/**
 * @file    beam_sim.c
 * @brief   束级仿真器实现：逐束生成回波（多目标 + 噪声 + 杂波）
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/io/frame_stream.py 的 BeamSim。
 *
 * 一束的处理顺序（_beam）：
 *   1. 标称方位 az = b · az_beam；
 *   2. 对每个目标：真值位置 → 船体四角 → 本束是否落在船体角宽内 → 沿扫描线切船体得 (rc, w)
 *      → 加测距/测角噪声 → 一条回波；
 *   3. 以 p_clutter 概率追加 1 颗杂波。
 *
 * 几何约定与 Python 完全一致：
 *   航向单位向量 h = (sin crs, cos crs)（正北 0 顺时针，x 东 y 北），
 *   右舷单位向量 b = (cos crs, −sin crs)，
 *   四角 = 中心 ± L/2·h ± B/2·b，B = 0.25 L。
 */
#include "beam_sim.h"

#include <math.h>

/** @brief 默认场景表（对应 Python arpa_pipeline.TARGETS，顺序、数值逐项一致） */
const SimTarget SIM_TARGETS[SIM_N_TARGETS] = {
    { "大船 A",  -1500.0,  3500.0, 10.0,  60.0, 180.0 },
    { "货船 B",   2600.0,  2600.0, 12.0, 200.0, 120.0 },
    { "渔船 C",  -2800.0,  1600.0,  5.0, 110.0,  22.0 },
    { "快艇 D",   1500.0, -2600.0, 16.0, 330.0,  15.0 },
    { "固定标 E", 4200.0,  3000.0,  0.0,   0.0,  10.0 },
};

/**
 * @brief  splitmix64 单步：推进状态并返回一个 64 位随机数
 * @param[in,out] s  仿真器上下文（rng 字段推进）
 * @return 64 位均匀随机数
 */
static uint64_t rng_u64(BeamSim *s)
{
    uint64_t z = (s->rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/** @copydoc sim_next_uniform */
double sim_next_uniform(BeamSim *s)
{
    /* 取高 53 位：和 numpy 一样是 [0,1) 上的 53 位精度均匀数 */
    return (double)(rng_u64(s) >> 11) * (1.0 / 9007199254740992.0);
}

/** @copydoc sim_next_normal */
double sim_next_normal(BeamSim *s, double sigma)
{
    /* Box-Muller：u1 开方取对数要防 0 */
    double u1 = sim_next_uniform(s);
    double u2 = sim_next_uniform(s);
    if (u1 < 1e-300) u1 = 1e-300;
    return sigma * sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

/**
 * @brief  船体四角坐标
 * @param[in]  cx, cy  船中心，m
 * @param[in]  L       船长，m
 * @param[in]  B       船宽，m
 * @param[in]  crs     航向，deg
 * @param[out] px[4]   四角 x，m（顺序：艏右、艏左、艉左、艉右）
 * @param[out] py[4]   四角 y，m
 * @return 无
 */
static void corners(double cx, double cy, double L, double B, double crs,
                    double px[4], double py[4])
{
    double cr = DEG2RAD(crs);
    double hx = sin(cr), hy = cos(cr);     /* 船头方向（x 东 y 北） */
    double bx = cos(cr), by = -sin(cr);    /* 右舷方向 */
    static const int sgn[4][2] = { { 1, 1 }, { 1, -1 }, { -1, -1 }, { -1, 1 } };
    for (int i = 0; i < 4; ++i) {
        px[i] = cx + sgn[i][0] * (L / 2.0) * hx + sgn[i][1] * (B / 2.0) * bx;
        py[i] = cy + sgn[i][0] * (L / 2.0) * hy + sgn[i][1] * (B / 2.0) * by;
    }
}

/**
 * @brief  船体角宽：四角方位相对船中心方位的最大偏离
 * @param[in]  cx, cy   船中心，m
 * @param[in]  L        船长，m
 * @param[in]  B        船宽，m
 * @param[in]  crs      航向，deg
 * @param[out] th0_deg  船中心方位，deg
 * @return 半角宽，deg（|az − th0| ≤ 返回值 的束都能扫到这条船）
 */
static double extent_half(double cx, double cy, double L, double B, double crs,
                          double *th0_deg)
{
    double px[4], py[4];
    double th0 = RAD2DEG(atan2(cy, cx));
    double half = 0.0;
    corners(cx, cy, L, B, crs, px, py);
    for (int i = 0; i < 4; ++i) {
        double d = fabs(wrap180(RAD2DEG(atan2(py[i], px[i])) - th0));
        if (d > half) half = d;
    }
    *th0_deg = th0;
    return half;
}

/**
 * @brief  沿本束扫描线切船体：四角在扫描线上的投影，取中点与跨度
 * @param[in]  cx, cy  船中心，m
 * @param[in]  L       船长，m
 * @param[in]  B       船宽，m
 * @param[in]  crs     航向，deg
 * @param[in]  az      本束方位，deg
 * @param[out] rc      段中心距离，m
 * @param[out] w       段宽，m
 * @return 无
 * @note   正横切到最长（≈L）、首尾切到最窄（≈B），与真实雷达"一个方位一个距离 + 段宽"同形态
 */
static void chord(double cx, double cy, double L, double B, double crs, double az,
                  double *rc, double *w)
{
    double px[4], py[4];
    double ux = cos(DEG2RAD(az)), uy = sin(DEG2RAD(az));
    double pmin = 1e300, pmax = -1e300;
    corners(cx, cy, L, B, crs, px, py);
    for (int i = 0; i < 4; ++i) {
        double p = px[i] * ux + py[i] * uy;
        if (p < pmin) pmin = p;
        if (p > pmax) pmax = p;
    }
    *rc = 0.5 * (pmax + pmin);
    *w = pmax - pmin;
}

/** @copydoc sim_init */
void sim_init(BeamSim *s, uint64_t seed, int n_sweep, double az_beam,
              double sweep_s, double gain, int clutter)
{
    s->az_beam = az_beam > 0.0 ? az_beam : 0.3;
    s->n_beam = (int)floor(360.0 / s->az_beam + 0.5);
    s->n_sweep = n_sweep > 0 ? n_sweep : 1;
    s->sweep_s = sweep_s > 0.0 ? sweep_s : ARPA_DT;
    s->gain = gain;
    s->clutter = clutter ? 1 : 0;
    s->p_clutter = s->clutter ? 2.0 / (double)s->n_beam : 0.0;
    s->sigma_r = ARPA_SIGMA_R;
    s->sigma_th = ARPA_SIGMA_THETA;
    s->rng = seed ? seed : 0x9E3779B97F4A7C15ULL;
    sim_set_targets(s, SIM_TARGETS, SIM_N_TARGETS);
}

/** @copydoc sim_set_targets */
int sim_set_targets(BeamSim *s, const SimTarget *t, int n)
{
    if (n > SIM_MAX_TARGETS) n = SIM_MAX_TARGETS;
    for (int i = 0; i < n; ++i) s->targets[i] = t[i];
    s->n_targets = n;
    return n;
}

/** @copydoc sim_truth */
void sim_truth(const BeamSim *s, int idx, int k, double *x, double *y)
{
    const SimTarget *t = &s->targets[idx];
    double v = t->spd_kn * ARPA_KN;                        /* kn → m/s */
    double cr = DEG2RAD(t->crs);
    *x = t->x0 + v * sin(cr) * s->sweep_s * (double)k;
    *y = t->y0 + v * cos(cr) * s->sweep_s * (double)k;
}

/** @copydoc sim_beam */
int sim_beam(BeamSim *s, int k, int b, Contact *out, int max_out)
{
    int n = 0;
    double az = (double)b * s->az_beam;                    /* 标称方位，deg */

    /* 1. 各目标：角宽内才出回波，沿扫描线切船体 */
    for (int i = 0; i < s->n_targets && n < max_out; ++i) {
        const SimTarget *t = &s->targets[i];
        double cx, cy, th0, rc, w;
        sim_truth(s, i, k, &cx, &cy);
        double half = extent_half(cx, cy, t->L, 0.25 * t->L, t->crs, &th0);
        if (fabs(wrap180(az - th0)) > half) continue;

        chord(cx, cy, t->L, 0.25 * t->L, t->crs, az, &rc, &w);
        out[n].r = rc + sim_next_normal(s, s->sigma_r * s->gain);   /* 测距噪声 */
        out[n].az = wrap360(az + sim_next_normal(s, s->sigma_th));   /* 测角噪声，环绕到 [0,360) */
        out[n].w = w;
        out[n].obj = i;
        n++;
    }

    /* 2. 杂波：每束以 p_clutter 概率出 1 颗，obj = -1 */
    if (s->clutter && n < max_out && sim_next_uniform(s) < s->p_clutter) {
        out[n].az = wrap360(sim_next_uniform(s) * 360.0);
        out[n].r = 800.0 + sim_next_uniform(s) * (6500.0 - 800.0);
        out[n].w = 0.0;
        out[n].obj = -1;
        n++;
    }
    return n;
}
