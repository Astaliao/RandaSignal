/**
 * @file    beam_sim.h
 * @brief   束级仿真器 — 接口声明：按方位步进逐束生成回波（多目标 + 测距/测角噪声 + 杂波）
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/io/frame_stream.py 的 BeamSim（_corners / _extent / _chord / _beam），
 * 场景表对应 python/core/arpa_pipeline.py 的 TARGETS / build_truth。
 *
 * 接法与真机完全一样：sim_beam() 吐出的 Contact[] 直接喂 sweep_feed.feed_push_contacts()，
 * 跨圈吐出整圈再交 track_api.api_frame()。所以"仿真跑得通"="真机数据接得上"。
 *
 * 回波口径（与 Python 一致）：
 *   1. 船体按矩形（长 L、宽 0.25L）建模，沿本束扫描线切船体，得到 段中心距离 rc 与 段宽 w
 *      —— 正横切到最长、首尾切到最窄，和真实雷达每帧给的"段中心距离 + 段宽"同形态；
 *   2. 只有船体角宽覆盖到本束方位时才出回波；
 *   3. 测距加 N(0, σ_R·gain)，测角加 N(0, σ_θ)，σ 取 arpa_types.h 的 ARPA_SIGMA_R / ARPA_SIGMA_THETA；
 *   4. 杂波：每束以 p = 2/n_beam 出 1 颗（平均每圈 2 颗），方位 U(0,360)、距离 U(800,6500)、obj = -1。
 *
 * 随机数：Python 用 numpy default_rng（PCG64），C 侧用 splitmix64 + Box-Muller；
 * 统计特性一致但序列不逐位相同，同一 seed 在 C 内部可复现。
 */
#ifndef BEAM_SIM_H
#define BEAM_SIM_H

#include <stdint.h>
#include "arpa_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief 仿真器最多支持的目标数 */
#define SIM_MAX_TARGETS 16

/**
 * @brief  仿真场景中的一个目标（对应 Python TARGETS 元组：名字, x0, y0, 航速kn, 航向deg, 船长m）
 */
typedef struct {
    const char *name;  /**< 目标名（日志用） */
    double x0, y0;     /**< 起点，m */
    double spd_kn;     /**< 航速，kn（内部按 ARPA_KN 换成 m/s） */
    double crs;        /**< 航向，deg（正北 0 顺时针） */
    double L;          /**< 船长，m；船宽按 Python 口径固定取 0.25 L */
} SimTarget;

/**
 * @brief  仿真器上下文（对应 Python BeamSim 实例）
 */
typedef struct {
    SimTarget targets[SIM_MAX_TARGETS]; /**< 场景目标表 */
    int       n_targets;                /**< 目标数 */
    double    az_beam;                  /**< 每束方位步进，deg */
    int       n_beam;                   /**< 一圈束数 = round(360 / az_beam) */
    int       n_sweep;                  /**< 仿真圈数 */
    double    sweep_s;                  /**< 一圈时长，s */
    double    gain;                     /**< 测距噪声增益（乘在 σ_R 上，标定时调） */
    int       clutter;                  /**< 是否加杂波：0 否 / 1 是 */
    double    p_clutter;                /**< 单束出杂波概率 = 2 / n_beam */
    double    sigma_r;                  /**< 测距噪声 std，m */
    double    sigma_th;                 /**< 测角噪声 std，deg */
    uint64_t  rng;                      /**< splitmix64 内部状态 */
} BeamSim;

/** @brief 默认场景表（与 Python TARGETS 逐项一致）：大船/货船/渔船/快艇/固定标 */
extern const SimTarget SIM_TARGETS[5];
/** @brief SIM_TARGETS 的目标数 */
#define SIM_N_TARGETS 5

/**
 * @brief  初始化仿真器（默认装入 SIM_TARGETS 场景）
 * @param[out] s        仿真器上下文
 * @param[in]  seed     随机种子（0 则用固定常数，保证可复现）
 * @param[in]  n_sweep  仿真圈数（≤ 0 按 1）
 * @param[in]  az_beam  每束方位步进，deg（≤ 0 按 0.3，即一圈 1200 束）
 * @param[in]  sweep_s  一圈时长，s（≤ 0 按 ARPA_DT）
 * @param[in]  gain     测距噪声增益（乘在 σ_R 上）
 * @param[in]  clutter  是否加杂波：0 否 / 1 是
 * @return 无
 */
void sim_init(BeamSim *s, uint64_t seed, int n_sweep, double az_beam,
              double sweep_s, double gain, int clutter);

/**
 * @brief  替换场景表（自定义目标）
 * @param[out] s  仿真器上下文
 * @param[in]  t  目标数组
 * @param[in]  n  目标数（超过 SIM_MAX_TARGETS 截断）
 * @return 实际装入的目标数
 */
int sim_set_targets(BeamSim *s, const SimTarget *t, int n);

/**
 * @brief  第 k 圈第 idx 个目标的真值位置（匀速直线，对应 Python build_truth）
 * @param[in]  s    仿真器上下文
 * @param[in]  idx  目标下标
 * @param[in]  k    圈号
 * @param[out] x    真值 x，m
 * @param[out] y    真值 y，m
 * @return 无
 */
void sim_truth(const BeamSim *s, int idx, int k, double *x, double *y);

/**
 * @brief  生成一束回波
 * @param[in,out] s       仿真器上下文（推进随机数状态）
 * @param[in]     k       圈号
 * @param[in]     b       束号（0..n_beam-1），标称方位 = b · az_beam
 * @param[out]    out     回波数组（调用方分配）
 * @param[in]     max_out out 容量
 * @return 本束回波条数（0 表示空束；超出 max_out 的部分丢弃）
 * @note   每条回波 az 已环绕到 [0,360)，r/w 单位 m，obj 为目标下标（杂波 -1）
 */
int sim_beam(BeamSim *s, int k, int b, Contact *out, int max_out);

/**
 * @brief  均匀随机数 U[0,1)
 * @param[in,out] s  仿真器上下文
 * @return 随机数
 */
double sim_next_uniform(BeamSim *s);

/**
 * @brief  高斯随机数 N(0, σ²)（Box-Muller）
 * @param[in,out] s      仿真器上下文
 * @param[in]     sigma  标准差
 * @return 随机数
 */
double sim_next_normal(BeamSim *s, double sigma);

#ifdef __cplusplus
}
#endif
#endif /* BEAM_SIM_H */
