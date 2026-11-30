/**
 * @file    track_api.c
 * @brief   对外接口打包实现：Chain 结果 → Pkt
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/io/track_api.py 的 _pack（plots/meas/tracks/stats）与 _window（绘图范围）。
 */
#include "track_api.h"
#include "fusion.h"
#include <math.h>
#include <string.h>

/* ======================= 内部工具 ======================= */

/**
 * @brief  四舍五入到 0.1（对齐 Python round(v, 1)）
 * @param[in] v  输入
 * @return 保留一位小数的值
 */
static double round1(double v) { return floor(v * 10.0 + 0.5) / 10.0; }

/* 运行期窗口锁：一旦有航迹就只扩不缩，否则远端杂波切片时有时无，
 * window 会 6.5→8→6.5 km 来回跳，显控跟着整幅画面缩放平移 */
static WinSnap s_win_lock;
static int     s_win_has;

/**
 * @brief  算建议绘图范围：航迹 + 航迹历史定范围（只扩不缩）；一条航迹都没有时才用切片兜底
 * @param[in]  p      当前数据包
 * @param[out] w      绘图范围
 * @param[in]  min_r  近距杂波下限，m（兜底时小于它的切片不参与定范围）
 * @return 无
 * @note   跨度不足 500 m 按 500 m 算，避免近距目标把范围压得太小；无数据时 w->has = 0。
 *         显控只画航迹，切片不再参与定范围，杂波进出不会让量程抖动。
 */
static void compute_window(const Pkt *p, WinSnap *w, double min_r) {
    static double xs[ARPA_MAX_TRK * ARPA_MAX_HIST + ARPA_MAX_PK];
    static double ys[ARPA_MAX_TRK * ARPA_MAX_HIST + ARPA_MAX_PK];
    int n = 0;

    for (int t = 0; t < p->n_trk; ++t) {
        const TrackSnap *s = &p->tracks[t];
        xs[n] = s->x; ys[n] = s->y; n++;
        for (int h = 0; h < s->hist_n; ++h) { xs[n] = s->hist[h].x; ys[n] = s->hist[h].y; n++; }
    }
    if (n == 0) {
        if (s_win_has) { *w = s_win_lock; return; }   /* 起过航迹就一直用锁定的范围 */
        for (int i = 0; i < p->n_plot; ++i)           /* 还没有过航迹：按切片兜底 */
            if (p->plots[i].r >= min_r) { xs[n] = p->plots[i].x; ys[n] = p->plots[i].y; n++; }
    }

    w->min_r = min_r;
    if (n == 0) { w->has = 0; return; }

    double x0 = xs[0], x1 = xs[0], y0 = ys[0], y1 = ys[0];
    for (int i = 1; i < n; ++i) {
        x0 = fmin(x0, xs[i]); x1 = fmax(x1, xs[i]);
        y0 = fmin(y0, ys[i]); y1 = fmax(y1, ys[i]);
    }
    double dx = fmax(x1 - x0, 500.0), dy = fmax(y1 - y0, 500.0);
    x0 = round1(x0 - 0.1 * dx);
    x1 = round1(x1 + 0.1 * dx);
    y0 = round1(y0 - 0.1 * dy);
    y1 = round1(y1 + 0.1 * dy);
    if (s_win_has) {                          /* 旧范围并进来：只扩不缩 */
        x0 = fmin(x0, s_win_lock.xmin); x1 = fmax(x1, s_win_lock.xmax);
        y0 = fmin(y0, s_win_lock.ymin); y1 = fmax(y1, s_win_lock.ymax);
    }
    w->xmin = x0; w->xmax = x1; w->ymin = y0; w->ymax = y1;
    w->has = 1;
    if (p->n_trk > 0) {       /* 只有航迹定的窗口才上锁；切片兜底不参与锁定 */
        s_win_lock = *w;
        s_win_has = 1;
    }
}

/* ======================= 对外接口（声明见 track_api.h） ======================= */

/** @copydoc api_init */
void api_init(TrackAPI *a, double dt, int model) {
    memset(a, 0, sizeof(TrackAPI));
    a->dt = dt;
    a->min_r = ARPA_MIN_R;
    a->k = -1;
    s_win_has = 0;
    track_init(&a->chain, dt, model);
}

/** @copydoc api_frame */
const Pkt *api_frame(TrackAPI *a, const Contact *pk, int n_pk, int k) {
    a->k = (k < 0) ? a->k + 1 : k;
    track_step(&a->chain, a->k, pk, n_pk);

    Pkt *p = &a->pkt;
    memset(p, 0, sizeof(Pkt));
    p->k = a->k;
    p->t = round1(a->k * a->dt);
    p->dt = a->dt;

    /* plots：本圈切片（画红圈） */
    p->n_plot = n_pk;
    for (int i = 0; i < n_pk; ++i) {
        double x, y;
        fusion_polar_xy(pk[i].r, pk[i].az, &x, &y);
        p->plots[i].x = round1(x);
        p->plots[i].y = round1(y);
        p->plots[i].r = round1(pk[i].r);
        p->plots[i].az = round1(pk[i].az);
    }

    /* meas：本圈融合中心（画红叉） */
    p->n_meas = a->chain.n_last_meas;
    for (int j = 0; j < p->n_meas; ++j) {
        const Meas *m = &a->chain.last_meas[j];
        p->meas[j].x = round1(m->x);
        p->meas[j].y = round1(m->y);
        p->meas[j].r = round1(m->R);
        p->meas[j].az = round1(m->th);
        p->meas[j].n = m->n;
    }

    /* tracks：航迹快照 + 确认数 */
    p->n_trk = track_snapshot(&a->chain, p->tracks, ARPA_MAX_TRK);
    p->n_conf = 0;
    for (int t = 0; t < p->n_trk; ++t)
        if (p->tracks[t].status == TRK_CONFIRMED) p->n_conf++;

    compute_window(p, &p->window, a->min_r);
    return p;
}

/** @copydoc api_set_truth */
void api_set_truth(TrackAPI *a, const TruthSnap *t, int n)
{
    if (n < 0) n = 0;
    if (n > ARPA_MAX_TRUTH) n = ARPA_MAX_TRUTH;
    a->pkt.n_truth = n;
    for (int i = 0; i < n; ++i)
        a->pkt.truth[i] = t[i];
}
