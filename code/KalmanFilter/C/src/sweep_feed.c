/**
 * @file    sweep_feed.c
 * @brief   逐束攒圈实现
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/io/radar_feed.py（判圈）+ python/run/online_track.py（SweepTracker 攒圈）。
 *
 * 典型用法：
 *   feed_init(&feed, 0.3);
 *   for 每束:
 *       n_c = 本束回波数（真机一帧多条 / 仿真 sim_beam；空束 n_c = 0 也要推）
 *       if (feed_push_contacts(&feed, beam_az, c, n_c, out, N, &n))   // 跨圈：out 是刚攒满的一圈
 *           api_frame(&api, out, n, k++);
 *   feed_flush(&feed, out, N, &n);                           // 收尾残余
 *   一帧只有一条回波时用 feed_push(az, r, w, obj, ...) 即可（内部转调上面那个）。
 */
#include "sweep_feed.h"
#include <math.h>
#include <string.h>

/** @copydoc feed_init */
void feed_init(Feed *f, double az_beam) {
    memset(f, 0, sizeof(Feed));
    f->az_beam = az_beam > 0.0 ? az_beam : 0.3;
    f->beams_per_round = (int)floor(360.0 / f->az_beam + 0.5);
}

/** @copydoc feed_push_contacts */
int feed_push_contacts(Feed *f, double beam_az, const Contact *c, int n_c,
                       Contact *out, int max_out, int *n_out) {
    *n_out = 0;
    int new_round = 0;

    if (f->n > 0) {
        if (beam_az < f->prev_az - 180.0) {
            new_round = 1;              /* 主判据：方位回绕（用标称方位，不受量测噪声影响） */
            f->wrapped = 1;
        } else if (!f->wrapped && f->beam_count >= f->beams_per_round &&
                   fabs(beam_az - f->prev_az) < 1e-9) {
            new_round = 1;              /* 兜底：束数满且方位完全不动 */
        }
    }

    if (new_round) {                    /* 吐出上一圈，清空缓冲 */
        int cnt = f->n < max_out ? f->n : max_out;
        for (int i = 0; i < cnt; ++i) out[i] = f->buf[i];
        *n_out = cnt;
        f->n = 0;
        f->beam_count = 0;
    }

    for (int i = 0; i < n_c; ++i) {     /* 本束所有回波进缓冲（各带自己的量测方位） */
        if (f->n < ARPA_MAX_PK) {
            f->buf[f->n] = c[i];
            f->n++;
        }
    }
    f->beam_count++;
    f->prev_az = beam_az;
    return new_round;
}

/** @copydoc feed_push */
int feed_push(Feed *f, double az, double r, double w, int obj,
              Contact *out, int max_out, int *n_out) {
    Contact c;
    c.r = r;
    c.az = az;
    c.w = w;
    c.obj = obj;
    return feed_push_contacts(f, az, &c, 1, out, max_out, n_out);
}

/** @copydoc feed_flush */
int feed_flush(Feed *f, Contact *out, int max_out, int *n_out) {
    int cnt = f->n < max_out ? f->n : max_out;
    for (int i = 0; i < cnt; ++i) out[i] = f->buf[i];
    *n_out = cnt;
    f->n = 0;
    return cnt > 0;
}
