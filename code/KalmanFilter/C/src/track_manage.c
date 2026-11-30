/**
 * @file    track_manage.c
 * @brief   航迹关联与管理实现：逐圈状态机
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/run/run_real.py 的 Trk / Chain。
 *
 * 一圈一帧：融合 → 预测 → 波门贪心关联 → 更新 / 外推 / 删除 → 起批 → 重复合并。
 * 逐束在线（sweep_feed 攒满一圈）和整表批处理共用这一个状态机，行为不会分叉。
 *
 * 状态迁移：
 *   tentative --hits≥3 且 4 圈内--> confirmed
 *   tentative --漏 1 圈 / 4 圈内未达 3 hit--> deleted
 *   confirmed --漏 1 圈--> coasting --关联上--> confirmed
 *   confirmed --连续漏 coast 圈--> deleted
 *   两条 confirmed 相距 < 120 m 连续 3 圈 --> 后者 deleted
 */
#include "track_manage.h"
#include "ekf.h"
#include "fusion.h"
#include <string.h>

/* ======================= 内部工具 ======================= */

/**
 * @brief  向航迹历史环形缓冲追加一个点（当前估计位置）
 * @param[in,out] t  航迹
 * @param[in]     k  圈号
 * @return 无
 * @note   满 ARPA_MAX_HIST 后整体前移一格丢最旧点
 */
static void push_hist(Trk *t, int k) {
    if (t->hist_n >= ARPA_MAX_HIST) {
        for (int i = 1; i < ARPA_MAX_HIST; ++i) t->hist[i - 1] = t->hist[i];
        t->hist_n = ARPA_MAX_HIST - 1;
    }
    t->hist[t->hist_n].k = k;
    t->hist[t->hist_n].x = t->x[0];
    t->hist[t->hist_n].y = t->x[1];
    t->hist_n++;
}

/**
 * @brief  新建航迹：用融合量测首帧初始化 EKF，状态 tentative
 * @param[in,out] c    状态机
 * @param[in]     f    起批用的融合量测
 * @param[in]     k0   起批圈号（Python 口径：候选所在圈 k−1）
 * @return 新航迹在 tracks[] 中的下标；航迹表满返回 -1
 * @note   EKF 的初始 R 取融合量测的等效方差；P 取 arpa_types.h 的 ARPA_P_POS/VEL/ACC
 */
static int add_track(Chain *c, const Meas *f, int k0) {
    if (c->n_trk >= ARPA_MAX_TRK) return -1;
    Trk *t = &c->tracks[c->n_trk];
    double sr = sqrt(fmax(f->var_r, 1.0));
    double sth = RAD2DEG(sqrt(fmax(f->var_th, 1e-8)));
    ekf_init(t, c->model, c->dt, sr, sth);
    ekf_update(t, f->R, f->th);
    t->id = c->next_id++;
    t->status = TRK_TENTATIVE;
    t->hits = 1; t->miss = 0; t->k0 = k0; t->conv_k = 0;
    t->near_cnt = 0; t->last_n = f->n;
    t->az_m = f->th; t->r_m = f->R;
    push_hist(t, k0);
    c->n_trk++;
    return c->n_trk - 1;
}

/**
 * @brief  用配对上的融合量测更新航迹（先覆盖 R，再 EKF 更新）
 * @param[in,out] t  航迹
 * @param[in]     f  融合量测
 * @return 无
 */
static void correct(Trk *t, const Meas *f) {
    ekf_set_R(t, f->var_r, f->var_th);
    ekf_update(t, f->R, f->th);
    t->last_n = f->n;
    t->az_m = f->th;
    t->r_m = f->R;
}

/* ======================= 对外接口（声明见 track_manage.h） ======================= */

/** @copydoc track_status_name */
const char *track_status_name(int status) {
    switch (status) {
        case TRK_TENTATIVE: return "tentative";
        case TRK_CONFIRMED: return "confirmed";
        case TRK_COASTING:  return "coasting";
        default:            return "deleted";
    }
}

/** @copydoc track_init */
void track_init(Chain *c, double dt, int model) {
    memset(c, 0, sizeof(Chain));
    c->dt = dt;
    c->model = model;
    c->next_id = 1;
    c->gate_main = ARPA_GATE_MAIN;
    c->gate_tent = ARPA_GATE_TENT;
    c->r_gap = ARPA_GAP0;
    c->span_max = ARPA_SPAN_MAX;
    c->az_step = ARPA_AZ_STEP;
    c->r_sep = ARPA_R_SEP;
    c->az_tol = 3.0;
    c->coast = ARPA_L_COAST;
}

/** @copydoc track_step */
const FrameRec *track_step(Chain *c, int k, const Contact *pk, int n_pk) {
    /* 1. 融合：一圈切片 → 每船一条量测 */
    static Meas meas[ARPA_MAX_MEAS];
    int nm = fusion_detect_real(pk, n_pk, meas, ARPA_MAX_MEAS,
                                c->r_gap, c->span_max, c->az_step, c->r_sep, c->az_tol);

    /* 存活航迹索引 */
    int live[ARPA_MAX_TRK], n_live = 0;
    for (int i = 0; i < c->n_trk; ++i)
        if (c->tracks[i].status != TRK_DELETED) live[n_live++] = i;

    /* 2. 预测：算每条存活航迹的预测点与新息协方差 */
    static double xp[ARPA_MAX_TRK][6];
    static double Sp[ARPA_MAX_TRK][2][2];
    for (int li = 0; li < n_live; ++li) {
        Trk *t = &c->tracks[live[li]];
        ekf_predict(t, xp[li], Sp[li]);
        t->az_m = 0.0; t->r_m = 0.0;      /* 本圈是否拿到量测，看这两个字段是否非 0 */
    }

    /* 3. 关联：波门 + 贪心全局最近邻 */
    static double cost[ARPA_MAX_TRK][ARPA_MAX_MEAS];
    for (int i = 0; i < n_live; ++i) {
        Trk *t = &c->tracks[live[i]];
        double gate = (t->status == TRK_TENTATIVE) ? c->gate_tent : c->gate_main;
        for (int j = 0; j < nm; ++j) {
            double d2 = ekf_mahal(xp[i], Sp[i], meas[j].R, meas[j].th);
            cost[i][j] = (d2 <= gate) ? d2 : 1e18;
        }
    }
    int used_c[ARPA_MAX_MEAS];
    memset(used_c, 0, sizeof(used_c));
    int pair_i[ARPA_MAX_MEAS], pair_j[ARPA_MAX_MEAS], n_pair = 0;
    int cap = n_live < nm ? n_live : nm;
    while (n_pair < cap) {                 /* 每轮取全局最小 d²，配对后该行列置 ∞ */
        double best = 1e18; int bi = -1, bj = -1;
        for (int i = 0; i < n_live; ++i)
            for (int j = 0; j < nm; ++j)
                if (cost[i][j] < best) { best = cost[i][j]; bi = i; bj = j; }
        if (bi < 0 || !isfinite(best)) break;
        pair_i[n_pair] = bi; pair_j[n_pair] = bj; n_pair++;
        used_c[bj] = 1;
        for (int j = 0; j < nm; ++j) cost[bi][j] = 1e18;
        for (int i = 0; i < n_live; ++i) cost[i][bj] = 1e18;
    }

    int assigned[ARPA_MAX_TRK];
    memset(assigned, 0, sizeof(assigned));
    int n_birth = 0, n_del = 0;

    /* 4. S8a 已配对：更新 + 状态迁移 */
    for (int p = 0; p < n_pair; ++p) {
        int li = pair_i[p], j = pair_j[p];
        Trk *t = &c->tracks[live[li]];
        correct(t, &meas[j]);
        t->hits++; t->miss = 0;
        assigned[li] = 1;
        if (t->status == TRK_TENTATIVE) {
            if (t->hits >= ARPA_M_HIT && (k - t->k0 + 1) <= ARPA_N_SCAN) {
                /* 转确认前查重：与已有确认航迹 100 m 内重合则直接删 */
                int dup = 0;
                for (int o = 0; o < c->n_trk; ++o) {
                    Trk *q = &c->tracks[o];
                    if (q->status == TRK_CONFIRMED && q->id != t->id &&
                        hypot(t->x[0] - q->x[0], t->x[1] - q->x[1]) < 100.0) { dup = 1; break; }
                }
                if (dup) { t->status = TRK_DELETED; n_del++; }
                else { t->status = TRK_CONFIRMED; t->conv_k = k; }
            } else if ((k - t->k0 + 1) >= ARPA_N_SCAN) {
                t->status = TRK_DELETED; n_del++;      /* 4 圈内没凑够 3 hit */
            }
        } else if (t->status == TRK_COASTING) {
            t->status = TRK_CONFIRMED;                 /* 外推中关联上 → 复活 */
        }
    }

    /* 5. S8b 未配对：外推 + 删除 / 转外推 */
    for (int li = 0; li < n_live; ++li) {
        if (assigned[li]) continue;
        Trk *t = &c->tracks[live[li]];
        ekf_advance(t);
        t->miss++;
        if (t->status == TRK_TENTATIVE && t->miss >= 1) {
            t->status = TRK_DELETED; n_del++;
        } else if (t->status == TRK_CONFIRMED && t->miss >= (int)c->coast) {
            t->status = TRK_DELETED; n_del++;
        } else if (t->status == TRK_CONFIRMED) {
            t->status = TRK_COASTING;
        }
    }

    /* 6. S8c 起始：本圈落点 + 上一圈候选，两圈对上才起批 */
    for (int j = 0; j < nm; ++j) {
        if (used_c[j]) continue;
        int near = 0;                        /* 离现有航迹 150 m 内不起新批 */
        for (int i = 0; i < c->n_trk; ++i) {
            Trk *q = &c->tracks[i];
            if (q->status != TRK_DELETED &&
                hypot(meas[j].x - q->x[0], meas[j].y - q->x[1]) < 150.0) { near = 1; break; }
        }
        if (near) continue;
        int hit = -1;                        /* 与上一圈候选 120 m 内对上 */
        for (int ci = 0; ci < c->n_cand; ++ci) {
            if (c->cand[ci].k == k - 1 &&
                hypot(meas[j].x - c->cand[ci].x, meas[j].y - c->cand[ci].y) < 120.0) {
                hit = ci; break;
            }
        }
        if (hit >= 0) {
            add_track(c, &meas[j], k - 1);
            n_birth++;
            for (int ci = hit; ci < c->n_cand - 1; ++ci) c->cand[ci] = c->cand[ci + 1];
            c->n_cand--;
        } else if (c->n_cand < ARPA_MAX_PK) {   /* 对不上：留作本圈候选 */
            c->cand[c->n_cand].k = k;
            c->cand[c->n_cand].x = meas[j].x;
            c->cand[c->n_cand].y = meas[j].y;
            c->n_cand++;
        }
    }
    /* 候选只保留上一圈 */
    int nc = 0;
    for (int ci = 0; ci < c->n_cand; ++ci)
        if (k - c->cand[ci].k <= 1) c->cand[nc++] = c->cand[ci];
    c->n_cand = nc;

    /* 7. S8d 重复航迹合并 */
    for (int a = 0; a < c->n_trk; ++a) {
        Trk *ta = &c->tracks[a];
        if (ta->status != TRK_CONFIRMED) continue;
        for (int b = a + 1; b < c->n_trk; ++b) {
            Trk *tb = &c->tracks[b];
            if (tb->status != TRK_CONFIRMED) continue;
            if (hypot(ta->x[0] - tb->x[0], ta->x[1] - tb->x[1]) < ARPA_MERGE_DIST) {
                tb->near_cnt++;
                if (tb->near_cnt >= ARPA_MERGE_CNT) { tb->status = TRK_DELETED; n_del++; }
            } else {
                tb->near_cnt = 0;
            }
        }
    }

    /* 留存本圈融合量测，供对外 pkt 打包 */
    c->n_last_meas = nm;
    for (int j = 0; j < nm; ++j) c->last_meas[j] = meas[j];

    /* 历史点 + 统计 */
    int n_trk = 0, n_conf = 0;
    for (int i = 0; i < c->n_trk; ++i) {
        Trk *t = &c->tracks[i];
        if (t->status == TRK_DELETED) continue;
        push_hist(t, k);
        n_trk++;
        if (t->status == TRK_CONFIRMED) n_conf++;
    }

    FrameRec *rec = &c->log[c->n_log++];
    rec->k = k; rec->n_plot = n_pk; rec->n_meas = nm;
    rec->n_trk = n_trk; rec->n_conf = n_conf;
    rec->n_birth = n_birth; rec->n_del = n_del;
    return rec;
}

/** @copydoc track_snapshot */
int track_snapshot(const Chain *c, TrackSnap *out, int max_out) {
    int n = 0;
    for (int i = 0; i < c->n_trk && n < max_out; ++i) {
        const Trk *t = &c->tracks[i];
        if (t->status == TRK_DELETED) continue;
        TrackSnap *s = &out[n++];
        s->id = t->id; s->status = t->status;
        s->x = t->x[0]; s->y = t->x[1];
        s->ax = t->nx == 6 ? t->x[4] : 0.0;
        s->ay = t->nx == 6 ? t->x[5] : 0.0;
        ekf_kn_cog(t, &s->kn, &s->cog);
        s->hits = t->hits; s->miss = t->miss;
        s->age = t->hits + t->miss;
        s->hist_n = t->hist_n;
        for (int h = 0; h < t->hist_n; ++h) s->hist[h] = t->hist[h];
    }
    return n;
}
