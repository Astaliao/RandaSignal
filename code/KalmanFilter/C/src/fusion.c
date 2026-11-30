/**
 * @file    fusion.c
 * @brief   点迹凝聚与融合实现
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：
 *   真机链路  python/run/run_real.py   merge_sweep / detect_real
 *   仿真链路  python/core/arpa_pipeline.py  cluster_first / merge_hull / fuse_cluster / polish
 *   融合核心  python/core/arpa_pipeline.py  fuse_cluster（两链路共用）
 *
 * 调用关系：
 *   fusion_detect_real → merge_sweep → fuse_cluster
 *   fusion_detect_sim  → cluster_first → merge_hull → fuse_cluster → polish
 *
 * 标量数学直接用 <math.h>（hypot / atan2 / cos / sin / fabs / fmin / fmax / remainder）。
 */
#include "fusion.h"
#include <string.h>

/* ======================= 真机链路：沿方位链式归并 ======================= */

/**
 * @brief  真机链路的簇：沿方位连续归并起来的一组切片（带径向包络）
 */
typedef struct {
    int idx[ARPA_MAX_PK]; /**< 簇内切片在 pk[] 中的下标 */
    int n;                /**< 切片数 */
    double rmin, rmax;    /**< 簇的径向包络 [rmin, rmax]，m（已含 ±w/2） */
    double az_last;       /**< 最后一片的展开方位，deg */
} Cluster;

/**
 * @brief  把一圈方位展开成单调序列：最大方位空缺当扫描接缝（±180 或 0/360 处不切断）
 * @param[in]  azs  原始方位数组，deg（可跨 0/360）
 * @param[in]  n    点数
 * @param[out] su   展开后的单调递增方位，deg（接缝后半段加了 360）
 * @param[out] idx  su 各元素对应的原数组下标
 * @return 无
 * @note   对应 Python run_real._unwrap_az
 */
static void unwrap_az(const double *azs, int n, double *su, int *idx) {
    static double a[ARPA_MAX_PK];
    static int order[ARPA_MAX_PK];

    for (int i = 0; i < n; ++i) { a[i] = wrap360(azs[i]); order[i] = i; }
    for (int i = 0; i < n - 1; ++i)                 /* 按方位升序（n 不大，交换排序够用） */
        for (int j = i + 1; j < n; ++j)
            if (a[order[j]] < a[order[i]]) { int t = order[i]; order[i] = order[j]; order[j] = t; }

    static double s[ARPA_MAX_PK];
    for (int i = 0; i < n; ++i) s[i] = a[order[i]];

    int cut = 0;
    double gap_max = -1.0;
    for (int i = 0; i < n; ++i) {
        double nxt = (i + 1 < n) ? s[i + 1] : s[0] + 360.0;
        double gap = nxt - s[i];
        if (gap > gap_max) { gap_max = gap; cut = i; }
    }

    int p = 0;
    for (int i = cut + 1; i < n; ++i) { su[p] = s[i];         idx[p] = order[i]; p++; }
    for (int i = 0; i <= cut; ++i)    { su[p] = s[i] + 360.0; idx[p] = order[i]; p++; }
}

/**
 * @brief  沿方位扫描的链式归并：相邻方位上径向包络重叠的切片连成同一簇
 * @param[in]  pk        本圈切片数组
 * @param[in]  n_pk      切片条数
 * @param[out] groups    输出簇数组（容量须 ≥ n_pk）
 * @param[in]  r_gap0    径向间隔合并阈值下限，m
 * @param[in]  span_max  合并后径向跨度上限，m
 * @param[in]  az_step   方位步进，deg
 * @param[in]  r_sep     同方位两船最小可分径向距离，m
 * @param[in]  az_tol    方位连续容差，deg
 * @return 簇数
 * @note   四条判据（都满足才算同一条船）：
 *         1) 方位连续：与上一片方位差 ≤ az_tol；
 *         2) 径向连续：径向间隔 ≤ max(r_gap0, 4·R·Δθ)；
 *         3) 同方位两条：方位差 < 0.5·Δθ 且径向间隔 ≥ r_sep → 是两条船，不并；
 *         4) 跨度上限：并进来之后径向跨度 ≤ span_max。
 *         对应 Python run_real.merge_sweep
 */
static int merge_sweep(const Contact *pk, int n_pk, Cluster *groups,
                       double r_gap0, double span_max, double az_step,
                       double r_sep, double az_tol) {
    static double azs[ARPA_MAX_PK], su[ARPA_MAX_PK];
    static int idx[ARPA_MAX_PK];

    if (n_pk <= 0) return 0;
    for (int i = 0; i < n_pk; ++i) azs[i] = pk[i].az;
    unwrap_az(azs, n_pk, su, idx);

    int ng = 0, have = 0;
    Cluster cur;
    for (int pos = 0; pos < n_pk; ++pos) {
        int i = idx[pos];
        double r = pk[i].r, half = 0.5 * pk[i].w;
        double lo = r - half, hi = r + half;

        if (!have) {                       /* 第一片：开新簇 */
            cur.n = 1; cur.idx[0] = i;
            cur.rmin = lo; cur.rmax = hi; cur.az_last = su[pos];
            have = 1;
            continue;
        }
        double daz = su[pos] - cur.az_last;
        double gap = (lo > cur.rmax) ? lo - cur.rmax
                   : (hi < cur.rmin) ? cur.rmin - hi : 0.0;   /* 包络重叠则间隔为 0 */
        double rc = 0.5 * (cur.rmin + cur.rmax);
        double r_gap = fmax(r_gap0, 4.0 * rc * DEG2RAD(az_step));
        double rmin_new = fmin(cur.rmin, lo), rmax_new = fmax(cur.rmax, hi);

        int join = (daz <= az_tol) && (gap <= r_gap)
                && !((daz < 0.5 * az_step) && (gap >= r_sep))
                && ((rmax_new - rmin_new) <= span_max);

        if (join) {
            cur.idx[cur.n++] = i;
            cur.rmin = rmin_new; cur.rmax = rmax_new;
            cur.az_last = su[pos];
        } else {                            /* 不满足：当前簇封口，开新簇 */
            groups[ng++] = cur;
            cur.n = 1; cur.idx[0] = i;
            cur.rmin = lo; cur.rmax = hi; cur.az_last = su[pos];
        }
    }
    if (have) groups[ng++] = cur;
    return ng;
}

/* ======================= 簇内融合（两条链路共用） ======================= */

/**
 * @brief  一簇多段 → 一条等效量测（加权中心 + 等效方差 + 尺度）
 * @param[in]  idx  簇内切片在 pk[] 中的下标数组
 * @param[in]  n    簇内切片数
 * @param[in]  pk   本圈切片数组
 * @param[out] m    输出量测
 * @return 无
 * @note   - 权重只含量测噪声 w = 1/(σx²+σy²)，方差由 σ_R 沿视线 / σ_θ·R 垂直视线投影；
 *         - 边缘切片剔除：段宽不到本簇最宽一半的不参与定心，全剔则保留；
 *         - 簇内散布是"船体占了多大一块"，输出成 spread / L_rad / dth，绝不并进 var；
 *         - 等效噪声：σ_R²/n + (0.1·Δr_span)²，σ_θ²/n + (0.1·Δr_span/R)²。
 *         对应 Python arpa_pipeline.fuse_cluster
 */
static void fuse_cluster(const int *idx, int n, const Contact *pk, Meas *m) {
    static double x[ARPA_MAX_PK], y[ARPA_MAX_PK], w[ARPA_MAX_PK];
    static double seg_w[ARPA_MAX_PK], rr[ARPA_MAX_PK], tt[ARPA_MAX_PK];
    static int keep[ARPA_MAX_PK];

    double sig_th_rad = DEG2RAD(ARPA_SIGMA_THETA);
    double wmax = 0.0;
    for (int a = 0; a < n; ++a) {
        int i = idx[a];
        double r = pk[i].r, th = pk[i].az;
        double px, py;
        fusion_polar_xy(r, th, &px, &py);
        x[a] = px; y[a] = py;
        seg_w[a] = pk[i].w; rr[a] = r; tt[a] = th;
        if (seg_w[a] > wmax) wmax = seg_w[a];

        /* 测量噪声投影到 x/y：σ_R 沿视线，σ_θ·R 垂直视线 */
        double tr = DEG2RAD(th);
        double sr2 = (ARPA_SIGMA_R * cos(tr)) * (ARPA_SIGMA_R * cos(tr))
                   + (r * sig_th_rad * sin(tr)) * (r * sig_th_rad * sin(tr));
        double st2 = (ARPA_SIGMA_R * sin(tr)) * (ARPA_SIGMA_R * sin(tr))
                   + (r * sig_th_rad * cos(tr)) * (r * sig_th_rad * cos(tr));
        double var = sr2 + st2;
        w[a] = var > 0.0 ? 1.0 / var : 1.0;
    }

    /* 边缘切片剔除 */
    int n_keep = 0;
    for (int a = 0; a < n; ++a) {
        keep[a] = (wmax <= 0.0) || (seg_w[a] >= 0.5 * wmax);
        n_keep += keep[a];
    }
    if (n_keep == 0) for (int a = 0; a < n; ++a) keep[a] = 1;

    /* 加权中心（只用保留的切片） */
    double wk_sum = 0.0, xw = 0.0, yw = 0.0;
    for (int a = 0; a < n; ++a) {
        double wk = keep[a] ? w[a] : 0.0;
        wk_sum += wk; xw += wk * x[a]; yw += wk * y[a];
    }
    double cx = wk_sum > 0.0 ? xw / wk_sum : 0.0;
    double cy = wk_sum > 0.0 ? yw / wk_sum : 0.0;

    /* 簇内散布（用未剔除权重） */
    double wsum = 0.0, spread = 0.0;
    for (int a = 0; a < n; ++a) wsum += w[a];
    for (int a = 0; a < n; ++a) {
        double dx = x[a] - cx, dy = y[a] - cy;
        spread += (dx * dx + dy * dy) * w[a];
    }
    spread = wsum > 0.0 ? spread / wsum : 0.0;

    /* 尺度：径向包络跨度、中心跨度、方位覆盖角 */
    double lo = 1e18, hi = -1e18, rmin = 1e18, rmax = -1e18, tmin = 1e18, tmax = -1e18;
    for (int a = 0; a < n; ++a) {
        lo = fmin(lo, rr[a] - 0.5 * seg_w[a]);
        hi = fmax(hi, rr[a] + 0.5 * seg_w[a]);
        rmin = fmin(rmin, rr[a]); rmax = fmax(rmax, rr[a]);
        tmin = fmin(tmin, tt[a]); tmax = fmax(tmax, tt[a]);
    }
    double span_cent = n > 1 ? rmax - rmin : 0.0;
    double dth_cover = n > 1 ? tmax - tmin : 0.0;

    double R = hypot(cx, cy);
    double r_safe = fmax(R, 1.0);
    double dth_term = 0.10 * span_cent;

    m->x = cx; m->y = cy; m->R = R;
    m->th = wrap360(RAD2DEG(atan2(cy, cx)));
    m->n = n;
    m->var_r = ARPA_SIGMA_R * ARPA_SIGMA_R / n + dth_term * dth_term;
    m->var_th = sig_th_rad * sig_th_rad / n + (dth_term / r_safe) * (dth_term / r_safe);
    m->spread = spread;
    m->L_rad = hi - lo;
    m->dth = dth_cover;
    m->n_idx = n;
    for (int a = 0; a < n; ++a) m->idx[a] = idx[a];
}

/** @copydoc fusion_polar_xy */
void fusion_polar_xy(double r, double th_deg, double *x, double *y) {
    double th = DEG2RAD(th_deg);
    *x = r * cos(th);
    *y = r * sin(th);
}

/** @copydoc fusion_detect_real */
int fusion_detect_real(const Contact *pk, int n_pk, Meas *meas, int max_meas,
                       double r_gap0, double span_max, double az_step,
                       double r_sep, double az_tol) {
    static Cluster groups[ARPA_MAX_PK];
    int ng = merge_sweep(pk, n_pk, groups, r_gap0, span_max, az_step, r_sep, az_tol);
    int nm = 0;
    for (int g = 0; g < ng && nm < max_meas; ++g)
        fuse_cluster(groups[g].idx, groups[g].n, pk, &meas[nm++]);
    return nm;
}

/* ======================= 仿真链路：一次 / 二次凝聚 + 碎片归并 ======================= */

/**
 * @brief  仿真链路一次凝聚产生的原始簇（只有成员下标）
 */
typedef struct {
    int idx[ARPA_MAX_PK]; /**< 簇内切片下标 */
    int n;                /**< 成员数 */
} RawCluster;

/**
 * @brief  一次凝聚的邻域半径：噪声下限与一个方位步进折算弧长取大
 * @param[in]  r  切片斜距，m
 * @return 邻域半径 eps，m
 * @note   eps = max(3σ_R, 1.3·R·Δθ)；取 1.3 倍是因为相邻方位格实际间距是弦长，略大于弧长
 */
static double eps_of(double r) {
    return fmax(3.0 * ARPA_SIGMA_R, 1.3 * r * DEG2RAD(ARPA_AZ_STEP));
}

/**
 * @brief  一次凝聚：队列区域生长（DBSCAN 式，无 MinPts），邻域取两簇 eps 较大值
 * @param[in]  pk    本圈切片数组
 * @param[in]  n_pk  切片条数
 * @param[out] cl    输出簇数组（容量须 ≥ n_pk）
 * @return 簇数
 * @note   对应 Python arpa_pipeline.cluster_first
 */
static int cluster_first(const Contact *pk, int n_pk, RawCluster *cl) {
    static double xy[ARPA_MAX_PK][2];
    static double eps[ARPA_MAX_PK];
    static int labels[ARPA_MAX_PK];
    static int queue[ARPA_MAX_PK];

    for (int i = 0; i < n_pk; ++i) {
        fusion_polar_xy(pk[i].r, pk[i].az, &xy[i][0], &xy[i][1]);
        eps[i] = eps_of(pk[i].r);
        labels[i] = -1;
    }
    int cid = 0;
    for (int i = 0; i < n_pk; ++i) {
        if (labels[i] != -1) continue;
        labels[i] = cid;
        int qh = 0, qt = 0;
        for (int j = 0; j < n_pk; ++j) {
            if (j == i) continue;
            double e = fmax(eps[i], eps[j]);
            if (hypot(xy[i][0] - xy[j][0], xy[i][1] - xy[j][1]) <= e) queue[qt++] = j;
        }
        while (qh < qt) {
            int j = queue[qh++];
            if (labels[j] != -1) continue;
            labels[j] = cid;
            for (int m = 0; m < n_pk; ++m) {
                if (labels[m] != -1) continue;
                double e = fmax(eps[m], eps[j]);
                if (hypot(xy[m][0] - xy[j][0], xy[m][1] - xy[j][1]) <= e) queue[qt++] = m;
            }
        }
        cid++;
    }
    int ng = 0;
    for (int c = 0; c < cid; ++c) {
        cl[ng].n = 0;
        for (int i = 0; i < n_pk; ++i) if (labels[i] == c) cl[ng].idx[cl[ng].n++] = i;
        if (cl[ng].n > 0) ng++;
    }
    return ng;
}

/**
 * @brief  求簇的径向区间与方位区间（方位按簇均值环绕展开，避免跨 0/360 截断）
 * @param[in]  c   簇
 * @param[in]  pk  本圈切片数组
 * @param[out] r0  径向下界，m
 * @param[out] r1  径向上界，m
 * @param[out] t0  方位下界，deg
 * @param[out] t1  方位上界，deg
 * @return 无
 * @note   对应 Python arpa_pipeline._ivals
 */
static void cluster_ivals(const RawCluster *c, const Contact *pk,
                          double *r0, double *r1, double *t0, double *t1) {
    double ra = 1e18, rb = -1e18, ta = 1e18, tb = -1e18, tmean = 0.0;
    for (int a = 0; a < c->n; ++a) tmean += pk[c->idx[a]].az;
    tmean /= c->n;
    for (int a = 0; a < c->n; ++a) {
        double r = pk[c->idx[a]].r;
        double tw = wrap180(pk[c->idx[a]].az - tmean) + tmean;
        ra = fmin(ra, r); rb = fmax(rb, r);
        ta = fmin(ta, tw); tb = fmax(tb, tw);
    }
    *r0 = ra; *r1 = rb; *t0 = ta; *t1 = tb;
}

/**
 * @brief  二次凝聚：把同一条船在不同方位上的切片并成一簇（循环直到不再有合并）
 * @param[in,out] cl   簇数组，合并后簇数减少
 * @param[in]     ng   输入簇数
 * @param[in]     pk   本圈切片数组
 * @return 合并后簇数
 * @note   三条判据缺一不可：
 *         ① 方位区间重叠、但径向区间明显断开（≥ R_SEP）→ 一定是两条船，不并；
 *         ② 两簇最近点距离 d_min ≤ max(GAP0, MERGE_K·R·Δθ)；
 *         ③ 合并后几何跨度（合并点集中任意两点最大距离）≤ SPAN_MAX。
 *         用"最近点"而不是"质心"：船体被切成几段时质心会飘。对应 Python merge_hull
 */
static int merge_hull(RawCluster *cl, int ng, const Contact *pk) {
    static double xy[ARPA_MAX_PK][2];   /* 以切片下标为索引缓存直角坐标 */
    for (int i = 0; i < ARPA_MAX_PK; ++i) { xy[i][0] = 0.0; xy[i][1] = 0.0; }
    for (int c = 0; c < ng; ++c)
        for (int a = 0; a < cl[c].n; ++a) {
            int i = cl[c].idx[a];
            fusion_polar_xy(pk[i].r, pk[i].az, &xy[i][0], &xy[i][1]);
        }

    int changed = 1;
    while (changed) {
        changed = 0;
        for (int i = 0; i < ng && !changed; ++i) {
            for (int j = i + 1; j < ng; ++j) {
                RawCluster *a = &cl[i], *b = &cl[j];

                /* 质心与最近点 */
                double ca[2] = {0, 0}, cb[2] = {0, 0};
                for (int q = 0; q < a->n; ++q) { ca[0] += xy[a->idx[q]][0]; ca[1] += xy[a->idx[q]][1]; }
                for (int q = 0; q < b->n; ++q) { cb[0] += xy[b->idx[q]][0]; cb[1] += xy[b->idx[q]][1]; }
                ca[0] /= a->n; ca[1] /= a->n; cb[0] /= b->n; cb[1] /= b->n;

                double dmin = 1e18;
                for (int pa = 0; pa < a->n; ++pa)
                    for (int pb = 0; pb < b->n; ++pb) {
                        int ia = a->idx[pa], ib = b->idx[pb];
                        double d = hypot(xy[ia][0] - xy[ib][0], xy[ia][1] - xy[ib][1]);
                        dmin = fmin(dmin, d);
                    }
                double rmean = 0.5 * (hypot(ca[0], ca[1]) + hypot(cb[0], cb[1]));
                if (dmin > fmax(ARPA_GAP0, ARPA_MERGE_K * rmean * DEG2RAD(ARPA_AZ_STEP))) continue;  /* ② */

                /* ① 方位重叠 + 径向断开 → 两条船 */
                double ra0, ra1, ta0, ta1, rb0, rb1, tb0, tb1;
                cluster_ivals(a, pk, &ra0, &ra1, &ta0, &ta1);
                cluster_ivals(b, pk, &rb0, &rb1, &tb0, &tb1);
                double ov_th = fmin(ta1, tb1) - fmax(ta0, tb0);
                double gap_r = fmax(ra0, rb0) - fmin(ra1, rb1);
                if (ov_th >= -2.0 && gap_r >= ARPA_R_SEP) continue;

                /* ③ 合并后几何跨度 = 合并点集中任意两点的最大距离（含簇内） */
                double span = 0.0;
                for (int p1 = 0; p1 < a->n + b->n; ++p1)
                    for (int p2 = p1 + 1; p2 < a->n + b->n; ++p2) {
                        int i1 = p1 < a->n ? a->idx[p1] : b->idx[p1 - a->n];
                        int i2 = p2 < a->n ? a->idx[p2] : b->idx[p2 - a->n];
                        span = fmax(span, hypot(xy[i1][0] - xy[i2][0], xy[i1][1] - xy[i2][1]));
                    }
                if (span > ARPA_SPAN_MAX) continue;

                /* 合并 b 进 a，删除 b，从头再扫 */
                for (int q = 0; q < b->n; ++q) a->idx[a->n++] = b->idx[q];
                for (int q = j; q < ng - 1; ++q) cl[q] = cl[q + 1];
                ng--;
                changed = 1;
                break;
            }
        }
    }
    return ng;
}

/**
 * @brief  碎片归并：同一条船被切成两段的量测再并回去
 * @param[in,out] fl  量测数组，合并后条数减少
 * @param[in,out] nm  量测条数指针
 * @return 无
 * @note   判据很窄：方位差 ≤ 3.5° 且径向差 ≤ 70 m；合并按片数加权，方差取两者较小。
 *         对应 Python arpa_pipeline.polish
 */
static void polish(Meas *fl, int *nm) {
    int changed = 1;
    while (changed) {
        changed = 0;
        for (int i = 0; i < *nm && !changed; ++i) {
            for (int j = i + 1; j < *nm; ++j) {
                Meas *a = &fl[i], *b = &fl[j];
                double dth = fabs(wrap180(a->th - b->th));
                if (dth > 3.5 || fabs(a->R - b->R) > 70.0) continue;
                int n = a->n + b->n;
                a->x = (a->x * a->n + b->x * b->n) / n;
                a->y = (a->y * a->n + b->y * b->n) / n;
                a->R = hypot(a->x, a->y);
                a->th = wrap360(RAD2DEG(atan2(a->y, a->x)));
                a->n = n;
                a->var_r  = fmin(a->var_r, b->var_r);
                a->var_th = fmin(a->var_th, b->var_th);
                a->spread = fmax(a->spread, b->spread);
                a->L_rad  = fmax(a->L_rad, b->L_rad);
                a->dth    = fmax(a->dth, b->dth);
                for (int q = 0; q < b->n_idx; ++q) a->idx[a->n_idx++] = b->idx[q];
                for (int q = j; q < *nm - 1; ++q) fl[q] = fl[q + 1];
                (*nm)--;
                changed = 1;
                break;
            }
        }
    }
}

/** @copydoc fusion_detect_sim */
int fusion_detect_sim(const Contact *pk, int n_pk, Meas *meas, int max_meas) {
    static RawCluster cl[ARPA_MAX_PK];
    int ng = cluster_first(pk, n_pk, cl);
    ng = merge_hull(cl, ng, pk);
    int nm = 0;
    for (int g = 0; g < ng && nm < max_meas; ++g)
        fuse_cluster(cl[g].idx, cl[g].n, pk, &meas[nm++]);
    polish(meas, &nm);
    return nm;
}
