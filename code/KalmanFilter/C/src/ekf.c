/**
 * @file    ekf.c
 * @brief   扩展卡尔曼滤波（EKF）CV / CA 实现
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/core/kalman_sim_2D.py（KalmanFilter2D / KalmanFilterCA）。
 *
 * 本文件自包含：
 *   - 标量数学直接用 <math.h>（sqrt / hypot / atan2 / fabs / cos / sin）；
 *   - 矩阵运算（6×6 乘法、转置乘、2×2 求解）C 标准库没有，作为静态函数放在这里。
 *
 * 调用关系（一条航迹一圈内）：
 *   ekf_predict  → 关联算波门（不改状态）
 *   ekf_set_R    → 用融合方差覆盖 R
 *   ekf_update   → 预测 + Joseph 更新（改状态）
 *   ekf_advance  → 未配对时只外推（改状态）
 */
#include "ekf.h"
#include <string.h>

/* ======================= 矩阵工具（仅本文件使用） ======================= */

/**
 * @brief  6×6 矩阵置零
 * @param[out] a  目标矩阵
 * @return 无
 */
static void mat_zero(double a[6][6]) {
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) a[i][j] = 0.0;
}

/**
 * @brief  6×6 单位阵
 * @param[out] a  目标矩阵
 * @return 无
 */
static void mat_eye(double a[6][6]) {
    mat_zero(a);
    for (int i = 0; i < 6; ++i) a[i][i] = 1.0;
}

/**
 * @brief  矩阵乘 C = A·B（6×6）
 * @param[out] c  结果矩阵，可与 a/b 重叠（内部用临时矩阵）
 * @param[in]  a  左矩阵
 * @param[in]  b  右矩阵
 * @return 无
 */
static void mat_mul(double c[6][6], const double a[6][6], const double b[6][6]) {
    double t[6][6];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            double s = 0.0;
            for (int k = 0; k < 6; ++k) s += a[i][k] * b[k][j];
            t[i][j] = s;
        }
    memcpy(c, t, sizeof(t));
}

/**
 * @brief  矩阵乘转置 C = A·Bᵀ（6×6），用于 F P Fᵀ、(I−KH)P(I−KH)ᵀ 这类对称形式
 * @param[out] c  结果矩阵
 * @param[in]  a  左矩阵
 * @param[in]  b  右矩阵（取转置参与相乘）
 * @return 无
 */
static void mat_mul_at(double c[6][6], const double a[6][6], const double b[6][6]) {
    double t[6][6];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            double s = 0.0;
            for (int k = 0; k < 6; ++k) s += a[i][k] * b[j][k];
            t[i][j] = s;
        }
    memcpy(c, t, sizeof(t));
}

/**
 * @brief  矩阵对称化 A ← (A + Aᵀ)/2，消除数值累积的不对称
 * @param[in,out] a  目标矩阵
 * @return 无
 */
static void mat_sym(double a[6][6]) {
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) a[i][j] = 0.5 * (a[i][j] + a[j][i]);
}

/**
 * @brief  向量-矩阵乘 y = A·x（只算前 n 维）
 * @param[out] y  结果向量（前 n 维有效）
 * @param[in]  a  6×6 矩阵
 * @param[in]  x  输入向量（前 n 维有效）
 * @param[in]  n  有效维数 4 或 6
 * @return 无
 */
static void vec_mul(double *y, const double a[6][6], const double *x, int n) {
    for (int i = 0; i < n; ++i) {
        double s = 0.0;
        for (int k = 0; k < n; ++k) s += a[i][k] * x[k];
        y[i] = s;
    }
}

/**
 * @brief  解 2×2 方程组 S·u = v（克莱姆法则，不解逆矩阵）
 * @param[out] u  解向量
 * @param[in]  s  系数矩阵 2×2
 * @param[in]  v  右端向量
 * @return 0 成功；1 行列式近似为 0（奇异）
 */
static int solve2(double u[2], const double s[2][2], const double v[2]) {
    double det = s[0][0] * s[1][1] - s[0][1] * s[1][0];
    if (fabs(det) < 1e-12) return 1;
    u[0] = (s[1][1] * v[0] - s[0][1] * v[1]) / det;
    u[1] = (s[0][0] * v[1] - s[1][0] * v[0]) / det;
    return 0;
}

/* ======================= 模型矩阵构造 ======================= */

/**
 * @brief  构造状态转移矩阵 F
 * @param[out] F      状态转移矩阵
 * @param[in]  model  MODEL_CV / MODEL_CA
 * @param[in]  dt     采样周期，s
 * @return 无
 * @note   CV：位置 += dt·速度；CA：另加 dt²/2·加速度，速度 += dt·加速度
 */
static void build_F(double F[6][6], int model, double dt) {
    mat_zero(F);
    F[0][0] = 1.0; F[1][1] = 1.0;
    F[2][2] = 1.0; F[3][3] = 1.0;
    F[0][2] = dt;  F[1][3] = dt;
    if (model == MODEL_CA) {
        F[4][4] = 1.0; F[5][5] = 1.0;
        F[0][4] = dt * dt / 2.0; F[1][5] = dt * dt / 2.0;
        F[2][4] = dt;            F[3][5] = dt;
    }
}

/**
 * @brief  构造过程噪声协方差 Q（连续白噪声离散化）
 * @param[out] Q           过程噪声协方差
 * @param[in]  model       MODEL_CV / MODEL_CA
 * @param[in]  dt          采样周期，s
 * @param[in]  acc_std_cv  CV 加速度白噪声 std，m/s²
 * @param[in]  jerk_std_ca CA jerk 白噪声 std，m/s³
 * @return 无
 * @note   CV：Q = θ_w²·[[dt⁴/4, dt³/2],[dt³/2, dt²]]，分别装 [x,vx] / [y,vy] 块；
 *         CA：Q = σ_j²·[[dt⁵/20, dt⁴/8, dt³/6],[dt⁴/8, dt³/3, dt²/2],[dt³/6, dt²/2, dt]]，
 *             分别装 [x,vx,ax] 与 [y,vy,ay] 对角块
 */
static void build_Q(double Q[6][6], int model, double dt,
                    double acc_std_cv, double jerk_std_ca) {
    mat_zero(Q);
    double d2 = dt * dt, d3 = d2 * dt, d4 = d2 * d2, d5 = d4 * dt;
    if (model == MODEL_CV) {
        double q = acc_std_cv * acc_std_cv;
        Q[0][0] = q * d4 / 4.0; Q[0][2] = q * d3 / 2.0;
        Q[2][0] = q * d3 / 2.0; Q[2][2] = q * d2;
        Q[1][1] = q * d4 / 4.0; Q[1][3] = q * d3 / 2.0;
        Q[3][1] = q * d3 / 2.0; Q[3][3] = q * d2;
    } else {
        double q = jerk_std_ca * jerk_std_ca;
        double q1d[3][3] = {
            { q * d5 / 20.0, q * d4 / 8.0, q * d3 / 6.0 },
            { q * d4 / 8.0,  q * d3 / 3.0, q * d2 / 2.0 },
            { q * d3 / 6.0,  q * d2 / 2.0, q * dt       }
        };
        int ia[3] = { 0, 2, 4 };   /* [x, vx, ax] */
        int ib[3] = { 1, 3, 5 };   /* [y, vy, ay] */
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                Q[ia[a]][ia[b]] = q1d[a][b];
                Q[ib[a]][ib[b]] = q1d[a][b];
            }
    }
}

/**
 * @brief  预测协方差 Pp = F P Fᵀ + Q
 * @param[in]  t   航迹（读 F/P/Q）
 * @param[out] Pp  预测协方差
 * @return 无
 */
static void predict_cov(const Trk *t, double Pp[6][6]) {
    double FP[6][6], FPF[6][6];
    mat_mul(FP, t->F, t->P);
    mat_mul_at(FPF, FP, t->F);
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) Pp[i][j] = FPF[i][j] + t->Q[i][j];
}

/**
 * @brief  新息协方差 S = H Pp Hᵀ + R，顺带算出 HP = H·Pp（算增益 K 时复用）
 * @param[in]  t   航迹（读 nx/R）
 * @param[in]  Pp  预测协方差
 * @param[in]  H   2×nx 雅可比
 * @param[out] HP  H·Pp，2×nx
 * @param[out] S   新息协方差 2×2
 * @return 无
 */
static void innovation_cov(const Trk *t, const double Pp[6][6], const double H[2][6],
                           double HP[2][6], double S[2][2]) {
    int n = t->nx;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int l = 0; l < n; ++l) s += H[i][l] * Pp[l][j];
            HP[i][j] = s;
        }
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            double s = 0.0;
            for (int l = 0; l < n; ++l) s += HP[i][l] * H[j][l];
            S[i][j] = s;
        }
    S[0][0] += t->R[0][0];
    S[1][1] += t->R[1][1];
}

/* ======================= 对外接口（声明见 ekf.h） ======================= */

/** @copydoc ekf_init */
void ekf_init(Trk *t, int model, double dt, double sigma_r, double sigma_th_deg) {
    memset(t, 0, sizeof(Trk));
    t->model = model;
    t->nx = (model == MODEL_CA) ? 6 : 4;
    t->initialized = 0;
    t->n_upd = 0;
    build_F(t->F, model, dt);
    build_Q(t->Q, model, dt, ARPA_ACC_STD_CV, ARPA_JERK_CA);
    ekf_set_R(t, sigma_r * sigma_r, DEG2RAD(sigma_th_deg) * DEG2RAD(sigma_th_deg));
}

/** @copydoc ekf_set_R */
void ekf_set_R(Trk *t, double var_r, double var_th) {
    t->R[0][0] = var_r > 1e-6 ? var_r : 1e-6;
    t->R[1][1] = var_th > 1e-12 ? var_th : 1e-12;
    t->R[0][1] = t->R[1][0] = 0.0;
}

/** @copydoc ekf_h */
void ekf_h(const double x[6], double hz[2]) {
    hz[0] = hypot(x[0], x[1]);
    hz[1] = atan2(x[1], x[0]);
}

/** @copydoc ekf_H_jacobian */
void ekf_H_jacobian(const double x[6], double H[2][6], int nx) {
    double px = x[0], py = x[1];
    double r2 = px * px + py * py;
    double r = sqrt(r2);
    if (r < 1e-6) { r = 1e-6; r2 = 1e-12; }
    H[0][0] = px / r;   H[0][1] = py / r;
    H[1][0] = -py / r2; H[1][1] = px / r2;
    for (int i = 0; i < 2; ++i)
        for (int j = 2; j < nx; ++j) H[i][j] = 0.0;
}

/** @copydoc ekf_predict */
void ekf_predict(const Trk *t, double xp[6], double S[2][2]) {
    double Pp[6][6], H[2][6], HP[2][6];
    vec_mul(xp, t->F, t->x, t->nx);
    predict_cov(t, Pp);
    ekf_H_jacobian(xp, H, t->nx);
    innovation_cov(t, Pp, H, HP, S);
}

/** @copydoc ekf_advance */
void ekf_advance(Trk *t) {
    double xn[6], Pp[6][6];
    vec_mul(xn, t->F, t->x, t->nx);
    predict_cov(t, Pp);
    for (int i = 0; i < t->nx; ++i) t->x[i] = xn[i];
    memcpy(t->P, Pp, sizeof(Pp));
}

/** @copydoc ekf_update */
void ekf_update(Trk *t, double R, double th_deg) {
    double theta = DEG2RAD(th_deg);
    t->n_upd++;

    /* 首帧：用测量值初始化 */
    if (!t->initialized) {
        t->x[0] = R * cos(theta);
        t->x[1] = R * sin(theta);
        t->x[2] = t->x[3] = 0.0;
        if (t->nx == 6) t->x[4] = t->x[5] = 0.0;
        mat_zero(t->P);
        t->P[0][0] = ARPA_P_POS; t->P[1][1] = ARPA_P_POS;
        t->P[2][2] = ARPA_P_VEL; t->P[3][3] = ARPA_P_VEL;
        if (t->nx == 6) { t->P[4][4] = ARPA_P_ACC; t->P[5][5] = ARPA_P_ACC; }
        t->initialized = 1;
        return;
    }

    /* 预测 */
    int n = t->nx;
    double xp[6], Pp[6][6], H[2][6], hz[2], nu[2];
    double S[2][2], HP[2][6], K[6][2];
    vec_mul(xp, t->F, t->x, n);
    predict_cov(t, Pp);
    ekf_H_jacobian(xp, H, n);
    ekf_h(xp, hz);

    /* 残差 ν = z − h(x⁻)，角度环绕到 [−π, π] */
    nu[0] = R - hz[0];
    nu[1] = wrap_pi(theta - hz[1]);

    /* S = H Pp Hᵀ + R；K = Pp Hᵀ S⁻¹ = (S⁻¹·H Pp)ᵀ，逐列解 2×2 */
    innovation_cov(t, Pp, H, HP, S);
    for (int j = 0; j < n; ++j) {
        double rhs[2] = { HP[0][j], HP[1][j] };
        double sol[2];
        if (solve2(sol, S, rhs) != 0) { sol[0] = sol[1] = 0.0; }
        K[j][0] = sol[0]; K[j][1] = sol[1];
    }

    /* 状态更新 x = x⁻ + Kν */
    for (int i = 0; i < n; ++i)
        t->x[i] = xp[i] + K[i][0] * nu[0] + K[i][1] * nu[1];

    /* Joseph 协方差更新 P = (I−KH) Pp (I−KH)ᵀ + K R Kᵀ */
    double KH[6][6], A[6][6], AP[6][6], APA[6][6], KRK[6][6];
    mat_zero(KH);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int l = 0; l < 2; ++l) s += K[i][l] * H[l][j];
            KH[i][j] = s;
        }
    mat_eye(A);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) A[i][j] -= KH[i][j];

    mat_mul(AP, A, Pp);
    mat_mul_at(APA, AP, A);

    mat_zero(KRK);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double s = K[i][0] * t->R[0][0] * K[j][0] + K[i][1] * t->R[1][1] * K[j][1];
            KRK[i][j] = s;
        }

    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) t->P[i][j] = APA[i][j] + KRK[i][j];
    mat_sym(t->P);
}

/** @copydoc ekf_kn_cog */
void ekf_kn_cog(const Trk *t, double *kn, double *cog_deg) {
    double vx = t->x[2], vy = t->x[3];
    *kn = hypot(vx, vy) / ARPA_KN;
    *cog_deg = wrap360(RAD2DEG(atan2(vx, vy)));
}

/** @copydoc ekf_mahal */
double ekf_mahal(const double xp[6], const double S[2][2], double R, double th_deg) {
    double nu[2], u[2];
    double r = hypot(xp[0], xp[1]);
    double th = atan2(xp[1], xp[0]);
    nu[0] = R - r;
    nu[1] = wrap_pi(DEG2RAD(th_deg) - th);
    if (solve2(u, S, nu) != 0) return 1e18;
    return nu[0] * u[0] + nu[1] * u[1];
}
