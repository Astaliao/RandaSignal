/**
 * @file    ekf.h
 * @brief   扩展卡尔曼滤波（EKF）CV 4 维 / CA 6 维 — 接口声明
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/core/kalman_sim_2D.py 的 KalmanFilter2D / KalmanFilterCA。
 *
 * 算法（极坐标量测 z = [r, θ]）：
 *   预测  x⁻ = F x,    P⁻ = F P Fᵀ + Q
 *   更新  S = H P⁻ Hᵀ + R,    K = P⁻ Hᵀ S⁻¹,    ν = z − h(x⁻)（角度环绕到 [−π, π]）
 *         x = x⁻ + K ν,    P = (I − K H) P⁻ (I − K H)ᵀ + K R Kᵀ（Joseph 形式，再对称化）
 *   首帧用测量值初始化；R 每圈由融合等效方差覆盖（ekf_set_R）。
 *
 * 状态向量：
 *   CV  x = [x, y, vx, vy]ᵀ
 *   CA  x = [x, y, vx, vy, ax, ay]ᵀ
 *
 * 单位：位置 m，速度 m/s，加速度 m/s²，量测斜距 m / 方位 deg（接口）↔ rad（内部）。
 * 6×6 矩阵乘法、2×2 求解 C 标准库没有，在 ekf.c 内部静态实现，不对外暴露。
 */
#ifndef EKF_H
#define EKF_H

#include "arpa_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief  初始化一条航迹的 EKF（模型矩阵 F/Q/R 与计数器），状态留待首帧 update 置位
 * @param[out] t              航迹结构（会被整体清零后填入 F/Q/R）
 * @param[in]  model          MODEL_CV / MODEL_CA
 * @param[in]  dt             采样周期，s
 * @param[in]  sigma_r        测距噪声 std，m
 * @param[in]  sigma_th_deg   测角噪声 std，deg
 * @return 无
 * @note   会 memset 整个 Trk，调用方之后再填 id/status 等管理字段
 */
void ekf_init(Trk *t, int model, double dt, double sigma_r, double sigma_th_deg);

/**
 * @brief  一次"预测-更新"；首帧仅用测量值初始化
 * @param[in,out] t     航迹（x/P 更新，n_upd 自增）
 * @param[in]     R     斜距量测，m
 * @param[in]     th_deg 方位量测，deg
 * @return 无
 * @note   角度残差环绕到 [−π, π]；协方差用 Joseph 形式并对称化
 */
void ekf_update(Trk *t, double R, double th_deg);

/**
 * @brief  预测：算预测点与新息协方差，不改动航迹状态（供关联算波门用）
 * @param[in]  t    航迹
 * @param[out] xp   预测状态 x⁻（前 nx 维有效）
 * @param[out] S    新息协方差 S = H P⁻ Hᵀ + R，2×2
 * @return 无
 */
void ekf_predict(const Trk *t, double xp[6], double S[2][2]);

/**
 * @brief  外推：未配对量测时只推进状态与协方差一步（x⁻=Fx，P⁻=FPFᵀ+Q）
 * @param[in,out] t  航迹（x/P 更新）
 * @return 无
 */
void ekf_advance(Trk *t);

/**
 * @brief  量测函数 h(x) = [r, atan2(y, x)]
 * @param[in]  x   状态向量（只用前 2 维）
 * @param[out] hz  h(x)：hz[0]=斜距 m，hz[1]=方位 rad
 * @return 无
 */
void ekf_h(const double x[6], double hz[2]);

/**
 * @brief  量测雅可比 H = ∂h/∂x（2×nx，只对位置分量非零）
 * @param[in]  x   状态向量（只用前 2 维）
 * @param[out] H   2×nx 雅可比，行 1 = [px/r, py/r, 0…]，行 2 = [−py/r², px/r², 0…]
 * @param[in]  nx  状态维数 4 或 6
 * @return 无
 * @note   r < 1e-6 时按 1e-6 兜底，避免除零
 */
void ekf_H_jacobian(const double x[6], double H[2][6], int nx);

/**
 * @brief  由状态速度分量算航速与航向
 * @param[in]  t        航迹
 * @param[out] kn       航速，kn = hypot(vx,vy)/0.514444
 * @param[out] cog_deg  航向，deg（正北 0 顺时针）= wrap360(atan2(vx, vy))
 * @return 无
 */
void ekf_kn_cog(const Trk *t, double *kn, double *cog_deg);

/**
 * @brief  预测点与量测的马氏距离 d² = νᵀ S⁻¹ ν（极坐标残差）
 * @param[in] xp     预测状态
 * @param[in] S      新息协方差 2×2
 * @param[in] R      量测斜距，m
 * @param[in] th_deg 量测方位，deg
 * @return d²；S 奇异时返回 1e18（视为波门外）
 */
double ekf_mahal(const double xp[6], const double S[2][2], double R, double th_deg);

/**
 * @brief  用融合等效方差覆盖量测噪声 R = diag(var_r, var_th)
 * @param[out] t       航迹
 * @param[in]  var_r   测距方差，m²（< 1e-6 按 1e-6）
 * @param[in]  var_th  测角方差，rad²（< 1e-12 按 1e-12）
 * @return 无
 */
void ekf_set_R(Trk *t, double var_r, double var_th);

#ifdef __cplusplus
}
#endif
#endif /* EKF_H */
