/**
 * @file    fusion.h
 * @brief   点迹凝聚与融合 — 接口声明：一圈多段切片 → 每船一条等效量测
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 两条链路，与 Python 对应：
 *   真机链路 fusion_detect_real：沿方位单链归并（merge_sweep）→ 簇内加权融合
 *       对应 python/run/run_real.py 的 merge_sweep / detect_real
 *   仿真链路 fusion_detect_sim ：一次凝聚（自适应邻域）→ 二次凝聚（三判据）
 *                                 → 簇内加权融合 → 碎片归并（polish）
 *       对应 python/core/arpa_pipeline.py 的 cluster_first / merge_hull / fuse_cluster / polish
 *
 * 输入：一圈内的切片 Contact[]（每条 = 一个方位上一段回波）；
 * 输出：每船一条等效量测 Meas[]（直角/极坐标中心 + 等效方差 + 尺度）。
 */
#ifndef FUSION_H
#define FUSION_H

#include "arpa_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief  极坐标 → 直角坐标（方位 deg，正北 0 顺时针；x 东 y 北）
 * @param[in]  r       斜距，m
 * @param[in]  th_deg  方位，deg
 * @param[out] x       直角坐标 x，m
 * @param[out] y       直角坐标 y，m
 * @return 无
 */
void fusion_polar_xy(double r, double th_deg, double *x, double *y);

/**
 * @brief  真机链路：一圈切片 → 每船一条中心量测（merge_sweep → fuse_cluster）
 * @param[in]  pk         本圈切片数组
 * @param[in]  n_pk       切片条数
 * @param[out] meas       输出量测数组（调用方分配）
 * @param[in]  max_meas   meas 容量，超出部分丢弃
 * @param[in]  r_gap0     径向间隔合并阈值下限，m（Python 默认 120）
 * @param[in]  span_max   合并后径向跨度上限，m（Python 默认 360）
 * @param[in]  az_step    方位步进，deg（Python 默认 1.0）
 * @param[in]  r_sep      同方位两船最小可分径向距离，m（Python 默认 80）
 * @param[in]  az_tol     方位连续容差，deg（Python 默认 3.0）
 * @return 输出量测条数
 */
int fusion_detect_real(const Contact *pk, int n_pk, Meas *meas, int max_meas,
                       double r_gap0, double span_max, double az_step,
                       double r_sep, double az_tol);

/**
 * @brief  仿真链路：一次/二次凝聚 + 簇内融合 + 碎片归并
 * @param[in]  pk        本圈切片数组
 * @param[in]  n_pk      切片条数
 * @param[out] meas      输出量测数组（调用方分配）
 * @param[in]  max_meas  meas 容量，超出部分丢弃
 * @return 输出量测条数
 * @note   门限全部取 arpa_types.h 常量（EPS1 / GAP0 / MERGE_K / R_SEP / SPAN_MAX）
 */
int fusion_detect_sim(const Contact *pk, int n_pk, Meas *meas, int max_meas);

#ifdef __cplusplus
}
#endif
#endif /* FUSION_H */
