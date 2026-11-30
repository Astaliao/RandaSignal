/**
 * @file    track_api.h
 * @brief   对外唯一接口 — 一圈一帧：喂本圈切片，回可直接画图的 Pkt
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/io/track_api.py 的 TrackAPI（frame / snapshot / _pack / _window）。
 *
 * 显控侧只需三个调用：
 *   api_init(&api, 2.5, MODEL_CA);
 *   for 每圈:  pkt = api_frame(&api, pk, n_pk, k);   // 每圈都回，不返回 NULL
 *   显控读 pkt->tracks / n_conf / window 画图；有真值时再读 pkt->truth
 *
 * 内部复用 track_manage 的 Chain（融合 → 关联 → 管理），与批处理链路同一份实现。
 */
#ifndef TRACK_API_H
#define TRACK_API_H

#include "track_manage.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief  对外接口上下文（对应 Python TrackAPI 实例）
 */
typedef struct {
    Chain   chain;   /**< 航迹状态机 */
    int     k;       /**< 当前圈号（k<0 自增模式下由本接口维护） */
    double  dt;      /**< 圈周期，s */
    double  min_r;   /**< 近距杂波下限，m（绘图范围忽略 r<min_r 的切片） */
    Pkt     pkt;     /**< 最近一帧数据包（下一次 api_frame 前有效） */
} TrackAPI;

/**
 * @brief  初始化对外接口
 * @param[out] a      接口上下文
 * @param[in]  dt     圈周期，s
 * @param[in]  model  MODEL_CV / MODEL_CA
 * @return 无
 */
void api_init(TrackAPI *a, double dt, int model);

/**
 * @brief  喂一圈切片，推进一帧并打包
 * @param[in,out] a     接口上下文
 * @param[in]     pk    本圈切片数组
 * @param[in]     n_pk  切片条数（可为 0）
 * @param[in]     k     圈号；传 < 0 则内部自增（首帧为 0）
 * @return 本帧 Pkt 指针（指向 a->pkt，下一次 api_frame 前有效；永不返回 NULL）
 * @note   数值按 Python 口径取整：位置/距离 0.1 m，方位 0.01° 由 round1 统一为 0.1
 */
const Pkt *api_frame(TrackAPI *a, const Contact *pk, int n_pk, int k);

/**
 * @brief  设置下一帧/当前帧下发的真值位置（显控叠加显示用）
 * @param[in,out] a 接口上下文
 * @param[in]     t 真值数组
 * @param[in]     n 真值条数（超过 ARPA_MAX_TRUTH 截断）
 * @return 无
 * @note   在 api_frame() 返回后、tcp_server_send_pkt() 前调用；实时流与 CSV 回放共用。
 */
void api_set_truth(TrackAPI *a, const TruthSnap *t, int n);

#ifdef __cplusplus
}
#endif
#endif /* TRACK_API_H */
