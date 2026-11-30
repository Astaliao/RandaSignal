/**
 * @file    track_manage.h
 * @brief   航迹关联与管理 — 接口声明：逐圈状态机
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/run/run_real.py 的 Trk / Chain。
 *
 * 一圈一帧的处理顺序（track_step 内部固定）：
 *   1. 融合：本圈切片 → 每船一条等效量测（fusion_detect_real）
 *   2. 预测：每条存活航迹算预测点与新息协方差（ekf_predict）
 *   3. 关联：马氏波门 d² ≤ 16（临时）/ 9（确认）+ 贪心全局最近邻一对一
 *   4. S8a 已配对：Joseph 更新，hits+1，miss=0；tentative 按 M/N 转确认或删除；coasting 复活
 *   5. S8b 未配对：外推一步，miss+1；tentative 漏 1 圈删；confirmed 漏 coast 圈删，否则转 coasting
 *   6. S8c 起批：本圈落单量测与上一圈候选 120 m 内对上才起批（相邻两圈对上才起批）
 *   7. S8d 重复合并：两条确认航迹相距 < 120 m 连续 3 圈，删后者
 */
#ifndef TRACK_MANAGE_H
#define TRACK_MANAGE_H

#include "arpa_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief  航迹状态机上下文（对应 Python run_real.Chain）
 */
typedef struct {
    Trk    tracks[ARPA_MAX_TRK];  /**< 航迹表（含已删除槽位，不回收） */
    int    n_trk;                 /**< 航迹表已用槽位数 */
    Cand   cand[ARPA_MAX_PK];     /**< 未起批候选 */
    int    n_cand;                /**< 候选数 */
    int    next_id;               /**< 下一个航迹批号 */
    double dt;                    /**< 圈周期，s */
    int    model;                 /**< MODEL_CV / MODEL_CA */

    /* 配置门限（track_init 默认取 arpa_types.h 常量，可覆盖） */
    double gate_main;             /**< 确认航迹波门 d²，默认 9 */
    double gate_tent;             /**< 临时航迹波门 d²，默认 16 */
    double r_gap;                 /**< 融合径向间隔阈值下限，m */
    double span_max;              /**< 融合径向跨度上限，m */
    double az_step;               /**< 方位步进，deg */
    double r_sep;                 /**< 同方位两船最小可分径向距离，m */
    double az_tol;                /**< 融合方位连续容差，deg */
    double coast;                 /**< 确认航迹外推圈数 */

    Meas   last_meas[ARPA_MAX_MEAS]; /**< 本圈融合量测，供对外打包 */
    int    n_last_meas;              /**< 本圈融合量测数 */
    FrameRec log[ARPA_MAX_PK];    /**< 逐圈日志 */
    int    n_log;                 /**< 日志条数 */
} Chain;

/**
 * @brief  初始化状态机（整体清零后填默认门限）
 * @param[out] c      状态机上下文
 * @param[in]  dt     圈周期，s
 * @param[in]  model  MODEL_CV / MODEL_CA
 * @return 无
 */
void track_init(Chain *c, double dt, int model);

/**
 * @brief  喂一圈切片，推进一帧
 * @param[in,out] c     状态机上下文
 * @param[in]     k     圈号（建议从 0 连续递增）
 * @param[in]     pk    本圈切片数组
 * @param[in]     n_pk  切片条数（可为 0，表示空圈）
 * @return 本圈日志指针（指向 Chain 内部 log 槽，下一次 track_step 前有效）
 * @note   空圈也要调：让航迹按 miss 外推/删除
 */
const FrameRec *track_step(Chain *c, int k, const Contact *pk, int n_pk);

/**
 * @brief  导出当前未删除航迹的快照（位置/航速/航向/计数/历史点）
 * @param[in]  c        状态机上下文
 * @param[out] out      快照输出数组（调用方分配）
 * @param[in]  max_out  输出数组容量
 * @return 实际导出条数
 */
int track_snapshot(const Chain *c, TrackSnap *out, int max_out);

/**
 * @brief  航迹状态枚举 → 字符串
 * @param[in]  status  TRK_TENTATIVE / TRK_CONFIRMED / TRK_COASTING / TRK_DELETED
 * @return "tentative" / "confirmed" / "coasting" / "deleted"（静态字符串）
 */
const char *track_status_name(int status);

#ifdef __cplusplus
}
#endif
#endif /* TRACK_MANAGE_H */
