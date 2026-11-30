/**
 * @file    sweep_feed.h
 * @brief   逐束攒圈 — 接口声明：把同一圈的回波切片攒满，再整圈交给 track_manage
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：python/io/radar_feed.py 的判圈口径。
 *
 * 真机送数每束 0.3°（一圈 1200 束，2.5 s 扫完），本模块只负责"攒"和"切圈"，
 * 不做任何融合/滤波；切出来的整圈切片交给 track_api / track_step。
 *
 * 判圈规则：
 *   主判据：方位回绕，az < prev_az − 180° 即新圈（0/360 接缝）；
 *   兜底  ：束数满 round(360/az_beam) 且方位完全不动、且本圈尚未触发过回绕，才按帧数切圈。
 */
#ifndef SWEEP_FEED_H
#define SWEEP_FEED_H

#include "arpa_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief  攒圈缓冲区上下文
 */
typedef struct {
    Contact buf[ARPA_MAX_PK];  /**< 当前圈已攒切片 */
    int    n;                  /**< 当前圈切片数 */
    double prev_az;            /**< 上一束方位，deg */
    int    wrapped;            /**< 本圈是否已触发过方位回绕：0 否 / 1 是 */
    int    beam_count;         /**< 本圈已收束数 */
    double az_beam;            /**< 每束方位步进，deg */
    int    beams_per_round;    /**< 一圈理论束数 = round(360/az_beam) */
} Feed;

/**
 * @brief  初始化攒圈缓冲区
 * @param[out] f        缓冲区上下文
 * @param[in]  az_beam  每束方位步进，deg（≤ 0 按 0.3 处理）
 * @return 无
 */
void feed_init(Feed *f, double az_beam);

/**
 * @brief  推入一束回波（一束可多次调用，每次一条切片）
 * @param[in,out] f        缓冲区上下文
 * @param[in]     az       本切片方位，deg
 * @param[in]     r        本切片距离，m
 * @param[in]     w        本切片径向段宽，m（无则 0）
 * @param[in]     obj      上游批号，-1 表示无标签
 * @param[out]    out      跨圈时吐出的上一圈切片数组（调用方分配）
 * @param[in]     max_out  out 容量
 * @param[out]    n_out    吐出的切片数（未跨圈时为 0）
 * @return 1 本束触发了跨圈（out 有效）；0 上一圈尚未攒满
 * @note   跨圈后当前束已计入新圈缓冲区；一束多条切片时按方位顺序连推即可，
 *         触发跨圈的那一条一定是新圈的第一条
 */
int feed_push(Feed *f, double az, double r, double w, int obj,
              Contact *out, int max_out, int *n_out);

/**
 * @brief  推入一束（一束可带 0..n 条回波）—— 真机一帧多条回波 / 仿真一束用这个
 * @param[in,out] f        缓冲区上下文
 * @param[in]     beam_az  本束标称方位，deg（只用于判圈，不写进切片）
 * @param[in]     c        本束回波数组（每条自带量测方位 az，可含噪声）
 * @param[in]     n_c      回波条数（空束传 0，仍要调用一次以推进方位）
 * @param[out]    out      跨圈时吐出的上一圈切片数组（调用方分配）
 * @param[in]     max_out  out 容量
 * @param[out]    n_out    吐出的切片数（未跨圈时为 0）
 * @return 1 本束触发了跨圈（out 有效）；0 上一圈尚未攒满
 * @note   对应 Python RadarFeed.push(az, contacts=[...])：判圈用标称方位、切片用量测方位，
 *         所以 ±1° 测角噪声或束内杂波（方位随机）都不会把圈切错
 */
int feed_push_contacts(Feed *f, double beam_az, const Contact *c, int n_c,
                       Contact *out, int max_out, int *n_out);

/**
 * @brief  主动收尾：把缓冲区里未满一圈的残余切片吐出（关流时调用）
 * @param[in,out] f        缓冲区上下文
 * @param[out]    out      输出数组（调用方分配）
 * @param[in]     max_out  out 容量
 * @param[out]    n_out    吐出的切片数
 * @return 1 有残余切片；0 缓冲区为空
 */
int feed_flush(Feed *f, Contact *out, int max_out, int *n_out);

#ifdef __cplusplus
}
#endif
#endif /* SWEEP_FEED_H */
