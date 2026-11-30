/**
 * @file    data_loader.h
 * @brief   数据入口 — 接口声明：读束表 CSV / 点迹 CSV / 落盘束表（只依赖 C 标准库）
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 对应 Python：
 *   read_beams_csv   ↔ python/io/frame_stream.py 的 read_beams()（束表）
 *   read_plots_csv   ↔ python/run/run_real.py 的 load_csv()（点迹表）
 *   beams_csv_open / beams_csv_write ↔ frame_stream.BeamRecorder（落盘，给标定 R/Q 与回放）
 *
 * 三种形态：
 *   束表   = 真机原始形态：一行一条回波，带圈号 k / 束号 n；同一束可有多行。
 *            列：k, n, t, az, r, len_m, beam_m, w_m, obj_id；
 *            可选真值列：truth_id, truth_x, truth_y（显控叠加真值轨迹，旧文件无这些列仍可回放）
 *   真机三列 = 每帧一行只有 宽度, 距离, 角度 三个数，没有圈号——靠方位回绕判圈，
 *            读入后每行喂 feed_push（frames_csv_open / frames_csv_write 按这个格式落盘）
 *   点迹表 = 整圈形态：一圈多条点迹，按圈号分组整圈喂 api_frame。
 *            列名兼容中英文别名（见 realio.py：k/frame/圈号、az/方位、r/距离、obj_id/id …）
 *
 * 读取方式：流式逐行，整表不进内存；用回调把每一行 / 每一圈交给调用方。
 * 列名匹配：忽略大小写与首尾空格；文件可带 UTF-8 BOM；字段可带双引号。
 * 文件编码：路径按本地代码页（Windows 下 fopen 不认 UTF-8 路径），内容按字节解析，不做转码。
 */
#ifndef DATA_LOADER_H
#define DATA_LOADER_H

#include <math.h>
#include <stdio.h>
#include "arpa_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief 一行数据最多字段数（超过部分丢弃） */
#define CSV_MAX_FIELD 64
/** @brief 一行数据最大字符数（超过部分截断） */
#define CSV_MAX_LINE  4096

/** @brief CSV 行缺省值：数值缺失用 NaN 表示（C99 <math.h> 的 NAN，可用 isnan 判断） */
#define CSV_NAN NAN

/**
 * @brief  束表一行（一条回波 = 一帧），缺失字段为 NaN / -1
 */
typedef struct {
    int    k;      /**< 圈号；表里没有圈号列时为 -1（见 has_k） */
    int    has_k;  /**< 表里是否有圈号列：1 有 / 0 无（无则调用方按方位回绕判圈） */
    int    n;      /**< 束号（表里没有 n 列时给行序号） */
    double t;      /**< 时刻，s（无 t 列为 NaN） */
    double az;     /**< 方位，deg */
    double r;      /**< 距离，m */
    double len_m;  /**< 船长，m（无则 NaN） */
    double beam_m; /**< 船宽，m（无则 NaN） */
    double w_m;    /**< 径向段宽，m（无则 NaN，喂 feed 时按 0） */
    int    obj;    /**< 批号（无则 -1） */
    int    truth_id;/**< 真值目标编号（无则 -1） */
    double truth_x;/**< 真值 x，m（无则 NaN） */
    double truth_y;/**< 真值 y，m（无则 NaN） */
    int    has_truth; /**< 本行是否带完整真值：1 是 / 0 否 */
    int    line;   /**< 源文件行号（含表头，从 1 起） */
} BeamRow;

/**
 * @brief  束行回调：读到一条回波
 * @param[in] row  回波
 * @param[in] user 调用方自定义上下文
 * @return 0 继续读；非 0 中止读取并作为 read_beams_csv 的返回值
 */
typedef int (*BeamRowFn)(const BeamRow *row, void *user);

/**
 * @brief  点迹回调：读到完整一圈的点迹
 * @param[in] k    圈号
 * @param[in] pk   本圈点迹数组（r/az/obj/w，len/beam 丢弃）
 * @param[in] n_pk 点迹条数
 * @param[in] user 调用方自定义上下文
 * @return 0 继续读；非 0 中止读取并作为 read_plots_csv 的返回值
 */
typedef int (*PlotFrameFn)(int k, const Contact *pk, int n_pk, void *user);

/**
 * @brief  读束表 CSV，逐行回调
 * @param[in]  path     文件路径
 * @param[in]  fn       行回调
 * @param[in]  user     回调上下文
 * @param[out] err      错误信息缓冲（可为 NULL）
 * @param[in]  err_size err 缓冲长度
 * @return 0 读完；回调返回非 0 时原样返回；-1 打不开/格式错（见 err）
 * @note   必须有 az / r 列；k 列可选——真机三列格式（宽度,距离,角度）没有圈号，
 *         此时 row.k = -1、row.has_k = 0，由调用方把每行喂 feed_push 按方位回绕判圈。
 *         az 或 r 为空的行跳过（同 Python _rows）
 */
int read_beams_csv(const char *path, BeamRowFn fn, void *user,
                   char *err, int err_size);

/**
 * @brief  读点迹 CSV，按圈号分组整圈回调
 * @param[in]  path     文件路径
 * @param[in]  fn       圈回调
 * @param[in]  user     回调上下文
 * @param[out] err      错误信息缓冲（可为 NULL）
 * @param[in]  err_size err 缓冲长度
 * @return 0 读完；回调返回非 0 时原样返回；-1 打不开/格式错（见 err）
 * @note   必须有 圈号 / az / r 列；文件需按圈号升序、同一圈的行连续；
 *         单圈超过 ARPA_MAX_PK 条时多余部分丢弃
 */
int read_plots_csv(const char *path, PlotFrameFn fn, void *user,
                   char *err, int err_size);

/**
 * @brief  新建束表 CSV 并写表头（格式同 Python BeamRecorder：UTF-8 BOM + CRLF）
 * @param[in] path  文件路径（目录不会自动创建）
 * @return 文件句柄；NULL 表示打开失败
 */
FILE *beams_csv_open(const char *path);

/**
 * @brief  写一束回波（每条一行）
 * @param[in,out] f    beams_csv_open 返回的句柄
 * @param[in]     k    圈号
 * @param[in]     n    束号
 * @param[in]     t    时刻，s
 * @param[in]     c    回波数组
 * @param[in]     n_c  回波条数
 * @param[in]     truth 真值数组（按 id 匹配 c[].obj；可为 NULL）
 * @param[in]     n_truth 真值条数
 * @return 实际写入行数
 */
int beams_csv_write(FILE *f, int k, int n, double t, const Contact *c, int n_c,
                    const TruthSnap *truth, int n_truth);

/**
 * @brief  关闭束表文件
 * @param[in,out] f  文件句柄（可为 NULL）
 * @return 无
 */
void beams_csv_close(FILE *f);

/**
 * @brief  新建"真机三列格式"CSV 并写表头：宽度,距离,角度（每帧一行，无圈号/束号）
 * @param[in] path  文件路径（目录不会自动创建）
 * @return 文件句柄；NULL 表示打开失败
 * @note   与真机一帧给的三个数一一对应：w（段宽 m）、r（段中心距离 m）、az（本束方位 deg）；
 *         回放时用 read_beams_csv 读入、feed_push 按方位回绕判圈（k 列不存在）
 */
FILE *frames_csv_open(const char *path);

/**
 * @brief  写一帧回波（真机三列格式，一行）
 * @param[in,out] f   frames_csv_open 返回的句柄
 * @param[in]     az  本束方位，deg（真机给的是帧的标称方位）
 * @param[in]     c   回波数组
 * @param[in]     n_c 回波条数
 * @return 实际写入行数
 */
int frames_csv_write(FILE *f, double az, const Contact *c, int n_c);

#ifdef __cplusplus
}
#endif
#endif /* DATA_LOADER_H */
