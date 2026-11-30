/**
 * @file    main.c
 * @brief   命令行入口：仿真 / 回放束表 / 回放点迹 / 内置自测 —— 四种跑法走同一条跟踪链路
 * @author  lqy
 * @date    2026-11-30
 * @version 1.1
 *
 * 用法：
 *   arpa_demo                                   内置确定性自测（单目标 12 圈 + Feed 攒圈演示）
 *   arpa_demo --sim  [圈数] [--seed S] [--clutter 0|1] [--gain G] [--noise-scale S]
 *                    [--save-beams 束表.csv] [--save-frames 真机三列.csv]
 *                    --save-beams 同时写可选 truth_id/truth_x/truth_y，供 CSV 回放叠真值
 *                                               C 内仿真器（对应 Python BeamSim），默认 40 圈
 *   arpa_demo --beams  束表.csv                 回放束表：有圈号列按 k 攒圈；真机三列格式
 *                                               （宽度,距离,角度，无圈号）按方位回绕判圈 → api_frame
 *   arpa_demo --plots  点迹.csv                 回放点迹表（整圈形态）：按圈号分组 → api_frame
 *   公共选项：--cv 用 CV 模型（默认 CA）  -v 每圈都打航迹明细  --help 看帮助
 *
 * 数据流（仿真和真机完全一样）：
 *   仿真：sim_beam() ─┐
 *   真机：采集回调 ───┼→ feed_push_contacts() 攒圈 ─→ 跨圈吐出整圈 Contact[] ─→ api_frame()
 *   真机三列 CSV：read_beams_csv() → feed_push 方位回绕判圈 ─┘
 *   束表 CSV：read_beams_csv()（自带圈号 k，直接按 k 攒圈）─→ api_frame()
 *   点迹：read_plots_csv() 按圈分组 ─────────────────────────────────────→ api_frame()
 *
 * 推显控（--tcp-port）：
 *   启动后 TCP 先等显控接入 → 控制台输入 start 才进入上面的处理循环；
 *   每圈处理完发一行 JSON，并按 2.5 s/圈节拍等待（模拟真实雷达转速）。
 *
 * 对应 Python：python/run/online_track.py（--sim / --beams）、python/run/run_real.py（load_csv）。
 * 构建：见同目录 CMakeLists.txt / Makefile。
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _WIN32
#include <windows.h>   /* SetConsoleOutputCP：让控制台按 UTF-8 解码中文输出 */
#endif
#include "arpa_types.h"
#include "track_api.h"
#include "sweep_feed.h"
#include "beam_sim.h"
#include "data_loader.h"
#include "tcp_server.h"

static int g_tcp_on = 0;   /* --tcp-port 开启后置 1：每圈把 Pkt 推给显控 */

static void sleep_ms(long ms);   /* 定义在文件末尾，前向声明供运行器使用 */

/* ========================= 打印 ========================= */

/**
 * @brief  打印命令行帮助
 * @return 无
 */
static void print_usage(void)
{
    printf(
        "用法：\n"
        "  arpa_demo                                  内置确定性自测（单目标 + Feed 攒圈）\n"
        "  arpa_demo --sim [圈数] [选项]              C 内仿真器造束 → 跟踪（默认 40 圈）\n"
        "  arpa_demo --beams 束表.csv [选项]          回放束表（真机/仿真通用，列 k,n,t,az,r,w_m,obj_id）\n"
        "  arpa_demo --plots 点迹.csv [选项]          回放点迹表（整圈形态，列 圈号,az,r,obj_id）\n"
        "选项：\n"
        "  --seed N        仿真随机种子（默认 11，与 Python 示例一致）\n"
        "  --clutter 0|1   仿真是否加杂波（默认 1）\n"
        "  --gain G        仿真测距噪声增益（默认 1.0）\n"
        "  --noise-scale S 仿真噪声总缩放，σ_R/σ_θ 同乘 S（默认 1.0；0 = 无噪声对照）\n"
        "  --save-beams F  仿真束表落盘（带圈号/束号 + 可选真值列，可回放/标定）\n"
        "  --save-frames F 仿真按真机格式落盘：每帧一行 宽度,距离,角度（无圈号，用 --beams 回放）\n"
        "  --cv            用 CV 模型（默认 CA）\n"
        "  -v              每圈都打印航迹明细（默认只在确认数变化时打）\n"
        "  --tcp-port P    启动本地 TCP 服务（端口 P）：先等显控接入，控制台输入 start\n"
        "                  后按 2.5 s/圈把航迹 JSON 行推给显控；未给数据源时默认跑仿真\n");
}

/**
 * @brief  直角坐标 → 极坐标
 * @param[in]  x       直角坐标 x，m
 * @param[in]  y       直角坐标 y，m
 * @param[out] r       斜距，m
 * @param[out] th_deg  方位，deg（正北 0 顺时针，[0,360)）
 * @return 无
 */
static void xy_to_polar(double x, double y, double *r, double *th_deg) {
    *r = hypot(x, y);
    *th_deg = wrap360(RAD2DEG(atan2(y, x)));
}

/**
 * @brief  打印一圈的汇总行
 * @param[in] p  本圈数据包
 * @return 无
 */
static void print_frame_line(const Pkt *p)
{
    printf("[圈 %3d] 点迹 %4d  量测 %2d  航迹 %2d(确认 %d)\n",
           p->k, p->n_plot, p->n_meas, p->n_trk, p->n_conf);
}

/**
 * @brief  打印一圈内每条航迹的明细
 * @param[in] p  本圈数据包
 * @return 无
 */
static void print_tracks(const Pkt *p)
{
    for (int i = 0; i < p->n_trk; ++i) {
        const TrackSnap *s = &p->tracks[i];
        printf("    航迹 #%-3d %-10s x=%8.1f y=%8.1f  v=%5.2f kn  cog=%6.1f°  "
               "hits=%d miss=%d age=%d\n",
               s->id, track_status_name(s->status), s->x, s->y,
               s->kn, s->cog, s->hits, s->miss, s->age);
    }
}

/* ========================= 运行器：三种数据源共用 ========================= */

/**
 * @brief  运行器：包一个 TrackAPI，负责喂圈、控制打印、统计峰值
 */
typedef struct {
    TrackAPI api;      /**< 对外接口上下文（约 3 MB，必须 static） */
    int      n_circle; /**< 已处理圈数 */
    int      max_conf; /**< 峰值确认航迹数 */
    int      prev_conf;/* 上一圈确认数，用来决定是否打明细 */
    int      verbose;  /**< 1 每圈都打明细 */
    const BeamSim *sim;/**< 仿真数据源；CSV/真实流为 NULL */
    TruthSnap truth[ARPA_MAX_TRUTH]; /**< 外部数据源提供的本圈真值 */
    int      n_truth;  /**< 外部真值条数 */
    int      has_truth;/**< 本圈是否带外部真值 */
} Runner;

/**
 * @brief  初始化运行器
 * @param[out] R        运行器
 * @param[in]  model    MODEL_CV / MODEL_CA
 * @param[in]  verbose  1 每圈都打航迹明细
 * @return 无
 */
static void runner_init(Runner *R, int model, int verbose)
{
    api_init(&R->api, ARPA_DT, model);
    R->n_circle = R->max_conf = R->prev_conf = 0;
    R->verbose = verbose;
    R->sim = NULL;
    R->n_truth = R->has_truth = 0;
}

/**
 * @brief  喂一圈切片并打印
 * @param[in,out] R     运行器
 * @param[in]     pk    本圈切片
 * @param[in]     n_pk  切片数
 * @param[in]     k     圈号（<0 自增）
 * @return 无
 */
static void runner_feed(Runner *R, const Contact *pk, int n_pk, int k)
{
    const Pkt *p = api_frame(&R->api, pk, n_pk, k);
    if (R->sim) {
        TruthSnap truth[ARPA_MAX_TRUTH];
        int n_truth = R->sim->n_targets;
        for (int i = 0; i < n_truth; ++i) {
            truth[i].id = i;
            sim_truth(R->sim, i, p->k, &truth[i].x, &truth[i].y);
        }
        api_set_truth(&R->api, truth, n_truth);
    } else if (R->has_truth) {
        api_set_truth(&R->api, R->truth, R->n_truth);
        R->has_truth = 0;
    }
    int conf_changed = (p->n_conf != R->prev_conf);
    R->n_circle++;
    if (p->n_conf > R->max_conf) R->max_conf = p->n_conf;
    /* 前 5 圈、每 10 圈、确认数变化、verbose 都打汇总行；明细在确认数变化或 verbose 时打 */
    if (R->verbose || p->k < 5 || (p->k % 10) == 9 || conf_changed)
        print_frame_line(p);
    if (R->verbose || conf_changed)
        print_tracks(p);
    if (g_tcp_on) {
        tcp_server_send_pkt(p);                  /* TCP：每圈处理完推给显控 */
        /* 模拟雷达真实节奏：每 2.5 s 发一圈，显控按收帧即显 */
        sleep_ms((long)(p->dt * 1000.0));
    }
    R->prev_conf = p->n_conf;
}

/**
 * @brief  收尾：打末圈明细 + 全程统计
 * @param[in] R  运行器
 * @return 无
 */
static void runner_final(Runner *R)
{
    const Pkt *p = &R->api.pkt;
    printf("\n--- 末圈 %d 明细 ---\n", p->k);
    print_frame_line(p);
    print_tracks(p);
    printf("统计: 共 %d 圈, 峰值确认航迹 %d 条, 末圈确认 %d 条\n",
           R->n_circle, R->max_conf, p->n_conf);
}

/* ========================= 1. C 内仿真 ========================= */

/**
 * @brief  仿真结束时打"真值 vs 估计"对照（每条确认/外推航迹找最近的真值目标）
 * @param[in] sim  仿真器（取场景与真值）
 * @param[in] k    末圈圈号
 * @param[in] p    末圈数据包
 * @return 无
 */
static void print_truth_vs_tracks(const BeamSim *sim, int k, const Pkt *p)
{
    printf("\n--- 真值 vs 估计（第 %d 圈，位置误差 = 估计点到最近真值的距离）---\n", k);
    for (int i = 0; i < sim->n_targets; ++i) {
        double tx, ty;
        sim_truth(sim, i, k, &tx, &ty);
        printf("  真值 %-9s x=%8.1f y=%8.1f  v=%5.1f kn  crs=%5.1f°\n",
               sim->targets[i].name, tx, ty, sim->targets[i].spd_kn, sim->targets[i].crs);
    }
    for (int i = 0; i < p->n_trk; ++i) {
        const TrackSnap *s = &p->tracks[i];
        double best = 1e300;
        int bi = -1;
        for (int j = 0; j < sim->n_targets; ++j) {
            double tx, ty, d;
            sim_truth(sim, j, k, &tx, &ty);
            d = hypot(s->x - tx, s->y - ty);
            if (d < best) { best = d; bi = j; }
        }
        if (bi >= 0)
            printf("  航迹 #%-3d %-10s ↔ %-9s  位置误差 %6.1f m   航速 %5.2f / %4.1f kn   航向 %6.1f / %5.1f°\n",
                   s->id, track_status_name(s->status), sim->targets[bi].name, best,
                   s->kn, sim->targets[bi].spd_kn, s->cog, sim->targets[bi].crs);
    }
}

/**
 * @brief  跑 C 内仿真器：逐束造回波 → feed 攒圈 → api_frame
 * @param[in] n_sweep   圈数
 * @param[in] seed      随机种子
 * @param[in] clutter   是否加杂波
 * @param[in] gain      测距噪声增益
 * @param[in] save_path 束表落盘路径（NULL 不落盘）
 * @param[in] model     MODEL_CV / MODEL_CA
 * @param[in] verbose   1 每圈打明细
 * @return 0 正常；-1 落盘失败
 */
static int run_sim(int n_sweep, unsigned long long seed, int clutter, double gain,
                   double noise_scale, const char *save_path, const char *frames_path,
                   int model, int verbose)
{
    static Runner R;
    static Contact c[ARPA_MAX_CONTACT];
    static Contact out[ARPA_MAX_PK];
    BeamSim sim;
    Feed feed;
    FILE *sf = NULL, *ff = NULL;
    int n_out = 0;
    long n_contact = 0;

    sim_init(&sim, (uint64_t)seed, n_sweep, 0.0, 0.0, gain, clutter);
    sim.sigma_r *= noise_scale;                        /* --noise-scale：0 = 无噪声对照，验几何用 */
    sim.sigma_th *= noise_scale;

    if (frames_path) {                                 /* 真机三列格式：每帧一行 宽度,距离,角度 */
        ff = frames_csv_open(frames_path);
        if (!ff) {
            printf("真机格式落盘失败: %s\n", frames_path);
            return -1;
        }
    }

    printf("=== C 内仿真器（对应 Python BeamSim）: %d 目标, 束宽 %.1f° × %d 束/圈, %d 圈, "
           "σ_R=%.3f m, σ_θ=%.3f°, 杂波 %s, seed=%llu, 模型 %s ===\n",
           sim.n_targets, sim.az_beam, sim.n_beam, sim.n_sweep,
           sim.sigma_r * sim.gain, sim.sigma_th, sim.clutter ? "开" : "关", seed,
           model == MODEL_CV ? "CV" : "CA");
    for (int i = 0; i < sim.n_targets; ++i)
        printf("  场景 %-9s 起点(%7.1f, %7.1f)  %5.1f kn  航向 %5.1f°  船长 %5.1f m\n",
               sim.targets[i].name, sim.targets[i].x0, sim.targets[i].y0,
               sim.targets[i].spd_kn, sim.targets[i].crs, sim.targets[i].L);

    if (save_path) {
        sf = beams_csv_open(save_path);
        if (!sf) {
            printf("束表落盘失败: %s\n", save_path);
            return -1;
        }
    }

    runner_init(&R, model, verbose);
    R.sim = &sim;
    feed_init(&feed, sim.az_beam);

    for (int k = 0; k < sim.n_sweep; ++k) {
        TruthSnap truth[ARPA_MAX_TRUTH];
        for (int i = 0; i < sim.n_targets; ++i) {
            truth[i].id = i;
            sim_truth(&sim, i, k, &truth[i].x, &truth[i].y);
        }
        for (int b = 0; b < sim.n_beam; ++b) {
            int n_c = sim_beam(&sim, k, b, c, ARPA_MAX_CONTACT);
            n_contact += n_c;
            if (sf) {
                double t = k * sim.sweep_s + (b * sim.az_beam / 360.0) * sim.sweep_s;
                beams_csv_write(sf, k, b, t, c, n_c, truth, sim.n_targets);
            }
            if (ff) frames_csv_write(ff, (double)b * sim.az_beam, c, n_c);   /* 真机给的是帧的标称方位 */
            /* 判圈用标称方位 b·az_beam，切片带噪声方位 —— 与 Python RadarFeed.push 同口径 */
            if (feed_push_contacts(&feed, (double)b * sim.az_beam, c, n_c, out, ARPA_MAX_PK, &n_out))
                runner_feed(&R, out, n_out, -1);
        }
    }
    if (feed_flush(&feed, out, ARPA_MAX_PK, &n_out))   /* 末圈没有回绕，收尾吐出 */
        runner_feed(&R, out, n_out, -1);

    if (sf) {
        beams_csv_close(sf);
        printf("\n束表已落盘（Python 口径，带圈号/束号/测角噪声）: %s（%ld 条回波）\n", save_path, n_contact);
    }
    if (ff) {
        beams_csv_close(ff);
        printf("真机三列格式已落盘（每帧一行 宽度,距离,角度）: %s（%ld 帧）\n", frames_path, n_contact);
    }
    printf("\n仿真结束: %d 圈 × %d 束 = %d 束, 回波 %ld 条（%.1f 条/圈）\n",
           sim.n_sweep, sim.n_beam, sim.n_sweep * sim.n_beam, n_contact,
           (double)n_contact / (double)sim.n_sweep);
    print_truth_vs_tracks(&sim, sim.n_sweep - 1, &R.api.pkt);
    runner_final(&R);
    return 0;
}

/* ========================= 2. 回放束表 ========================= */

/**
 * @brief  束表回放上下文：有圈号列按 k 攒圈；没有则交给 Feed 按方位回绕判圈
 */
typedef struct {
    Runner *R;              /**< 运行器 */
    Feed   *feed;           /**< 攒圈缓冲（无圈号列时用） */
    Contact buf[ARPA_MAX_PK]; /**< 当前圈切片 / Feed 吐出的整圈 */
    int    n;               /**< 当前圈切片数（按 k 攒圈时） */
    int    cur_k;           /**< 当前圈号 */
    int    has;             /**< 是否已经开始处理 */
    int    wrap_mode;       /**< 1 = 表里无圈号列，按方位回绕判圈 */
    TruthSnap truth[ARPA_MAX_TRUTH]; /**< 当前圈真值（按 id 去重） */
    int    n_truth;         /**< 当前圈真值条数 */
    long   n_row;           /**< 总回波行数 */
    long   n_drop;          /**< 单圈超容量丢弃数 */
} BeamCtx;

/**
 * @brief  束表行回调
 * @param[in] row  回波行
 * @param[in] user BeamCtx
 * @return 0 继续
 * @note   有圈号列：同圈追加，换圈先把上一圈喂掉；
 *         无圈号列（真机三列格式）：每行就是一帧，喂 feed_push，跨圈吐出整圈
 */
static int on_beam_row(const BeamRow *row, void *user)
{
    BeamCtx *B = (BeamCtx *)user;
    double w = isnan(row->w_m) ? 0.0 : row->w_m;

    if (!B->has) {                                    /* 首行决定攒圈方式 */
        B->wrap_mode = !row->has_k;
        if (B->wrap_mode) feed_init(B->feed, 0.3);    /* 真机：一圈 1200 束 */
        B->has = 1;
    }

    if (B->wrap_mode) {
        int n_out = 0;
        if (feed_push(B->feed, row->az, row->r, w, row->obj, B->buf, ARPA_MAX_PK, &n_out))
            runner_feed(B->R, B->buf, n_out, -1);
        B->n_row++;
        return 0;
    }

    if (row->k != B->cur_k) {
        if (B->n > 0) {
            memcpy(B->R->truth, B->truth, sizeof(B->truth));
            B->R->n_truth = B->n_truth;
            B->R->has_truth = 1;
            runner_feed(B->R, B->buf, B->n, B->cur_k);
        }
        B->cur_k = row->k;
        B->n = 0;
        B->n_truth = 0;
    }
    if (row->has_truth) {
        int found = 0;
        for (int i = 0; i < B->n_truth; ++i)
            if (B->truth[i].id == row->truth_id) { found = 1; break; }
        if (!found && B->n_truth < ARPA_MAX_TRUTH) {
            B->truth[B->n_truth].id = row->truth_id;
            B->truth[B->n_truth].x = row->truth_x;
            B->truth[B->n_truth].y = row->truth_y;
            B->n_truth++;
        }
    }
    if (B->n < ARPA_MAX_PK) {
        Contact *c = &B->buf[B->n++];
        c->r = row->r;
        c->az = row->az;
        c->w = w;
        c->obj = row->obj;
    } else {
        B->n_drop++;
    }
    B->n_row++;
    return 0;
}

/**
 * @brief  回放束表 CSV：有圈号按 k 攒圈，无圈号按方位回绕判圈 → api_frame
 * @param[in] path    束表路径（束表 / 真机三列格式 都行）
 * @param[in] model   MODEL_CV / MODEL_CA
 * @param[in] verbose 1 每圈打明细
 * @return 0 正常；-1 读取失败
 */
static int run_beams(const char *path, int model, int verbose)
{
    static Runner R;
    static Feed feed;
    static BeamCtx B;
    char err[256] = { 0 };
    int rc;

    printf("=== 回放束表: %s（模型 %s）===\n", path, model == MODEL_CV ? "CV" : "CA");
    runner_init(&R, model, verbose);
    memset(&B, 0, sizeof(B));
    B.R = &R;
    B.feed = &feed;
    rc = read_beams_csv(path, on_beam_row, &B, err, sizeof(err));
    if (rc == 0 && B.has) {
        if (B.wrap_mode) {                            /* 收尾：最后一圈没有回绕，主动吐出 */
            int n_out = 0;
            if (feed_flush(B.feed, B.buf, ARPA_MAX_PK, &n_out))
                runner_feed(&R, B.buf, n_out, -1);
        } else if (B.n > 0) {
            memcpy(R.truth, B.truth, sizeof(B.truth));
            R.n_truth = B.n_truth;
            R.has_truth = 1;
            runner_feed(&R, B.buf, B.n, B.cur_k);
        }
    }
    if (rc != 0) {
        printf("读取失败: %s\n", err);
        return -1;
    }
    if (err[0]) printf("%s\n", err);
    printf("\n攒圈方式: %s\n", B.wrap_mode
           ? "表里没有圈号列 → 每行当一帧喂 feed_push，按方位回绕判圈（真机口径）"
           : "表里自带圈号 k → 按 k 攒圈");
    printf("束表统计: 回波 %ld 行, 攒成 %d 圈, 丢弃 %ld 行\n", B.n_row, R.n_circle, B.n_drop);
    runner_final(&R);
    return 0;
}

/* ========================= 3. 回放点迹表 ========================= */

/**
 * @brief  点迹圈回调：整圈直接喂运行器
 * @param[in] k    圈号
 * @param[in] pk   点迹数组
 * @param[in] n_pk 点迹数
 * @param[in] user Runner
 * @return 0 继续
 */
static int on_plot_frame(int k, const Contact *pk, int n_pk, void *user)
{
    runner_feed((Runner *)user, pk, n_pk, k);
    return 0;
}

/**
 * @brief  回放点迹 CSV：按圈号分组 → api_frame
 * @param[in] path    点迹表路径
 * @param[in] model   MODEL_CV / MODEL_CA
 * @param[in] verbose 1 每圈打明细
 * @return 0 正常；-1 读取失败
 */
static int run_plots(const char *path, int model, int verbose)
{
    static Runner R;
    char err[256] = { 0 };
    int rc;

    printf("=== 回放点迹表: %s（模型 %s）===\n", path, model == MODEL_CV ? "CV" : "CA");
    runner_init(&R, model, verbose);
    rc = read_plots_csv(path, on_plot_frame, &R, err, sizeof(err));
    if (rc != 0) {
        printf("读取失败: %s\n", err);
        return -1;
    }
    if (err[0]) printf("%s\n", err);
    runner_final(&R);
    return 0;
}

/* ========================= 4. 内置确定性自测 ========================= */

/**
 * @brief  内置自测：一个匀速目标的确定性切片跑 12 圈 + Feed 攒圈演示
 * @return 0 正常结束
 */
static int selftest(void)
{
    printf("=== ARPA C99 移植自测（dt=%.1f s, CA 模型）===\n", ARPA_DT);

    /* ---------- 1. 全链路：融合 → 关联 → 航迹管理 → EKF ---------- */
    static TrackAPI api;
    api_init(&api, ARPA_DT, MODEL_CA);

    double x0 = 2000.0, y0 = 3000.0, vx = 3.0, vy = 2.0;   /* 匀速目标参数 */
    int n_frame = 12;

    for (int k = 0; k < n_frame; ++k) {
        double cx = x0 + vx * ARPA_DT * k;
        double cy = y0 + vy * ARPA_DT * k;
        double R, th;
        xy_to_polar(cx, cy, &R, &th);

        /* 模拟船体在相邻三个方位各留一片，段宽 20 m */
        Contact pk[3];
        int npk = 0;
        double offs[3] = { -1.0, 0.0, 1.0 };
        for (int s = 0; s < 3; ++s) {
            pk[npk].r = R;
            pk[npk].az = wrap360(th + offs[s]);
            pk[npk].w = 20.0;
            pk[npk].obj = -1;
            npk++;
        }

        const Pkt *p = api_frame(&api, pk, npk, k);

        printf("\n[圈 %2d] 点迹 %d, 量测 %d, 航迹 %d(确认 %d)\n",
               p->k, p->n_plot, p->n_meas, p->n_trk, p->n_conf);
        for (int j = 0; j < p->n_meas; ++j) {
            const MeasSnap *m = &p->meas[j];
            printf("  量测 #%d  x=%8.1f y=%8.1f  R=%7.1f θ=%6.2f°  片数=%d\n",
                   j, m->x, m->y, m->r, m->az, m->n);
        }
        print_tracks(p);
        if (p->window.has) {
            printf("  绘图范围: x[%.1f, %.1f]  y[%.1f, %.1f]  min_r=%.0f\n",
                   p->window.xmin, p->window.xmax, p->window.ymin, p->window.ymax,
                   p->window.min_r);
        }
    }

    /* ---------- 2. sweep_feed 攒圈：方位 0→359 每度一束，回到 0 触发跨圈 ---------- */
    printf("\n=== sweep_feed 攒圈演示 ===\n");
    Feed feed;
    feed_init(&feed, 0.3);
    static Contact out[ARPA_MAX_PK];
    int n_out = 0;
    int round = 0;
    for (int az = 0; az < 360; ++az) {
        if (feed_push(&feed, (double)az, 2000.0, 10.0, -1, out, ARPA_MAX_PK, &n_out))
            printf("  跨圈：第 %d 圈攒满，共 %d 束\n", round++, n_out);
    }
    /* 回到方位 0，触发回绕，吐出第一圈 */
    feed_push(&feed, 0.0, 2000.0, 10.0, -1, out, ARPA_MAX_PK, &n_out);
    printf("  跨圈：第 %d 圈攒满，共 %d 束\n", round++, n_out);
    if (feed_flush(&feed, out, ARPA_MAX_PK, &n_out))
        printf("  收尾：残余 %d 束\n", n_out);

    printf("\n自测结束。\n");
    return 0;
}

/* ========================= main：命令行分发 ========================= */

/**
 * @brief  判断字符串是否是纯数字串
 * @param[in] s  字符串
 * @return 1 是；0 否
 */
static int is_number(const char *s)
{
    if (!s || !*s) return 0;
    for (; *s; ++s)
        if (*s < '0' || *s > '9') return 0;
    return 1;
}

/**
 * @brief  简单毫秒睡眠（Windows Sleep / 类 Unix nanosleep）
 * @param[in] ms  毫秒数
 * @return 无
 */
static void sleep_ms(long ms)
{
#ifdef _WIN32
    Sleep((DWORD)ms);
#else
    struct timespec ts;
    ts.tv_sec = ms / 1000;
    ts.tv_nsec = (long)(ms % 1000) * 1000000L;
    nanosleep(&ts, NULL);
#endif
}

/**
 * @brief  --tcp-port 门控：没有显控连接就一直等待；连接后等控制台输入 start 才开始发送
 * @return 1 继续运行（收到 start）；0 用户输入 exit/quit 中止
 */
static int wait_start_gate(void)
{
    char line[64];
    printf("[门控] 没有显控连接 —— 持续等待，直到显控接入 ...\n");
    while (!tcp_server_has_client())
        sleep_ms(200);
    printf("[门控] 显控已接入。\n");
    for (;;) {
        printf("[门控] 输入 start 回车 → 开始发送航迹结果（exit 退出）: ");
        fflush(stdout);
        if (!fgets(line, sizeof line, stdin)) return 0;   /* EOF：按退出算 */
        size_t n = strlen(line);
        while (n && (line[n - 1] == '\n' || line[n - 1] == '\r')) line[--n] = '\0';
        if (!strcmp(line, "start")) { printf("[门控] 收到 start，开始发送。\n"); return 1; }
        if (!strcmp(line, "exit") || !strcmp(line, "quit")) return 0;
        printf("[门控] 未知输入 \"%s\"，请重新输入 start。\n", line);
    }
}

/**
 * @brief  入口：解析参数并分发
 * @param[in] argc  参数个数
 * @param[in] argv  参数数组
 * @return 0 正常；1 参数错误；-1 运行失败
 */
int main(int argc, char **argv)
{
#ifdef _WIN32
    /*
     * 源码按 UTF-8 编译（CMake 已加 /utf-8），printf 输出的中文字节是 UTF-8；
     * Windows 中文控制台默认代码页 936(GBK) 会显示乱码，这里切成 65001(UTF-8)。
     */
    SetConsoleOutputCP(CP_UTF8);
#endif

    const char *mode = NULL, *path = NULL, *save_path = NULL, *frames_path = NULL;
    int n_sweep = 40, clutter = 1, model = MODEL_CA, verbose = 0, tcp_port = 0;
    double gain = 1.0, noise_scale = 1.0;
    unsigned long long seed = 11;

    for (int i = 1; i < argc; ++i) {
        const char *a = argv[i];
        if (!strcmp(a, "--help") || !strcmp(a, "-h")) { print_usage(); return 0; }
        else if (!strcmp(a, "--sim")) {
            mode = "sim";
            if (i + 1 < argc && is_number(argv[i + 1])) n_sweep = atoi(argv[++i]);
        }
        else if (!strcmp(a, "--beams")) {
            mode = "beams";
            if (++i >= argc) { printf("--beams 缺文件路径\n"); print_usage(); return 1; }
            path = argv[i];
        }
        else if (!strcmp(a, "--plots")) {
            mode = "plots";
            if (++i >= argc) { printf("--plots 缺文件路径\n"); print_usage(); return 1; }
            path = argv[i];
        }
        else if (!strcmp(a, "--seed") && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(a, "--clutter") && i + 1 < argc) clutter = atoi(argv[++i]) ? 1 : 0;
        else if (!strcmp(a, "--gain") && i + 1 < argc) gain = atof(argv[++i]);
        else if (!strcmp(a, "--noise-scale") && i + 1 < argc) noise_scale = atof(argv[++i]);
        else if (!strcmp(a, "--save-beams") && i + 1 < argc) save_path = argv[++i];
        else if (!strcmp(a, "--save-frames") && i + 1 < argc) frames_path = argv[++i];
        else if (!strcmp(a, "--cv")) model = MODEL_CV;
        else if (!strcmp(a, "-v") || !strcmp(a, "--verbose")) verbose = 1;
        else if (!strcmp(a, "--tcp-port") && i + 1 < argc) tcp_port = atoi(argv[++i]);
        else { printf("未知参数: %s\n", a); print_usage(); return 1; }
    }

    if (tcp_port > 0) {
        if (!tcp_server_init(tcp_port)) {
            printf("TCP: 端口 %d 启动失败（可能被占用）\n", tcp_port);
            return 1;
        }
        g_tcp_on = 1;
        printf("TCP: 监听端口 %d。\n", tcp_port);
        /* 门控：先等显控接入，再等控制台输入 start，之后才进入处理循环推送航迹结果 */
        if (!wait_start_gate()) {
            tcp_server_close();
            printf("已退出（未开始发送）。\n");
            return 0;
        }
    }

    int rc;
    if (mode && !strcmp(mode, "sim"))
        rc = run_sim(n_sweep, seed, clutter, gain, noise_scale, save_path, frames_path,
                     model, verbose) ? -1 : 0;
    else if (mode && !strcmp(mode, "beams"))
        rc = run_beams(path, model, verbose) ? -1 : 0;
    else if (mode && !strcmp(mode, "plots"))
        rc = run_plots(path, model, verbose) ? -1 : 0;
    else if (tcp_port > 0)                  /* 只开 TCP 没给模式：默认跑内置仿真推流 */
        rc = run_sim(n_sweep, seed, clutter, gain, noise_scale, NULL, NULL,
                     model, verbose) ? -1 : 0;
    else
        rc = selftest();

    if (g_tcp_on) tcp_server_close();
    return rc;
}