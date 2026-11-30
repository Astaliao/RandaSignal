/**
 * @file    arpa_types.h
 * @brief   ARPA 多目标跟踪 C99 移植 — 公共常量、数据结构、角度工具
 * @author  lqy
 * @date    2026-11-30
 * @version 1.0
 *
 * 口径与 Python 版一一对应（python/core/arpa_pipeline.py、python/run/run_real.py、
 * python/core/kalman_sim_2D.py）。坐标单位：位置 m，速度 m/s，方位 deg（正北 0、顺时针）。
 *
 * 本文件只放"定义"不放算法；三角/双曲/取余等标量数学直接用 C 标准库 <math.h>
 * （sqrt / hypot / atan2 / remainder / fmod / cos / sin），不重复实现。
 *
 * 数据结构对应关系（C ↔ Python）：
 *   Contact   切片/回波          ↔ pk 元素 (r, az, obj, w)
 *   Meas      融合量测            ↔ fuse_cluster() 返回 dict
 *   Trk       单条航迹（含 EKF）  ↔ run_real.Trk
 *   Cand      未起批候选          ↔ Chain.cand
 *   TrackSnap 对外航迹快照        ↔ track_api._pack 的 tracks[]
 *   Pkt       一圈一帧对外数据包  ↔ track_api.frame() 返回 pkt
 *   FrameRec  本圈日志            ↔ Chain.step 返回 rec
 */
#ifndef ARPA_TYPES_H
#define ARPA_TYPES_H

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846   /**< 圆周率（MSVC C 模式下 math.h 不一定定义） */
#endif

/** @brief 角度制 → 弧度制 */
#define DEG2RAD(d) ((d) * (M_PI / 180.0))
/** @brief 弧度制 → 角度制 */
#define RAD2DEG(r) ((r) * (180.0 / M_PI))

/**
 * @brief  方位差归到 [-180, 180]，deg（封装 C 标准库 remainder）
 * @param[in] deg  任意角度，deg
 * @return 环绕后的角度，范围 [-180, 180]
 * @note   remainder(x, y) 返回 x − n·y（n 取最近整数），结果落在 [−y/2, y/2]
 */
static inline double wrap180(double deg) { return remainder(deg, 360.0); }

/**
 * @brief  弧度残差归到 [-π, π]（封装 C 标准库 remainder）
 * @param[in] rad  任意弧度
 * @return 环绕后的弧度，范围 [-π, π]
 */
static inline double wrap_pi(double rad) { return remainder(rad, 2.0 * M_PI); }

/**
 * @brief  方位归到 [0, 360)，deg（封装 C 标准库 fmod）
 * @param[in] deg  任意方位，deg
 * @return 环绕后的方位，范围 [0, 360)
 */
static inline double wrap360(double deg)
{
    double d = fmod(deg, 360.0);
    return d < 0.0 ? d + 360.0 : d;
}

#ifdef __cplusplus
extern "C" {
#endif

/* ========================= 常量（对齐 Python 口径） ========================= */
#define ARPA_KN          0.514444   /**< m/s → kn 换算系数 */
#define ARPA_DT          2.5        /**< 一圈周期，s */
#define ARPA_AZ_STEP     1.0        /**< 方位步进，deg */
#define ARPA_R_SEP       80.0       /**< 同方位两船最小可分径向距离，m */
#define ARPA_MERGE_K     4.0        /**< 二次凝聚距离自适应系数 */
#define ARPA_GAP0        120.0      /**< 最近点合并阈值下限，m */
#define ARPA_SPAN_MAX    360.0      /**< 合并后几何跨度上限，m */
#define ARPA_GATE_MAIN   9.0        /**< 确认航迹波门 d² */
#define ARPA_GATE_TENT   16.0       /**< 临时航迹波门 d² */
#define ARPA_M_HIT       3          /**< 起批命中数 M */
#define ARPA_N_SCAN      4          /**< 起批窗口 N，圈 */
#define ARPA_L_COAST     4          /**< 确认航迹外推圈数 */
#define ARPA_MERGE_DIST  120.0      /**< 重复合并距离，m */
#define ARPA_MERGE_CNT   3          /**< 重复合并连续圈数 */
#define ARPA_CAP_BIRTH   4          /**< 单帧最多起批 */
#define ARPA_MIN_R       200.0      /**< 近距杂波下限，m */

/* EKF 默认初值（对齐 KalmanFilterCA / KalmanFilter2D） */
#define ARPA_P_POS       300.0      /**< 初始位置方差，m² */
#define ARPA_P_VEL       60.0       /**< 初始速度方差，(m/s)² */
#define ARPA_P_ACC       0.05       /**< 初始加速度方差，(m/s²)² */
#define ARPA_JERK_CA     0.002      /**< CA jerk 白噪声 std，m/s³ */
#define ARPA_ACC_STD_CV  0.158      /**< CV 加速度白噪声 std，m/s² */
#define ARPA_SIGMA_R     6.326      /**< 测距噪声 std，m（标定后可覆盖） */
#define ARPA_SIGMA_THETA 0.996      /**< 测角噪声 std，deg（标定后可覆盖） */

/* 容量上限（嵌入式/定长数组，超出会被截断） */
#define ARPA_MAX_PK      2048       /**< 一圈最多切片数 */
#define ARPA_MAX_MEAS    256        /**< 一圈最多融合量测数 */
#define ARPA_MAX_TRK     64         /**< 最多同时维护航迹数 */
#define ARPA_MAX_HIST    1000       /**< 单航迹最多历史点数 */
#define ARPA_MAX_CONTACT 16         /**< 预留：单束最多回波条数 */
#define ARPA_MAX_TRUTH   16         /**< 每帧最多真值目标数 */

/** @brief 航迹状态枚举 */
enum {
    TRK_TENTATIVE = 0,   /**< 起批中 */
    TRK_CONFIRMED = 1,   /**< 已确认 */
    TRK_COASTING  = 2,   /**< 外推中（丢失量测但未删除） */
    TRK_DELETED   = 3    /**< 已删除 */
};

/** @brief 运动模型枚举 */
enum {
    MODEL_CV = 0,        /**< 匀速模型，状态 [x,y,vx,vy] */
    MODEL_CA = 1         /**< 匀加速模型，状态 [x,y,vx,vy,ax,ay] */
};

/**
 * @brief  切片：一圈内一条回波（对应 Python pk 元素）
 */
typedef struct {
    double r;        /**< 段中心距离，m */
    double az;       /**< 方位，deg（0~360，正北 0 顺时针） */
    int    obj;      /**< 上游批号，-1 表示无标签（不参与计算，只透传） */
    double w;        /**< 本束径向段宽，m（无则 0） */
} Contact;

/**
 * @brief  融合量测：一簇切片折成的一条等效量测（对应 Python fuse_cluster 返回 dict）
 */
typedef struct {
    double x, y;             /**< 直角坐标，m */
    double R, th;            /**< 极坐标：斜距 m、方位 deg */
    int    n;                /**< 本簇片数 */
    double var_r;            /**< 等效测距方差，m² */
    double var_th;           /**< 等效测角方差，rad² */
    double spread;           /**< 簇内加权散布，m²（尺度量，不进方差） */
    double L_rad;            /**< 径向包络跨度，m（尺度量） */
    double dth;              /**< 方位覆盖角，deg（尺度量） */
    int    idx[ARPA_MAX_PK]; /**< 来源切片在 pk[] 中的下标 */
    int    n_idx;            /**< idx 有效长度 */
} Meas;

/**
 * @brief  航迹历史点（画航迹线用）
 */
typedef struct {
    int    k;    /**< 圈号 */
    double x, y; /**< 该圈估计位置，m */
} HistPoint;

/**
 * @brief  单条航迹：EKF 状态 + 管理计数（对应 Python run_real.Trk）
 */
typedef struct {
    int    id;        /**< 航迹批号，从 1 自增 */
    int    model;     /**< MODEL_CV / MODEL_CA */
    int    nx;        /**< 状态维数：CV=4，CA=6 */

    double x[6];      /**< 状态向量 [x,y,vx,vy,(ax,ay)]，m / m/s / m/s² */
    double P[6][6];   /**< 估计协方差 */
    double F[6][6];   /**< 状态转移矩阵 */
    double Q[6][6];   /**< 过程噪声协方差 */
    double R[2][2];   /**< 量测噪声协方差（每圈由融合方差覆盖） */
    int    initialized; /**< EKF 是否已用首帧初始化：0 否 / 1 是 */

    int    status;    /**< 航迹状态，见 TRK_* 枚举 */
    int    hits;      /**< 累计命中圈数 */
    int    miss;      /**< 连续漏检圈数 */
    int    k0;        /**< 起批圈号 */
    int    conv_k;    /**< 转确认圈号，0 表示尚未确认 */
    int    near_cnt;  /**< 与其他确认航迹靠近的连续圈数（重复合并用） */
    int    last_n;    /**< 最近一次更新所用融合量测的片数 */
    double az_m;      /**< 本圈用于更新的融合量测方位，deg（无则 0） */
    double r_m;       /**< 本圈用于更新的融合量测斜距，m（无则 0） */
    int    n_upd;     /**< EKF update 调用次数 */

    HistPoint hist[ARPA_MAX_HIST]; /**< 历史点环形缓冲 */
    int    hist_n;   /**< 历史点个数 */
} Trk;

/**
 * @brief  未起批候选：上一圈落单的量测，等下一圈对上才起批（对应 Python Chain.cand）
 */
typedef struct {
    int    k;    /**< 所在圈号 */
    double x, y; /**< 量测直角坐标，m */
} Cand;

/**
 * @brief  对外航迹快照：对外接口打包给显控的航迹字段（对应 Python track_api tracks[]）
 */
typedef struct {
    int    id;      /**< 航迹批号 */
    int    status;  /**< 航迹状态，见 TRK_* 枚举 */
    double x, y;    /**< 估计位置，m */
    double kn;      /**< 航速，kn */
    double cog;     /**< 航向，deg（正北 0 顺时针） */
    double ax, ay;  /**< 加速度分量，m/s²（CV 模型恒为 0） */
    int    hits;    /**< 累计命中圈数 */
    int    miss;    /**< 连续漏检圈数 */
    int    age;     /**< 从起批到现在第几圈 */
    HistPoint hist[ARPA_MAX_HIST]; /**< 历史点 */
    int    hist_n;  /**< 历史点个数 */
} TrackSnap;

/**
 * @brief  画图用切片点（对应 Python pkt.plots[]）
 */
typedef struct {
    double x, y; /**< 直角坐标，m */
    double r;    /**< 斜距，m */
    double az;   /**< 方位，deg */
} PlotSnap;

/**
 * @brief  画图用融合中心（对应 Python pkt.meas[]）
 */
typedef struct {
    double x, y; /**< 直角坐标，m */
    double r;    /**< 斜距，m */
    double az;   /**< 方位，deg */
    int    n;    /**< 该中心所用片数 */
} MeasSnap;

/**
 * @brief  建议绘图范围（对应 Python pkt.window）
 */
typedef struct {
    double xmin, xmax; /**< x 范围，m */
    double ymin, ymax; /**< y 范围，m */
    double min_r;      /**< 近距杂波下限，m */
    int    has;        /**< 1 有数据可定范围 / 0 无 */
} WinSnap;

/**
 * @brief  本圈单个目标的真值位置（显控叠加真值轨迹用）
 */
typedef struct {
    int    id;      /**< 真值目标编号 */
    double x, y;    /**< 真值直角坐标，m */
} TruthSnap;

/**
 * @brief  一圈一帧对外数据包（对应 Python track_api.frame() 返回 pkt）
 */
typedef struct {
    int      k;        /**< 圈号 */
    double   t;        /**< 时刻，s（k·dt） */
    double   dt;       /**< 圈周期，s */
    PlotSnap plots[ARPA_MAX_PK];    /**< 本圈切片 */
    int      n_plot;   /**< 切片数 */
    MeasSnap meas[ARPA_MAX_MEAS];   /**< 本圈融合中心 */
    int      n_meas;   /**< 融合中心数 */
    TrackSnap tracks[ARPA_MAX_TRK]; /**< 未删除航迹快照 */
    int      n_trk;    /**< 航迹数 */
    int      n_conf;   /**< 其中确认航迹数 */
    WinSnap  window;   /**< 建议绘图范围 */
    TruthSnap truth[ARPA_MAX_TRUTH]; /**< 本圈真值位置（可选） */
    int      n_truth;  /**< 真值目标数 */
} Pkt;

/**
 * @brief  本圈日志（对应 Python Chain.step 返回 rec）
 */
typedef struct {
    int k;       /**< 圈号 */
    int n_plot;  /**< 本圈切片数 */
    int n_meas;  /**< 本圈融合量测数 */
    int n_trk;   /**< 未删除航迹数 */
    int n_conf;  /**< 确认航迹数 */
    int n_birth; /**< 本圈起批数 */
    int n_del;   /**< 本圈删除数 */
} FrameRec;

#ifdef __cplusplus
}
#endif
#endif /* ARPA_TYPES_H */
