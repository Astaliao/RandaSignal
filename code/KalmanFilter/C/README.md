# ARPA 多目标跟踪 — 纯 C99 移植

把 Python 版 ARPA 多目标跟踪链路的**对外接口 + 核心算法**移植为纯 C99（`.h/.c`，无 C++/STL 依赖），便于后续向 FPGA / 嵌入式平台迁移。公式、门限、状态机口径与 Python 版一一对应，可逐项对账。

交付演示的 TCP 链路：程序启动后 **TCP 先等显控接入 → 控制台输入 `start` → 才按 2.5 s/圈把航迹 JSON 推给显控**；显控显示估计航迹，并在 pkt 带 `truth` 时叠加真值轨迹，没收到数据就一直等待、不显示目标。

## 目录结构（文件名 = 算法名，一眼对应）

```
C/
├── include/
│   ├── arpa_types.h      公共常量、数据结构、角度工具（wrap 直接封装 <math.h> remainder/fmod）
│   ├── ekf.h             EKF 卡尔曼滤波：CV 4 维 / CA 6 维
│   ├── fusion.h          点迹凝聚与融合：多段切片 → 每船一条等效量测
│   ├── track_manage.h    航迹关联与管理：波门关联、起批、外推、删除、重复合并
│   ├── sweep_feed.h      逐束攒圈：方位回绕判圈（一束多条回波用 feed_push_contacts）
│   ├── track_api.h       对外唯一接口：一圈一帧打包 pkt
│   ├── beam_sim.h        束级仿真器：多目标 + 噪声 + 杂波，逐束造回波（对应 Python BeamSim）
│   ├── data_loader.h     数据入口：读束表 CSV / 点迹 CSV / 落盘束表（只依赖 stdio）
│   └── tcp_server.h      显控 TCP 服务端：非阻塞收发、200 帧历史环补发、断线自愈
│                         （start 门控在 main.c：先等显控接入，再等控制台输入 start）
├── src/
│   ├── ekf.c             EKF 实现（含 6×6 矩阵运算，标准库没有，静态函数）
│   ├── fusion.c          真机链路 merge_sweep + 仿真链路 cluster/merge_hull/polish
│   ├── track_manage.c    Chain 状态机实现
│   ├── sweep_feed.c      Feed 实现
│   ├── track_api.c       pkt 打包（plots/meas/tracks/window/truth）
│   ├── beam_sim.c        BeamSim 实现：切船体弦长、角宽、splitmix64 + Box-Muller
│   ├── data_loader.c     CSV 流式解析：列名中英文别名、BOM、引号；束表落盘
│   └── tcp_server.c      TCP 实现：JSON 行序列化、历史帧补发、断线清理
├── main.c                命令行：--sim 仿真 / --beams 回放束表 / --plots 回放点迹 / 不带参数自测
│                         --tcp-port 起 TCP 服务，等显控接入 + 控制台 start 后按 2.5 s/圈推流
├── data/                 仿真数据：frames_sim_c.csv 三列 / beams_sim_c.csv 旧束表 / beams_sim_c_240.csv 含真值束表
├── CMakeLists.txt        CMake 构建（MSVC / gcc / clang）
├── Makefile              gcc / clang 直接构建
└── README.md
```

## 模块对照（C ↔ Python）

| C 文件 | Python 来源 | 职责 |
| --- | --- | --- |
| `ekf.c` | `python/core/kalman_sim_2D.py`（KalmanFilter2D / KalmanFilterCA） | EKF：F/Q/R/H、预测、Joseph 更新、角度环绕、马氏距离 |
| `fusion.c`（`fusion_detect_real`） | `python/run/run_real.py`（merge_sweep）+ `arpa_pipeline.fuse_cluster` | 沿方位单链归并 → 簇内方差加权融合 |
| `fusion.c`（`fusion_detect_sim`） | `python/core/arpa_pipeline.py`（cluster_first / merge_hull / fuse_cluster / polish） | 一次凝聚、二次凝聚三判据、碎片归并 |
| `track_manage.c` | `python/run/run_real.py`（Trk / Chain） | 波门贪心关联、M/N 起批、外推/删除、重复航迹合并 |
| `sweep_feed.c` | `python/io/radar_feed.py`（RadarFeed.push） | 逐束攒圈、方位回绕判圈 |
| `track_api.c` | `python/io/track_api.py`（TrackAPI / _pack） | 一圈一帧打包 pkt：plots/meas/tracks/stats/window；`api_set_truth` 附加可选真值 |
| `beam_sim.c` | `python/io/frame_stream.py`（BeamSim）+ `arpa_pipeline.TARGETS / build_truth` | 逐束造回波：船体四角、角宽、沿扫描线切弦、σ 噪声、泊松杂波 |
| `data_loader.c` | `frame_stream.read_beams` / `run_real.load_csv` / `realio._pick` / `BeamRecorder` | 束表与点迹 CSV 读取（列名中英文别名）、束表落盘 |
| `tcp_server.c` | —（C 端独有） | 显控 TCP：JSON 行推送、历史帧补发、断线清理；start 门控在 `main.c` |

## 关于"系统库有的不重复写"

- 标量数学直接用 C 标准库 `<math.h>`：`sqrt / hypot / atan2 / cos / sin / fabs / fmin / fmax`。
- 角度环绕不自己写取模分支：`wrap180 = remainder(x, 360)`，`wrap_pi = remainder(x, 2π)`，`wrap360 = fmod` 一行封装，放在 `arpa_types.h`。
- **C 标准库没有线性代数**：6×6 矩阵乘法、转置乘、2×2 方程求解、Joseph 协方差更新必须自己实现，全部收在 `ekf.c` 内部做 `static` 函数，不对外暴露、不单独成文件。

## 注释规范（全工程统一，Doxygen 风格）

**文件头**（每个 `.h/.c` 及构建脚本开头）：

```c
/**
 * @file    ekf.c                 文件名
 * @brief   扩展卡尔曼滤波（EKF）CV / CA 实现   文件作用
 * @author  lqy           作者
 * @date    2026-11-30            创建日期
 * @version 1.0                   版本
 *
 * 对应 Python：python/core/kalman_sim_2D.py  ← 口径来源，便于对账
 * 调用关系 / 处理顺序 / 状态迁移 等文件级说明
 */
```

**函数注释**（每个函数，含 `static` 内部函数）：

```c
/**
 * @brief  一次"预测-更新"；首帧仅用测量值初始化        函数作用
 * @param[in,out] t      航迹（x/P 更新，n_upd 自增）    参数：方向 + 含义 + 单位
 * @param[in]     R      斜距量测，m
 * @param[in]     th_deg 方位量测，deg
 * @return 无                                           返回值（无则写"无"）
 * @note   角度残差环绕到 [−π, π]；协方差用 Joseph 形式  约束 / 坑 / 对应 Python
 */
```

- 参数方向：`[in]` 只读、`[out]` 只写、`[in,out]` 读写；每个参数标明**含义 + 单位**。
- 公开函数的完整注释写在头文件；`.c` 里对应实现用 `/** @copydoc 函数名 */` 引用，避免两处不一致。
- `static` 函数只在 `.c` 里出现，直接写完整注释。
- 结构体每个字段用 `/**< 含义，单位 */` 行尾注释；常量宏同样。
- 关键算法步骤（如 S8a~S8d、四条归并判据）在函数体内部用编号行注释对应到 Python 原版。

## 构建与运行

### CMake（推荐，Windows MSVC / Linux gcc 均可）

```bash
cmake -S . -B build
cmake --build build --config Release
./build/Release/arpa_demo.exe      # Windows
./build/arpa_demo                  # Linux
```

### VS2022 直接 F5 运行（不用命令行传参）

调试参数已写进工程，两种打开方式都能直接按 F5 / 点绿色启动按钮，等效于命令行：

```bash
arpa_demo --beams data\beams_sim_c_240.csv --tcp-port 12345
```

- **方式一 · Open Folder**：VS2022「打开本地文件夹」选本目录（`C/`），顶部调试目标下拉选 **Beams+TCP 12345（默认 F5）**，按 F5。配置见根目录 `launch.vs.json`。
- **方式二 · 打开解决方案**：打开 `build/arpa_c.sln`，把 `arpa_demo` 设为启动项目，按 F5。启动参数与工作目录由 CMake 的 `VS_DEBUGGER_COMMAND_ARGUMENTS / VS_DEBUGGER_WORKING_DIRECTORY` 属性写入项目调试属性（见 `CMakeLists.txt`）。
- 工作目录固定为工程根目录，`data/beams_sim_c_240.csv` 相对路径可直接解析；TCP 监听 12345，启动后先一直等显控接入，再在控制台输入 `start` 才开始推流。
- 调试目标下拉里另附 **Sim 40**（内置仿真 40 圈）和 **自测（无参数）** 两个配置，切换即可。

### gcc / clang（Makefile）

```bash
make
./arpa_demo
```

### 四种跑法（同一条跟踪链路 `api_frame`）

```bash
./arpa_demo                                   # 内置确定性自测：单目标 12 圈 + Feed 攒圈演示
./arpa_demo --sim 40 --save-frames out.csv    # C 内仿真器造 40 圈 → 跟踪；按真机三列格式落盘（宽度,距离,角度）
./arpa_demo --sim 40 --save-beams  out2.csv   # 同一次仿真另存束表（带圈号 + 可选真值列，可回放/标定）
./arpa_demo --sim 240 --save-beams data/beams_sim_c_240.csv  # 生成 240 圈含真值束表
./arpa_demo --beams data/beams_sim_c_240.csv --tcp-port 12345 # CSV 回放 240 圈并推显控
./arpa_demo --beams  data/frames_sim_c.csv                   # 回放真机三列格式：无圈号 → 方位回绕判圈
./arpa_demo --beams  data/beams_sim_c.csv                    # 回放束表（带圈号；Python 生成 / 真机存盘 都行）
./arpa_demo --plots  ../../doc/res/real_track/api_calib_tracks.csv   # 回放点迹表（整圈形态）
./arpa_demo --sim 120 --seed 7 --clutter 0 --cv -v        # 其它选项：种子 / 杂波开关 / CV 模型 / 每圈打明细
```

仿真模式结束时打印"真值 vs 估计"对照（每条航迹找最近的真值目标，给位置误差、航速/航向对比），
无噪声对照 `--noise-scale 0 --clutter 0` 下 5 个目标位置误差 ≤ 3.4 m、航速航向与真值一致，可用来验几何移植。

### TCP 推显控（start 门控，交付演示用）

```bash
# 终端 1：先开显控（连不上会每 2 s 自动重连）
radar_display.exe --tcp

# 终端 2：算法端。没有显控接入时一直等待；任一模式（--sim / --beams / --plots）
# 加 --tcp-port 都会在"显控接入 + 控制台 start"后才开始推流
arpa_demo --sim 200 --tcp-port 12345
# 只给 --tcp-port 不给数据源：默认跑内置仿真（40 圈）
arpa_demo --tcp-port 12345
```

- 顺序：**等显控接入 → 控制台输入 `start` 回车 → 每圈处理完推一行 JSON**；输入 `exit`/`quit` 退出。
- 节拍：开启 TCP 后每圈固定等 2.5 s（`Pkt.dt`），模拟真实雷达转速；一帧里可带多条航迹。
- 后接入的显控自动补发最近 200 帧；对端断开自动清理，不打断推流。
- 停止推流后显控清屏、不算旧目标，继续等待重连。

### 中文输出不乱码

源码按 UTF-8 编译（MSVC 走 CMake 的 `/utf-8`，gcc 默认 UTF-8），`printf` 打出的中文字节是 UTF-8。
`main.c` 启动时调用 `SetConsoleOutputCP(CP_UTF8)` 把本进程的控制台输出代码页切成 65001，
所以在 cmd / PowerShell / Windows Terminal 里直接运行都不会乱码，不需要手动 `chcp 65001`。
若把输出重定向到文件，文件内容就是 UTF-8，用 VS Code / Notepad 打开正常。

## 调用流程

1. `api_init(dt, model)` 初始化对外接口；每圈 `api_frame(api, pk, n_pk, k)` 喂入本圈切片，返回一份 `Pkt`（plots / meas / tracks / stats / window）；有真值时调用 `api_set_truth` 附加 `truth`。
2. 逐束场景先用 `feed_push_contacts(feed, beam_az, c, n_c, ...)` 攒圈（一束多条回波；判圈用标称方位 `beam_az`，切片各带量测方位），跨圈吐出的 `Contact[]` 再交给 `api_frame`。一帧一条回波用 `feed_push`。
3. 底层状态机 `track_step` / 快照 `track_snapshot` 也可单独使用，绕过 pkt 打包。

## 仿真与真机数据接入

算法链路只有一条：**切片 → 融合 → 关联 → 航迹管理 → EKF**。仿真和真机的差别只在"切片从哪来"，接法完全相同：

| 数据源 | 切片从哪来 | 攒圈方式 | 入口 |
| --- | --- | --- | --- |
| C 内仿真 | `beam_sim.c`：`sim_beam()` 逐束造回波（5 目标 + 噪声 + 杂波） | `feed_push_contacts` 方位回绕判圈 | `arpa_demo --sim` |
| 真机实时流 | 采集回调每帧给 `(az, r, w, obj)` 或一束多条 | `feed_push` / `feed_push_contacts` 方位回绕判圈 | 自己的采集程序调 `sweep_feed.h` |
| 真机三列 CSV（每帧一行 `宽度,距离,角度`） | `data_loader.c`：`read_beams_csv()` 逐行读 | **没有圈号列**，每行当一帧喂 `feed_push`，方位回绕判圈 | `arpa_demo --beams 三列.csv` |
| 束表 CSV（带圈号 k；Python 落盘 / 真机存盘） | `data_loader.c`：`read_beams_csv()` 逐行读 | 表里自带圈号 `k`，按 `k` 攒圈 | `arpa_demo --beams 束表.csv` |
| 点迹 CSV（整圈形态） | `data_loader.c`：`read_plots_csv()` 按 `k` 分组 | 按圈号分组直接整圈 | `arpa_demo --plots 点迹.csv` |

**真机一帧 = 三个数**：宽度 `w`（本束扫到的径向段宽，m）、距离 `r`（段中心距离，m）、角度 `az`（本束方位，deg）。
C 仿真器按这个口径造数：沿扫描线切船体得到 `w` 和 `r`，角度用本束标称方位；`--save-frames` 落出来就是每帧一行的三列文件。

**真机接入最小代码**（采集端只管推，圈号/束号不用算）：

```c
#include "sweep_feed.h"
#include "track_api.h"

static TrackAPI api;                 /* 约 3 MB，必须 static/全局 */
static Feed feed;
static Contact circle[ARPA_MAX_PK];
int  n_out = 0;

void radar_init(void)  { api_init(&api, 2.5, MODEL_CA); feed_init(&feed, 0.3); }

/* 雷达每来一帧调一次：az 标称方位，c[] 这一帧的回波（可 0 条），n_c 条数 */
void radar_on_frame(double az, const Contact *c, int n_c)
{
    if (feed_push_contacts(&feed, az, c, n_c, circle, ARPA_MAX_PK, &n_out)) {
        const Pkt *p = api_frame(&api, circle, n_out, -1);   /* 一圈算完：p 给显控画 */
        /* 上游若提供真值，按同一口径附加；没有真值时跳过，显控只画估计航迹 */
        TruthSnap truth[ARPA_MAX_TRUTH];
        int n_truth = 0;                 /* 设备真值接入时填充 truth[] 与 n_truth */
        if (n_truth > 0) api_set_truth(&api, truth, n_truth);
        tcp_server_send_pkt(p);
    }
}
```

CSV 调试与实时设备最终都走 `api_frame()` → 可选 `api_set_truth()` → `tcp_server_send_pkt()`；切换数据来源不需要改显控或 TCP 帧格式。

**束表格式**：`k,n,t,az,r,len_m,beam_m,w_m,obj_id[,truth_id,truth_x,truth_y]`，UTF-8 BOM + CRLF，空字段留空。真值列可选；`--beams` 回放时按 `k + truth_id` 去重，同一圈目标只下发一次真值位置。
**真机三列格式**：表头 `宽度,距离,角度`，每帧一行 `w(m),r(m),az(deg)`，没有圈号/束号；`--beams` 读到没有圈号列就自动改用方位回绕判圈。
**点迹表格式**：必须有 圈号 / 方位 / 距离 三列，列名兼容中英文别名（`k/frame/圈号`、`az/方位/角度`、`r/距离`、`w_m/宽度/段宽`、`obj_id/id` …），需按圈号升序、同一圈连续。

**现成数据文件**（C 仿真器的在工程内 `data/`；Python 生成的在 `../../doc/res/sim_data/`）：

| 文件 | 来源 | 格式 | 规模 |
| --- | --- | --- | --- |
| `data/frames_sim_c.csv` | C 仿真器 `--sim 60 --save-frames` | **真机三列** `宽度,距离,角度`，无圈号 | 60 圈 / 1079 帧 |
| `data/beams_sim_c.csv` | C 仿真器 `--sim 60 --save-beams`（旧文件） | 束表，带圈号/束号，方位含测角噪声 | 60 圈 / 1079 行 |
| `data/beams_sim_c_240.csv` | C 仿真器 `--sim 240 --save-beams` | 束表，带圈号 + `truth_id/truth_x/truth_y` | 240 圈 / 6650 行 |
| `../../doc/res/sim_data/beams_calib.csv`、`beams_flow.csv` | Python `BeamSim` 落盘 | 束表 | 60 圈 / 1065 行 等 |
| `../../doc/res/real_track/api_calib_tracks.csv` | Python 航迹输出（当点迹表用） | 点迹表 | 238 圈 |

重新生成（仍落在 `data/`）：`arpa_demo --sim 60 --save-beams data/beams_sim_c.csv --save-frames data/frames_sim_c.csv`。
仿真器本体 Python 侧在 `python/io/frame_stream.py` 的 `BeamSim`，场景表在 `python/core/arpa_pipeline.py` 的 `TARGETS`。

## 关键口径（与 Python 一致）

- 周期 `dt = 2.5 s`；状态：CV `[x,y,vx,vy]`（4 维），CA `[x,y,vx,vy,ax,ay]`（6 维）。
- 量测 `h(x)=[r, atan2(y,x)]`；残差角度环绕到 `[-π, π]`。
- 更新用 Joseph 形式：`P=(I−KH)P⁻(I−KH)ᵀ+KRKᵀ`，再对称化；不解大矩阵，2×2 新息协方差直接求解。
- 关联波门：确认 `d² ≤ 9`，临时 `d² ≤ 16`；贪心全局最近邻一对一。
- 起批 `M/N = 3/4`；临时漏 1 圈删；确认漏 `coast=4` 圈删；coasting 关联上复活；重复航迹 `120 m` 连续 3 圈删。
- 融合：权重 `1/(σx²+σy²)`；边缘短切片剔除；等效方差随片数下降，簇内散布单列不进方差。

## 已知差异与遗留

- **coasting 删除出口**：Python 原版遗留——coasting 状态没有独立删除分支，长时间丢失会留幽灵航迹。C 侧**照抄原口径未擅自补**，如需补删除策略请单独确认。
- **随机序列不逐位相同**：`beam_sim.c` 的几何（船体四角 / 角宽 / 切弦 / 噪声 σ / 杂波率）与 Python `BeamSim` 一致，但随机数用 splitmix64 + Box-Muller（Python 是 numpy PCG64），所以同 seed 不会得到同一份数据；要逐位对账请回放同一份束表 CSV。
- **标定 R/Q 未接入**：Python 的 σ 实际从 `python/config/tune_result_api.json` 读（当前 σ_R = 5.376 m、σ_θ = 0.831°），C 侧用 `arpa_types.h` 的未标定兜底值（6.326 m / 0.996°），仿真噪声与 KF 的 R 用同一组值、自洽，但比 Python 略噪（短圈数下航向收敛慢一些，120 圈后一致）。接入标定时在 `sim_init` 后改 `sim.sigma_r / sim.sigma_th`，并同步覆盖 `arpa_types.h` 常量或 `ekf_set_R`。
- **小目标不起批**：固定标 E（10 m、5 km 远）角宽 ≈0.11° < 束宽 0.3°，束格落不进角宽内，每圈 0 片，M/N 3/4 对不上。Python 侧同样如此（`doc/res/sim_data/beams_calib.csv` 里 obj_id=4 的回波为 0 条，`tracks_flow.csv` 也无 E 航迹），不是移植差异。
- **静态缓冲、单线程**：容量上限见 `arpa_types.h`（`ARPA_MAX_PK / MAX_MEAS / MAX_TRK / MAX_HIST`）；部分大缓冲用静态存储避免栈溢出，当前为单线程设计，多线程复用需改为堆分配并加锁。
