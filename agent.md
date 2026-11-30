# agent.md —— 船舶雷达 ARPA 跟踪 + Qt 显控（项目交接与改码指南）

> 这份文件写给"下一个上下文里的自己"：先读它，再动代码。
> 两个仓库是一套系统：`E:\lqy\project` 出算法，`E:\lqy\study\radar_display_cpp` 只显示。
> 更新时间：2026-11-30。**硬性约定：每次工程改动（源码 / 配置 / 文档 / 数据文件）后，都要同步更新本文件对应章节**，保持与实际工程一致。

---

## 1. 一句话说清这套东西

雷达每转一圈（2.5 s）送来一批"方位切片"；算法侧在一圈内做 **凝聚 → 融合 → 波门关联 →
EKF(CA) → 起批/确认/外推**，输出一圈一帧的 pkt（一行 JSON）。交付链路以 C99 移植
`arpa_demo` 为数据/算法端：内置仿真或 CSV 回放模拟真实多目标回波，处理完经 TCP 推给显控；
Qt 显控接收并显示估计航迹，pkt 带 `truth` 时叠加真值轨迹（切片/融合中心不绘制）。

**C 端 TCP 门控（交付口径）**：启动 → TCP 等显控接入 → 控制台输入 `start` → 才按
2.5 s/圈推送；显控没收到数据就一直等待、不显示目标。

```
C 仿真/CSV 回放 ──► 凝聚/融合/波门关联/EKF/航迹管理 ──► pkt（一行 JSON）──► TCP ──► 显控画航迹 + 真值
     ↑ --sim / --beams（都在 C 端）                    ↑ 算法在 C 里          ↑ 零算法
```

Python 侧 `TrackAPI.frame()`（`python\io\track_api.py`）仍保留为同口径原型，用于对账/标定，
不再是显控的数据来源。

---

## 2. 项目目标

### 2.1 算法仓 `E:\lqy\project`（船舶雷达 ARPA / 卡尔曼跟踪）

1. 用一份可复现的仿真（5 条船、多反射亮点、虚警、1° 方位量化、2.5 s 圈周期），把 ARPA 全链路跑通：
   点迹凝聚 → 簇内融合 → 航迹关联 → EKF 滤波 → 航迹管理（起批/确认/外推/删除）→ 指标评估。
2. 真实数据同一套代码：束表 CSV / 逐束在线流，不依赖真值也能做 R/Q 标定与模型复核。
3. 对外只暴露"一圈一帧"的 `TrackAPI.frame()`，供显控或其它上位机调用。
4. 交付物：方案与仿真报告（`doc\报告\Kalman跟踪滤波方案与仿真报告.md/.pdf`）、
   算法全解（`doc\ARPA算法全解.md`）、方案图（`doc\res\scheme\S1~S7*.png`）；
   **C99 纯 C 移植**（`code\KalmanFilter\C\`，无 C++/STL 依赖，备 FPGA / 嵌入式迁移）；
   对外教程稿 `E:\lqy\study\doc\ARPA跟踪原理.md`（CSDN 待发，10 张配图在同目录 `arpa_imgs\`）。

### 2.2 显控仓 `E:\lqy\study\radar_display_cpp`（Qt6 PPI 显控）

1. 纯 TCP 数据源：`--tcp [host:port]` 连算法端逐行收 pkt；首连失败/断线都每 2 s 自动重连，
   无数据就不显示目标，断线立即清屏。
2. 显示估计航迹与可选真值：绿色 PPI + 扫描线余辉 + 航迹历史折线/标签（状态配色）+ 彩色真值虚线 + 右侧中文目标表；
   切片、融合中心不绘制，`--file/--speed/--once/--shot` 与 `tools\export_pkt、data\pkt_sim` 已删除。
3. `IPktSource` 只读抽象只留 TCP 实现（`TcpPktFeed`，按 `\n` 切行、环形留 1024 帧）；
   `RadarWidget` 只依赖接口。接真雷达（**元感 SKY32B750 采集卡**）只需 C 端把 pkt 推到 TCP，界面一行不改。

---

## 3. 数据契约（改字段前先看这一节）

`TrackAPI.frame(sweep)` 返回的 pkt：

| 字段 | 内容 | 谁产生 |
|---|---|---|
| `k / t / dt` | 圈号、时间、圈周期（2.5 s） | 算法 |
| `plots[{x,y,r,az}]` | 本圈切片（直角 + 极坐标） | 算法 |
| `meas[{x,y,r,az,n}]` | 圈内融合后的中心，`n` = 参与融合的切片数 | 算法 |
| `tracks[{id,status,x,y,kn,cog,ax,ay,hits,miss,age,hist[{k,x,y}]}]` | 航迹：状态/位置/航速(kn)/航向(deg)/加速度分量/计数/全历史 | 算法 |
| `stats{n_plot,n_meas,n_trk,n_conf}` | 本圈计数 | 算法 |
| `window{xmin,xmax,ymin,ymax,min_r}` | 绘图窗口：航迹+历史定范围、只扩不缩；一条航迹都没有时才按切片兜底（切片进出不再搅动量程） | 算法 |
| `truth[{id,x,y}]` | **可选**：本圈各目标真值；C 仿真/带真值列的 CSV 会下发，显控按 id 累积历史画彩色虚线 | C `api_set_truth` / `tcp_server` |

**显控侧解析** `k / t / dt`、`window`、`stats{n_trk,n_conf}`、`tracks[]`、`truth[]`；
`plots`/`meas` 即使下发也忽略不画。真值只叠加显示，不进入右侧估计航迹目标表。

坐标约定（两个仓一致）：

- 直角坐标 `x` 向**东**、`y` 向**北**，单位 m，雷达在原点；
- 方位 `az` 是**正北 0°、顺时针**，换算关系 `az = (90 - atan2(y,x)) mod 360`；
- 航速 kn、航向 deg（`cog`，正北起算）、加速度 m/s²；
- 最近演化方向：**不再往 pkt 里塞"目标长/宽"**（见 §7.3）。

---

## 4. 怎么执行

### 4.1 环境

- Python：`C:\Users\NPC\AppData\Local\Programs\Python\Python312\python.exe`（3.12，装 numpy / matplotlib）
- Qt：`E:\Qt653\6.5.3\msvc2019_64`；CMake ≥ 3.21；VS 2022（"使用 C++ 的桌面开发"）
- 采集卡手册（中文要点已译好）：`E:\lqy\doc\SKY32B750_采集卡中文要点.md` / 同名 PDF

### 4.2 算法仓常用命令（在 `E:\lqy\project` 下）

```powershell
python code\KalmanFilter\python\run\plot_targets_api.py        # 仿真走 TrackAPI 出 6 张对照图
python code\KalmanFilter\python\run\online_track.py --sim 240 --save doc\res\sim_data\beams_flow.csv
python code\KalmanFilter\python\calib\rq_from_beams.py --beams doc\res\sim_data\beams_flow.csv --json code\KalmanFilter\python\config\tune_result_flow.json
python code\KalmanFilter\python\run\flow_trace.py --all        # 采集→标定→跟踪 三步走一遍
python code\KalmanFilter\python\verify\verify_kalman.py        # 四层自证（真值/量测/滤波/模型可分）
```

### 4.2b C99 移植工程（在 `code\KalmanFilter\C` 下）

```powershell
cmake -S . -B build; cmake --build build --config Release
.\build\Release\arpa_demo.exe --beams data\frames_sim_c.csv --tcp-port 12345
.\build\Release\arpa_demo.exe --sim 240 --save-beams data\beams_sim_c_240.csv  # 生成含真值 CSV
.\build\Release\arpa_demo.exe --beams data\beams_sim_c_240.csv --tcp-port 12345 # CSV 回放 240 圈
.\build\Release\arpa_demo.exe --sim 40        # C 内仿真器 40 圈（不开 TCP 时全速跑）
.\build\Release\arpa_demo.exe --tcp-port 12345   # 只开 TCP：默认内置仿真 40 圈推流
.\build\Release\arpa_demo.exe                 # 内置确定性自测
```

**TCP 门控（交付流程）**：`--tcp-port` 启动后先一直等显控接入 → 控制台输入 `start`
回车才进入处理循环；每圈处理完发一行 JSON，再等 2.5 s（模拟真实雷达转速）。
`exit`/`quit` 可退出。显控随时可先启动（自动重连），后接入会补发最近 200 帧。

**VS2022 免命令行 F5**（等效上面的 `--beams ... --tcp-port 12345`）：

- Open Folder 选 `C\` 目录 → 调试目标下拉选 **Beams+TCP 12345（默认 F5）** → F5；
- 或打开 `build\arpa_c.sln`，把 `arpa_demo` 设为启动项目 → F5。启动参数与工作目录由
  CMake 的 `VS_DEBUGGER_COMMAND_ARGUMENTS / VS_DEBUGGER_WORKING_DIRECTORY` 属性写入项目调试属性；
  Open Folder 配置见根目录 `launch.vs.json`（另附 Sim 40、自测两个可切换配置）。
- 冒烟基线：`beams_sim_c_240.csv` 6650 行攒成 240 圈、0 丢弃，峰值确认航迹 4 条；
  TCP 模式下启动先停在"等显控接入"，无显控时不会开始跑数据。

### 4.3 显控仓常用命令（在 `E:\lqy\study\radar_display_cpp` 下）

```powershell
# 1) 编译（也可直接双击 build\radar_display_cpp.sln 用 VS 编）
cmake --build build --config Release --parallel

# 2) 开显控（先开也行，连不上每 2 s 自动重连）
.\build\Release\radar_display.exe --tcp
.\build\Release\radar_display.exe --tcp 192.168.1.20:12345

# 3) 起算法端，等显控接入后在其控制台输入 start
arpa_demo --beams data/beams_sim_c_240.csv --tcp-port 12345
```

CLI 参数：`--tcp [host:port]`（默认 127.0.0.1:12345）、`--range`（固定米数，0 = 按算法端
第一帧带航迹的 `window` 定一次量程，之后不再随帧变）。窗口 1380×840。
按键：`空格` 暂停扫描动画 / `Esc` 退出。
行为：连不上/断线 → 清屏并每 2 s 重连；已连接但没帧 → HUD 显示"等待航迹数据"，不显示目标。

### 4.4 接真机的路径（TCP 链路已落地，剩采集卡接入）

1. C 端采集回调里每束调 `feed_push_contacts(az, c, n_c, …)` 攒圈（对应 Python `RadarFeed.push`）；
2. C 算法链路出 pkt；R/Q 目前用 `arpa_types.h` 兜底值，真机需换成标定的 `config\tune_result_real.json`；
3. pkt 经 `tcp_server_send_pkt` 逐行发，显控 `--tcp` 接入即可；上游有真值时在 `api_frame()` 后调用 `api_set_truth()`，没有则跳过。
   显控 `TcpPktFeed` 用 `QTcpSocket` 按 `\n` 切行，解析走 `PktFeed::parse`，断线/首连都自动重试。CSV 调试与后续实时设备共用这条接口，不需改显控。

---

## 5. `E:\lqy\project` 文件清单

```
README.md                     总说明（方案 + 目录 + 跑法）
agent.md                      本文件
.gitignore
code\make_scheme_figs.py      生成 doc\res\scheme\S1~S7 方案图
code\KalmanFilter\
  python\                     Python 原型子包（下列文件路径均相对 python\）
    paths.py                  统一 ROOT / 输出目录 / 标定 json 路径，所有脚本都 import 它
    core\kalman_sim_2D.py     EKF 本体：KalmanFilter2D(CV,Joseph) / KalmanFilterCA(CA,Joseph)，
                              以及 SIGMA_R=6.326 m、SIGMA_THETA≈0.996°、ACC_STD_CV/CA 等常量
    core\arpa_pipeline.py     ARPA 全链路仿真（本项目的"数据源头"）：TARGETS 5 条船、
                              build_truth()、hull_slices()、make_plots()、merge/fuse、评估；入口 ap.run(seed)
    sim\sim_gen.py            CV/CA 单目标仿真造量测 + 出图 + 逐帧 CSV
    io\track_api.py           **唯一对外接口** TrackAPI.frame(sweep) → pkt（内部调 run_real.Chain）
    io\kf_api.py              对外两个函数：BeamStore.frame(az,r,w) 只存盘 / LiveTracker.frame 跟踪
    io\radar_feed.py          RadarFeed.push(az,r,w)：采集端最省事入口，自动攒圈存盘
    io\frame_stream.py        BeamSim 造束 / read_beams 流式读束表 / BeamRecorder 落盘
                              束表列：k,n,t,az,r,len_m,beam_m,w_m,obj_id
    io\realio.py              轨迹表/点迹表读入、趋势残差噪声估计、plots_to_tracks
    run\run_real.py           库（非入口）：merge_sweep / detect_real / Trk / Chain / chain_args
    run\online_track.py       逐束在线跟踪入口（仿真造束或回放束表）
    run\sim_via_api.py        用 kf_api 两个函数回放并与官方链路逐行对账
    run\flow_trace.py         采集→标定→跟踪 三步打标记，确认 EKF 真在跑
    run\plot_targets_api.py     仿真走 TrackAPI → doc\res\arpa_check\api_sim\fig_target_01..05.png
    run\plot_targets_api_calib.py 一条龙：造束→重标 R/Q→新进程加载→跟踪出图（Q 是 import 常量的，必须换进程）
    run\plot_targets_zoom.py    五目标放大图（只读算法输出）
    run\step_figs.py          9 工位分步效果图（doc\res\steps\step1~9*.png）
    calib\ARPA_RQ_calib.py     R/Q 标定工具（--demo 零数据跑通 / --csv 离线标）
    calib\real_calib.py        真实轨迹标定：趋势残差定 R、NIS≈2+新息白定 Q，边界则回退经验值
    calib\rq_from_beams.py      束表→圈内融合→R/Q→写 json（跟跟踪吃同一份融合）
    eval\filter_cv_ca.py       同一轨迹表 CV/CA 各跑一遍，按 NIS 判模型（不需真值）
    verify\verify_kalman.py     四层自证：真值/量测/滤波实现/模型可分
    config\tune_result_*.json   标定结果（sim / flow / api；真机是 tune_result_real.json）
  C\                          纯 C99 移植（无 C++/STL；算法口径与 Python 一一对应，备 FPGA/嵌入式迁移）
    main.c                    命令行分发：--sim / --beams / --plots / 无参自测；--tcp-port 起 TCP
                              （先等显控接入 → 控制台 start 门控 → 每圈推 pkt；只开 TCP 默认仿真）
    include\arpa_types.h      公共常量、数据结构、角度工具（wrap 封装 <math.h> remainder/fmod）
    include\ekf.h             EKF：CV 4 维 / CA 6 维
    include\fusion.h          点迹凝聚与融合：真机 merge_sweep / 仿真 cluster-merge-polish
    include\track_manage.h    波门关联、起批/外推/删除/重复合并状态机
    include\sweep_feed.h      逐束攒圈、方位回绕判圈
    include\track_api.h       一圈一帧打包 pkt 对外接口；api_set_truth 附加可选真值
    include\beam_sim.h        束级仿真器（多目标 + 噪声 + 杂波）
    include\data_loader.h     束表/点迹 CSV 流式解析与落盘；束表可选 truth_id/truth_x/truth_y
    include\tcp_server.h      显控 TCP 服务端：非阻塞收发、200 帧历史环缓冲补发、断线自愈
                              （不解析 start 命令；门控在 main.c）
    src\ekf.c / fusion.c / track_manage.c / sweep_feed.c / track_api.c /
        beam_sim.c / data_loader.c / tcp_server.c   对应实现；6×6 矩阵运算等标准库没有的部分
                              收在 ekf.c 内部 static，不对外暴露
    data\frames_sim_c.csv     真机三列格式 宽度,距离,角度（60 圈 / 1079 帧，无圈号，方位回绕判圈）
    data\beams_sim_c.csv      旧束表（带圈号/束号，方位含测角噪声）
    data\beams_sim_c_240.csv  240 圈束表（带圈号 + truth_id/truth_x/truth_y，6650 行）
    CMakeLists.txt / Makefile 构建脚本；launch.vs.json VS2022 调试配置；README.md 模块对照与已知差异
doc\
  报告\Kalman跟踪滤波方案与仿真报告.md/.pdf   主报告（含 §1.11 pkt 字段表）
  ARPA算法全解.md                              算法逐段讲解
  卡尔曼滤波_阿帕.md                           滤波推导/笔记
  res\arpa_check\...                           全链路检查图 + frame_arpa.csv + api_sim\ 五目标图
  res\ca_check\ / cv_check\ / filter_sim\      CA/CV 复核图与 CSV、指标 metrics.csv
  res\scheme\S1~S7_*.png                       方案图（总体/时序/环路/CV/CA/凝聚/关联）
  res\sim_data\beams_*.csv、tracks_flow.csv    仿真束表与航迹表
  res\real_track\api_calib_tracks.csv          标定后航迹表
  参考资料\                                    方案设计 docx + 两篇 ARPA 论文 PDF
```

关键常量（`python\core\arpa_pipeline.py`）：`DT=2.5`、`N_FRAME=240`、`AZ_STEP=1.0°`、`R_SEP=80 m`、
`MERGE_K=4`、`L_HULL_MAX=300 m`、波门 `GATE_MAIN=9 / GATE_TENT=16`；
链路基线：**起批 3/4、consecutive miss ≥4 转外推**（`python\run\run_real.py` 的 `Chain`，参数由 `chain_args` 给）。

仿真 5 目标（`TARGETS`，第 76–82 行）：大船 A 180 m(10kn/60°)、货船 B 120 m(12kn/200°)、
渔船 C 22 m(5kn/110°)、快艇 D 15 m(16kn/330°)、固定标 E 10 m(0kn)。
注意：仿真**没有船宽字段**，`make_plots()` 里写死 `B = 0.25 * L`，且切片第四项 `w` 历史上恒为 0
（`hull_slices` 只给 (r, az)），所以仿真链路本身给不出目标长宽——这正是 §7.3 那条决策的由来。

---

## 6. `E:\lqy\study\radar_display_cpp` 文件清单

```
CMakeLists.txt            Qt6 Widgets + Network；/utf-8 编译选项；编译后跑 windeployqt 把 DLL 拷到 exe 旁
src\main.cpp              参数解析（--tcp [host:port] / --range）、开窗 1380×840、启动连接、
                          Windows 控制台 SetConsoleOutputCP(CP_UTF8)（中文 printf 不乱码）
src\IPktSource.h          数据源只读抽象接口：size/at（当前只有 TCP 实现）
src\PktFeed.h/.cpp        Pkt / TrkState / TruthState 结构 + pkt JSON 解析（k/t/dt、window、stats、
                          tracks、truth；plots/meas 忽略）；parse() 为公开静态
src\TcpPktFeed.h/.cpp     TCP 客户端：QTcpSocket 按 \n 切行、半行残流缓冲、首连失败/断线统一
                          每 2 s 重试、环形留 1024 帧；信号 connected/frameReceived/disconnected
src\RadarWidget.h/.cpp    PPI 绘制：底色/距离圈/辐条/扫描余辉(尾部 210°，跨度 200°)/真值(彩色虚线)/
                          航迹(实线)/HUD/右侧目标表；帧由到达驱动，断线清屏，未收到数据不画目标；
                          目标表 x0=w-408、宽 396，PPI 可用区 w-424
data\shot_*.png           历史截图；shot_240_csv_truth.png 为 CSV 240 圈真值叠加效果
```

目标表列：`编号 / 距离km / 方位° / 航速kn / 航向° / 加速度`（单位标签仍用 km/kn/m/s²，未中文化）。
航迹标签：第一行 `T01 11.1kn 068°`，第二行 `a 0.010 m/s²`；标签沿"圆心→目标"方向外移防压字。
配色：亮绿 = 确认、蓝 = 起批中、橙 = 外推；真值按 id 使用粉/青/黄/紫等彩色虚线，标签 `Gxx`。

---

## 7. 已定下来的决策（改之前先看，别回退）

1. **算法只在数据端**：交付链路在 C（`arpa_demo`），Python 版保留作同口径对账原型；
   显控 C++ 里一行融合/滤波/外推都没有，任何"显示需要而算法没给的量"都只能让 C 端补，
   或者接受不显示。
2. **长/宽改动已还原**：为显示"目标长/宽"曾改过 `track_api`/`run_real`（+44 行），
   后来整仓 `git checkout` 还原；当前未跟踪 / 已改状态以 §8 提交前清单为准。
3. **不再显示长/宽**：仿真切片 `w=0`、单段回波物理上估不出横向尺度，逐圈跳动的数字没意义。
   真要用长宽，正确做法是让上游束表带 `w_m`（真机本来就有），由 feed 透传，而不是在显控里造。
4. **显控显示可选真值**：C 仿真与带 `truth_id/truth_x/truth_y` 的 CSV 会下发 `truth[{id,x,y}]`；
   显控按 id 累积历史画彩色虚线、当前真值十字点和 `Gxx` 标签。真值不进右侧估计航迹表，断线即清空。
5. **加速度只出合并量 |a| = hypot(ax, ay)**，不再拆 ax/ay；C++ 端就地计算，不依赖 pkt 额外字段。
6. **`data/` 用文件级忽略**（`/data/*.jsonl`、`/data/*.png`）。用户明确接受目录红角标，
   不要改成 `/data/` 整目录忽略（会被还原）。
7. **单位标签保持 km / kn / m/s²**，暂不做中文化。
8. **C 移植照抄 Python 口径**：不擅自补算法策略。coasting 删除出口、真机 R/Q 标定接入等遗留均与 Python 侧保持一致，要改需先确认。
9. **TCP start 门控在 C 控制台**：`tcp_server.c` 只管接入/推送/补发/清理，不解析命令；
   显控只收不发（"只去接收并显示航迹"）。
10. **显控只显示航迹与真值**：切片/融合中心不绘制；文件回放、`--shot`、`tools\export_pkt.py`、
    `tools\feed_sim.py`、`data\pkt_sim.jsonl` 已整体删除，不要再加回来；等待/断线一律清空目标。
11. **量程不逐帧自适应**：C 的 `window` 只按航迹（含历史）定范围且只扩不缩，切片仅无航迹时兜底；
    显控只在第一帧带航迹时定量程并锁死。原因与复现方式见 §9.7。

---

## 8. 改代码的检查表

**每次改动收尾（硬性约定）**：回头更新本文件对应章节——文件清单、执行命令、参数、已知遗留、未提交状态，保持 agent.md 与实际工程一致。

**改算法 / C 端（`E:\lqy\project`）**

- 改 C 的航迹/真值字段 → 显控 `PktFeed.h` 结构 + `PktFeed.cpp::parse` 同步；字段一律给默认值（缺字段不能崩）。
  切片/融合中心字段显控不解析，随便改，不影响显示。
- 改 C 的 TCP 行为（门控/推送/补发）→ `main.c` 的 `wait_start_gate` / `runner_feed` 与
  `src\tcp_server.c`；改完按"显控先连 → 输入 start → 2.5 s/帧 → 断线重连"跑一遍冒烟。
- Python 侧（`arpa_pipeline` / `tune_result*.json`）只作对账原型：Q 是 import 时读进常量的，
  **必须换进程**才生效（`plot_targets_api_calib.py` 已内置这一步）。

**改显控（`E:\lqy\study\radar_display_cpp`）**

- 只改显示 → 只动 `RadarWidget.cpp`（`drawTable` / `drawTruth` / `drawTracks` / `drawHud`）。
  注意画布分区：目标表宽 396、`x0 = w - 408`，PPI 区 `area = w - 424`，改表宽要同步这两个数。
- 连接/重连/等待逻辑在 `TcpPktFeed.cpp`；"没数据不显示、断线清屏"在 `RadarWidget::onSourceLost/onFrameArrived`。
- 改完编译：`cmake --build build --config Release --parallel`；产物 `build\Release\radar_display.exe`。
  Release 后置 `windeployqt` 会报警 "Cannot find Visual Studio installation directory"，**不影响运行**。
- 界面核对：起 `arpa_demo --beams data/beams_sim_c_240.csv --tcp-port 12345` + `radar_display.exe --tcp`，
  控制台输入 start，看 HUD 圈号/航迹数、目标表、航迹标签与真值虚线是否随圈刷新。

**提交前**

- `git -C E:\lqy\study\radar_display_cpp status --short` / `git -C E:\lqy\project status --short`
- 当前未提交改动（2026-11-30）：
  - 算法仓：`code\KalmanFilter\C\` 整体未跟踪（含 `tcp_server.c/.h`、`data\beams_sim_c_240.csv`）；`code\KalmanFilter\python\` 未跟踪
    （旧平铺的 `calib/core/eval/io/run/sim/verify` 已删除，等于重组）；`.gitignore` 已改；
    `doc\ARPA算法全解.md` 已改、`doc\res\steps\` 未跟踪；本 `agent.md` 未跟踪。
  - cpp 仓：改 `CMakeLists.txt`、`README.md`、`src\{main.cpp,PktFeed.*,RadarWidget.*}`；
    新增未跟踪 `src\{IPktSource.h,TcpPktFeed.h,TcpPktFeed.cpp}`；已 `git rm` `tools\{export_pkt.py,feed_sim.py}`；
    `data/pkt_sim.jsonl` 已删（本就被 ignore，不显示）。

---

## 9. 踩过的坑（别再踩）

1. **控制台中文乱码**（`锛?40 鍦?`）：程序输出 UTF-8、控制台是 GBK。已在 `main.cpp` 里
   `SetConsoleOutputCP(CP_UTF8)` + 路径用 `toUtf8()` 修好。
2. **长/宽只有两条有、数值逐圈跳**：根因是尺度=单圈簇的径向跨度（只有被切到 ≥2 段才有值），
   且没有平滑。结论是这列本来就不该由显控显示（见 §7.3）。
3. **仿真永远给不出宽度**：`hull_slices()` 返回 `(r, th)`、`make_plots()` 里 `w` 写死 0，
   `SimFeed` 早期也只取前两项——想看宽度得先修上游并透传。
4. **`data/` 红角标**：文件级忽略造成，已确认接受，别"优化"成目录级忽略。
5. **Q 标定后不生效**：标定结果在 import 时才被读进常量，必须新进程加载 json。
6. **`tcp_server.c` 曾被半截编辑损坏**：重复声明（C2371/C4013）+ 函数截断（C1075），直接编译不过；
   已重写为"只管接入/推送/补发/清理"，start 门控固定在 `main.c`，不要再把命令解析塞回 TCP 模块。
7. **画面整体漂移/量程跳**（航迹线"整体移动"）：根因是 C 的 `window` 每帧按切片+航迹重算，
   远端杂波切片时有时无 → 6.5/7/8 km 来回跳；显控又每帧跟着重设 `m_extent`，整幅 PPI 缩放平移。
   已修：C 端 `track_api.c::compute_window` 改为航迹/历史定范围、只扩不缩、切片仅无航迹时兜底；
   显控 `RadarWidget::fitExtentFromPkt` 只在第一帧带航迹时定一次，之后锁死（`--range` 仍可强制）。
   **不要再把任一端改回"逐帧自适应"**，否则毛病立刻复现。
8. **束表 CSV 多一个空列会让真值错位**：旧 `beams_csv_write` 在 `r` 后写了 4 个逗号，表头只有 3 个空列，
   导致 `w_m/obj_id/truth_*` 左移一位。已改为 3 个逗号；新增真值列后用首帧 JSON 的 `truth_x/y` 核对坐标，别只看行数。

---

## 10. 速查：我想改 X，该动哪里

| 想改的 | 动哪里 |
|---|---|
| 目标表列头 / 列宽 / 数值格式 | `src\RadarWidget.cpp` → `drawTable` |
| 航迹标签内容与位置 | `src\RadarWidget.cpp` → `drawTracks` |
| 扫描余辉长度、颜色、距离圈 | `src\RadarWidget.cpp` → `drawSweep`/`drawGrid`/`drawBackground`（常量在文件顶部） |
| 显控等待/断线/重连文案与行为 | `src\RadarWidget.cpp` → `drawHud`；重连定时在 `src\TcpPktFeed.cpp` |
| 显控收哪些字段 | `src\PktFeed.cpp::parse`（目前收 k/t/dt/window/stats/tracks/truth） |
| 真值轨迹配色 / 标签 / 线型 | `src\RadarWidget.cpp` → `truthColor` / `drawTruth` |
| 画面量程（自适应/固定） | 显控 `src\RadarWidget.cpp::fitExtentFromPkt`（首帧带航迹定一次）；C 端建议窗口 `C\src\track_api.c::compute_window`（只扩不缩） |
| C 端 TCP 门控 / 发送节奏 | `C\main.c` → `wait_start_gate`、`runner_feed` 的 2.5 s 节拍 |
| C 端 JSON 字段 / 补发策略 | `C\src\tcp_server.c` → `pkt_to_json`、`TCP_HIST_CAP` |
| 换 C 仿真种子 / 圈数 / 虚警 | `arpa_demo --sim N --seed S --clutter 0|1`（`C\src\beam_sim.c` 场景） |
| 换真机束表数据 | `arpa_demo --beams 束表.csv` / `C\src\data_loader.c` |
| 接实时 TCP 流 / 改显控数据源 | `src\TcpPktFeed.*`；新数据源实现 `IPktSource` 接口，`main.cpp` 接线 |
| 改 C 滤波参数（Q/R、波门、起批） | `C\include\arpa_types.h` 常量；Python 对账口径见 `arpa_pipeline`/`tune_result*.json` |
| 方案图、报告 | `code\make_scheme_figs.py`、`doc\报告\...md`（改完要重导 PDF） |

---

## 11. 还没做 / 下一步

1. **接元感 SKY32B750 采集卡**：束回调 → C `feed_push_contacts` → C 算法出 pkt → TCP 推显控（链路已在 C 端打通；显控只 `--tcp` 接入）。
   采集卡寄存器与接线要点已在 `E:\lqy\doc\SKY32B750_采集卡中文要点.md`。
2. **真机 R/Q 标定**：跑 `code\KalmanFilter\python\calib\rq_from_beams.py` 产出 `tune_result_real.json`，再把数值接到 C 的 `arpa_types.h` / `ekf_set_R`。
3. **真机长/宽**（如果后续还要）：靠束表 `w_m` 列透传到 `Contact.w`，在 C 融合层补，不进显控。
4. **单位中文化**（km→海里？kn→节？）目前是保留原单位标签，未定。
5. **C 侧遗留**（照抄 Python 口径，待确认后再动）：
   - coasting 状态无独立删除出口，长时间丢失会留幽灵航迹；
   - R/Q 用 `arpa_types.h` 未标定兜底值（σ_R 6.326 m / σ_θ 0.996°），未接标定 json；
   - 随机数用 splitmix64 + Box-Muller，与 numpy PCG64 不逐位相同，逐位对账请回放同一束表 CSV；
   - 固定标 E 角宽 < 束宽，每圈 0 片，M/N 起不来（Python 侧同样如此，非移植差异）。
