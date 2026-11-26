# 船舶雷达 ARPA 跟踪（EKF 滤波 + 点迹凝聚 / 关联 / 管理）

正式文档：[`doc/报告/Kalman跟踪滤波方案与仿真报告.pdf`](doc/报告/Kalman跟踪滤波方案与仿真报告.pdf)（源文件同目录 `.md`）

## 目录结构

```text
code/
  KalmanFilter/
    paths.py         统一路径与 import 引导（ROOT、config、res 都从这里给）
    core/            kalman_sim_2D.py（滤波器算法）、arpa_pipeline.py（场景与融合库）
    sim/             sim_gen.py（单目标 CV/CA 基线、自证用真值）
    io/              frame_stream.py（逐束数据流）、radar_feed.py（真机攒圈）、kf_api.py（束级接口）、track_api.py（整圈接口）、realio.py（表解析与统计）
    calib/           rq_from_beams.py（从束表标定）、real_calib.py（从航迹表标定）、ARPA_RQ_calib.py（仿真口径）
    eval/            filter_cv_ca.py（CV/CA 复核与判决）
    run/             online_track.py（逐束在线）、run_real.py（融合与航迹管理实现）、sim_via_api / flow_trace（自检与对账）、plot_targets_api*（TrackAPI 出图）
    verify/          verify_kalman.py（15 条判据自证）
    config/          标定结果：tune_result.json（报告口径）/ tune_result_flow.json（束表标定）/ tune_result_real.json（真机）
  make_scheme_figs.py  画 S1~S7 流程图
doc/
  报告/              本报告 md + pdf
  参考资料/          需求 docx + 两篇参考 PDF
  res/               生成物，按用途分子目录
```

显控（C++/Qt 6，独立目录，不在本仓内）：`E:\lqy\study\radar_display_cpp`，
只读本仓 `io/track_api.py` 每圈回的 pkt（JSONL 回放）；用法见该目录 `README.md`。

## 显控接口：一圈一帧

- 唯一对外接口：`io/track_api.py` 的 `TrackAPI.frame(sweep)`，一圈切片 `[(r,az,w),…]` 进，回一包 `pkt`（`plots / meas / tracks[id,status,x,y,kn,cog,ax,ay,hits,miss,age,hist] / stats / window`）。
- 仿真出图：`run/plot_targets_api*.py`；给 C++ 显控：`study\radar_display_cpp\tools\export_pkt.py`（一行一圈写 `data\pkt_sim.jsonl`）。
- 真机上线：`RadarFeed.push(az,r,w)` 攒满一圈 → 同一个 `TrackAPI.frame()` → pkt 落文件或走 TCP，显控不用改。

## 一条链路：仿真按真机节拍走

真机按方位步进送数：每帧（一束）0.几度，一圈 360° 用 2.5 s，一圈约 1200 束。一束里带的是"这个方位上各船的回波"：方位、雷达到船体中心的距离，上游给了船长/船宽也一起收。

仿真不做第二套，照这个节拍来：**造数存盘 → 拿存下来的束算 R/Q → 再从束表一帧一帧回放，做圈内融合、关联、滤波、航迹管理**。

| 步骤 | 仿真 | 真实 |
|---|---|---|
| ① 出量测 | `online_track.py --sim --save-only`：每束现算，落 `beams_sim.csv` | 真机自己送束（或已有束表 CSV） |
| ② 标定 R/Q | `rq_from_beams.py`：束 → 圈内融合 → σ 与 Q | 同一个 `rq_from_beams.py`（也可用航迹表走 `real_calib.py`） |
| ③ 回放跟踪 | `online_track.py --beams`：攒满一圈 → 融合 → 关联 → 起批/外推/合并 | 同一个 `online_track.py --beams` |
| ④ 复核 | `filter_cv_ca.py`：CV/CA 各跑一遍，看 NIS/白性/RMS | 同一个 `filter_cv_ca.py` |

②~④ 是同一份实现（`run_real.merge_sweep` / `detect_real` / `Trk` / `Chain`），所以"仿真跑通"和"真机跑通"验的是同一串函数；差别只有第一手数据来自代码还是文件。

## 运行顺序

在项目根目录执行（Windows PowerShell）：

```text
python code\KalmanFilter\run\online_track.py --sim 20          # 仿真：造束 + 逐帧跟踪（默认 CA）
python code\KalmanFilter\run\online_track.py --sim 20 --model cv  # 对照 CV
python code\KalmanFilter\run\sim_via_api.py --sweeps 60        # 仿真也走两个对外函数，逐圈对账
python code\KalmanFilter\run\flow_trace.py --all               # 采集 → 标定 → 逐帧跟踪，看流程走到哪
```

默认四步各干什么：

| 步骤 | 脚本 | 产物 |
|---|---|---|
| ① | `run/online_track.py --sim 240 --save-only` | `doc/res/sim_data/beams_sim.csv`（288000 束 / 240 圈） |
| ② | `calib/rq_from_beams.py` | `config/tune_result_flow.json` |
| ③ | `run/online_track.py --beams` | `doc/res/sim_data/online_tracks.csv` |
| ④ | `eval/filter_cv_ca.py` | `doc/res/filter_sim/`（三图 + `metrics.csv`） |

## 逐束在线：一束进、攒满一圈出结论

```text
python code\KalmanFilter\run\online_track.py --sim 240 --save-only doc\res\sim_data\beams_sim.csv
python code\KalmanFilter\run\online_track.py --beams doc\res\sim_data\beams_sim.csv --tracks-out doc\res\sim_data\online_tracks.csv
```

控制台每圈一行（束太多，不逐束打）：

```text
[圈 003] 本圈收束   19   回波  19 → 融合  6   航迹 3（确认 3）   起批 0  删除 0
```

采集程序接进来，一束进、攒满一圈出结论：

```python
import sys; sys.path.insert(0, r"code\KalmanFilter\io"); sys.path.insert(0, r"code\KalmanFilter\run")
from online_track import SweepTracker
from frame_stream import make_beam

trk = SweepTracker(dt=2.5)                 # 一圈 2.5 s
for az, echoes in 你的采集循环:              # 一个方位束
    beam = make_beam(k=圈号, n=束号, az=az, t=时间, contacts=echoes)
    rec = trk.push(beam)                   # 只有攒满一圈才返回：n_plot/n_meas/n_trk/n_conf
```

束表列：`k`(圈号)、`n`(束号)、`t`(s)、`az`(deg)、`r`(本束段中心距离)、`len_m`(船长)、`beam_m`(船宽)、`w_m`(本束扫到的那一段径向宽度)、`obj_id`。
没有 `n` 列的表，每行当一束；同一圈的束在攒满时一起融合。

`w_m` 就是真机逐帧能给的那个"扫到目标的宽度"：正横扫到接近船长、首尾扫到接近船宽。融合时用它算船体真实径向跨度（`中心±w/2` 的包络），聚簇也用它判"两段是否重叠 → 同一条船"，所以**不需要上游给船长**；`len_m/beam_m` 有就存着当诊断。

## 给别人调用的接口：`io/radar_feed.py`

分工是"采集端只管喂帧，你只管标 R/Q"时，别人不需要知道圈号、束号、攒圈这些事，只调一个 `push`：

```python
import sys; sys.path.insert(0, r"code\KalmanFilter\io")
from radar_feed import RadarFeed

feed = RadarFeed(r"doc\res\sim_data\beams_real.csv",   # 落盘路径（目录自动建）
                 az_beam=0.3,      # 每束方位步进，一圈 = 360/0.3 = 1200 束
                 dt=2.5,           # 一圈 2.5 s
                 track=False,      # True 则顺带实时出航迹
                 rotate_every=0,   # >0 时每 N 圈切一个文件
                 keep_files=0)     # 切文件时保留几个

for az, r, w in 雷达回调:              # 一帧：方位、段中心距离、本束扫到的宽度
    feed.push(az, r, w=w)              # 自动攒圈、自动写盘；攒满一圈才换 k
feed.close()
feed.summary()                          # 打印束数/回波数/圈数/文件大小
```

- 没有宽度就 `feed.push(az, r)`（此时跨束合并只能用距离门限，大船容易被切成两簇）
- 圈号不用算：`k/n` 都不传时按"方位从 359° 回到 0°"自动切圈，1 秒几帧、束宽 0.1° 还是 0.3° 都不影响
- 一帧多条回波：`feed.push(az, contacts=[(r1, w1), (r2, w2)])` 或 `[(r, len, beam, w), ...]`
- 这一束没回波也要调：`feed.push(az)`（不调会导致圈号错位）
- 雷达自己给圈号：`feed.push(az, r, k=圈号, n=束号)`
- 要实时航迹：`RadarFeed(..., track=True)`，`rec = feed.push(...)` 攒满一圈返回该圈日志，字段同 `SweepTracker`

存多少、怎么切：

| 量 | 数 |
|---|---|
| 一行 = 一条回波（不是一束），仿真 28 条/圈 ≈ 0.3 KB/圈 | 真实按 30~100 条/圈估 0.5~1 KB/圈 |
| 标定最低用量 | ≥ 50 圈（2 分钟），建议 200~300 圈（8~12 分钟，每目标 ≥ 8 条） |
| 24 h 连续 | 34560 圈 ≈ 17~35 MB |
| 建议策略 | `rotate_every=240`（10 分钟一片）+ `keep_files=144`（留一天）；要长存就按天切片、定期归档 |

只做标定的话，拿其中任意一份 ≥50 圈的切片就行：

```python
from radar_feed import calibrate
res = calibrate(r"doc\res\sim_data\beams_real.csv",          # 入力：存下来的束表
                r"code\KalmanFilter\config\tune_result_real.json",  # 输出：标定 json
                az_beam=0.3, dt=2.5)
```

等价命令行：`python code\KalmanFilter\calib\rq_from_beams.py --beams 束表.csv --json code\KalmanFilter\config\tune_result_real.json`。

> 上游不给 `obj_id` 也能标定：`rq_from_beams` 会按 x/y 连续性把各圈簇串成"假航迹"再扫 Q（门限 250 m）。σ 只依赖融合方差，不受标签影响；P 的置信度低于有标签时，结论看 NIS 是否贴 2 即可。

## 对外只有两个函数：`io/kf_api.py`

分工固定：别人只负责"存数据"和"每帧把数据递过来"，融合、标定、跟踪都在本方案这边。

```python
from kf_api import BeamStore, LiveTracker      # code\KalmanFilter\io\kf_api.py

# 采集端：只落盘，不碰算法
st = BeamStore(r"doc\res\sim_data\beams_real.csv", az_beam=0.3, dt=2.5)
st.frame(az, r, w)          # 没扫到就 st.frame(az)

# 主程序：一帧进、一圈出结果
lt = LiveTracker(r"doc\res\sim_data\beams_real.csv", az_beam=0.3, dt=2.5)
rec = lt.frame(az, r, w)    # 攒满一圈才返回，其余 None
```

`LiveTracker.frame` 返回：

```text
{k, n_beam, n_plot, n_meas, n_trk, n_conf,
 meas:  [{"x","y","R","th","n"}, ...]        本圈融合后的量测
 tracks:[{"id","status","x","y","kn","cog"}, ...]  当前航迹快照}
```

标定、融合、跟踪都在本方案内部完成，对外接口里不出现 `calibrate()`。需要当场用新标定的 σ 时传 `LiveTracker(..., sigma_json=那份json)`（只覆盖 σ，Q 由 `KF_TUNE_JSON` 在启动前指定）。收尾 `lt.close()` 会把航迹表写盘。

仿真走的是同一对函数：`python code\KalmanFilter\run\sim_via_api.py --sweeps 240`（造束→`BeamStore`→`LiveTracker`，再与逐束链路对账；60 圈 0 差异、228 行航迹逐行相同）。

## 真机一条链：`io/kf_api.py` 两个函数

采集端只调 `BeamStore.frame` 存盘；处理端调 `LiveTracker.frame`，一帧进、一圈出。滤波默认 CA（`model="cv"` 可切回）。

```python
from kf_api import BeamStore, LiveTracker

st = BeamStore(r"doc\res\sim_data\beams_real.csv", az_beam=0.3, dt=2.5)
lt = LiveTracker(None, az_beam=0.3, dt=2.5)          # 默认 model="ca"

for az, r, w in 你的雷达.读帧():        # 一帧一条回波
    st.frame(az, r, w)                 # 只存
    rec = lt.frame(az, r, w)           # 每 2.5 s 返回一次；None 表示这一圈还没满
    if rec:
        print(rec["k"], rec["n_meas"], rec["n_trk"], rec["tracks"])
st.close(); lt.close()
```

标定 R/Q 是处理端自己的事：`radar_feed.calibrate(束表)` 写 `config/tune_result_real.json`，之后 `LiveTracker(..., sigma_json=那份json)` 或设 `KF_TUNE_JSON` 就生效；采集端不参与。

## 一次运行到底走了哪些文件

仿真和真实用的是同一串函数，区别只在 `input` 那一格。

| 步 | 仿真实际执行 | 真实实际执行 | 里面调的函数 |
|---|---|---|---|
| 入口 | `run/online_track.py`（`--sim`）或 `run/sim_via_api.py` | `run/online_track.py --beams` | `SweepTracker.push()` / `LiveTracker.frame()` |
| ① 造数 | `run/online_track.py --sim --save-only` → `io/frame_stream.py` | 无（数据本来就是束） | `BeamSim.beams()` / `_beam()` / `_extent()`、`BeamRecorder.write()` |
| ② 标定 | `calib/rq_from_beams.py` | 同一个（有航迹表则 `calib/real_calib.py`） | `fs.read_beams()` → `run_real.merge_sweep()` → `arpa_pipeline.fuse_cluster()` → `real_calib.scan()/pick()` |
| ③ 回放 | `run/online_track.py --beams` | 同一个 | `SweepTracker.push()` → `Chain.step()` → `Trk.correct()/predict()` |
| ④ 复核 | `eval/filter_cv_ca.py` | 同一个 | `realio.load_track()/group_by_obj()/split_segments()/nis_stats()`、`KalmanFilter2D/CA` |
| 自证 | `verify/verify_kalman.py` | 同一个 | 真值/量测来自 `sim/sim_gen.py` |

再往下拆成"谁 import 谁"：

```
online_track.py / kf_api.py
 ├─ online_track.py ── frame_stream.py ── realio.py
 │                    └ run_real.py ── kalman_sim_2D.py
 │                                 └ arpa_pipeline.py ── kalman_sim_2D.py
 ├─ rq_from_beams.py ── frame_stream.py / run_real.py / arpa_pipeline.py / real_calib.py
 └─ filter_cv_ca.py ── realio.py / kalman_sim_2D.py / real_calib.py
verify_kalman.py ── sim_gen.py / kalman_sim_2D.py
```

`run/run_real.py` 现在是**纯库**（没有命令行入口），对外只暴露 `merge_sweep` / `detect_real` / `Trk` / `Chain` / `chain_args`；找"融合、关联、航迹管理"的代码就去这个文件。

## 文件作用

| 路径 | 作用 |
|---|---|
| `code/KalmanFilter/paths.py` | 统一 ROOT / config / res 路径，把各模块目录加进 sys.path |
| `code/KalmanFilter/core/kalman_sim_2D.py` | 只放滤波算法：`KalmanFilter2D`(CV)、`KalmanFilterCA`(CA)、参数读取 |
| `code/KalmanFilter/core/arpa_pipeline.py` | 场景与融合库：目标表、真值、船体角宽、`fuse_cluster`；四级全链路仿真入口保留为 3.3 节归档（不进主链） |
| `code/KalmanFilter/sim/sim_gen.py` | 单目标 CV/CA 基线（3.1/3.2 的图），也是 15 条自证的真值/量测来源 |
| `code/KalmanFilter/io/frame_stream.py` | 逐束数据流：`BeamSim` 每束现算、`read_beams` 边读边 yield、`BeamRecorder` 落盘 |
| `code/KalmanFilter/io/realio.py` | 表解析与统计：按目标分组、断档切段、NIS |
| `code/KalmanFilter/io/kf_api.py` | 束级对外接口：`BeamStore.frame` 存数据、`LiveTracker.frame` 逐帧处理（默认 CA） |
| `code/KalmanFilter/io/track_api.py` | 整圈对外接口：`TrackAPI.frame(sweep)` 一圈切片进、画图包出（供显控画航迹） |
| `code/KalmanFilter/io/radar_feed.py` | 攒圈与落盘底层：`RadarFeed.push`、`calibrate()` |
| `code/KalmanFilter/run/sim_via_api.py` | 仿真走束级接口，并与官方逐束链路对账 |
| `code/KalmanFilter/run/flow_trace.py` | 采集→标定→逐帧跟踪自检，逐圈打印 EKF 更新次数 |
| `code/KalmanFilter/run/plot_targets_api.py` | 仿真走 `TrackAPI` 出 6 张目标图（`render()` 可复用） |
| `code/KalmanFilter/run/plot_targets_api_calib.py` | 造束 → 标 R/Q → 新进程 → `TrackAPI` → 6 图（`--step collect/calibrate/track`） |
| `code/KalmanFilter/run/run_real.py` | 融合与航迹管理库（无 CLI）：`merge_sweep` / `detect_real` / `Trk` / `Chain` |
| `code/KalmanFilter/run/online_track.py` | 逐束在线与造数：`SweepTracker.push(束)`；`--model ca/cv`（默认 ca）；`--save-only` 造数落盘 |
| `code/KalmanFilter/calib/rq_from_beams.py` | 从束表标定 R/Q：圈内融合 → 融合中心等效方差给 σ → 扫 Q |
| `code/KalmanFilter/calib/real_calib.py` | 从一圈一条的航迹表标定 R/Q（趋势残差 + 扫 Q） |
| `code/KalmanFilter/calib/ARPA_RQ_calib.py` | 造数口径 R/Q 标定（`tune_result.json` 的来源，改雷达参数才需要跑） |
| `code/KalmanFilter/eval/filter_cv_ca.py` | 同一份航迹表上 CV/CA 对比与模型判决 |
| `code/KalmanFilter/verify/verify_kalman.py` | CV/CA 15 条判据自证 |
| `code/KalmanFilter/config/tune_result.json` | 造数用的 σ_R、σ_θ、Q |
| `code/KalmanFilter/config/tune_result_flow.json` | 束表标定的结果（`flow_trace` 自检与分步跑共用，随束表变） |
| `code/KalmanFilter/config/tune_result_real.json` | 真实数据标定结果 |
| `code/make_scheme_figs.py` | 七张流程图（`doc/res/scheme/`） |
| `doc/报告/Kalman跟踪滤波方案与仿真报告.md/.pdf` | 报告源文件与成品 |
| `doc/res/sim_data/` | 束表、回放产出的航迹表 |
| `doc/res/filter_sim/` | 航迹表上的 CV/CA 三图与 `metrics.csv` |
| `doc/res/cv_check/`、`doc/res/ca_check/` | CV/CA 单目标四张图 + 逐圈 CSV |
| `doc/res/arpa_check/` | 早期四级凝聚全链路四张图 + `frame_arpa.csv`（归档对照） |
| `doc/res/real_filter/`、`doc/res/rq_real/` | 真实数据复核三图与 R/Q 扫描（`online_track.py --beams` / `filter_cv_ca.py --csv` 产出） |
| `doc/res/scheme/`、`doc/res/参考图/` | 流程图、版式参照图 |

## 真实数据：两种形态，一个入口

| 输入 | 一行是什么 | 必需列 | 走哪条 |
|---|---|---|---|
| 束表 | 一个方位束上的回波 | `t`/`k`、`az`、`r`；可选 `n`、`len_m`、`beam_m`、`obj_id` | `--beams` → 回放 + 标定 + 复核 |
| 航迹表 | 一艘船在一圈里的一条中心量测（融合已完成） | `k`/`t`、`az`、`r`；可选 `obj_id`、`az_m`/`r_m`、`status` | `real_calib.py --csv` 标定 + `filter_cv_ca.py --csv` 复核 |

顺序固定：束 → 攒满一圈 → 圈内融合 → 关联 → EKF → 航迹管理；卡尔曼只吃融合后的中心量测，不碰切片。

## 已删掉的东西

| 删了什么 | 原来干什么 | 现在替代 |
|---|---|---|
| `run/run_real.py` 的 `__main__` / `main()` / `run_chain()` / `make_figs()` / `--selftest` | 第二套"整表进"的批处理入口和出图 | `run/online_track.py --beams` |
| `fuse/fuse_tracks.py`、`verify/verify_arpa.py`（整个 `fuse/` 目录） | 四级凝聚批处理入口、19 条判据 | `run_real.merge_sweep` + `Chain`；15 条自证在 `verify_kalman.py` |
| `paths.py` 里的 `fuse` 路径 | 已删目录 | — |
| `doc/res/sim_data/` 的 `sim_plots.csv`、`sim_tracks.csv`、`frames_sim.csv`、`frames_real.csv`、`online_tracks_real.csv`、`real_tracks.csv` | 旧"帧=一圈"那版的中间表 | 现在只留 `beams_flow.csv`、`tracks_flow.csv` |
| `doc/res/filter_online/`、`doc/res/rq_online/`、`doc/res/real_demo/`（整个目录） | 旧"帧=一圈"那版的图、中间表和示例表 | 复核图看 `doc/res/filter_sim/`；没数据就直接传 `--beams` 或 `--csv` |
| `run/run_all.py` | 一键四步聚合入口（造数→标定→回放→复核） | `online_track.py` + `rq_from_beams.py` + `filter_cv_ca.py` 分步跑 |
| `run/real_session.py` | 旧"真机三步"模板（collect/calibrate/track） | `io/kf_api.py` 的 `BeamStore`/`LiveTracker` + `flow_trace.py` |
| `real_calib.py` / `filter_cv_ca.py` 的 `--make-sample` | 无输入时自动造示例轨迹 | 两个脚本现在都要求显式 `--csv` |

`core/arpa_pipeline.py` 里四级全链路的 `run()` / `plot_all()` 仍保留，因为报告 3.3 节的数字和图出自它（产物在 `doc/res/arpa_check/`），但它不参与任何主链步骤。

## 归档说明

一份归档包含三块，缺一块都不完整：

| 块 | 位置 | 内容 |
|---|---|---|
| 文档 | `doc/` | 报告 md + pdf（正式版）、`ARPA算法全解.md`、`参考资料/`（需求 docx + 两篇参考 PDF） |
| 算法 | `code/KalmanFilter/` | core / sim / io / calib / eval / run / verify / config；`make_scheme_figs.py` 出 S1~S7 |
| 显控 | `E:\lqy\study\radar_display_cpp` | Qt 6 C++ PPI（CMake + VS2022 编译，读每圈 pkt JSONL）；工程内 `README.md` 有构建与真机接法 |

环境：Python 3.12（numpy、matplotlib；无 scipy 依赖）、Qt 6.5.3 MSVC2019_64、VS 2022 + CMake ≥ 3.21。

归档后最小验证（三条，任一失败说明环境不全）：

```text
python code\KalmanFilter\run\online_track.py --sim 20      # 造束 + 逐帧跟踪，控制台逐圈打印
python code\KalmanFilter\run\flow_trace.py --all           # 采集→标定→跟踪一条链自检
python -c "import sys;sys.path.insert(0,r'code\KalmanFilter\io');from track_api import TrackAPI;print('ok')"
```

显控验证（另开）：`python tools\export_pkt.py` → VS 里 F5；或直接跑已编译的 `build\Release\radar_display.exe`。

归档时**不必带走**：`__pycache__/`、`build/`、`data\pkt_sim.jsonl`（4.8 MB，可由 `export_pkt.py` 重新生成）、`*.csv` 中间表；这些都在 `.gitignore` 里。
