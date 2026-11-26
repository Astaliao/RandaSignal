# -*- coding: utf-8 -*-
"""仿真一条龙：造束 → R/Q 重新标定 → 新进程加载标定结果 → 一圈一帧喂 TrackAPI → 出轨迹图

为什么要分两个进程：
  Q（过程噪声）是在 import 卡尔曼模块时从 tune json 读进常量的，标定完必须重新起进程才生效
  （真实部署同理：标定产出 json → 显控程序重启并指向它）。脚本自己负责这一步，
  你只跑一条命令。

用法：
  python .\\run\\plot_targets_api_calib.py                       # 一条龙（造束 60 圈 → 标定 → 跟踪出图）
  python .\\run\\plot_targets_api_calib.py --calib-sweeps 120     # 标定用 120 圈

分步（推荐对照着看每步产物）：
  python .\\run\\plot_targets_api_calib.py --step collect
  python .\\run\\plot_targets_api_calib.py --step calibrate
  $env:KF_TUNE_JSON = "E:\\lqy\\project\\code\\KalmanFilter\\config\\tune_result_api.json"
  python .\\run\\plot_targets_api_calib.py --step track

产物：
  doc/res/sim_data/beams_calib.csv            标定用束表
  code/KalmanFilter/config/tune_result_api.json   本次标定的 R/Q
  doc/res/arpa_check/api_sim_calib/fig_targets_zoom.png + fig_target_01~05.png
"""
import os
import sys
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
KF = os.path.dirname(HERE)
for _p in (KF, os.path.join(KF, "io"), HERE, os.path.join(KF, "core")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import paths

ROOT = paths.ROOT
BEAMS = os.path.join(ROOT, "doc", "res", "sim_data", "beams_calib.csv")
TUNE = os.path.join(paths.CONFIG, "tune_result_api.json")
OUTDIR = os.path.join(ROOT, "doc", "res", "arpa_check", "api_sim_calib")


# ==================== 一、造束 + 标定（不需要卡尔曼参数，可同进程做） ====================
def stage_collect(n_sweep=60, seed=11, az_beam=0.3, dt=2.5):
    import frame_stream as fs
    from kf_api import BeamStore

    print(f"\n[1/3 采集] 仿真造束 {n_sweep} 圈 → BeamStore 只落盘：{BEAMS}")
    st = BeamStore(BEAMS, az_beam=az_beam, dt=dt)
    n_beam = n_ct = 0
    for b in fs.BeamSim(seed=seed, n_sweep=n_sweep, az_beam=az_beam, sweep_s=dt).beams():
        cs = [(c["r"], c["w"]) for c in b["contacts"]]
        st.frame(b["az"], contacts=cs)
        n_beam += 1
        n_ct += len(cs)
    st.close()
    print(f"        {n_beam} 束 / {n_ct} 回波，只写盘，没进算法")


def stage_calib(az_beam=0.3, dt=2.5):
    import io as _io
    import contextlib
    from radar_feed import calibrate

    print(f"\n[2/3 标定] 束表 → σ_R/σ_θ（圈内融合散度）+ Q 扫描：{TUNE}")
    buf = _io.StringIO()
    with contextlib.redirect_stdout(buf):          # Q 扫描会把逐条 KF 日志刷屏，收起来只挑摘要
        res = calibrate(BEAMS, TUNE, az_beam=az_beam, dt=dt)
    lines = buf.getvalue().splitlines()
    keep = ("步", "融合后", "目标", "σ", "acc_std", "jerk_std", "回退", "写入", "json")
    for ln in lines:
        if any(w in ln for w in keep):
            print("        " + ln.strip())
    print(f"        σ_R = {res['sigma_r']:.3f} m    σ_θ = {res['sigma_theta_deg']:.3f} deg")
    print(f"        CV acc_std = {res['acc_std']:.5f} m/s^2    CA jerk_std = {res['jerk_std']:.5f} m/s^3")
    print(f"        json：{TUNE}")
    return res


# ==================== 二、跟踪 + 出图（必须新进程，Q 才生效） ====================
def stage_track(seed=11, model="ca", az_beam=0.3, dt=2.5):
    import io as _io
    import contextlib
    import math

    import arpa_pipeline as ap
    import kalman_sim_2D as kf2
    from track_api import TrackAPI
    import plot_targets_api as pta

    print(f"\n[3/3 跟踪] 本进程加载的 R/Q（应为刚标定的那一份）：")
    kf2.print_param_source()
    print(f"        融合用 σ 也一样：σ_R={ap.SIGMA_R:.3f} m  σ_θ={ap.SIGMA_THETA:.3f} deg")

    # 切片用标定后的噪声生成：真正闭环（标定 → 造数 → 跟踪）
    with contextlib.redirect_stdout(_io.StringIO()):
        _res, truth, plots, _t, _log, _m = ap.run(seed=seed)

    api = TrackAPI(dt=dt, model=model, quiet=True,
                   tracks_out=os.path.join(ROOT, "doc", "res", "real_track", "api_calib_tracks.csv"))
    prev_hits = 0
    pkts = []
    for k in range(ap.N_FRAME):
        pkt = api.frame(plots[k], k=k)
        pkts.append(pkt)
        hits = sum(t.hits for t in api.chain.tracks)
        upd = hits - prev_hits
        prev_hits = hits
        if k % 40 == 0 or k == ap.N_FRAME - 1:
            print(f"        圈 {k:03d}: 切片 {pkt['stats']['n_plot']:3d} → 融合 {pkt['stats']['n_meas']:2d}"
                  f" → 航迹 {pkt['stats']['n_trk']:2d}（确认 {pkt['stats']['n_conf']:2d}）"
                  f" → EKF 更新 {upd:2d} 次（累计 {hits}）")
    final = api.close()

    print("        完成：接口调用 %d 次（一圈一帧），EKF 更新累计 %d 次" % (len(pkts), prev_hits))
    print("        ✓ 每次更新都走 kalman_sim_2D.KalmanFilterCA.update（Joseph 形式）"
          if prev_hits else "        ✗ 一次更新都没有，量测为 0，检查切片输入")

    trk_of = pta.render(truth, plots, final, outdir=OUTDIR,
                        suptitle="仿真：R/Q 标定后喂 TrackAPI（一圈一帧）→ 切片/融合中心/航迹点",
                        note="R/Q 本次标定 · EKF 更新 %d 次" % prev_hits)

    # ---- 与真值比对 ----
    print("\n航迹-真值偏差（全 239 点）：")
    for i, (nm, *_r) in enumerate(ap.TARGETS):
        t = trk_of.get(i)
        if not t:
            print("  %-6s 无航迹" % nm)
            continue
        d = [math.hypot(x - truth[k, i, 0], y - truth[k, i, 1])
             for k, x, y in t.hist if 0 <= k < ap.N_FRAME]
        print("  %-6s 航迹%02d 点数%3d  RMS %.1f m  最大 %.1f m"
              % (nm, t.id, len(d), math.sqrt(sum(v * v for v in d) / len(d)), max(d)))
    return prev_hits


def main():
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--step", choices=["all", "collect", "calibrate", "track"], default="all",
                   help="all=一条龙（默认）；collect=只造束；calibrate=只标定；track=只跟踪出图（需先设 KF_TUNE_JSON）")
    p.add_argument("--calib-sweeps", type=int, default=60, help="标定用多少圈束（默认 60）")
    p.add_argument("--seed", type=int, default=11)
    p.add_argument("--model", choices=["cv", "ca"], default="ca")
    p.add_argument("--az-beam", type=float, default=0.3)
    p.add_argument("--dt", type=float, default=2.5)
    ns = p.parse_args()

    # ---- 分步：只做其中一步 ----
    if ns.step == "collect":
        stage_collect(ns.calib_sweeps, ns.seed, ns.az_beam, ns.dt)
        print(f"\n下一步：python .\\run\\plot_targets_api_calib.py --step calibrate")
        return 0
    if ns.step == "calibrate":
        if not os.path.exists(BEAMS):
            print(f"没有束表：{BEAMS}（先跑 --step collect）")
            return 1
        stage_calib(ns.az_beam, ns.dt)
        print("\n下一步（Q 要新进程才生效，先设环境变量）：")
        print(f'  $env:KF_TUNE_JSON = "{TUNE}"')
        print("  python .\\run\\plot_targets_api_calib.py --step track")
        return 0
    if ns.step == "track":
        tune = os.environ.get("KF_TUNE_JSON")
        if not tune:
            print(f"[注意] 没设 KF_TUNE_JSON，将退回默认 R/Q（{paths.TUNE_JSON}）")
        elif not os.path.exists(tune):
            print(f"[注意] KF_TUNE_JSON 指向的文件不存在：{tune}")
        stage_track(ns.seed, ns.model, ns.az_beam, ns.dt)
        return 0

    # ---- 一条龙：造束 → 标定 → fork 一个带新 env 的进程去跟踪 ----
    stage_collect(ns.calib_sweeps, ns.seed, ns.az_beam, ns.dt)
    stage_calib(ns.az_beam, ns.dt)
    env = dict(os.environ, KF_TUNE_JSON=TUNE)
    cmd = [sys.executable, os.path.abspath(__file__), "--step", "track",
           "--seed", str(ns.seed), "--model", ns.model,
           "--az-beam", str(ns.az_beam), "--dt", str(ns.dt)]
    print("\n[进程] 新起一个进程加载标定后的 R/Q（Q 在 import 时读入，必须换进程）")
    r = subprocess.run(cmd, env=env, cwd=os.path.dirname(KF))
    return r.returncode


if __name__ == "__main__":
    raise SystemExit(main())
