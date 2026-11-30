"""一条链看流程走到哪：采集存数据 → 标定 → 逐帧进算法（融合 → 关联 → 滤波）

每一步都打标记，方便确认"到底有没有走到卡尔曼滤波"：
  [采集] 每束调 BeamStore.frame，只落盘
  [标定] 读存下来的束表，圈内融合 → σ_R/σ_θ → 扫 Q
  [跟踪] 每帧调 LiveTracker.frame；每满一圈打印 回波→量测→航迹，
         并打印"本圈滤波更新次数"（= 各航迹 hits 的增量），大于 0 就说明 EKF 真的在跑

用法：
  python code\\KalmanFilter\\run\\flow_trace.py --all                 # 30 圈走完三步
  python code\\KalmanFilter\\run\\flow_trace.py --collect-only --sweeps 60
  python code\\KalmanFilter\\run\\flow_trace.py --calibrate
  python code\\KalmanFilter\\run\\flow_trace.py --track --sweeps 60
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT

import argparse
import os

BEAMS = os.path.join(ROOT, "doc", "res", "sim_data", "beams_flow.csv")
TRACKS = os.path.join(ROOT, "doc", "res", "sim_data", "tracks_flow.csv")
TUNE = os.path.join(paths.CONFIG, "tune_result_flow.json")


def _stat(path):
    import csv
    n_row = n_w = 0
    ks = set()
    with open(path, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            n_row += 1
            ks.add(int(float(r["k"])))
            if (r.get("w_m") or "").strip():
                n_w += 1
    return n_row, len(ks), n_w


def stage_collect(n_sweep, seed, az_beam, dt):
    import frame_stream as fs
    from kf_api import BeamStore

    print(f"\n[采集] 仿真造束 → BeamStore.frame 只存盘：{BEAMS}")
    st = BeamStore(BEAMS, az_beam=az_beam, dt=dt)
    n_beam = n_ct = n_w = 0
    for b in fs.BeamSim(seed=seed, n_sweep=n_sweep, az_beam=az_beam, sweep_s=dt).beams():
        cs = [(c["r"], c["w"]) for c in b["contacts"]]
        st.frame(b["az"], contacts=cs)
        n_beam += 1
        n_ct += len(cs)
        n_w += sum(1 for c in b["contacts"] if c["w"] is not None)
    st.close()
    print(f"        {n_beam} 束 / {n_ct} 回波（带段宽 {n_w}）")
    print("        → 只写了 CSV，没进算法（这是采集端的全部职责）")


def stage_calibrate(az_beam, dt):
    from radar_feed import calibrate
    print(f"\n[标定] 读束表做圈内融合 → σ，再扫 Q：{TUNE}")
    res = calibrate(BEAMS, TUNE, az_beam=az_beam, dt=dt)
    print(f"        σ_R={res['sigma_r']:.3f} m   σ_θ={res['sigma_theta_deg']:.3f} deg"
          f"   CV acc={res['acc_std']:.4f}   CA jerk={res['jerk_std']:.4f}")
    print("        说明：每个回波只是扫描线切船的一段弦，σ 取自圈内融合后的散度，")
    print("        擦角处的短切片已在融合时排除在定心之外，不参与 σ。")
    return res


def stage_track(az_beam, dt, sigma_json=None):
    import frame_stream as fs
    from kf_api import LiveTracker

    print(f"\n[跟踪] 从存下来的束表逐帧喂 LiveTracker.frame：{BEAMS}")
    # 回放已存束表时 csv_path 传 None：不重复落盘（否则会把正在读的源表截断）
    lt = LiveTracker(None, az_beam=az_beam, dt=dt, sigma_json=sigma_json, tracks_out=TRACKS)
    prev_hits = 0
    n_sweep = n_fused = 0
    for b in fs.read_beams(BEAMS):
        rec = lt.frame(b["az"], contacts=[(c["r"], c["w"]) for c in b["contacts"]],
                       k=b["k"], n=b["n"])
        if not rec:
            continue
        n_sweep += 1
        n_fused += rec["n_meas"]
        hits = sum(t.hits for t in lt._feed.trk.chain.tracks)
        upd = hits - prev_hits
        prev_hits = hits
        print(f"        圈 {rec['k']:03d}: 回波 {rec['n_plot']:3d} → 融合 {rec['n_meas']:2d}"
              f" → 航迹 {rec['n_trk']:2d}（确认 {rec['n_conf']:2d}）"
              f" → EKF 更新 {upd:2d} 次（累计 {hits}）")
    lt.close()
    print(f"        共 {n_sweep} 圈、融合 {n_fused} 条量测、滤波更新累计 {prev_hits} 次")
    print(f"        航迹表：{TRACKS}（{len(lt.tracks())} 条在场航迹）")
    if prev_hits:
        print("        ✓ 滤波算法确实被执行（每圈都有 Trk.correct → KalmanFilter2D/CA.update）")
    else:
        print("        ✗ 没有任何更新，检查量测是否为 0")
    return n_sweep, prev_hits


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--all", action="store_true")
    p.add_argument("--collect-only", action="store_true")
    p.add_argument("--calibrate", action="store_true")
    p.add_argument("--track", action="store_true")
    p.add_argument("--sweeps", type=int, default=30)
    p.add_argument("--seed", type=int, default=11)
    p.add_argument("--az-beam", type=float, default=0.3)
    p.add_argument("--dt", type=float, default=2.5)
    ns = p.parse_args()

    # Q 是部署参数：必须在 import 卡尔曼模块之前定好，否则会用默认 tune_result.json
    if os.path.exists(TUNE):
        os.environ.setdefault("KF_TUNE_JSON", TUNE)

    do_all = ns.all or not (ns.collect_only or ns.calibrate or ns.track)
    if do_all or ns.collect_only:
        stage_collect(ns.sweeps, ns.seed, ns.az_beam, ns.dt)
    if do_all or ns.calibrate:
        stage_calibrate(ns.az_beam, ns.dt)
    if do_all or ns.track:
        stage_track(ns.az_beam, ns.dt, sigma_json=TUNE if os.path.exists(TUNE) else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
