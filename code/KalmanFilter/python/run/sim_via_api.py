"""仿真也走"存数据 + 喂一帧"这两个对外函数，并与官方逐束链路对账

用途：
  1) 证明 io/kf_api.py 的两个函数不是另写一套：同一批帧喂进去，融合/关联/管理
     的结果与 run/online_track.py 的 SweepTracker 逐圈、逐行一致；
  2) 给现场演示"采集端-处理端"的最小闭环怎么跑。

三步：
  ① BeamSim 造束 → BeamStore.frame 存盘（= 采集端只存数据）
  ② 读回存下来的束表 → SweepTracker 回放（基准）
  ③ 同一批帧 → LiveTracker.frame 回放（对外接口），逐圈与逐行对账

用法：
  python code\\KalmanFilter\\run\\sim_via_api.py
  python code\\KalmanFilter\\run\\sim_via_api.py --sweeps 120 --keep
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT

import argparse
import csv
import os
import tempfile

import frame_stream as fs
import online_track as ot
from kf_api import BeamStore, LiveTracker

KEYS = ("k", "n_plot", "n_meas", "n_trk", "n_conf")


def _rows(path):
    with open(path, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sweeps", type=int, default=60, help="仿真多少圈")
    p.add_argument("--seed", type=int, default=11)
    p.add_argument("--az-beam", type=float, default=0.3)
    p.add_argument("--keep", action="store_true", help="保留束表与航迹表（默认跑完删）")
    ns = p.parse_args()

    out_dir = os.path.join(ROOT, "doc", "res", "sim_data") if ns.keep else tempfile.mkdtemp()
    os.makedirs(out_dir, exist_ok=True)
    beams_csv = os.path.join(out_dir, "beams_api.csv" if ns.keep else "beams.csv")
    tracks_csv = os.path.join(out_dir, "tracks_api.csv" if ns.keep else "tracks.csv")

    # ① 采集端：只存数据
    store = BeamStore(beams_csv, az_beam=ns.az_beam, dt=fs.DT)
    sim = fs.BeamSim(seed=ns.seed, n_sweep=ns.sweeps, az_beam=ns.az_beam, sweep_s=fs.DT)
    n_beam = n_ct = exp_w = 0
    for b in sim.beams():
        store.frame(b["az"], contacts=[(c["r"], c["w"]) for c in b["contacts"]])
        n_beam += 1
        n_ct += len(b["contacts"])
        exp_w += sum(1 for c in b["contacts"] if c["w"] is not None)
    store.close()
    print(f"① 存盘：{beams_csv}\n   {n_beam} 束 / {n_ct} 回波（其中带段宽 {exp_w}）")

    beams = list(fs.read_beams(beams_csv))
    w_n = sum(1 for b in beams for c in b["contacts"] if c["w"] is not None)
    if w_n != exp_w:
        print(f"  [警告] 段宽 w 落盘 {w_n} 条 ≠ 应存 {exp_w} 条")
    else:
        print(f"  段宽 w 落盘完整：{w_n}/{exp_w}（杂波无宽度不计）")

    # ② 基准：官方逐束链路
    base = ot.SweepTracker(fs.DT)
    recs_base = []
    for b in beams:
        lg = base.push(b)
        if lg:
            recs_base.append(lg)
    base.finish()

    # ③ 对外接口：同一批帧再喂一遍
    live = LiveTracker(beams_csv, az_beam=ns.az_beam, dt=fs.DT, tracks_out=tracks_csv)
    recs_live = []
    for b in beams:
        # 回放已存表时把表里的 k 带进去：若某些整圈没有回波（表里没行），
        # 只靠方位回绕会少数几圈；带 k 就与原始圈号完全对齐
        rec = live.frame(b["az"], contacts=[(c["r"], c["w"]) for c in b["contacts"]],
                         k=b["k"], n=b["n"])
        if rec:
            recs_live.append(rec)
    live.close()

    # ④ 对账
    n_bad = sum(1 for a, b in zip(recs_base, recs_live)
                if any(a[k] != b[k] for k in KEYS))
    row_same = base.rows == live._feed.trk.rows
    print(f"\n②③ 对账：{len(recs_base)} 圈（接口 {len(recs_live)} 圈）")
    print(f"  逐圈 n_plot/n_meas/n_trk/n_conf 不一致处：{n_bad}")
    print(f"  航迹表 {len(base.rows)} 行 vs {len(live._feed.trk.rows)} 行，逐行一致：{row_same}")
    print("  结论：接口与官方链路同一份实现" + ("，对账通过" if n_bad == 0 and row_same else "，对账不通过"))

    if ns.keep:
        print(f"  束表：{beams_csv}\n  航迹表：{tracks_csv}")
    else:
        import shutil
        shutil.rmtree(out_dir, ignore_errors=True)
    return 0 if (n_bad == 0 and row_same) else 1


if __name__ == "__main__":
    raise SystemExit(main())
