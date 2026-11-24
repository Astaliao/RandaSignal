"""仿真里把"船长"当参数：任意给几条船的长度，跑一遍尺寸估计 + 跟踪

做的事：
  ① 用给定船长重建场景（船宽仍按 0.25·L，扫描线按几何切矩形 → 每束只得到一段弦）
  ② BeamStore.frame 存盘（和真机一样只存"方位 / 段中心距离 / 段宽"）
  ③ 每圈 merge_sweep + fuse_cluster，拿 L_rad（径向跨度估计）与"真实径向跨度"对比
  ④ LiveTracker.frame 逐帧跑完整链路，确认航迹能起批

为什么要对比"真实径向跨度"而不是船长：扫描线沿某个方位切船，看到的长度介于船宽和船长之间
（正横≈船长，首尾≈船宽）。所以 L_rad 应该贴着"该方位上的真实投影跨度"，而不是永远等于船长。

用法：
  python code\\KalmanFilter\\run\\sim_length.py
  python code\\KalmanFilter\\run\\sim_length.py --lengths 180,120,60,22,10 --sweeps 60
  python code\\KalmanFilter\\run\\sim_length.py --az-beam 0.1 --sweeps 120
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT

import argparse
import csv
import math
import os
import statistics as st
import tempfile

import numpy as np

import arpa_pipeline as ap
import frame_stream as fs
import run_real as rr
from kf_api import BeamStore, LiveTracker


def true_span(cx, cy, L, B, crs, az):
    """船体在该方位上的真实径向跨度（m）：把四个角投到方位射线上取极差"""
    c, s = math.cos(math.radians(crs)), math.sin(math.radians(crs))
    ux, uy = math.sin(math.radians(az)), math.cos(math.radians(az))
    pts = []
    for dx, dy in ((+0.5 * L, +0.5 * B), (+0.5 * L, -0.5 * B),
                   (-0.5 * L, +0.5 * B), (-0.5 * L, -0.5 * B)):
        px = cx + dx * c - dy * s
        py = cy + dx * s + dy * c
        pts.append(px * ux + py * uy)
    return max(pts) - min(pts)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--lengths", default="", help="逗号分隔的船长（m），按目标顺序覆盖")
    p.add_argument("--sweeps", type=int, default=60)
    p.add_argument("--seed", type=int, default=11)
    p.add_argument("--az-beam", type=float, default=0.3)
    ns = p.parse_args()

    if ns.lengths:
        lens = [float(x) for x in ns.lengths.split(",") if x.strip()]
        ap.TARGETS = [(nm, x0, y0, spd, crs, lens[i] if i < len(lens) else L, off)
                      for i, (nm, x0, y0, spd, crs, L, off) in enumerate(ap.TARGETS)]
        print("场景船长：" + "，".join(f"{t[0]} {t[5]:.0f} m" for t in ap.TARGETS))

    truth = ap.build_truth()
    tmp = tempfile.mkdtemp()
    beams_csv = os.path.join(tmp, "beams.csv")

    # ① 造束 + 存盘
    store = BeamStore(beams_csv, az_beam=ns.az_beam, dt=fs.DT)
    buf = {}
    n_beam = n_ct = 0
    for b in fs.BeamSim(seed=ns.seed, n_sweep=ns.sweeps, az_beam=ns.az_beam,
                        sweep_s=fs.DT).beams():
        cs = [(c["r"], c["w"]) for c in b["contacts"]]
        store.frame(b["az"], contacts=cs)
        n_beam += 1
        n_ct += len(cs)
        buf.setdefault(b["k"], []).extend(
            [(c["r"], c["az"], c["obj"], c["w"]) for c in b["contacts"]])
    store.close()
    print(f"\n[采集] {n_beam} 束 / {n_ct} 回波（每束只是一个弦切片）")

    # ② 每圈融合，比较 L_rad 与真实径向跨度
    stat = {}      # oid -> {"est": [], "true": []}
    for k in sorted(buf):
        pk = buf[k]
        for g in rr.merge_sweep(pk, 120.0, 360.0, ns.az_beam, 80.0, 3.0):
            f = ap.fuse_cluster({"idx": g["idx"], "pk": pk})
            oid = max((pk[i][2] for i in g["idx"]),
                      key=lambda o: sum(1 for i in g["idx"] if pk[i][2] == o))
            if oid < 0:
                continue
            L = ap.TARGETS[oid][5]
            B = 0.25 * L
            crs = ap.TARGETS[oid][4]
            ts = true_span(truth[k, oid, 0], truth[k, oid, 1], L, B, crs, f["th"])
            d = stat.setdefault(oid, {"est": [], "true": []})
            d["est"].append(f["L_rad"])
            d["true"].append(ts)
    print("\n[尺寸] 每圈融合出的 L_rad  vs  该方位上的真实径向跨度")
    print("  目标        船长   样本    L_rad 中位   真实跨度中位   偏差中位")
    for oid, d in sorted(stat.items()):
        nm, L = ap.TARGETS[oid][0], ap.TARGETS[oid][5]
        med_e, med_t = st.median(d["est"]), st.median(d["true"])
        med_d = st.median([e - t for e, t in zip(d["est"], d["true"])])
        print(f"  {nm:<8} {L:6.0f} {len(d['est']):6d} {med_e:11.1f} {med_t:14.1f} {med_d:+10.1f}")

    # ③ 完整链路：逐帧跟踪
    lt = LiveTracker(None, az_beam=ns.az_beam, dt=fs.DT)
    recs = 0
    for b in fs.read_beams(beams_csv):
        r = lt.frame(b["az"], contacts=[(c["r"], c["w"]) for c in b["contacts"]],
                     k=b["k"], n=b["n"])
        if r:
            recs += 1
    lt.close()
    conf = [t for t in lt._feed.trk.chain.tracks if t.status == "confirmed"]
    print(f"\n[跟踪] {recs} 圈，确认航迹 {len(conf)} 条，"
          f"平均融合 {sum(rr['n_meas'] for rr in lt._feed.trk.chain.log) / max(recs, 1):.2f} 条/圈")
    print("注：L_rad 是'一圈里各切片包络的外包'，随方位在船宽～船长之间变化；")
    print("    擦角短切片只进包络、不参与定心，所以不会把中心拉偏。")

    import shutil
    shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
