"""从落盘的束表算 R/Q（仿真/真机同一套，不需要真值）

输入是"一束一帧"的原始表（k,n,t,az,r,len_m,beam_m,obj_id），两步：

  1) 圈内融合：把同一圈里同一条船的若干个方位束合成一条中心量测
     —— 用的就是跟踪时那份 run_real.merge_sweep + arpa_pipeline.fuse_cluster，
     所以标定吃到的量测和跟踪吃到的完全一样；
  2) 标定：σ_R/σ_θ 走"趋势残差"（real_calib.realio.noise_from_tracks），
     Q 走"NIS 贴 2 + 残差白"的扫描（real_calib.scan），最后写 json。

用法：
  python code\\KalmanFilter\\calib\\rq_from_beams.py --beams doc\\res\\sim_data\\beams_flow.csv --json code\\KalmanFilter\\config\\tune_result_flow.json
"""

# ---- 模块路径引导 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT

import argparse
import json
import math
import os
import time

import numpy as np

import arpa_pipeline as ap
import frame_stream as fs
import realio
import run_real as rr
import real_calib as rc


def fuse_beams(path, dt=2.5, az_beam=fs.AZ_BEAM, r_gap=120.0, span_max=360.0,
               r_sep=80.0, az_tol=3.0, min_range=800.0):
    """【多段 → 一船一圈一条】束表 → {目标: [(k, az, r, None, None)]}

    与在线链路同一套融合：本圈各段先连成簇，簇内折成中心量测，
    所以标定用的 σ 和跟踪时吃的 R 是同一个口径。
    """
    groups, cur_k, buf = {}, None, []
    n_beam, n_plot = 0, 0
    vr_all, vt_all = [], []
    pseudo = {}          # 上游没给批号时：按 x/y 连续性把各圈簇串成假航迹，供扫 Q 用
    next_pid = [1000]

    def flush(k, buf):
        pk = [(c["r"], c["az"], c["obj"], c.get("w")) for c in buf]
        for g in rr.merge_sweep(pk, r_gap, span_max, az_beam, r_sep, az_tol):
            cl = {"idx": g["idx"], "pk": pk}
            f = ap.fuse_cluster(cl)
            if f["R"] < min_range:
                continue
            vr_all.append(f["var_r"])
            vt_all.append(f["var_th"])
            oids = [pk[i][2] for i in g["idx"]]
            oid = max(set(oids), key=oids.count) if oids else -1
            if oid < 0:                       # 无标签：就近接到已有假航迹，接不上就新起一条
                x = f["R"] * math.cos(math.radians(f["th"]))
                y = f["R"] * math.sin(math.radians(f["th"]))
                best, bd = None, 250.0
                for pid, (px, py, pk_) in pseudo.items():
                    if pk_ < k - 2:
                        continue
                    d = math.hypot(x - px, y - py)
                    if d < bd:
                        best, bd = pid, d
                if best is None:
                    best = next_pid[0]
                    next_pid[0] += 1
                pseudo[best] = (x, y, k)
                oid = best
            groups.setdefault(oid, []).append((k, f["th"], f["R"], None, None))

    for beam in fs.read_beams(path):
        n_beam += 1
        k = beam["k"]
        if cur_k is None:
            cur_k = k
        if k != cur_k:
            n_plot += len(buf)
            flush(cur_k, buf)
            buf = []
            cur_k = k
        buf.extend(beam["contacts"])
    if buf:
        n_plot += len(buf)
        flush(cur_k, buf)
    # 只保留有批号的目标，并把同一圈被切出来的多个簇按圈合并成一条（一船一圈一条量测）
    out = {}
    for oid, seq in groups.items():
        if oid < 0:
            continue
        per_k = {}
        for k, az, r, _tx, _ty in seq:
            per_k.setdefault(k, []).append((az, r))
        merged = []
        for k in sorted(per_k):
            azs = [a for a, _ in per_k[k]]
            rs = [r for _, r in per_k[k]]
            merged.append((k, float(np.mean(azs)), float(np.mean(rs)), None, None))
        if len(merged) >= 8:
            out[oid] = merged
    vstat = {"var_r": float(np.mean(vr_all)) if vr_all else 0.0,
             "var_th": float(np.mean(vt_all)) if vt_all else 0.0}
    return out, n_beam, n_plot, vstat


def slice_stats(path, dt=2.5):
    """按 (圈, 目标) 统计切片散布：单切片噪声 + 每船每圈切了几片

    融合后的中心量测噪声 ≈ 单切片噪声 / √n（船体量化偏置另算），
    所以这两个量才是"跟踪时真正喂给滤波器的噪声"。
    """
    grp, cur_k, buf = {}, None, []

    def flush(k, buf):
        for c in buf:
            grp.setdefault((k, c["obj"]), []).append((c["r"], c["az"]))

    for beam in fs.read_beams(path):
        k = beam["k"]
        if cur_k is None:
            cur_k = k
        if k != cur_k:
            flush(cur_k, buf)
            buf, cur_k = [], k
        buf.extend(beam["contacts"])
    if buf:
        flush(cur_k, buf)

    std_r, std_a, ns = [], [], []
    for (k, oid), pts in grp.items():
        if oid < 0 or len(pts) < 2:
            continue
        rs = np.array([p[0] for p in pts])
        azs = np.radians(np.array([p[1] for p in pts]))
        std_r.append(float(np.std(rs, ddof=1)))
        std_a.append(float(np.degrees(np.std(azs, ddof=1))))
        ns.append(len(pts))
    if not ns:
        return None
    return {"sigma_slice_r": float(np.median(std_r)),
            "sigma_slice_az": float(np.median(std_a)),
            "n_slice": float(np.mean(ns)), "n_grp": len(ns)}


def calibrate(beams, out_json=None, dt=fs.DT, az_beam=fs.AZ_BEAM,
              min_range=800.0, scan=True):
    """束表 → R/Q：写 json 并返回结果 dict（命令行与 radar_feed.calibrate 共用）"""
    out_json = out_json or os.path.join(paths.CONFIG, "tune_result_flow.json")
    if not os.path.exists(beams):
        print(f"找不到束表：{beams}")
        return None

    t0 = time.time()
    groups, n_beam, n_plot, vstat = fuse_beams(beams, dt, az_beam, min_range=min_range)
    print("=" * 70)
    print(f"读束 {n_beam} 条，回波 {n_plot} 条 → 目标 {len(groups)} 个，"
          f"每圈一条中心量测；融合用时 {time.time() - t0:.1f}s")
    for oid in sorted(groups):
        seq = groups[oid]
        rr_ = [s[2] for s in seq]
        print(f"  目标 {oid}: {len(seq)} 圈，R {min(rr_):.0f}~{max(rr_):.0f} m")

    # ---- σ：直接用融合中心的等效方差（跟踪时 R 就是它，口径一致） ----
    ss = slice_stats(beams, dt)
    sigma_r = math.sqrt(max(vstat["var_r"], 1e-12))
    sigma_th = math.degrees(math.sqrt(max(vstat["var_th"], 1e-24)))
    bias_r = 0.0
    print("=" * 70)
    print("第 1 步：融合中心等效方差 → σ（与跟踪时用的 R 同一口径）")
    if ss:
        print(f"  单切片：σ_R={ss['sigma_slice_r']:.2f} m，σ_θ={ss['sigma_slice_az']:.2f} deg，"
              f"一圈 n≈{ss['n_slice']:.1f} 片")
    print(f"  融合后：σ_R={sigma_r:.2f} m，σ_θ={sigma_th:.2f} deg")

    # ---- Q：扫 acc / jerk，判 NIS 与白性 ----
    acc, jerk = rc.ACC_FALLBACK, rc.JERK_FALLBACK
    if scan:
        print("=" * 70)
        print("第 2 步：扫 Q（CV 的 acc_std、CA 的 jerk_std）")
        best_cv, edge_cv, acc = rc.pick(
            rc.scan(groups, sigma_r, sigma_th, rc.ACC_GRID, "cv"), rc.ACC_GRID,
            rc.ACC_FALLBACK)
        print(f"  CV  acc_std  = {acc:.4f}   NIS={best_cv['nis']:.2f}"
              f"  |rho1|={best_cv['rho1']:.2f}")
        best_ca, edge_ca, jerk = rc.pick(
            rc.scan(groups, sigma_r, sigma_th, rc.JERK_GRID, "ca"), rc.JERK_GRID,
            rc.JERK_FALLBACK)
        print(f"  CA  jerk_std = {jerk:.4f}   NIS={best_ca['nis']:.2f}"
              f"  |rho1|={best_ca['rho1']:.2f}")

    out = {"sigma_r": round(float(sigma_r), 4),
           "sigma_theta_deg": round(float(sigma_th), 4),
           "acc_std": float(acc), "jerk_std": float(jerk),
           "bias_r": round(float(bias_r), 4), "bias_theta_deg": 0.0,
           "source": "beams", "beams_csv": os.path.abspath(beams),
           "dt": float(dt), "az_beam": float(az_beam),
           "n_beam": int(n_beam), "n_plot": int(n_plot), "n_obj": len(groups),
           "n_rec": int(sum(len(v) for v in groups.values()))}
    os.makedirs(os.path.dirname(os.path.abspath(out_json)), exist_ok=True)
    with open(out_json, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=2)
    print("=" * 70)
    print(f"已写入 {out_json}")
    print(f"  σ_R={out['sigma_r']} m  σ_θ={out['sigma_theta_deg']} deg  "
          f"acc_std={out['acc_std']:.4f}  jerk_std={out['jerk_std']:.4f}")
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--beams", required=True, help="束表 CSV（k,n,t,az,r,...）")
    p.add_argument("--json", default=os.path.join(paths.CONFIG, "tune_result_flow.json"),
                   help="标定结果写到这里")
    p.add_argument("--dt", type=float, default=fs.DT)
    p.add_argument("--az-beam", type=float, default=fs.AZ_BEAM)
    p.add_argument("--min-range", type=float, default=800.0)
    p.add_argument("--no-scan", action="store_true", help="只估 σ，不扫 Q（快）")
    ns = p.parse_args()
    res = calibrate(ns.beams, ns.json, ns.dt, ns.az_beam, ns.min_range, not ns.no_scan)
    return 0 if res else 1


if __name__ == "__main__":
    raise SystemExit(main())
