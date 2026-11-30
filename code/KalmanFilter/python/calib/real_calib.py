"""真实轨迹上的 R/Q 标定：不依赖真值，只用"趋势残差 + NIS 一致性"

流程：
  1) 噪声：对每条船的 (x, y) 序列做二次趋势拟合，残差按径向/切向分解，
     径向稳健标准差 → σ_R，切向 / R → σ_θ；同时给 bias 与距离分档
  2) CV 的 Q：扫 acc_std，判据 NIS 均值≈2 且 |ρ1|<0.25（新息白）；
     贴扫描边界 → 判定"这批数据没给出 Q 的信息"，回退工程经验值
  3) CA 的 Q：同上，扫 jerk_std，并额外检查加速度是否可观测
  4) 落地：输出 R/Q 参数块 + tune_result_real.json + 两张扫描图
  5) 复核：用落地参数逐目标跑一遍，打印 RMS（有真值时）/ NIS / 白性

用法：
  python code\\KalmanFilter\\real_calib.py --csv 轨迹.csv
"""

# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import os
import sys
import json
import math
import argparse

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import realio
from kalman_sim_2D import KalmanFilter2D, KalmanFilterCA

ROOT = paths.ROOT
plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["mathtext.fontset"] = "dejavusans"
plt.rcParams["axes.formatter.use_mathtext"] = False

ACC_GRID = np.logspace(math.log10(0.005), math.log10(5.0), 15)
JERK_GRID = np.logspace(math.log10(0.0005), math.log10(0.1), 15)
ACC_FALLBACK = 0.158
JERK_FALLBACK = 0.002


def run_pair(groups, sigma_r, sigma_th, acc=ACC_FALLBACK, jerk=JERK_FALLBACK,
             dt=2.5, model="cv"):
    """对每条船跑一遍滤波（按断档分段、每段重启），汇总 NIS / 白性 / RMS"""
    nis, rows = [], []
    for oid, seq in groups.items():
        est, tr, stats = [], [], []
        for seg in realio.split_segments(seq):
            if len(seg) < 6:
                continue
            if model == "cv":
                kf = KalmanFilter2D(dt=dt, R_std=sigma_r, theta_std_deg=sigma_th, theta_w=acc)
            else:
                kf = KalmanFilterCA(dt=dt, R_std=sigma_r, theta_std_deg=sigma_th,
                                    sigma_jerk=jerk)
            for k, az, r, tx, ty in seg:
                est.append(kf.update(r, az))
                tr.append((tx, ty) if tx is not None and ty is not None else (None, None))
            stats.append(realio.nis_stats(kf, skip=2))
        if not stats:
            continue
        w = np.array([s["n"] for s in stats], dtype=float)
        agg = {}
        for key in ("nis", "rho1_r", "rho1_a", "ratio_r", "ratio_a"):
            v = np.array([s[key] for s in stats], dtype=float)
            ok = ~np.isnan(v)
            agg[key] = float(np.sum(v[ok] * w[ok]) / np.sum(w[ok])) if ok.any() else float("nan")
        agg["n"] = int(w.sum())
        rms = float("nan")
        if all(t[0] is not None for t in tr[5:]):
            d = [(est[i][0] - tr[i][0], est[i][1] - tr[i][1]) for i in range(5, len(est))]
            rms = float(np.sqrt(np.mean([x * x + y * y for x, y in d])))
        agg.update({"obj": oid, "rms": rms, "est": est, "truth": tr})
        rows.append(agg)
        nis.append(agg["nis"])
    return rows


def score(rows):
    """打分：NIS 贴 2，残差要白（|ρ1|>0.25 罚）"""
    if not rows:
        return float("inf"), 0.0, 0.0
    nis = float(np.mean([r["nis"] for r in rows]))
    r1 = float(np.nanmax([abs(r["rho1_r"]) for r in rows] +
                         [abs(r["rho1_a"]) for r in rows]))
    return abs(nis - 2.0) + 3.0 * max(0.0, r1 - 0.25), nis, r1


def scan(groups, sigma_r, sigma_th, grid, model):
    out = []
    for q in grid:
        rows = run_pair(groups, sigma_r, sigma_th, acc=q, jerk=q, model=model)
        s, nis, r1 = score(rows)
        rms = float(np.nanmean([r["rms"] for r in rows]))
        out.append({"q": float(q), "score": s, "nis": nis, "rho1": r1, "rms": rms})
    return out


def pick(plot, grid, fallback):
    best = min(plot, key=lambda d: d["score"])
    at_edge = (best["q"] <= grid[0] * 1.02) or (best["q"] >= grid[-1] * 0.98)
    used = fallback if at_edge else best["q"]
    return best, at_edge, used


def draw(plot, ax, title, unit, edge_note, used):
    q = [p["q"] for p in plot]
    ax.semilogx(q, [p["nis"] for p in plot], "o-", color="#2f7bbf", ms=3, label="NIS mean")
    ax.axhline(2.0, color="#999999", ls="--", lw=1)
    ax.set_xlabel(f"{unit}"); ax.set_ylabel("NIS 均值（理论 2）")
    ax2 = ax.twinx()
    ax2.semilogx(q, [p["rho1"] for p in plot], "s-", color="#c0504d", ms=3,
                 label="max |rho1|")
    ax2.axhline(0.25, color="#c0504d", ls=":", lw=1)
    ax2.set_ylabel("新息最大 |rho1|（白 <0.25）")
    ax.axvline(used, color="#4f8a4f", ls="-.", lw=1.2)
    ax.set_title(f"{title}\n{edge_note}；落地 = {used:g} {unit}", fontsize=10)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--csv", help="真实轨迹表（一圈一条量测）")
    p.add_argument("--dt", type=float, default=2.5, help="一圈几秒")
    p.add_argument("--out-dir", default=os.path.join(ROOT, "doc", "res", "rq_real"))
    p.add_argument("--json", default=paths.TUNE_JSON_REAL)
    p.add_argument("--min-range", type=float, default=800.0,
                   help="近距屏蔽：R 小于该值的量测不参与标定（方位剧变，模型本来就不适配）")
    args = p.parse_args()

    path = args.csv
    if not path:
        print("需要 --csv 轨迹表（一圈一条融合量测）")
        return 1
    os.makedirs(args.out_dir, exist_ok=True)

    recs = realio.load_track(path, args.dt)
    if not recs:
        print(f"读不到有效记录：{path}（需要列 k/az/r）")
        return 1
    groups = realio.group_by_obj(recs)
    if args.min_range > 0:
        drop, kept = 0, {}
        for oid, seq in groups.items():
            keep = [s for s in seq if s[2] >= args.min_range]
            drop += len(seq) - len(keep)
            if len(keep) >= 8:
                kept[oid] = keep
        groups = kept
        print(f"[近距屏蔽] R < {args.min_range:.0f} m 剔除 {drop} 条"
              f"（近距方位剧变，CV/CA 都不适配，留着会把 NIS 拉爆）")
    print("=" * 70)
    print(f"读入 {len(recs)} 条量测，{len(groups)} 个目标：")
    for oid, seq in groups.items():
        rr = [s[2] for s in seq]
        print(f"  目标 {oid}: {len(seq)} 圈，距离 {min(rr):.0f}~{max(rr):.0f} m，"
              f"方位 {min(s[1] for s in seq):.0f}~{max(s[1] for s in seq):.0f} deg")

    # ---- 第 1 步：无真值标定 R ----
    print("=" * 70)
    print("第 1 步：用趋势残差标定 R（不需要真值）")
    nz = realio.noise_from_tracks(groups)
    print(f"  sigma_r        = {nz['sigma_r']:.3f} m")
    print(f"  sigma_theta    = {nz['sigma_theta_deg']:.3f} deg")
    print(f"  bias_r         = {nz['bias_r']:+.3f} m   bias_theta = {nz['bias_theta_deg']:.3f} deg")
    for oid, d in nz["per_obj"].items():
        print(f"   目标 {oid}: n={d['n']:3d}  sigma_r={d['sigma_r']:.2f} m  "
              f"sigma_th={d['sigma_theta_deg']:.2f} deg  R中位={d['R_med']:.0f} m")
    for lo, hi, n, s in nz.get("bins", []):
        print(f"   距离 {lo:5.0f}-{hi:6.0f} m  n={n:5d}  sigma_r={s:.2f} m")

    sigma_r = max(nz["sigma_r"], 1.0)
    sigma_th = max(nz["sigma_theta_deg"], 0.05)

    # ---- 第 2 步：CV 的 Q ----
    print("=" * 70)
    print("第 2 步：扫 CV 的 acc_std（判 NIS 一致性 + 残差白性）")
    pv = scan(groups, sigma_r, sigma_th, ACC_GRID, "cv")
    best_cv, edge_cv, acc_used = pick(pv, ACC_GRID, ACC_FALLBACK)
    for d in pv:
        print(f"   acc_std={d['q']:7.4f}  NIS={d['nis']:5.2f}  |rho1|max={d['rho1']:5.2f}  "
              f"score={d['score']:5.2f}  RMS={d['rms']:.1f}" if not math.isnan(d["rms"])
              else f"   acc_std={d['q']:7.4f}  NIS={d['nis']:5.2f}  |rho1|max={d['rho1']:5.2f}  "
                   f"score={d['score']:5.2f}")
    print(f"  推荐 acc_std = {best_cv['q']:.4f}"
          + ("  ⚠ 贴扫描边界 → 回退经验值 %.3f" % ACC_FALLBACK if edge_cv else ""))

    # ---- 第 3 步：CA 的 Q ----
    print("=" * 70)
    print("第 3 步：扫 CA 的 jerk_std")
    pa = scan(groups, sigma_r, sigma_th, JERK_GRID, "ca")
    best_ca, edge_ca, jerk_used = pick(pa, JERK_GRID, JERK_FALLBACK)
    for d in pa:
        print(f"   jerk_std={d['q']:7.4f}  NIS={d['nis']:5.2f}  |rho1|max={d['rho1']:5.2f}  "
              f"score={d['score']:5.2f}")
    print(f"  推荐 jerk_std = {best_ca['q']:.4f}"
          + ("  ⚠ 贴扫描边界 → 回退经验值 %.3f" % JERK_FALLBACK if edge_ca else ""))

    # ---- 图 ----
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    draw(pv, ax, "CV：NIS 与 acc_std", "m/s^2",
         "贴边界说明这批数据没给出 Q 的信息" if edge_cv else "推荐值落在区间内", acc_used)
    fig.tight_layout(); fig.savefig(os.path.join(args.out_dir, "fig_rq_cv.png"), dpi=150)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    draw(pa, ax, "CA：NIS 与 jerk_std", "m/s^3",
         "贴边界说明这批数据没给出 Q 的信息" if edge_ca else "推荐值落在区间内", jerk_used)
    fig.tight_layout(); fig.savefig(os.path.join(args.out_dir, "fig_rq_ca.png"), dpi=150)
    plt.close(fig)

    # ---- 落地 ----
    print("=" * 70)
    print("落地参数（真实数据口径，可直接抄进代码）")
    print(f"  sigma_r     = {sigma_r:.3f} m")
    print(f"  sigma_theta = {sigma_th:.3f} deg")
    print(f"  CV  acc_std  = {acc_used:.4f} m/s^2" +
          ("   # 扫描值贴边界，已回退" if edge_cv else ""))
    print(f"  CA  jerk_std = {jerk_used:.4f} m/s^3" +
          ("   # 扫描值贴边界，已回退" if edge_ca else ""))
    res = {"sigma_r": sigma_r, "sigma_theta_deg": sigma_th,
           "acc_std": float(acc_used), "jerk_std": float(jerk_used),
           "acc_scan": best_cv["q"], "acc_edge": bool(edge_cv),
           "jerk_scan": best_ca["q"], "jerk_edge": bool(edge_ca),
           "source": "real", "csv": os.path.abspath(path),
           "dt": args.dt, "n_rec": len(recs), "n_obj": len(groups),
           "bias_r": nz["bias_r"], "bias_theta_deg": nz["bias_theta_deg"]}
    with open(args.json, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=2)
    print(f"  已写入 {args.json}")

    # ---- 复核 ----
    print("=" * 70)
    print("复核：用落地参数逐目标跑一遍")
    for model, q in (("CV", acc_used), ("CA", jerk_used)):
        rows = run_pair(groups, sigma_r, sigma_th, acc=q, jerk=q,
                        dt=args.dt, model="cv" if model == "CV" else "ca")
        for r in rows:
            rms = "—" if math.isnan(r["rms"]) else f"{r['rms']:.2f} m"
            print(f"  {model} 目标 {r['obj']}: n={r['n']:3d} NIS={r['nis']:.2f} "
                  f"|rho1|={max(abs(r['rho1_r']), abs(r['rho1_a'])):.2f} "
                  f"ratio_r={r['ratio_r']:.2f} RMS={rms}")
        nis = float(np.mean([r["nis"] for r in rows]))
        flag = "✓ 适配" if abs(nis - 2.0) < 0.4 else "✗ 失配（NIS 明显偏离 2）"
        print(f"  {model} 汇总：NIS={nis:.2f}  {flag}")
    print(f"  图：{os.path.join(args.out_dir, 'fig_rq_cv.png')}")
    print(f"      {os.path.join(args.out_dir, 'fig_rq_ca.png')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
