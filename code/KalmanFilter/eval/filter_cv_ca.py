"""CV / CA 复核：同一份轨迹表，两种模型各跑一遍，按 NIS 判谁吃得下

仿真链路和真实链路共用这一个脚本，输入都是回放产出的航迹表（online_tracks.csv）：
  仿真：python code\\KalmanFilter\\filter_cv_ca.py --csv doc/res/sim_data/sim_tracks.csv --sigma-json tune_result.json
  真实：python code\\KalmanFilter\\filter_cv_ca.py --csv 轨迹.csv --sigma-json tune_result_real.json
没有真值也能判模型（NIS 只用新息与预测协方差，不需要真值）。
"""

# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import os
import sys
import csv
import math
import argparse

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import realio
from kalman_sim_2D import KalmanFilter2D, KalmanFilterCA, ACC_STD_CV, JERK_STD_CA, KN

ROOT = paths.ROOT
plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False
C_CV, C_CA, C_TR = "#1f77b4", "#c0504d", "#333333"


def run_model(seq, sigma_r, sigma_th, dt, model, bias=None):
    """按断档分段跑（每段重启滤波器），再把新息统计按段加权合并

    bias=(b_r_m, b_a_deg)：把量测里的系统偏差并入 R（R_eff = sigma^2 + b^2），
    融合后的量测中心与船体几何中心有固定偏移，不补这一项 NIS 会虚高。
    """
    if bias:
        sigma_r = math.hypot(sigma_r, bias[0])
        sigma_th = math.hypot(sigma_th, bias[1])
    est, meas, truth, ks, stats, nu = [], [], [], [], [], []
    for seg in realio.split_segments(seq):
        if len(seg) < 6:
            continue
        if model == "cv":
            kf = KalmanFilter2D(dt=dt, R_std=sigma_r, theta_std_deg=sigma_th,
                                theta_w=ACC_STD_CV)
        else:
            kf = KalmanFilterCA(dt=dt, R_std=sigma_r, theta_std_deg=sigma_th,
                                sigma_jerk=JERK_STD_CA)
        for k, az, r, tx, ty in seg:
            e = kf.update(r, az)
            est.append(e); meas.append(realio.xy_of(az, r)); ks.append(k)
            truth.append((tx, ty) if tx is not None and ty is not None else (None, None))
        stats.append(realio.nis_stats(kf, skip=2))
        nu.extend([v.tolist() for v, _s in kf.rec[2:]])
    agg = {"nis": float("nan"), "rho1_r": 0.0, "rho1_a": 0.0,
           "ratio_r": float("nan"), "ratio_a": float("nan"), "n": 0,
           "bias_r": 0.0, "bias_a": 0.0}
    if stats:
        w = np.array([s["n"] for s in stats], dtype=float)
        agg["n"] = int(w.sum())
        for key in ("nis", "rho1_r", "rho1_a", "ratio_r", "ratio_a"):
            v = np.array([s[key] for s in stats], dtype=float)
            ok = ~np.isnan(v)
            agg[key] = float(np.sum(v[ok] * w[ok]) / np.sum(w[ok])) if ok.any() else float("nan")
    if nu:
        m = np.mean(np.array(nu), axis=0)
        agg["bias_r"] = float(m[0])                       # m
        agg["bias_a"] = float(math.degrees(m[1]))         # deg
    return dict(agg, est=np.array(est), meas=np.array(meas), truth=truth, k=np.array(ks))


def rms_of(est, truth, skip=5):
    if any(t[0] is None for t in truth[skip:]):
        return float("nan")
    d = np.array([[est[i][0] - truth[i][0], est[i][1] - truth[i][1]]
                  for i in range(skip, len(est))])
    return float(np.sqrt(np.mean(np.sum(d ** 2, axis=1))))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--csv", help="轨迹表（一圈一条融合量测）")
    p.add_argument("--dt", type=float, default=2.5)
    p.add_argument("--sigma-json", default="tune_result_real.json",
                   help="R 来源：仿真用 tune_result.json，真实用 tune_result_real.json")
    p.add_argument("--sigma-r", type=float, default=None, help="手动指定，优先于 --sigma-json")
    p.add_argument("--sigma-th", type=float, default=None)
    p.add_argument("--out-dir", default=os.path.join(ROOT, "doc", "res", "filter_out"))
    p.add_argument("--min-range", type=float, default=800.0,
                   help="近距屏蔽：R 小于该值的量测不参与（方位剧变）")
    p.add_argument("--bias-comp", action="store_true",
                   help="把量测的系统偏差并入 R（R_eff^2 = sigma^2 + bias^2），融合后建议开")
    args = p.parse_args()

    path = args.csv
    if not path:
        print("需要 --csv 轨迹表（一圈一条融合量测）")
        return 1
    os.makedirs(args.out_dir, exist_ok=True)

    sig_r, sig_th = args.sigma_r, args.sigma_th
    if sig_r is None or sig_th is None:
        js = args.sigma_json
        if not os.path.isabs(js):
            js = os.path.join(paths.CONFIG, js)
        if os.path.exists(js):
            import json
            with open(js, encoding="utf-8") as fh:
                d = json.load(fh)
            # 两种"标定结果"格式都认：仿真口径是嵌套 R{sigma_r_m,...}，真实口径是平铺 sigma_r
            if "sigma_r" in d:
                sr0, st0 = d["sigma_r"], d["sigma_theta_deg"]
            else:
                sr0, st0 = d["R"]["sigma_r_m"], d["R"]["sigma_theta_deg"]
            sig_r = sig_r or sr0
            sig_th = sig_th or st0
            print(f"[R 来源] {os.path.basename(js)}: sigma_r={sig_r:.3f} m, "
                  f"sigma_theta={sig_th:.3f} deg")
        else:
            print("[R 来源] 无 tune_result_real.json，先跑 real_calib.py；本步用内置默认")
            from kalman_sim_2D import SIGMA_R, SIGMA_THETA
            sig_r = sig_r or SIGMA_R
            sig_th = sig_th or SIGMA_THETA

    recs = realio.load_track(path, args.dt)
    if not recs:
        print(f"读不到有效记录：{path}（需要列 k/az/r）")
        return 1
    groups = {}
    n_drop = 0
    for oid, seq in realio.group_by_obj(recs).items():
        keep = [s for s in seq if s[2] >= args.min_range]
        n_drop += len(seq) - len(keep)
        if len(keep) >= 6:
            groups[oid] = keep
    if n_drop:
        print(f"[近距屏蔽] R < {args.min_range:.0f} m 剔除 {n_drop} 条")

    print("=" * 72)
    print(f"读入 {len(recs)} 条量测，{len(groups)} 个目标；R: sigma_r={sig_r:.3f} m, "
          f"sigma_theta={sig_th:.3f} deg")
    res = {}
    for oid, seq in groups.items():
        if len(seq) < 8:
            continue
        res[oid] = {}
        for model in ("cv", "ca"):
            rf = run_model(seq, sig_r, sig_th, args.dt, model)
            if args.bias_comp:
                rf = run_model(seq, sig_r, sig_th, args.dt, model,
                               bias=(rf["bias_r"], rf["bias_a"]))
            rf["rms"] = rms_of(rf["est"], rf["truth"])
            res[oid][model] = rf

    print("=" * 72)
    print("每目标结果（NIS 理论值 2；|rho1|<0.25 视为白；ratio≈1 表示 R 吸收正确）")
    print(f"{'目标':>4}  {'模型':>4}  {'n':>4}  {'NIS':>5}  {'|rho1|':>6}  "
          f"{'ratio_r':>7}  {'RMS':>9}  {'末速kn':>7}")
    for oid in sorted(res):
        for model in ("cv", "ca"):
            d = res[oid][model]
            spd = math.hypot(d["est"][-1, 2], d["est"][-1, 3]) / KN
            rms = "—" if math.isnan(d["rms"]) else f"{d['rms']:.2f}"
            print(f"{oid:>4}  {model.upper():>4}  {d['n']:>4}  {d['nis']:>5.2f}  "
                  f"{max(abs(d['rho1_r']), abs(d['rho1_a'])):>6.2f}  "
                  f"{d['ratio_r']:>7.2f}  {rms:>9}  {spd:>7.2f}")

    print("=" * 72)
    print("模型判决（NIS 贴 2 且新息白 → 适配）")
    # obj_id < 0 是融合后没能对应上目标的那一串（虚警/碎片），只作观察，不进判决
    judge = [o for o in sorted(res) if o >= 0] or sorted(res)
    if any(o < 0 for o in res) and any(o >= 0 for o in res):
        n_neg = sum(res[o]["cv"]["n"] for o in res if o < 0)
        print(f"  未关联组 obj_id<0：n={n_neg} 条，属虚警/碎片，只观察不进判决")
    verdict = {}
    for model in ("cv", "ca"):
        vals = [res[o][model]["nis"] for o in judge]
        nis = float(np.mean(vals)) if vals else float("nan")
        white = all(max(abs(res[o][model]["rho1_r"]), abs(res[o][model]["rho1_a"])) < 0.25
                    for o in judge)
        verdict[model] = (abs(nis - 2.0) < 0.4) and white
        print(f"  {model.upper()}: NIS 均值 {nis:.2f}，"
              f"最差 |rho1| {max(max(abs(res[o][model]['rho1_r']), abs(res[o][model]['rho1_a'])) for o in judge):.2f}"
              f" → {'适配' if verdict[model] else '失配'}")
    if verdict["cv"] and verdict["ca"]:
        print("  两个模型都吃得下这批数据 → 按最小阶数取 CV（状态少、数值更稳）")
    elif verdict["ca"]:
        print("  只有 CA 通过 → 取 CA（这批数据里有加速/机动，CV 吃不下）")
    elif verdict["cv"]:
        print("  只有 CV 通过 → 取 CV（CA 多出的两个状态没有数据支撑，反而放大噪声）")
    else:
        print("  两个都失配 → 先查 R（噪声估计）与圈间一致性，不要急着换模型")

    # ---- 指标落盘（复习用） ----
    ids = sorted(res)
    mpath = os.path.join(args.out_dir, "metrics.csv")
    with open(mpath, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["obj", "model", "n", "nis", "rho1", "ratio_r", "rms", "kn_last"])
        for oid in ids:
            for model in ("cv", "ca"):
                d = res[oid][model]
                spd = math.hypot(d["est"][-1, 2], d["est"][-1, 3]) / KN
                w.writerow([oid, model, d["n"], round(d["nis"], 3),
                            round(max(abs(d["rho1_r"]), abs(d["rho1_a"]), ), 3),
                            round(d["ratio_r"], 3),
                            "" if math.isnan(d["rms"]) else round(d["rms"], 2),
                            round(spd, 2)])

    # ---- 图 1：量测 + 两条航迹 + 真值 ----
    fig, ax = plt.subplots(figsize=(7.8, 6.2))
    for oid in sorted(res):
        m = res[oid]["cv"]["meas"]
        ax.plot(m[:, 0], m[:, 1], ".", ms=3, color="#999999", alpha=0.6,
                label="量测" if oid == sorted(res)[0] else None)
        for model, c in (("cv", C_CV), ("ca", C_CA)):
            e = res[oid][model]["est"]
            ax.plot(e[:, 0], e[:, 1], "-", lw=1.5, color=c,
                    label=model.upper() if oid == sorted(res)[0] else None)
        tr = np.array([t for t in res[oid]["cv"]["truth"] if t[0] is not None])
        if len(tr):
            ax.plot(tr[:, 0], tr[:, 1], "k--", lw=0.9, alpha=0.6,
                    label="真值" if oid == sorted(res)[0] else None)
    ax.plot(0, 0, "^", ms=11, color="#7f7f7f")
    ax.set_xlabel("x / m"); ax.set_ylabel("y / m")
    ax.set_title("真实轨迹：量测点、CV 航迹、CA 航迹（有真值列时叠虚线）")
    ax.grid(alpha=0.3); ax.legend(fontsize=9)
    f1 = os.path.join(args.out_dir, "fig_real_traj.png")
    fig.tight_layout(); fig.savefig(f1, dpi=150); plt.close(fig)

    # ---- 图 2：每目标 NIS 柱状 ----
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    w = 0.36
    x = np.arange(len(ids))
    ax.bar(x - w / 2, [res[o]["cv"]["nis"] for o in ids], w, color=C_CV, label="CV")
    ax.bar(x + w / 2, [res[o]["ca"]["nis"] for o in ids], w, color=C_CA, label="CA")
    ax.axhline(2.0, color="#4f8a4f", ls="--", lw=1.2)
    ax.set_xticks(x); ax.set_xticklabels([f"目标{o}" for o in ids])
    ax.set_ylabel("NIS 均值（理论 2）")
    ax.set_title("每目标 NIS：贴 2 说明模型与噪声假设都对得上")
    ax.legend(); ax.grid(axis="y", alpha=0.3)
    f2 = os.path.join(args.out_dir, "fig_real_nis.png")
    fig.tight_layout(); fig.savefig(f2, dpi=150); plt.close(fig)

    # ---- 图 3：航速（CV/CA vs 真值） ----
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    for oid in ids:
        for model, c in (("cv", C_CV), ("ca", C_CA)):
            e = res[oid][model]["est"]
            spd = np.hypot(e[:, 2], e[:, 3]) / KN
            ax.plot(res[oid][model]["k"], spd, "-", lw=1.3, color=c, alpha=0.85)
        tr = res[oid]["cv"]["truth"]
        if all(t[0] is not None for t in tr):
            p = np.array(tr)
            v = np.gradient(p, args.dt, axis=0)
            ax.plot(res[oid]["cv"]["k"], np.hypot(v[:, 0], v[:, 1]) / KN,
                    "k--", lw=0.8, alpha=0.5)
    ax.set_xlabel("圈号 k"); ax.set_ylabel("航速 / kn")
    ax.set_title("航速收敛（蓝 CV / 红 CA / 黑虚线真值）")
    ax.grid(alpha=0.3)
    f3 = os.path.join(args.out_dir, "fig_real_speed.png")
    fig.tight_layout(); fig.savefig(f3, dpi=150); plt.close(fig)

    print(f"输出：{f1}\n      {f2}\n      {f3}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
