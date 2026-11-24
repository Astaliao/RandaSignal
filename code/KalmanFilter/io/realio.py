"""真实数据读入与统计：把"一圈一条量测"的轨迹表读进来，供标定与模型复核用

两种输入：
  1) 轨迹表（主角）：一圈一条量测。必需列 k/t、az、r；
     可选 obj_id（多目标区分）、truth_x/truth_y（有真值才算 RMS）
  2) 点迹表（run_real 用的那种）：同一目标一圈可能多条切片，
     plots_to_tracks() 按 obj_id 分组求中心，换成轨迹表

所有统计都不依赖真值：噪声用"趋势拟合后的残差"估，模型是否吃得下数据用 NIS 判。
"""

# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import csv
import math
import os

import numpy as np

T_COLS = ("k", "frame", "sweep", "scan", "圈", "圈号", "帧")
AZ_COLS = ("az_m", "az", "az_deg", "bearing", "brg", "angle", "方位", "方位角", "角度")
R_COLS = ("r_m", "r", "range", "range_m", "dist", "distance", "距离", "斜距")
OBJ_COLS = ("obj_id", "tid", "truth", "truth_id", "id", "trk", "track", "track_id",
            "目标", "目标号", "航迹号")
STATUS_COLS = ("status", "state", "状态")
SKIP_STATUS = ("deleted", "tentative", "coasting", "删除", "试探", "外推")
TX_COLS = ("truth_x", "x_true", "tx", "真值x")
TY_COLS = ("truth_y", "y_true", "ty", "真值y")


def _pick(row, names):
    low = {(k or "").strip().lower(): v for k, v in row.items()}
    for n in names:
        if n.lower() in low and str(low[n.lower()]).strip() != "":
            return str(low[n.lower()]).strip()
    return None


def load_track(path, dt=2.5):
    """读轨迹表 → [(k, az_deg, r_m, obj, tx, ty)]，obj 缺省为 0"""
    recs = []
    t0 = None
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            ks = _pick(row, T_COLS)
            az = _pick(row, AZ_COLS)
            r = _pick(row, R_COLS)
            if az is None or r is None:
                continue
            if ks is not None:
                k = int(round(float(ks)))
            else:
                t = float(_pick(row, ("t", "t_s", "time", "时间", "时刻", "秒")))
                if t0 is None:
                    t0 = t
                k = int(round((t - t0) / dt))
            obj = _pick(row, OBJ_COLS)
            oid = int(float(obj)) if obj is not None else 0
            st = _pick(row, STATUS_COLS)
            if st is not None and st.lower() in SKIP_STATUS:
                continue          # 试探/外推/已删的圈没有真实量测，喂进去会把 NIS 拉爆
            tx, ty = _pick(row, TX_COLS), _pick(row, TY_COLS)
            recs.append((k, float(az), float(r), oid,
                         float(tx) if tx is not None else None,
                         float(ty) if ty is not None else None))
    return recs


def group_by_obj(recs):
    g = {}
    for k, az, r, oid, tx, ty in recs:
        g.setdefault(oid, []).append((k, az, r, tx, ty))
    for oid in g:
        g[oid].sort(key=lambda x: x[0])
    return g


def xy_of(az, r):
    th = math.radians(az)
    return r * math.cos(th), r * math.sin(th)


def _robust_std(v):
    v = np.asarray(v, dtype=float)
    if v.size < 5:
        return float("nan"), 0.0
    med = np.median(v)
    mad = np.median(np.abs(v - med))
    return float(1.4826 * mad), float(med)


def noise_from_tracks(groups, deg=2):
    """无真值估 σ_R / σ_θ：对每条船的位置序列做趋势拟合，取残差的稳健尺度

    残差按径向/切向分解：径向分量 ≈ 测距噪声，切向分量 = R·σ_θ。
    比"相邻帧差分"稳，因为差分只用到两帧、对机动过敏。
    """
    rad_all, tan_ratio, per_obj = [], [], {}
    for oid, seq in groups.items():
        ks = np.array([s[0] for s in seq], dtype=float)
        xs, ys = [], []
        for s in seq:
            x, y = xy_of(s[1], s[2])
            xs.append(x); ys.append(y)
        xs, ys = np.array(xs), np.array(ys)
        if len(ks) < 8:
            continue
        cx = np.polyfit(ks, xs, deg)
        cy = np.polyfit(ks, ys, deg)
        px, py = np.polyval(cx, ks), np.polyval(cy, ks)
        rr = np.hypot(px, py)
        ux, uy = px / rr, py / rr
        dx, dy = xs - px, ys - py
        rad = dx * ux + dy * uy
        tan = -dx * uy + dy * ux
        rad_all += list(rad)
        tan_ratio += list(tan / np.maximum(rr, 1.0))
        sr, b_r = _robust_std(rad)
        sth, _ = _robust_std(tan_ratio)
        per_obj[oid] = {"n": len(ks), "sigma_r": sr, "sigma_theta_deg": math.degrees(sth),
                        "bias_r": b_r, "R_med": float(np.median(rr))}
    sr, b_r = _robust_std(rad_all)
    sth, _ = _robust_std(tan_ratio)
    out = {"sigma_r": abs(sr), "sigma_theta_deg": abs(math.degrees(sth)),
           "bias_r": b_r, "bias_theta_deg": abs(math.degrees(_robust_std(tan_ratio)[1])),
           "per_obj": per_obj}
    # 分档：只报，不参与判决
    bins = [(0, 1000), (1000, 2000), (2000, 4000), (4000, 1e9)]
    out["bins"] = []
    for lo, hi in bins:
        seg = [v for v, s in zip(rad_all, _rad_ranges(groups))
               if lo <= s < hi]
        if len(seg) > 30:
            out["bins"].append((lo, hi, len(seg), abs(_robust_std(seg)[0])))
    return out


def _rad_ranges(groups):
    out = []
    for oid, seq in groups.items():
        for s in seq:
            out.append(s[2])
    return out


def split_segments(seq, max_gap=1):
    """按圈号断档切段：断档说明目标丢了/被屏蔽，滤波器应重启而不是硬接"""
    segs, cur = [], []
    for s in seq:
        if cur and s[0] - cur[-1][0] > max_gap:
            segs.append(cur)
            cur = []
        cur.append(s)
    if cur:
        segs.append(cur)
    return segs


def nis_stats(kf, skip=0):
    """从滤波器的 rec（新息 ν、新息协方差 S）算 NIS 与白性

    NIS 均值理论值 = 量测维数（2）；|ρ1|<0.25 视为白；
    ratio = mean(ν²)/mean(S) 用于反演"实际噪声 / 假设噪声"，≈1 说明 R 吸收正确。
    skip 用于丢掉初始化的前几帧（第一帧是量测初始化，没有新息；第二帧协方差还很大）。
    """
    rec = kf.rec[skip:]
    if not rec:
        return {"nis": float("nan"), "rho1_r": float("nan"),
                "rho1_a": float("nan"), "ratio_r": float("nan"),
                "ratio_a": float("nan"), "n": 0}
    d2, nu_r, nu_a, s_r, s_a = [], [], [], [], []
    for y, S in rec:
        nu = np.array([float(y[0]), float(y[1])])
        S = np.asarray(S, dtype=float)
        d2.append(float(nu @ np.linalg.solve(S, nu)))
        nu_r.append(abs(float(nu[0]))); s_r.append(math.sqrt(max(S[0, 0], 1e-12)))
        nu_a.append(abs(float(nu[1]))); s_a.append(math.sqrt(max(S[1, 1], 1e-12)))
    n = len(d2)
    m = float(np.mean(d2))
    r1r = float(np.corrcoef(d2[:-1], d2[1:])[0, 1]) if n > 3 else float("nan")
    r1a = float(np.corrcoef(nu_a[:-1], nu_a[1:])[0, 1]) if n > 3 else float("nan")
    rr = float(np.mean(np.square(nu_r)) / max(np.mean(np.square(s_r)), 1e-12))
    ra = float(np.mean(np.square(nu_a)) / max(np.mean(np.square(s_a)), 1e-12))
    return {"nis": m, "rho1_r": r1r, "rho1_a": r1a,
            "ratio_r": rr, "ratio_a": ra, "n": n}


def plots_to_tracks(plots_path, out_path, dt=2.5, truth=None):
    """点迹表 → 轨迹表：同圈同目标的多条切片按位置均值合成一条中心量测

    这是"上游没做跨方位融合"时的兜底；上游已经融合好的数据不需要这一步。
    点迹表只有时间列时按 dt 换算成圈号（否则一圈会被拆成很多"圈"）。
    """
    acc = {}
    t0 = None
    with open(plots_path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            ks = _pick(row, T_COLS)
            az = _pick(row, AZ_COLS)
            r = _pick(row, R_COLS)
            obj = _pick(row, OBJ_COLS)
            if az is None or r is None or obj is None:
                continue
            if ks is not None:
                k = int(round(float(ks)))
            else:
                t = float(_pick(row, ("t", "t_s", "time", "时间", "时刻", "秒")))
                if t0 is None:
                    t0 = t
                k = int(round((t - t0) / dt))
            acc.setdefault((k, int(float(obj))), []).append(xy_of(float(az), float(r)))
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
    with open(out_path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["k", "az_deg", "range_m", "obj_id", "truth_x", "truth_y"])
        for (k, oid), pts in sorted(acc.items()):
            x = sum(p[0] for p in pts) / len(pts)
            y = sum(p[1] for p in pts) / len(pts)
            tx = ty = ""
            if truth is not None and k < truth.shape[0] and oid < truth.shape[1]:
                tx, ty = round(float(truth[k, oid, 0]), 2), round(float(truth[k, oid, 1]), 2)
            w.writerow([k, round(math.degrees(math.atan2(y, x)), 4),
                        round(math.hypot(x, y), 3), oid, tx, ty])
    return out_path
