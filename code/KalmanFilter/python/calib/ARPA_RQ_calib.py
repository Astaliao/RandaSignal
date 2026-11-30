# -*- coding: utf-8 -*-
"""
雷达卡尔曼滤波 R / Q 标定工具（可直接接真实数据，与技术方案完全对齐）

用法 1（内置仿真，零数据即可跑完整演示）：
    python ARPA_RQ_calib.py --demo
    → 自动模拟 R 标定多点位 + 按模型配对应场景调 Q → 自动完成全流程

用法 2（拿到别人的数据后，离线标定）：
    python ARPA_RQ_calib.py --csv radar_dynamic.csv --static-csv radar_static.csv
    python ARPA_RQ_calib.py --csv radar_dynamic.csv --model ca      # 只调 CA
    python ARPA_RQ_calib.py --csv radar_dynamic.csv --model both    # CV、CA 各调一遍

模型与要调的 Q 标量：
    cv  匀速     状态 [x,y,vx,vy]           Q 标量 acc_std   (m/s^2)
    ca  匀加速   状态 [x,y,vx,vy,ax,ay]     Q 标量 jerk_std  (m/s^3)

    CSV 必需列 : t, R_meas, theta_meas_deg
    CSV 可选列 : true_x, true_y（有真值才算 RMS / bias）, snr（有 SNR 才能分档）
    角度约定   : theta 必须是数学坐标（x 轴逆时针）；
                 若别人给的是方位角（北顺时针），先做 theta = 90 - az 换算。

输出：
    终端 4 步报告（R 标定 + R 校验 + Q 粗扫/精扫 + 落地参数）
    tune_result.json（落地参数，直接抄进代码）
    matplotlib 诊断图（航迹对比 + NIS/白性扫描）
"""

# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import argparse
import csv
import json
import math
import os

import numpy as np

# 项目根目录：<root>\code\KalmanFilter\本文件，往上三级
_ROOT = paths.ROOT


# ============================================================
# 0、数据读取
# ============================================================
_ALIAS = {
    "t": ["t", "t_s", "time", "ts", "timestamp"],
    "R_meas": ["R_meas", "range", "r", "dist"],
    "theta_meas_deg": ["theta_meas_deg", "theta", "azimuth", "az"],
    "true_x": ["true_x", "tx", "gt_x"],
    "true_y": ["true_y", "ty", "gt_y"],
    "snr": ["snr", "snr_db"],
}


def load_csv(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rd = csv.DictReader(f)
        fields = {c.strip(): c for c in (rd.fieldnames or [])}
    raw = {}
    for std, alts in _ALIAS.items():
        for a in alts:
            if a in fields:
                raw[std] = fields[a]
                break
    if "R_meas" not in raw or "theta_meas_deg" not in raw:
        raise ValueError("CSV 至少要有 R_meas 和 theta_meas_deg 两列")

    buf = {k: [] for k in raw}
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            for k, c in raw.items():
                v = row.get(c, "")
                buf[k].append(float(v) if v not in ("", None) else np.nan)

    out = {k: np.asarray(v, float) for k, v in buf.items()}
    if "t" not in out:
        out["t"] = np.arange(len(out["R_meas"])) * 1.0
    # 顺手补出直角坐标量测，画图和统计都要用
    th = np.deg2rad(out["theta_meas_deg"])
    out["x_meas"] = out["R_meas"] * np.cos(th)
    out["y_meas"] = out["R_meas"] * np.sin(th)
    return out


def sample_dt(data):
    t = data["t"]
    d = np.diff(t[np.isfinite(t)])
    return float(np.median(d)) if len(d) else 1.0


# ============================================================
# 1、静态标定 R（最靠得住的一步）
# ============================================================
def calibrate_R(R_meas, th_deg, truth=None, k_sigma=4.0, iters=6):
    """
    truth=None 视为固定目标，用测量自身的离散度；
    truth=(true_x, true_y) 时用 测量-真值，能同时抓出系统偏差。
    返回的是 sigma / bias，σ 后面要平方才进 R。
    """
    R_meas = np.asarray(R_meas, float)
    th = np.asarray(th_deg, float)

    if truth is not None:
        r_true = np.hypot(truth[0], truth[1])
        th_true = np.rad2deg(np.arctan2(truth[1], truth[0]))
        e_r = R_meas - r_true
        e_th = (th - th_true + 180.0) % 360.0 - 180.0
    else:
        e_r = R_meas - np.nanmedian(R_meas)
        e_th = (th - np.nanmedian(th) + 180.0) % 360.0 - 180.0

    keep = np.isfinite(e_r) & np.isfinite(e_th)
    for _ in range(iters):
        m_r, s_r = e_r[keep].mean(), e_r[keep].std()
        m_t, s_t = e_th[keep].mean(), e_th[keep].std()
        new = keep & (np.abs(e_r - m_r) <= k_sigma * s_r) & (np.abs(e_th - m_t) <= k_sigma * s_t)
        if new.sum() == keep.sum():
            break
        keep = new

    return {
        "sigma_r": float(e_r[keep].std()),
        "sigma_theta_deg": float(e_th[keep].std()),
        "bias_r": float(e_r[keep].mean()),
        "bias_theta_deg": float(e_th[keep].mean()),
        "n_used": int(keep.sum()),
        "n_drop": int(len(e_r) - keep.sum()),
        "residual_R": e_r[keep],
        "residual_theta_deg": e_th[keep],
    }


def calibrate_R_from_trend(data, win=25, deg=2):
    """
    真实数据往往没有真值列。运动目标的 R_meas 自身跨几千米，
    直接减中位数等于把航迹变化当噪声（σ 会估成上千米，R 过大→滤波器不敢吃量测）。
    全局多项式也不够：转弯/加速会让残差里留下几十米的结构性走势。

    这里用滑动窗口局部拟合：每个点的残差 = 该点减去"邻域其余点拟合的曲线"，
    窗口内曲率影响可忽略，残差基本就是量测噪声本身。
    """
    t = np.asarray(data["t"], float)
    R = np.asarray(data["R_meas"], float)
    th_rad = np.unwrap(np.deg2rad(np.asarray(data["theta_meas_deg"], float)))

    n = len(t)
    half = max(win // 2, deg + 2)
    res_r = np.full(n, np.nan)
    res_t = np.full(n, np.nan)
    for k in range(n):
        a, b = max(0, k - half), min(n, k + half + 1)
        idx = np.array([i for i in range(a, b) if i != k])
        if len(idx) < deg + 2:
            continue
        tt = t[idx]
        res_r[k] = R[k] - np.polyval(np.polyfit(tt, R[idx], deg), t[k])
        res_t[k] = th_rad[k] - np.polyval(np.polyfit(tt, th_rad[idx], deg), t[k])
    res_t = np.rad2deg(res_t)

    keep = np.isfinite(res_r) & np.isfinite(res_t)
    for _ in range(6):                       # 4 sigma 迭代剔除野值
        m_r, s_r = res_r[keep].mean(), res_r[keep].std()
        m_t, s_t = res_t[keep].mean(), res_t[keep].std()
        new = (keep & (np.abs(res_r - m_r) <= 4 * s_r)
               & (np.abs(res_t - m_t) <= 4 * s_t))
        if new.sum() == keep.sum():
            break
        keep = new

    return {
        "sigma_r": float(res_r[keep].std()),
        "sigma_theta_deg": float(res_t[keep].std()),
        "bias_r": float(res_r[keep].mean()),
        "bias_theta_deg": float(res_t[keep].mean()),
        "n_used": int(keep.sum()),
        "n_drop": int(len(res_r) - keep.sum()),
        "residual_R": res_r[keep],
        "residual_theta_deg": res_t[keep],
    }


def calibrate_R_multi(points, range_bins=(500, 1000, 2000, 5000)):
    """
    多点位批量标定（对齐文档 8 步流程）。

    points: list of dict，每个元素是一个角反射器点位：
        {
            "R_meas":          (N,) 测量距离 m
            "theta_meas_deg":  (N,) 测量角度 deg（数学坐标，x 轴逆时针）
            "x_truth_m":        真值 X（有则算 bias，无则跳过）
            "y_truth_m":        真值 Y
            "R_truth_m":        可选，直接给距离真值（和 x/y 二选一）
        }

    返回：dict，含总体 sigma / bias + 分档统计 + 自相关检验结果
    """
    all_e_r, all_e_th, all_R_truth = [], [], []
    for i, p in enumerate(points):
        truth = None
        if "x_truth_m" in p and "y_truth_m" in p:
            truth = (p["x_truth_m"], p["y_truth_m"])
        elif "R_truth_m" in p:
            truth = (p["R_truth_m"], 0.0)   # θ 方向只能靠 median，这里简化

        r = calibrate_R(p["R_meas"], p["theta_meas_deg"], truth)
        all_e_r.append(r["residual_R"])
        all_e_th.append(r["residual_theta_deg"])

        Rt = p.get("R_truth_m")
        if Rt is None and truth is not None:
            Rt = np.hypot(truth[0], truth[1])
        if Rt is not None:
            all_R_truth.append(np.full_like(r["residual_R"], Rt))

    e_r = np.concatenate(all_e_r)
    e_th = np.concatenate(all_e_th)
    Rt_all = np.concatenate(all_R_truth) if all_R_truth else None

    result = {
        "sigma_r": float(e_r.std()),
        "sigma_theta_deg": float(e_th.std()),
        "bias_r": float(e_r.mean()),
        "bias_theta_deg": float(e_th.mean()),
        "n_total": int(len(e_r)),
    }

    # —— 白噪声检验（残差必须去 bias，否则自相关不准）——
    er_white = e_r - e_r.mean()
    et_white = e_th - e_th.mean()
    result["acf"] = {}
    for lag in [1, 2, 3, 5]:
        if len(er_white) > 2*lag and len(et_white) > 2*lag:
            ar = float(np.corrcoef(er_white[:-lag], er_white[lag:])[0, 1])
            at = float(np.corrcoef(et_white[:-lag], et_white[lag:])[0, 1])
            result["acf"][lag] = {"R": ar, "theta_deg": at}

    # —— 距离相关性分档（有真值距离时才做）——
    if Rt_all is not None:
        bins = list(range_bins)
        result["by_range"] = []
        prev = 0
        for b in bins:
            mask = (Rt_all >= prev) & (Rt_all < b)
            if mask.sum() > 10:
                result["by_range"].append({
                    "range_bin": f"{prev}-{b} m",
                    "n": int(mask.sum()),
                    "sigma_r": float(e_r[mask].std()),
                })
            prev = b
        mask = Rt_all >= prev
        if mask.sum() > 10:
            result["by_range"].append({
                "range_bin": f">= {prev} m",
                "n": int(mask.sum()),
                "sigma_r": float(e_r[mask].std()),
            })

    return result


# ============================================================
# 2、带诊断记录的滤波器（CV / CA）
# ============================================================
class _Recorder:
    def __init__(self):
        self.nu = []
        self.S = []

    def push(self, nu, S):
        self.nu.append(nu)
        self.S.append(S)


class CVFilter:
    """匀速模型，状态 [x, y, vx, vy]"""

    def __init__(self, dt, sigma_r, sigma_theta_deg, acc_std,
                 P_pos=100.0, P_vel=20.0):
        self.dt = dt
        self.F = np.array([[1, 0, dt, 0], [0, 1, 0, dt],
                           [0, 0, 1, 0], [0, 0, 0, 1]], float)
        self.Q = acc_std**2 * np.array(
            [[dt**4/4, 0, dt**3/2, 0], [0, dt**4/4, 0, dt**3/2],
             [dt**3/2, 0, dt**2, 0], [0, dt**3/2, 0, dt**2]])
        self.R = np.diag([sigma_r**2, np.deg2rad(sigma_theta_deg)**2])
        self.I = np.eye(4)
        self.P_pos, self.P_vel = P_pos, P_vel
        self.x = None
        self.P = None
        self.rec = _Recorder()

    @staticmethod
    def h(x):
        return np.array([math.hypot(x[0], x[1]), math.atan2(x[1], x[0])])

    @staticmethod
    def H(x):
        px, py = x[0], x[1]
        r2 = max(px*px + py*py, 1e-12)
        r = math.sqrt(r2)
        return np.array([[px/r, py/r, 0, 0], [-py/r2, px/r2, 0, 0]])

    def update(self, R, th_deg):
        th = np.deg2rad(th_deg)
        if self.x is None:
            self.x = np.array([R*math.cos(th), R*math.sin(th), 0.0, 0.0])
            self.P = np.diag([self.P_pos, self.P_pos, self.P_vel, self.P_vel])
            return self.x.copy()

        xp = self.F @ self.x
        Pp = self.F @ self.P @ self.F.T + self.Q
        H = self.H(xp)
        nu = np.array([R, th]) - self.h(xp)
        nu[1] = (nu[1] + np.pi) % (2*np.pi) - np.pi
        S = H @ Pp @ H.T + self.R
        self.rec.push(nu.copy(), S.copy())
        K = np.linalg.solve(S, H @ Pp).T
        self.x = xp + K @ nu
        A = self.I - K @ H
        self.P = A @ Pp @ A.T + K @ self.R @ K.T
        return self.x.copy()


class CAFilter:
    """
    匀加速模型（CA），状态 [x, y, vx, vy, ax, ay]

    F 与 Q 的构造和仿真脚本 kalman_sim_2D.py 里的 KalmanFilterCA 完全一致：
    F 前两行同时含 dt 与 dt^2/2，Q 按轴分组取 [[dt^5/20,dt^4/8,dt^3/6], ...]。
    Q 的标量是 jerk_std（加速度变化率的标准差，m/s^3），不是加速度标准差。
    """

    def __init__(self, dt, sigma_r, sigma_theta_deg, jerk_std,
                 P_pos=100.0, P_vel=20.0, P_acc=0.05):
        self.dt = dt
        F = np.eye(6)
        F[0, 2], F[0, 4] = dt, 0.5 * dt * dt
        F[1, 3], F[1, 5] = dt, 0.5 * dt * dt
        F[2, 4] = dt
        F[3, 5] = dt
        self.F = F

        Q1 = jerk_std**2 * np.array([
            [dt**5 / 20.0, dt**4 / 8.0, dt**3 / 6.0],
            [dt**4 / 8.0,  dt**3 / 3.0, dt**2 / 2.0],
            [dt**3 / 6.0,  dt**2 / 2.0, dt],
        ])
        self.Q = np.zeros((6, 6))
        for i in (0, 1):            # X 轴 i=0，Y 轴 i=1，各自一块 3x3
            idx = [i, i + 2, i + 4]
            self.Q[np.ix_(idx, idx)] = Q1

        self.R = np.diag([sigma_r**2, np.deg2rad(sigma_theta_deg)**2])
        self.I = np.eye(6)
        self.P_pos, self.P_vel, self.P_acc = P_pos, P_vel, P_acc
        self.x = None
        self.P = None
        self.rec = _Recorder()

    @staticmethod
    def h(x):
        return np.array([math.hypot(x[0], x[1]), math.atan2(x[1], x[0])])

    @staticmethod
    def H(x):
        px, py = x[0], x[1]
        r2 = max(px * px + py * py, 1e-12)
        r = math.sqrt(r2)
        H = np.zeros((2, 6))
        H[0, 0], H[0, 1] = px / r, py / r
        H[1, 0], H[1, 1] = -py / r2, px / r2
        return H

    def update(self, R, th_deg):
        th = np.deg2rad(th_deg)
        if self.x is None:
            self.x = np.array([R * math.cos(th), R * math.sin(th),
                               0.0, 0.0, 0.0, 0.0])
            self.P = np.diag([self.P_pos, self.P_pos,
                              self.P_vel, self.P_vel,
                              self.P_acc, self.P_acc])
            return self.x.copy()

        xp = self.F @ self.x
        Pp = self.F @ self.P @ self.F.T + self.Q
        H = self.H(xp)
        nu = np.array([R, th]) - self.h(xp)
        nu[1] = (nu[1] + np.pi) % (2 * np.pi) - np.pi
        S = H @ Pp @ H.T + self.R
        self.rec.push(nu.copy(), S.copy())
        K = np.linalg.solve(S, H @ Pp).T
        self.x = xp + K @ nu
        A = self.I - K @ H
        P = A @ Pp @ A.T + K @ self.R @ K.T
        self.P = (P + P.T) * 0.5
        return self.x.copy()


MODELS = {
    "cv": {
        "cls": CVFilter, "q_name": "acc_std", "q_unit": "m/s^2",
        "q_range": (0.005, 5.0), "q_probe": 0.3,
        "q_hint": "Q = acc_std^2 * [[dt^4/4,0,dt^3/2,0],"
                 "[0,dt^4/4,0,dt^3/2],[dt^3/2,0,dt^2,0],[0,dt^3/2,0,dt^2]]",
        "demo": "直线匀速",
    },
    "ca": {
        "cls": CAFilter, "q_name": "jerk_std", "q_unit": "m/s^3",
        "q_range": (0.0005, 0.1), "q_probe": 0.01,
        "q_hint": "Q = jerk_std^2 * [[dt^5/20,dt^4/8,dt^3/6],"
                 "[dt^4/8,dt^3/3,dt^2/2],[dt^3/6,dt^2/2,dt]]（按轴分块，6x6）",
        "demo": "直线 + 中间一段匀加速",
    },
}

# Q 搜索贴到扫描边界时，说明"这批数据没给出 Q 的信息"（内置仿真零失配就会这样），
# 此时不采用扫描值，退回工程经验值（与仿真报告那版口径一致）
Q_FALLBACK = {"cv": 0.158, "ca": 0.002}
Q_BOUND_MARGIN = 0.05      # 距上下界 5% 以内即判为"贴边"


def run_filter(data, model, sigma_r, sigma_th_deg, q_value, skip_frac=0.2, **kw):
    """按 model 选滤波器；q_value 是 cv 的 acc_std 或 ca 的 jerk_std"""
    dt = sample_dt(data)
    kf = MODELS[model]["cls"](dt, sigma_r, sigma_th_deg, q_value, **kw)
    est = np.array([kf.update(data["R_meas"][k], data["theta_meas_deg"][k])
                    for k in range(len(data["R_meas"]))])
    n_skip = int(len(est) * skip_frac)
    return est, np.array(kf.rec.nu[n_skip:]), np.array(kf.rec.S[n_skip:])


# ============================================================
# 3、诊断：NIS / 白性 / R 反演
# ============================================================
def diagnose(nu, S, R):
    eps = np.array([np.linalg.solve(np.linalg.cholesky(s), n) for n, s in zip(nu, S)])
    nis = np.sum(eps**2, axis=1)

    def rho1(a):
        if len(a) < 5:
            return float("nan")
        return float(np.corrcoef(a[:-1], a[1:])[0, 1])

    C = np.einsum("ki,kj->ij", nu, nu) / len(nu)
    S_mean = S.mean(axis=0)
    R_hat = C - (S_mean - R)          # = mean(nu nu^T) - mean(H P- H^T)
    return {
        "nis_mean": float(nis.mean()),
        "nis_p95": float(np.percentile(nis, 95)),
        "rho1_range": rho1(eps[:, 0]),
        "rho1_angle": rho1(eps[:, 1]),
        "R_hat": R_hat,
        "sigma_r_hat": float(math.sqrt(max(R_hat[0, 0], 0))),
        "sigma_th_hat_deg": float(np.rad2deg(math.sqrt(max(R_hat[1, 1], 0)))),
    }


# ============================================================
# 4、搜 Q（真正要"调"的只有 acc_std 这一个标量）
# ============================================================
def _score(d, m=2):
    """NIS 均值贴近观测维数 m，同时距离/角度两个方向的残差都要白"""
    return (abs(d["nis_mean"] - m)
            + 3.0 * max(0.0, abs(d["rho1_range"]) - 0.25)
            + 3.0 * max(0.0, abs(d["rho1_angle"]) - 0.25))


def tune_q(data, model, sigma_r, sigma_th_deg, m=2,
           lo=None, hi=None, n_coarse=17, n_fine=9, skip_frac=0.2):
    cfg = MODELS[model]
    q_name = cfg["q_name"]
    if lo is None or hi is None:
        lo, hi = cfg["q_range"]
    grid = np.logspace(np.log10(lo), np.log10(hi), n_coarse)
    cache = {}

    def evaluate(a):
        key = float(f"{a:.8f}")
        if key in cache:
            return cache[key]
        est, nu, S = run_filter(data, model, sigma_r, sigma_th_deg, a, skip_frac)
        R = np.diag([sigma_r**2, np.deg2rad(sigma_th_deg)**2])
        d = diagnose(nu, S, R)
        d[q_name] = a
        d["q_name"] = q_name
        d["q_value"] = a
        d["est"] = est
        if "true_x" in data:
            ex = est[:, 0] - data["true_x"]
            ey = est[:, 1] - data["true_y"]
            d["rms_pos"] = float(np.sqrt(np.mean(ex**2 + ey**2)))
        cache[key] = d
        return d

    coarse = [evaluate(a) for a in grid]
    best = min(coarse, key=_score)
    fine = np.logspace(np.log10(best["q_value"]) - 0.25,
                       np.log10(best["q_value"]) + 0.25, n_fine)
    refined = [evaluate(a) for a in fine]
    best = min(coarse + refined, key=_score)
    return best, coarse, refined


# ============================================================
# 5、demo 数据：直接调 kalman_sim_2D 的生成器（两边共用一份数据）
# ============================================================
def demo_datasets():
    """
    demo 场景不再在本脚本里自己造，统一调 kalman_sim_2D.py 的生成函数。
    这样"标定用的数据"和"仿真报告用的数据"是同一份，Q 标完能逐帧对得上。
    """
    try:
        from sim_gen import simulate_target, simulate_target_CA
    except Exception as e:
        raise SystemExit(f"无法 import kalman_sim_2D.py（应与本脚本同目录）：{e}")

    cv = simulate_target(N=300, dt=2.5, xθ=1000.0, yθ=500.0, vxθ=10.0, vyθ=-5.0,
                         R_std=6.326, theta_std_deg=0.996, seed=42)
    ca = simulate_target_CA(N=600, dt=2.5, xθ=-3000.0, yθ=2500.0,
                            vxθ=6.0, vyθ=1.5, a=(0.02, 0.005), segments=(100, 160),
                            R_std=6.326, theta_std_deg=0.996, seed=7)
    # 加速段帧号，出图时标出来
    ca["acc_from"], ca["acc_to"] = 100, 160
    ca["acc_true"] = (0.02, 0.005)
    return {"cv": cv, "ca": ca}


def simulate_static(dt=1.0, seed=11, sigma_r=5.0, sigma_th_deg=1.0,
                    bias_r=3.0, bias_th_deg=0.3, N=600, r0=5000.0, th0_deg=30.0):
    """固定角反，用来标定 R（单点版本，留作 CSV 接口）"""
    rng = np.random.default_rng(seed)
    R_meas = r0 + bias_r + rng.normal(0, sigma_r, N)
    th_meas = th0_deg + bias_th_deg + rng.normal(0, sigma_th_deg, N)
    tx = np.full(N, r0*math.cos(math.radians(th0_deg)))
    ty = np.full(N, r0*math.sin(math.radians(th0_deg)))
    return {"t": np.arange(N)*dt, "true_x": tx, "true_y": ty,
            "R_meas": R_meas, "theta_meas_deg": th_meas}


def simulate_R_calibration_set(seed=11, sigma_r=5.0, sigma_th_deg=1.0,
                                bias_r=3.0, bias_th_deg=0.3, N=1000):
    """
    对齐技术方案"标定流程 8 步"：
    4 个距离档 × 3 个方位档 = 12 个角反射器点位。
    返回 list[dict]，直接喂给 calibrate_R_multi。
    """
    rng = np.random.default_rng(seed)
    points = []
    dists = [300, 800, 1500, 2500]
    angles_deg = [-30, 0, 30]
    for r in dists:
        for th_deg in angles_deg:
            th = math.radians(th_deg)
            x_truth = r * math.cos(th)
            y_truth = r * math.sin(th)
            # 测距噪声轻微随距离增长（每 km +1 m），模拟真实雷达特性
            sigma_r_local = sigma_r + r * 0.001
            R_meas = r + bias_r + rng.normal(0, sigma_r_local, N)
            th_meas = th_deg + bias_th_deg + rng.normal(0, sigma_th_deg, N)
            points.append({
                "R_meas":          R_meas,
                "theta_meas_deg":  th_meas,
                "x_truth_m":       x_truth,
                "y_truth_m":       y_truth,
                "R_truth_m":       r,
            })
    return points


# ============================================================
# 5.5、标定完就跑滤波：真实数据/仿真数据同一套出图与落盘
# ============================================================
KN = 0.514444


def plot_track_report(data, est, model, outdir, dt):
    """
    用标定后的 R/Q 跑出来的滤波结果，出四张图：
        航迹 / x 方向误差 / y 方向误差 / 航速
    有真值就画真值对照，没有真值就只画量测散点 + 估计线。
    """
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
    plt.rcParams["axes.unicode_minus"] = False
    os.makedirs(outdir, exist_ok=True)

    has_truth = ("true_x" in data) and ("true_y" in data)
    N = len(est)
    k = np.arange(N)
    s = slice(4, None)                       # 第 5 帧起统计，首帧是初始化
    mx, my = data["x_meas"], data["y_meas"]
    bx, by = est[:, 0], est[:, 1]
    col = "m" if model == "ca" else "tab:blue"
    paths = []

    # ---- 图 1：航迹 ----
    fig = plt.figure(figsize=(7.6, 5.0))
    plt.plot(mx, my, ".", color="0.72", ms=2.5, alpha=0.8,
             label="雷达量测", zorder=1)
    if has_truth:
        plt.plot(data["true_x"], data["true_y"], "k-", lw=2.2,
                 label="真值", zorder=3)
    plt.plot(bx, by, color=col, lw=1.5, label=f"{model.upper()} 估计", zorder=4)
    plt.plot(bx[0], by[0], "ks", ms=7, label="起点", zorder=5)
    plt.plot(bx[-1], by[-1], "ko", ms=7, mfc="none", label="终点", zorder=5)
    if "acc_from" in data:
        k0, k1 = data["acc_from"], data["acc_to"]
        plt.plot(bx[k0], by[k0], "r^", ms=9, label="加速起点", zorder=5)
        plt.plot(bx[k1], by[k1], "rv", ms=9, label="加速终点", zorder=5)
    plt.xlabel("x (m)")
    plt.ylabel("y (m)")
    plt.title(f"{model.upper()} 滤波航迹（R/Q 取自标定）")
    plt.legend(fontsize=8.5)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    p = os.path.join(outdir, f"fig_{model}_traj.png")
    fig.savefig(p, dpi=170)
    plt.close(fig)
    paths.append(p)

    # ---- 图 2、3：x / y 方向误差 ----
    for ax_name, meas, est_c, tname in (
            ("x", mx, bx, "true_x"), ("y", my, by, "true_y")):
        fig = plt.figure(figsize=(7.8, 4.2))
        if has_truth:
            e_m = meas - data[tname]
            e_e = est_c - data[tname]
            lab_m = f"量测误差 RMS {np.sqrt(np.mean(e_m[s] ** 2)):.1f} m"
            lab_e = f"估计误差 RMS {np.sqrt(np.mean(e_e[s] ** 2)):.1f} m"
            plt.plot(k, e_m, color="0.62", lw=1.0, label=lab_m)
        else:
            e_e = est_c - meas
            lab_e = f"估计-量测 RMS {np.sqrt(np.mean(e_e[s] ** 2)):.1f} m"
        plt.plot(k, e_e, color=col, lw=1.3, label=lab_e)
        plt.axhline(0, color="k", lw=1)
        if "acc_from" in data:
            plt.axvspan(data["acc_from"], data["acc_to"],
                        color="r", alpha=0.12)
        plt.xlabel("帧号")
        plt.ylabel(f"{ax_name} 方向误差 (m)")
        plt.title(f"{model.upper()} {ax_name} 方向误差")
        plt.legend(fontsize=9)
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        p = os.path.join(outdir, f"fig_{model}_e{ax_name}.png")
        fig.savefig(p, dpi=170)
        plt.close(fig)
        paths.append(p)

    # ---- 图 4：航速 ----
    spd_e = np.hypot(est[:, 2], est[:, 3]) / KN
    fig = plt.figure(figsize=(7.8, 4.2))
    if has_truth:
        spd_t = np.hypot(np.gradient(data["true_x"], dt),
                         np.gradient(data["true_y"], dt)) / KN
        plt.plot(k, spd_t, "k--", lw=2.0, label="真值航速")
    plt.plot(k, spd_e, color=col, lw=1.4,
             label=f"{model.upper()} 估计航速（后半段抖动 "
                   f"{np.std(spd_e[N // 2:]):.2f} kn）")
    if "acc_from" in data:
        plt.axvspan(data["acc_from"], data["acc_to"], color="r", alpha=0.12,
                    label="匀加速段")
    plt.xlabel("帧号")
    plt.ylabel("航速 (kn)")
    plt.title(f"{model.upper()} 航速收敛")
    plt.legend(fontsize=9)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    p = os.path.join(outdir, f"fig_{model}_v.png")
    fig.savefig(p, dpi=170)
    plt.close(fig)
    paths.append(p)
    return paths


def apply_tuned(data, model, sigma_r, sigma_th_deg, q_value,
                outdir, csv_path=None, dt=None):
    """
    拿标定好的 R / Q 真正跑一遍滤波（CV 或 CA），并把结果落成 CSV。
    真实数据和仿真数据都走这一条路径：输入只要 R_meas / theta_meas_deg，真值可选。
    """
    dt = dt if dt is not None else sample_dt(data)
    est, nu, S = run_filter(data, model, sigma_r, sigma_th_deg, q_value, skip_frac=0.0)

    k = np.arange(len(est))
    s = slice(4, None)
    mx, my = data["x_meas"], data["y_meas"]
    bx, by = est[:, 0], est[:, 1]
    R = np.diag([sigma_r**2, np.deg2rad(sigma_th_deg)**2])
    diag = diagnose(nu, S, R)
    spd_e = np.hypot(est[:, 2], est[:, 3]) / KN

    has_truth = ("true_x" in data) and ("true_y" in data)
    met = {"nis_mean": diag["nis_mean"],
           "rho1_range": diag["rho1_range"],
           "rho1_angle": diag["rho1_angle"]}

    if has_truth:
        ex, ey = bx - data["true_x"], by - data["true_y"]
        emx, emy = mx - data["true_x"], my - data["true_y"]
        rms_m = float(np.sqrt(np.mean(emx[s] ** 2 + emy[s] ** 2)))
        rms_e = float(np.sqrt(np.mean(ex[s] ** 2 + ey[s] ** 2)))
        met["rms_pos"] = rms_e
        met["rms_pos_meas"] = rms_m
        print(f"  位置 RMS：量测 {rms_m:7.2f} m   估计 {rms_e:7.2f} m"
              f"   改善 {100 * (1 - rms_e / rms_m):.1f}%")
        print(f"  末帧速度：真值 "
              f"({np.gradient(data['true_x'], dt)[-1]:.3f}, "
              f"{np.gradient(data['true_y'], dt)[-1]:.3f}) m/s   "
              f"估计 ({est[-1, 2]:.3f}, {est[-1, 3]:.3f}) m/s")
        spd_t = np.hypot(np.gradient(data["true_x"], dt),
                         np.gradient(data["true_y"], dt)) / KN
        print(f"  末帧航速：真值 {spd_t[-1]:.2f} kn   估计 {spd_e[-1]:.2f} kn"
              f"   后半段抖动 {np.std(spd_e[len(spd_e) // 2:]):.2f} kn")
        if model == "ca":
            if "acc_from" in data:
                a0, a1 = data["acc_from"] + 15, data["acc_to"]
                m_ax, m_ay = est[a0:a1, 4].mean(), est[a0:a1, 5].mean()
                tag = ""
                if "acc_true" in data:
                    tag = (f"（真值 {data['acc_true'][0]:.3f}, "
                           f"{data['acc_true'][1]:.3f}）")
                print(f"  加速度（{a0}~{a1} 帧）：估计 ({m_ax:.4f}, {m_ay:.4f})"
                      f" m/s^2{tag}")
            else:
                print(f"  加速度均值（全程）：估计 ({est[:, 4].mean():.4f}, "
                      f"{est[:, 5].mean():.4f}) m/s^2")
    else:
        print("  无真值列：只报残差类指标（NIS / 白性 / 估计-量测 RMS）")
        print(f"  估计-量测 RMS：x {np.sqrt(np.mean((bx - mx)[s] ** 2)):.2f} m"
              f"   y {np.sqrt(np.mean((by - my)[s] ** 2)):.2f} m")

    print(f"  NIS 均值={diag['nis_mean']:.2f}   "
          f"rho1(range)={diag['rho1_range']:+.3f}   "
          f"rho1(angle)={diag['rho1_angle']:+.3f}")

    # ---- 逐帧落盘 ----
    cols = [k, data["t"], data["R_meas"], data["theta_meas_deg"], mx, my,
            bx, by, est[:, 2], est[:, 3]]
    header = ("frame,t_s,R_meas,theta_meas_deg,x_meas,y_meas,"
              "est_x,est_y,est_vx,est_vy")
    if model == "ca":
        cols += [est[:, 4], est[:, 5]]
        header += ",est_ax,est_ay"
    if has_truth:
        cols += [data["true_x"], data["true_y"]]
        header += ",true_x,true_y"
    cols += [spd_e]
    header += ",spd_est_kn"
    arr = np.column_stack(cols)
    if csv_path:
        d = os.path.dirname(os.path.abspath(csv_path))
        if d:
            os.makedirs(d, exist_ok=True)
        np.savetxt(csv_path, arr, delimiter=",", header=header, comments="",
                   fmt=["%d"] + ["%.4f"] * (arr.shape[1] - 1))
        print(f"  逐帧结果已存：{csv_path}")

    # ---- 四张图 ----
    paths = plot_track_report(data, est, model, outdir, dt)
    print(f"  四图已存：{outdir}（{', '.join(os.path.basename(x) for x in paths)}）")
    met["figs"] = paths
    return met


# ============================================================
# 6、报告与入口
# ============================================================
def report_R(title, c):
    print(f"\n[{title}]")
    print(f"  有效帧 {c['n_used']} / {c['n_used'] + c['n_drop']}  (剔除野值 {c['n_drop']})")
    print(f"  sigma_r        = {c['sigma_r']:.3f} m")
    print(f"  sigma_theta    = {c['sigma_theta_deg']:.3f} deg")
    print(f"  bias_r         = {c['bias_r']:+.3f} m")
    print(f"  bias_theta     = {c['bias_theta_deg']:+.3f} deg")

    bias_r_over  = abs(c["bias_r"])       > 2 * c["sigma_r"]
    bias_th_over = abs(c["bias_theta_deg"]) > 2 * c["sigma_theta_deg"]
    if bias_r_over or bias_th_over:
        print("  ⚠️ 系统偏差警告：")
        if bias_r_over:
            print(f"     |bias_r|={abs(c['bias_r']):.2f} m > 2σᵣ={2*c['sigma_r']:.2f} m")
        if bias_th_over:
            print(f"     |bias_θ|={abs(c['bias_theta_deg']):.2f}° > 2σₐ={2*c['sigma_theta_deg']:.2f}°")
        print("  行动选项：")
        print("     ① 物理校准雷达：调方位零点 / 调测距基准，让 bias 归零（推荐）")
        print("     ② 扩展卡尔曼状态：把 bias 作为额外状态量 [x,y,vx,vy,bias_r,bias_θ] 一起估计")
        print("     ❌ 切勿调大 R 来掩盖 bias——K 变小，估计带系统性偏差，CPA/TCPA 全错")
    else:
        print("  ✓ 偏差正常（< 2σ），R 标定可信")


def report_R_multi(c):
    """多点位批量标定报告（对齐文档 8 步：σ/bias + 白噪声检验 + 分档）"""
    print("\n[多点位批量标定]")
    print(f"  总帧数 {c['n_total']}")
    print(f"  sigma_r        = {c['sigma_r']:.3f} m")
    print(f"  sigma_theta    = {c['sigma_theta_deg']:.3f} deg")
    print(f"  bias_r         = {c['bias_r']:+.3f} m")
    print(f"  bias_theta     = {c['bias_theta_deg']:+.3f} deg")

    # bias 判断
    if abs(c["bias_r"]) > 2 * c["sigma_r"] or abs(c["bias_theta_deg"]) > 2 * c["sigma_theta_deg"]:
        print("  ⚠️ 系统偏差超 2σ，需校准或扩展状态（见 report_R 的行动选项）")
    else:
        print("  ✓ bias 正常")

    # 白噪声检验
    print("\n  残差自相关（|ACF|>0.1 说明有色噪声）：")
    for lag, acf in c.get("acf", {}).items():
        flag_r = " !" if abs(acf["R"]) > 0.1 else ""
        flag_t = " !" if abs(acf["theta_deg"]) > 0.1 else ""
        print(f"    滞后 {lag} 帧  ACF_R={acf['R']:+.4f}{flag_r}   "
              f"ACF_θ={acf['theta_deg']:+.4f}{flag_t}")

    # 距离分档
    bins = c.get("by_range", [])
    if bins:
        print("\n  距离相关性分档：")
        prev_sigma = None
        variances = [b["sigma_r"]**2 for b in bins]
        ratio = max(variances) / min(variances) if min(variances) > 0 else 0
        for b in bins:
            print(f"    {b['range_bin']:>12}  n={b['n']:5d}  σᵣ={b['sigma_r']:.2f} m")
        print(f"    各档 σᵣ² 最大/最小比 = {ratio:.2f}")
        if ratio > 1.5**2:
            print("    ⚠️ 距离相关性明显，建议用量程自适应 R（见技术方案步骤⑧）")
        else:
            print("    ✓ 各档差异 < 30%，取最大值统一 R 即可")


def _fmt_q(v):
    """Q 标量跨 3 个数量级，小值多给一位小数位，避免表格里出现重复值"""
    return f"{v:.5f}" if v < 0.01 else f"{v:.4f}"


def report_q_table(model, rows, best):
    q_name = MODELS[model]["q_name"]
    unit = MODELS[model]["q_unit"]
    print(f"\n[{model.upper()}] {q_name} 扫描（{unit}；NIS 均值应≈2，|rho1|<0.25 算白）")
    hdr = f"  {q_name:>10} | {'NIS均值':>8} {'rho1_r':>7} {'rho1_a':>7}"
    if "rms_pos" in rows[0]:
        hdr += f" {'RMS(m)':>8}"
    hdr += f" {'R^sr':>7} {'R^sth':>7}"
    print(hdr)
    for d in rows:
        line = (f"  {_fmt_q(d[q_name]):>10} | {d['nis_mean']:8.2f} "
                f"{d['rho1_range']:7.3f} {d['rho1_angle']:7.3f}")
        if "rms_pos" in d:
            line += f" {d['rms_pos']:8.2f}"
        line += f" {d['sigma_r_hat']:7.2f} {d['sigma_th_hat_deg']:7.3f}"
        print(line + ("   <== 选中" if abs(d[q_name] - best[q_name]) < 1e-12 else ""))


def main():
    ap = argparse.ArgumentParser(description="雷达 KF 的 R/Q 标定（CV / CA）")
    ap.add_argument("--csv", help="动态目标日志（用来定 Q；真实数据走这个入口）")
    ap.add_argument("--static-csv", help="固定目标日志（用来定 R，最准）")
    ap.add_argument("--model", default="both",
                    choices=["cv", "ca", "both"],
                    help="both = cv+ca（默认）")
    # 相对路径统一按"项目根"解析，这样从任意目录跑都能落到同一处
    ap.add_argument("--out", default=paths.TUNE_JSON,
                    help="标定结果 json（kalman_sim_2D.py 会读这一份）")
    ap.add_argument("--outdir", default=os.path.join(_ROOT, "doc", "res", "rq_check"),
                    help="诊断图与逐帧结果输出目录")
    ap.add_argument("--demo", action="store_true", help="用内置仿真跑一遍")
    ap.add_argument("--no-show", action="store_true", help="只存图不弹窗")
    args = ap.parse_args()

    models = {"both": ["cv", "ca"]}.get(args.model, [args.model])

    if args.demo or (not args.csv):
        print("=" * 78)
        print("内置仿真模式：sigma_r=6.326 m, sigma_theta=0.996 deg, dt=2.5 s")
        print("  CV 场景：直线匀速 (10,-5) m/s = 21.7 kn，300 帧")
        print("  CA 场景：直线 (6,1.5) m/s，第 100~160 帧匀加速 (0.02,0.005) m/s^2，600 帧")
        print("=" * 78)
        datasets = demo_datasets()
        static = simulate_static()
        multi_points = simulate_R_calibration_set()
        demo = True
    else:
        dyn = load_csv(args.csv)
        datasets = {m: dyn for m in models}
        static = load_csv(args.static_csv) if args.static_csv else None
        multi_points = None
        demo = False

    # ---- 第 1 步：静态标定 R（单点 + 多点位双路径，多点位更完整）----
    print("\n" + "=" * 78)
    print("第 1 步：标定 R（固定目标 / 有真值）")
    print("=" * 78)

    if multi_points is not None:
        calib = calibrate_R_multi(multi_points)
        report_R_multi(calib)
    elif static is not None:
        truth = (static["true_x"], static["true_y"]) if "true_x" in static else None
        calib = calibrate_R(static["R_meas"], static["theta_meas_deg"], truth)
        report_R("固定目标（含真值，可识别 bias）", calib)
    else:
        d_first = datasets[models[0]]
        if "true_x" in d_first and "true_y" in d_first:
            calib = calibrate_R(d_first["R_meas"], d_first["theta_meas_deg"],
                                (d_first["true_x"], d_first["true_y"]))
            report_R("动态数据（含真值，用 测量-真值 残差）", calib)
        else:
            calib = calibrate_R_from_trend(d_first)
            report_R("动态数据（无真值，用航迹趋势拟合残差）", calib)
            print("  说明：没有真值列时 bias 只能取残差均值（≈0），"
                  "系统性偏差识别不出来；要抓 bias 必须给固定目标段（--static-csv）")

    sigma_r = calib["sigma_r"]
    sigma_th = calib["sigma_theta_deg"]
    R = np.diag([sigma_r**2, np.deg2rad(sigma_th)**2])
    print(f"\n  => R = diag([{sigma_r:.2f}^2 , deg2rad({sigma_th:.2f})^2])")

    # ---- 第 2、3 步：每个模型各自校验 R、各自搜 Q ----
    results = {}
    for m in models:
        data = datasets[m]
        cfg = MODELS[m]

        print("\n" + "=" * 78)
        print(f"第 2 步：{m.upper()} 残差反演校验 R"
              "（R^ 明显大于标定值，是 Q 太小，不是 R 要调）")
        print("=" * 78)
        est0, nu0, S0 = run_filter(data, m, sigma_r, sigma_th, cfg["q_probe"])
        d0 = diagnose(nu0, S0, R)
        print(f"  标定值    sigma_r={sigma_r:.2f} m   sigma_theta={sigma_th:.3f} deg")
        print(f"  残差反演  sigma_r={d0['sigma_r_hat']:.2f} m   "
              f"sigma_theta={d0['sigma_th_hat_deg']:.3f} deg")
        print(f"  NIS 均值={d0['nis_mean']:.2f}  rho1(range)={d0['rho1_range']:+.3f}"
              f"  （先用 {cfg['q_name']}={cfg['q_probe']} {cfg['q_unit']} 起探）")

        print("\n" + "=" * 78)
        print(f"第 3 步：搜 {m.upper()} 的 Q（{cfg['q_name']}，单位 {cfg['q_unit']}）")
        print("=" * 78)
        best, coarse, refined = tune_q(data, m, sigma_r, sigma_th)
        rows = sorted({round(d["q_value"], 10): d
                       for d in coarse + refined}.values(),
                      key=lambda d: d["q_value"])
        report_q_table(m, rows, best)

        print(f"\n  推荐 {cfg['q_name']} = {_fmt_q(best['q_value'])} {cfg['q_unit']}"
              f"   (NIS={best['nis_mean']:.2f}, "
              f"rho1_r={best['rho1_range']:+.3f}, rho1_a={best['rho1_angle']:+.3f})")
        lo_b, hi_b = cfg["q_range"]
        q_hit = (best["q_value"] <= lo_b * (1 + Q_BOUND_MARGIN)
                 or best["q_value"] >= hi_b * (1 - Q_BOUND_MARGIN)
                 or best["q_value"] < lo_b or best["q_value"] > hi_b)
        q_used = Q_FALLBACK[m] if q_hit else best["q_value"]
        q_status = "boundary" if q_hit else "ok"
        if q_hit:
            print(f"  ⚠ 推荐值贴/越扫描边界 [{lo_b}, {hi_b}] → 判定为"
                  "\"这批数据没给出 Q 的信息\"（零失配仿真必出现），"
                  "不采用该扫描值。")
            print(f"    实际采用工程经验值 {cfg['q_name']} = "
                  f"{_fmt_q(q_used)} {cfg['q_unit']}（与仿真报告口径一致）")
            print("    换真实 CSV 日志重标后，推荐值通常落在区间中部，那时才自动采用。")
        else:
            print(f"  ✓ 推荐值在扫描区间内部，直接采用 {_fmt_q(q_used)} {cfg['q_unit']}")
        if "rms_pos" in best:
            ex = data["x_meas"] - data["true_x"]
            ey = data["y_meas"] - data["true_y"]
            print(f"  位置 RMS：测量 {np.sqrt(np.mean(ex**2 + ey**2)):.2f} m  ->  "
                  f"估计 {best['rms_pos']:.2f} m")

        # —— 模型适配度判定：这才是"模型对不对"的硬指标 ——
        ok_nis = abs(best["nis_mean"] - 2.0) <= 0.5
        ok_white = (abs(best["rho1_range"]) <= 0.25
                    and abs(best["rho1_angle"]) <= 0.25)
        ratio_r = best["sigma_r_hat"] / sigma_r if sigma_r > 0 else 0.0
        ok_r = 0.7 <= ratio_r <= 1.4
        print("\n  [模型适配度]")
        if ok_nis and ok_white and ok_r:
            print("  ✓ 适配：NIS 均值≈2、残差白、R^≈标定 R —— 该模型吃得下这批数据")
        else:
            print("  ⚠ 失配，逐条看：")
            if not ok_nis:
                hi = best["nis_mean"] > 2.0
                if hi:
                    print(f"    NIS 均值 {best['nis_mean']:.2f} > 2：残差总比 S 预估的大，"
                          "机动没被模型吸收（加速段用 CV 会这样），换更高阶模型或加 Q")
                else:
                    print(f"    NIS 均值 {best['nis_mean']:.2f} < 2：残差偏小，"
                          "多半是 R 估大了（S 虚胖、滤波器不敢吃量测），先查 R 标定")
            if not ok_white:
                print(f"    残差有色（rho1_r={best['rho1_range']:+.3f}, "
                      f"rho1_a={best['rho1_angle']:+.3f}）：模型跟不上运动形态，"
                      "换更高阶模型或分段调 Q")
            if not ok_r:
                print(f"    R^({best['sigma_r_hat']:.2f} m)/R({sigma_r:.2f} m)="
                      f"{ratio_r:.2f} 偏离 1：R 标定值可能被高估/低估，"
                      "或 Q 把量测噪声吃进去了")

        # —— 参数验收：四条判据，任一不过就判"参数不可用" ——
        print("\n  [参数验收]")
        est_u, nu_u, S_u = run_filter(data, m, sigma_r, sigma_th, q_used)
        dd_u = diagnose(nu_u, S_u, R)
        c_bound = (q_status == "ok")
        c_nis = abs(dd_u["nis_mean"] - 2.0) <= 0.5
        c_white = (abs(dd_u["rho1_range"]) <= 0.25
                   and abs(dd_u["rho1_angle"]) <= 0.25)
        c_acc, a_est = None, None
        if m == "ca" and "acc_true" in data:
            a0 = int(data.get("acc_from", 0))
            a1 = int(data.get("acc_to", len(est_u)))
            a_est = (float(est_u[a0 + 30:a1, 4].mean()),
                     float(est_u[a0 + 30:a1, 5].mean()))
            c_acc = all(abs(e - t) <= max(0.2 * abs(t), 0.002)
                        for e, t in zip(a_est, data["acc_true"]))
        mark = lambda b: "—" if b is None else ("✓" if b else "✗")
        print(f"    ① 不贴扫描边界 {mark(c_bound)}   ② NIS 均值≈2 {mark(c_nis)}"
              f"   ③ 残差白 {mark(c_white)}   ④ 加速度可观测 {mark(c_acc)}")
        if a_est is not None:
            print(f"       CA 加速度估计 ({a_est[0]:+.4f}, {a_est[1]:+.4f}) "
                  f"vs 真值 {data['acc_true']}")
        ok_param = c_bound and c_nis and c_white and (c_acc is not False)
        if ok_param:
            print("  ✓ 参数可用：按 q_used 写入 tune_result.json")
        else:
            print("  ⚠ 参数不可用（上面打 ✗ 的那条）：q_used 已退回经验值，"
                  "json 里同时保留扫描值与状态标记，下游不会误用。")

        results[m] = {"q_name": cfg["q_name"], "q_value": best["q_value"],
                      "q_used": q_used, "q_status": q_status,
                      "nis_mean": best["nis_mean"],
                      "rho1_range": best["rho1_range"],
                      "rho1_angle": best["rho1_angle"],
                      "rms_pos": best.get("rms_pos"),
                      "sigma_r_hat": best["sigma_r_hat"],
                      "fit": bool(ok_nis and ok_white and ok_r),
                      "est": best["est"]}

        # ---- 第 4 步：标定一旦定下来，立刻用它跑滤波（这才是落地后的实际输出）----
        print("\n" + "=" * 78)
        print(f"第 4 步：{m.upper()} 用标定的 R/Q 跑滤波（落地后的实际输出）")
        print("=" * 78)
        met = apply_tuned(data, m, sigma_r, sigma_th, q_used,
                          outdir=args.outdir,
                          csv_path=os.path.join(args.outdir, f"track_{m}.csv"))
        results[m].update({k: met[k] for k in
                           ("nis_mean", "rho1_range", "rms_pos",
                            "rms_pos_meas") if k in met})
        results[m]["track_nis"] = met["nis_mean"]

    # ---- 附：模型-数据交叉检验（只有 demo 才有多种场景数据）----
    if demo and len(datasets) > 1:
        print("\n" + "=" * 78)
        print("附：模型-数据 交叉检验（同一模型换到别的场景，NIS 立刻暴露失配）")
        print("=" * 78)
        label = {"cv": "直线匀速数据", "ca": "加速数据"}
        for dname in [k for k in ("cv", "ca") if k in datasets]:
            data = datasets[dname]
            cells = []
            for m in models:
                _, nu, S = run_filter(data, m, sigma_r, sigma_th,
                                      results[m]["q_value"])
                dd = diagnose(nu, S, R)
                cells.append(f"{m.upper()} NIS={dd['nis_mean']:5.2f} "
                             f"rho1={dd['rho1_range']:+.2f}")
            print(f"  {label[dname]:<12} " + " | ".join(cells))
        print("  读法：自己的场景 NIS≈2，换到不匹配的场景 NIS 明显偏离 → 模型选择正确")

    # ---- 第 4 步：落地参数 ----
    print("\n" + "=" * 78)
    print("落地参数（直接抄进代码）")
    print("=" * 78)
    print(f"  sigma_r        = {sigma_r:.3f}      # m")
    print(f"  sigma_theta    = {sigma_th:.3f}      # deg")
    print(f"  R = np.diag([{sigma_r:.3f}**2, np.deg2rad({sigma_th:.3f})**2])")
    for m, r in results.items():
        cfg = MODELS[m]
        tail = "" if r["q_status"] == "ok" else \
            f"   # 扫描值 {_fmt_q(r['q_value'])} 贴边界，未采用"
        print(f"  {m.upper():2s}: {cfg['q_name']:9s} = {_fmt_q(r['q_used'])}   "
              f"# {cfg['q_unit']}{tail}")
        print(f"      {cfg['q_hint']}")

    payload = {
        "R": {"sigma_r_m": sigma_r, "sigma_theta_deg": sigma_th,
              "bias_r_m": calib["bias_r"],
              "bias_theta_deg": calib["bias_theta_deg"]},
        "Q": {m: {"model": m, "q_name": r["q_name"],
                  "q_value": r["q_used"],           # 采用值（下游直接读这个）
                  "q_value_raw": r["q_value"],      # 扫描原始推荐值
                  "q_status": r["q_status"],        # ok / boundary
                  "nis_mean": r["nis_mean"], "rho1_range": r["rho1_range"],
                  "rho1_angle": r["rho1_angle"], "fit": r["fit"],
                  "rms_pos": r.get("rms_pos"),
                  "rms_pos_meas": r.get("rms_pos_meas"),
                  "track_nis": r.get("track_nis")}
              for m, r in results.items()},
        "data": {"n_frames": {m: int(len(datasets[m]["R_meas"])) for m in models}},
    }
    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2)
    print(f"\n  结果已写入 {args.out}")

    # ---- 出图：每个模型一张（航迹 + NIS 扫描），一律落盘 ----
    try:
        import matplotlib
        if args.no_show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
        plt.rcParams["axes.unicode_minus"] = False
        plt.rcParams["mathtext.fontset"] = "dejavusans"
        os.makedirs(args.outdir, exist_ok=True)

        for m in models:
            data = datasets[m]
            cfg = MODELS[m]
            best, coarse, _ = tune_q(data, m, sigma_r, sigma_th)
            fig, ax = plt.subplots(1, 2, figsize=(13.5, 5.2))

            if "true_x" in data:
                ax[0].plot(data["true_x"], data["true_y"], "k-", lw=2.2,
                           label="真值", zorder=3)
            ax[0].plot(data["x_meas"], data["y_meas"], ".", color="0.72",
                       ms=2.5, alpha=0.8, label="雷达量测", zorder=1)
            e = results[m]["est"]
            ax[0].plot(e[:, 0], e[:, 1], lw=1.5,
                       label=f"{m.upper()} 估计", zorder=4)
            if "acc_from" in data:
                k0, k1 = data["acc_from"], data["acc_to"]
                ax[0].plot(data["true_x"][k0], data["true_y"][k0], "r^", ms=8,
                           label="加速起点", zorder=5)
                ax[0].plot(data["true_x"][k1], data["true_y"][k1], "rv", ms=8,
                           label="加速终点", zorder=5)
            ax[0].set_title(f"{m.upper()}：航迹 真值 / 量测 / 估计")
            ax[0].set_xlabel("x (m)")
            ax[0].set_ylabel("y (m)")
            ax[0].legend(fontsize=8)
            ax[0].grid(True, alpha=.35)
            ax[0].set_aspect("equal", adjustable="datalim")

            rows = sorted(coarse, key=lambda d: d["q_value"])
            a = np.array([d["q_value"] for d in rows])
            idx = np.arange(len(a))
            ax[1].plot(idx, [d["nis_mean"] for d in rows], "b-o", ms=4,
                       label="NIS 均值")
            ax[1].axhline(2.0, color="b", ls="--", lw=1, label="期望值 2")
            ax[1].set_xlabel(f"{cfg['q_name']} ({cfg['q_unit']})")
            ax[1].set_ylabel("NIS 均值", color="b")
            ax[1].set_xticks(idx[::3])
            ax[1].set_xticklabels([f"{v:.3g}" for v in a[::3]])
            ax2 = ax[1].twinx()
            ax2.plot(idx, [d["rho1_range"] for d in rows], "r-s", ms=4,
                     label="rho1(距离)")
            ax2.axhline(0.0, color="r", ls=":", lw=1)
            ax2.set_ylabel("rho1", color="r")
            ib = int(np.argmin(np.abs(a - best["q_value"])))
            ax[1].axvline(ib, color="k", ls="--", lw=1)
            ax[1].set_title(f"{m.upper()}：NIS 与残差白性随 {cfg['q_name']} 变化"
                            "（竖线为选中值）")
            h1, l1 = ax[1].get_legend_handles_labels()
            h2, l2 = ax2.get_legend_handles_labels()
            ax[1].legend(h1 + h2, l1 + l2, loc="best", fontsize=8)
            ax[1].grid(True, alpha=.4)

            fig.tight_layout()
            path = os.path.join(args.outdir, f"fig_rq_{m}.png")
            for attempt in range(3):
                try:
                    fig.savefig(path, dpi=170)
                    break
                except OSError:
                    if attempt == 2:
                        raise
                    import time
                    time.sleep(1.0)
            if not args.no_show:
                plt.show()
            plt.close(fig)
            print(f"  图已存：{path}")
    except Exception as e:
        print(f"  （画图跳过：{e}）")


if __name__ == "__main__":
    main()

