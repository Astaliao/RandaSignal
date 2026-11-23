# -*- coding: utf-8 -*-
"""
雷达卡尔曼滤波 R / Q 标定工具（可直接接真实数据，与技术方案完全对齐）

用法 1（内置仿真，零数据即可跑完整演示）：
    python ARPA_RQ_calib.py --demo
    → 自动模拟 R 标定多点位 + Q 调试一段动态跟踪序列 → 自动完成全流程

用法 2（拿到别人的数据后，离线标定）：
    python ARPA_RQ_calib.py --csv radar_dynamic.csv --static-csv radar_static.csv

    CSV 必需列 : t, R_meas, theta_meas_deg
    CSV 可选列 : true_x, true_y（有真值才算 RMS / bias）, snr（有 SNR 才能分档）
    角度约定   : theta 必须是数学坐标（x 轴逆时针）；
                 若别人给的是方位角（北顺时针），先做 theta = 90 - az 换算。

输出：
    终端 4 步报告（R 标定 + R 校验 + Q 粗扫/精扫 + 落地参数）
    tune_result.json（落地参数，直接抄进代码）
    matplotlib 诊断图（航迹对比 + NIS/白性扫描）
"""
import argparse
import csv
import json
import math

import numpy as np


# ============================================================
# 0、数据读取
# ============================================================
_ALIAS = {
    "t": ["t", "time", "ts", "timestamp"],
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
# 2、带诊断记录的滤波器（CV / CT）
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


class CTFilter:
    """匀速转弯模型，状态 [x, y, vx, vy, w]"""

    def __init__(self, dt, sigma_r, sigma_theta_deg, acc_std,
                 omega_std=0.01, omega_max=0.5,
                 P_pos=100.0, P_vel=20.0, P_omega=0.005):
        self.dt = dt
        self.omega_max = omega_max
        self.Q = np.zeros((5, 5))
        self.Q[:4, :4] = acc_std**2 * np.array(
            [[dt**4/4, 0, dt**3/2, 0], [0, dt**4/4, 0, dt**3/2],
             [dt**3/2, 0, dt**2, 0], [0, dt**3/2, 0, dt**2]])
        self.Q[4, 4] = omega_std**2 * dt
        self.R = np.diag([sigma_r**2, np.deg2rad(sigma_theta_deg)**2])
        self.I = np.eye(5)
        self.P_pos, self.P_vel, self.P_omega = P_pos, P_vel, P_omega
        self.x = None
        self.P = None
        self.rec = _Recorder()

    def f(self, x):
        T, w = self.dt, x[4]
        if abs(w) < 1e-6:
            A, B, c, s = T, T*T/2.0, 1.0, 0.0
        else:
            c, s = math.cos(w*T), math.sin(w*T)
            A, B = s/w, (1.0 - c)/w
        return np.array([x[0] + A*x[2] - B*x[3],
                         x[1] + B*x[2] + A*x[3],
                         c*x[2] - s*x[3],
                         s*x[2] + c*x[3],
                         w])

    def Phi(self, x):
        T, w = self.dt, x[4]
        if abs(w) < 1e-6:
            A, B, c, s = T, T*T/2.0, 1.0, 0.0
            dA, dB = 0.0, T*T/2.0
        else:
            c, s = math.cos(w*T), math.sin(w*T)
            A, B = s/w, (1.0 - c)/w
            dA = (w*T*c - s) / (w*w)
            dB = (w*T*s - (1.0 - c)) / (w*w)
        Phi = np.eye(5)
        Phi[0, 2], Phi[0, 3] = A, -B
        Phi[1, 2], Phi[1, 3] = B, A
        Phi[2, 2], Phi[2, 3] = c, -s
        Phi[3, 2], Phi[3, 3] = s, c
        Phi[0, 4] = dA*x[2] - dB*x[3]
        Phi[1, 4] = dB*x[2] + dA*x[3]
        Phi[2, 4] = -T*(s*x[2] + c*x[3])
        Phi[3, 4] = T*(c*x[2] - s*x[3])
        return Phi

    @staticmethod
    def h(x):
        return np.array([math.hypot(x[0], x[1]), math.atan2(x[1], x[0])])

    @staticmethod
    def H(x):
        px, py = x[0], x[1]
        r2 = max(px*px + py*py, 1e-12)
        r = math.sqrt(r2)
        H = np.zeros((2, 5))
        H[0, 0], H[0, 1] = px/r, py/r
        H[1, 0], H[1, 1] = -py/r2, px/r2
        return H

    def update(self, R, th_deg):
        th = np.deg2rad(th_deg)
        if self.x is None:
            self.x = np.array([R*math.cos(th), R*math.sin(th), 0.0, 0.0, 0.0])
            self.P = np.diag([self.P_pos, self.P_pos, self.P_vel, self.P_vel,
                              self.P_omega])
            return self.x.copy()

        xp = self.f(self.x)
        Phi = self.Phi(self.x)
        Pp = Phi @ self.P @ Phi.T + self.Q
        H = self.H(xp)
        nu = np.array([R, th]) - self.h(xp)
        nu[1] = (nu[1] + np.pi) % (2*np.pi) - np.pi
        S = H @ Pp @ H.T + self.R
        self.rec.push(nu.copy(), S.copy())
        K = np.linalg.solve(S, H @ Pp).T
        self.x = xp + K @ nu
        A = self.I - K @ H
        P = A @ Pp @ A.T + K @ self.R @ K.T
        self.P = (P + P.T) * 0.5
        self.x[4] = float(np.clip(self.x[4], -self.omega_max, self.omega_max))
        return self.x.copy()


def run_filter(data, model, sigma_r, sigma_th_deg, acc_std, skip_frac=0.2, **kw):
    dt = sample_dt(data)
    cls = CVFilter if model == "cv" else CTFilter
    kf = cls(dt, sigma_r, sigma_th_deg, acc_std, **kw)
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
           lo=0.005, hi=5.0, n_coarse=17, n_fine=9):
    grid = np.logspace(np.log10(lo), np.log10(hi), n_coarse)
    cache = {}

    def evaluate(a):
        key = float(f"{a:.6f}")
        if key in cache:
            return cache[key]
        est, nu, S = run_filter(data, model, sigma_r, sigma_th_deg, a)
        R = np.diag([sigma_r**2, np.deg2rad(sigma_th_deg)**2])
        d = diagnose(nu, S, R)
        d["acc_std"] = a
        d["est"] = est
        if "true_x" in data:
            ex = est[:, 0] - data["true_x"]
            ey = est[:, 1] - data["true_y"]
            d["rms_pos"] = float(np.sqrt(np.mean(ex**2 + ey**2)))
        cache[key] = d
        return d

    coarse = [evaluate(a) for a in grid]
    best = min(coarse, key=_score)
    fine = np.logspace(np.log10(best["acc_std"]) - 0.25,
                       np.log10(best["acc_std"]) + 0.25, n_fine)
    refined = [evaluate(a) for a in fine]
    best = min(coarse + refined, key=_score)
    return best, coarse, refined


# ============================================================
# 5、内置仿真（仅用于验证工具有效，真实使用走 CSV）
# ============================================================
def simulate_maneuver(dt=1.0, seed=7, sigma_r=5.0, sigma_th_deg=1.0,
                      bias_r=3.0, bias_th_deg=0.3, T_total=900.0):
    """巡航 -> 转弯 -> 巡航 -> 反向急转，带测量偏差"""
    rng = np.random.default_rng(seed)
    fine = 0.02
    n_fine = int(T_total / fine)
    x, y, vx, vy = 3000.0, 1000.0, 8.0, -3.0
    ts, xs, ys = [], [], []
    n_out = int(T_total / dt)
    for i in range(n_fine + 1):
        t = i * fine
        w = 0.0
        if 250 <= t < 400:
            w = 0.015
        elif 700 <= t < 900:
            w = -0.02
        c, s = math.cos(w*fine), math.sin(w*fine)
        vx, vy = c*vx - s*vy, s*vx + c*vy
        x, y = x + vx*fine, y + vy*fine
        if i % int(round(dt/fine)) == 0 and len(ts) < n_out:
            ts.append(t)
            xs.append(x)
            ys.append(y)

    t = np.array(ts[:n_out])
    tx, ty = np.array(xs[:n_out]), np.array(ys[:n_out])
    r_true = np.hypot(tx, ty)
    th_true = np.arctan2(ty, tx)
    R_meas = r_true + bias_r + rng.normal(0, sigma_r, len(t))
    th_meas = np.rad2deg(th_true) + bias_th_deg + rng.normal(0, sigma_th_deg, len(t))
    return {
        "t": t, "true_x": tx, "true_y": ty,
        "R_meas": R_meas, "theta_meas_deg": th_meas,
        "x_meas": R_meas*np.cos(np.deg2rad(th_meas)),
        "y_meas": R_meas*np.sin(np.deg2rad(th_meas)),
    }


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


def report_q_table(model, rows, best):
    print(f"\n[{model.upper()}] acc_std 扫描（NIS 均值应≈2，|rho1|<0.25 算白）")
    hdr = f"  {'acc_std':>8} | {'NIS均值':>8} {'rho1_r':>7} {'rho1_a':>7}"
    if "rms_pos" in rows[0]:
        hdr += f" {'RMS(m)':>8}"
    hdr += f" {'R^sr':>7} {'R^sth':>7}"
    print(hdr)
    for d in rows:
        line = (f"  {d['acc_std']:8.4f} | {d['nis_mean']:8.2f} {d['rho1_range']:7.3f} "
                f"{d['rho1_angle']:7.3f}")
        if "rms_pos" in d:
            line += f" {d['rms_pos']:8.2f}"
        line += f" {d['sigma_r_hat']:7.2f} {d['sigma_th_hat_deg']:7.3f}"
        print(line + ("   <== 选中" if abs(d["acc_std"] - best["acc_std"]) < 1e-9 else ""))


def main():
    ap = argparse.ArgumentParser(description="雷达 KF 的 R/Q 标定")
    ap.add_argument("--csv", help="动态目标日志（用来定 Q）")
    ap.add_argument("--static-csv", help="固定目标日志（用来定 R，最准）")
    ap.add_argument("--model", default="both", choices=["cv", "ct", "both"])
    ap.add_argument("--out", default="tune_result.json")
    ap.add_argument("--demo", action="store_true", help="用内置仿真跑一遍")
    args = ap.parse_args()

    if args.demo or (not args.csv):
        print("=" * 78)
        print("内置仿真模式：真值 sigma_r=5.0 m (+ 距离相关 +1m/km), "
              "sigma_theta=1.0 deg, bias_r=+3.0 m, bias_theta=+0.3 deg")
        print("=" * 78)
        static = simulate_static()                 # 单点（兼容路径）
        dyn = simulate_maneuver()                  # 动态跟踪序列（含转弯+加速）
        multi_points = simulate_R_calibration_set()  # 12 点位批量（8 步完整流程）
    else:
        dyn = load_csv(args.csv)
        static = load_csv(args.static_csv) if args.static_csv else None
        multi_points = None

    # ---- 第 1 步：静态标定 R（单点 + 多点位双路径，多点位更完整）----
    print("\n" + "=" * 78)
    print("第 1 步：标定 R（固定目标 / 有真值）")
    print("=" * 78)

    if multi_points is not None:
        # —— 多点位批量（对齐文档 8 步：σ + bias + 白噪声 + 距离分档）——
        calib = calibrate_R_multi(multi_points)
        report_R_multi(calib)
    elif static is not None:
        truth = (static["true_x"], static["true_y"]) if "true_x" in static else None
        calib = calibrate_R(static["R_meas"], static["theta_meas_deg"], truth)
        report_R("固定目标（含真值，可识别 bias）", calib)
    else:
        calib = calibrate_R(dyn["R_meas"], dyn["theta_meas_deg"],
                            (dyn["true_x"], dyn["true_y"]) if "true_x" in dyn else None)
        report_R("动态数据（无静态段，用动态真值近似）", calib)

    sigma_r = calib["sigma_r"]
    sigma_th = calib["sigma_theta_deg"]
    print(f"\n  => R = diag([{sigma_r:.2f}^2 , deg2rad({sigma_th:.2f})^2])")

    # ---- 第 2 步：用残差反演校验 R 是否被高估 ----
    print("\n" + "=" * 78)
    print("第 2 步：残差反演校验 R（若 R^ 明显大于标定值，是 Q 太小，不是 R 要调）")
    print("=" * 78)
    probe_model = "cv" if args.model in ("cv", "both") else "ct"
    est0, nu0, S0 = run_filter(dyn, probe_model, sigma_r, sigma_th, 0.3)
    R = np.diag([sigma_r**2, np.deg2rad(sigma_th)**2])
    d0 = diagnose(nu0, S0, R)
    print(f"  标定值      sigma_r={sigma_r:.2f} m   sigma_theta={sigma_th:.2f} deg")
    print(f"  残差反演    sigma_r={d0['sigma_r_hat']:.2f} m   "
          f"sigma_theta={d0['sigma_th_hat_deg']:.2f} deg")
    print(f"  NIS 均值={d0['nis_mean']:.2f}  rho1(range)={d0['rho1_range']:.3f}")

    # ---- 第 3 步：搜 Q（只调 acc_std 一个标量）----
    results = {}
    models = ["cv", "ct"] if args.model == "both" else [args.model]
    for m in models:
        print("\n" + "=" * 78)
        print(f"第 3 步：搜 {m.upper()} 的 Q（acc_std，单位 m/s^2）")
        print("=" * 78)
        best, coarse, refined = tune_q(dyn, m, sigma_r, sigma_th)
        rows = sorted({round(d["acc_std"], 6): d for d in coarse + refined}.values(),
                      key=lambda d: d["acc_std"])
        report_q_table(m, rows, best)
        print(f"\n  推荐 acc_std = {best['acc_std']:.4f} m/s^2   "
              f"(NIS={best['nis_mean']:.2f}, rho1={best['rho1_range']:.3f})")
        if "rms_pos" in best:
            ex = dyn["x_meas"] - dyn["true_x"]
            ey = dyn["y_meas"] - dyn["true_y"]
            print(f"  位置 RMS：测量 {np.sqrt(np.mean(ex**2 + ey**2)):.2f} m  ->  "
                  f"估计 {best['rms_pos']:.2f} m")
        results[m] = {"acc_std": best["acc_std"], "nis_mean": best["nis_mean"],
                      "rho1_range": best["rho1_range"],
                      "rms_pos": best.get("rms_pos"), "est": best["est"]}

    # ---- 第 4 步：落地参数 ----
    print("\n" + "=" * 78)
    print("落地参数（直接抄进代码）")
    print("=" * 78)
    print(f"  sigma_r        = {sigma_r:.3f}      # m")
    print(f"  sigma_theta    = {sigma_th:.3f}      # deg")
    print(f"  R = np.diag([{sigma_r:.3f}**2, np.deg2rad({sigma_th:.3f})**2])")
    for m, r in results.items():
        print(f"  {m.upper():2s}: acc_std = {r['acc_std']:.4f}   # m/s^2，"
              f"对应 Q = acc_std**2 * [[T**4/4,0,T**3/2,0],...]")

    payload = {
        "R": {"sigma_r_m": sigma_r, "sigma_theta_deg": sigma_th,
              "bias_r_m": calib["bias_r"], "bias_theta_deg": calib["bias_theta_deg"]},
        "Q": {m: {"model": m, "acc_std_m_s2": r["acc_std"], "nis_mean": r["nis_mean"],
                  "rho1": r["rho1_range"]} for m, r in results.items()},
        "data": {"n_frames": int(len(dyn["R_meas"]))},
    }
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2)
    print(f"\n  结果已写入 {args.out}")

    # ---- 出图 ----
    try:
        import matplotlib.pyplot as plt
        plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
        plt.rcParams["axes.unicode_minus"] = False
        plt.rcParams["mathtext.fontset"] = "dejavusans"
        fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))

        if "true_x" in dyn:
            ax[0].plot(dyn["true_x"], dyn["true_y"], "g-", lw=2, label="真值")
        ax[0].plot(dyn["x_meas"], dyn["y_meas"], "r.", ms=2, alpha=.5, label="测量")
        for m, r in results.items():
            e = r["est"]
            ax[0].plot(e[:, 0], e[:, 1], lw=1.3, label=f"{m.upper()} 估计")
        ax[0].set_title("航迹：真值 / 测量 / 两种模型估计")
        ax[0].set_xlabel("x (m)"); ax[0].set_ylabel("y (m)")
        ax[0].legend(); ax[0].grid(True); ax[0].set_aspect("equal")

        m0 = models[0]
        best, coarse, refined = tune_q(dyn, m0, sigma_r, sigma_th)
        rows = sorted(coarse, key=lambda d: d["acc_std"])
        a = np.array([d["acc_std"] for d in rows])
        idx = np.arange(len(a))
        ax[1].plot(idx, [d["nis_mean"] for d in rows], "b-o", ms=4, label="NIS 均值")
        ax[1].axhline(2.0, color="b", ls="--", lw=1, label="期望值 2")
        ax[1].set_xlabel("acc_std (m/s2)"); ax[1].set_ylabel("NIS 均值", color="b")
        ax[1].set_xticks(idx[::3])
        ax[1].set_xticklabels([f"{v:.3g}" for v in a[::3]])
        ax2 = ax[1].twinx()
        ax2.plot(idx, [d["rho1_range"] for d in rows], "r-s", ms=4, label="rho1(距离)")
        ax2.axhline(0.0, color="r", ls=":", lw=1)
        ax2.set_ylabel("rho1", color="r")
        ib = int(np.argmin(np.abs(a - best["acc_std"])))
        ax[1].axvline(ib, color="k", ls="--", lw=1)
        ax[1].set_title(f"{m0.upper()}：NIS 与残差白性随 acc_std 变化（竖线为选中值）")
        h1, l1 = ax[1].get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax[1].legend(h1 + h2, l1 + l2, loc="best")
        ax[1].grid(True, alpha=.4)

        fig.tight_layout()
        print("  图已显示")
        plt.show()
    except Exception as e:
        print(f"  （画图跳过：{e}）")


if __name__ == "__main__":
    main()
