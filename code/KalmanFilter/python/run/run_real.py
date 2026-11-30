"""融合与航迹管理的实现（库，不是入口）

逐束在线入口是 run/online_track.py，对外封装是 io/kf_api.py；本文件只提供被它们 import 的函数：
  merge_sweep  本圈回波 → 沿方位链式归并成簇（同一条船的若干切片）
  detect_real  链式归并 + 融合，返回 (中心量测, 簇)
  Trk          单条航迹：EKF 更新、外推、状态迁移
  Chain        逐圈状态机：关联 → 更新 → 起批/外推/合并 → 落航迹行
  chain_args   命令行参数 → Chain 的构造参数

输入量测的三元组统一是 (r, az, obj_id)，obj_id 为 -1 表示上游没给标签。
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

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
if CODE_DIR not in sys.path:
    sys.path.insert(0, CODE_DIR)

import arpa_pipeline as ap                      # 复用融合与航迹管理体例
from kalman_sim_2D import (KalmanFilter2D, KalmanFilterCA, ACC_STD_CV,
                           JERK_STD_CA, SIGMA_R, SIGMA_THETA)


DEG = math.degrees
RAD = math.radians
KN = 0.514444


# ==================== 1、读数据 ====================
def _pick(row, names):
    low = {k.strip().lower(): v for k, v in row.items()}
    for n in names:
        if n in low and str(low[n]).strip() != "":
            return low[n]
    return None


COLS = {
    "t": ("t", "t_s", "time", "time_s", "utc", "时间", "时刻", "秒"),
    "k": ("k", "frame", "sweep", "scan", "圈", "圈号", "帧"),
    "az": ("az", "az_deg", "bearing", "brg", "angle", "方位", "方位角", "角度"),
    "r": ("r", "range", "range_m", "dist", "distance", "距离", "斜距"),
    "obj": ("obj_id", "tid", "truth", "truth_id", "目标", "目标号"),
}


def load_csv(path, dt):
    """读成 {圈号: [(r, th, obj_id), ...]}"""
    frames = {}
    t0 = None
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        for row in rd:
            az = _pick(row, COLS["az"]); r = _pick(row, COLS["r"])
            if az is None or r is None:
                continue
            tt = _pick(row, COLS["t"]); kk = _pick(row, COLS["k"])
            if kk is not None:
                k = int(float(kk))
            elif tt is not None:
                t = float(tt); t0 = t if t0 is None else t0
                k = int(math.floor((t - t0) / dt + 1e-9))
            else:
                k = 0
            obj = _pick(row, COLS["obj"])
            oid = int(float(obj)) if obj is not None else -1
            frames.setdefault(k, []).append((float(r), float(az), oid))
    return frames


# ==================== 2、沿方位扫描的链式归并 ====================
def _unwrap_az(azs):
    """把方位展开成单调序列，扫描接缝处（±180 或 0/360）不切断"""
    a = np.array(azs, dtype=float) % 360.0
    order = np.argsort(a)
    s = a[order]
    gaps = np.diff(np.r_[s, s[0] + 360.0])
    i = int(np.argmax(gaps))                    # 最大的空缺当接缝
    s2 = np.r_[s[i + 1:], s[:i + 1] + 360.0]    # 从接缝后开始，单调递增
    idx = np.r_[order[i + 1:], order[:i + 1]]
    return s2, idx


def merge_sweep(pk, r_gap0=120.0, span_max=360.0, az_step=1.0, r_sep=80.0, az_tol=3.0):
    """【多段 → 一条船】把一圈里相邻方位上的切片连成同一条船

    雷达扫描线穿过船体时，相邻几束各留一段（每段就是一个 az/r/w 回波）；
    这里按"方位连续 + 径向包络 [r±w/2] 重叠"把它们连成同一簇，
    下游 fuse_cluster 再把这一簇折成一条中心量测 —— 一圈一船只出一条。

    四条判据（都满足才算同一条船）：
      1) 方位连续：与上一片方位差 ≤ az_tol（默认 3°，给 1° 方位噪声留余量）；
      2) 径向连续：径向间隔 ≤ max(r_gap0, 4·R·Δθ)（相邻方位格的固有间距随距离放大）；
      3) 同方位两条：方位差 < 0.5·Δθ 且径向间隔 ≥ r_sep → 是两条船，不并；
      4) 跨度上限：并进来之后径向跨度 ≤ span_max（单船尺度，防并排两船被连起来）。
    """
    if not pk:
        return []
    azs = [p[1] for p in pk]
    su, idx = _unwrap_az(azs)
    groups = []
    cur = None
    for pos, i in enumerate(idx):
        p = pk[i]
        r, az = p[0], p[1]
        half = 0.5 * float(p[3]) if len(p) > 3 and p[3] else 0.0   # 本束段宽的一半
        lo, hi = r - half, r + half
        su_pos = su[pos]
        if cur is None:
            cur = {"idx": [i], "rmin": lo, "rmax": hi, "az_last": su_pos, "az_first": su_pos}
            continue
        daz = su_pos - cur["az_last"]
        if lo > cur["rmax"]:
            gap = lo - cur["rmax"]
        elif hi < cur["rmin"]:
            gap = cur["rmin"] - hi
        else:
            gap = 0.0                    # 两段在径向上有重叠（同一条船的相邻切片）
        rc = 0.5 * (cur["rmin"] + cur["rmax"])
        r_gap = max(r_gap0, 4.0 * rc * RAD(az_step))
        join = (daz <= az_tol and gap <= r_gap
                and not (daz < 0.5 * az_step and gap >= r_sep)
                and (max(cur["rmax"], hi) - min(cur["rmin"], lo)) <= span_max)
        if join:
            cur["idx"].append(i)
            cur["rmin"] = min(cur["rmin"], lo)
            cur["rmax"] = max(cur["rmax"], hi)
            cur["az_last"] = su_pos
        else:
            groups.append(cur)
            cur = {"idx": [i], "rmin": lo, "rmax": hi, "az_last": su_pos, "az_first": su_pos}
    if cur is not None:
        groups.append(cur)
    return groups


def detect_real(pk, r_gap0, span_max, az_step, r_sep, az_tol=3.0):
    """一圈的完整融合：多段 → 簇（merge_sweep）→ 每船一条中心量测（fuse_cluster）"""

    out = []
    for g in merge_sweep(pk, r_gap0, span_max, az_step, r_sep, az_tol):
        # ③ 一簇 N 段 → 一条量测（x/y/R/θ + 等效方差），这才是喂给卡尔曼的东西
        out.append(ap.fuse_cluster({"idx": g["idx"], "pk": pk}))
    return out


# ==================== 3、航迹（EKF + M/N 管理） ====================
class Trk:
    def __init__(self, tid, f, k0, dt, sigma_r=None, sigma_th=None, model="ca"):
        self.id = tid
        self.model = "ca" if str(model).lower() == "ca" else "cv"
        sr = math.sqrt(max(f["var_r"], 1.0))
        sth = DEG(math.sqrt(max(f["var_th"], 1e-8)))
        if self.model == "ca":        # 6 维状态，过程噪声用 jerk
            self.kf = KalmanFilterCA(dt=dt, R_std=sr, theta_std_deg=sth,
                                     sigma_jerk=JERK_STD_CA, P_pos=300.0, P_vel=60.0)
        else:
            self.kf = KalmanFilter2D(dt=dt, R_std=sr, theta_std_deg=sth,
                                     theta_w=ACC_STD_CV, P_pos=300.0, P_vel=60.0)
        self.kf.update(f["R"], f["th"])
        self.status = "tentative"
        self.hits, self.miss, self.k0 = 1, 0, k0
        self.conv_k = None
        self.near_cnt = 0
        self.az_m, self.r_m = None, None
        self.last_n = f["n"]

    def predict(self):
        kf = self.kf
        xp = kf.F @ kf.x
        Pp = kf.F @ kf.P @ kf.F.T + kf.Q
        H = kf.H_jacobian(xp)
        S = H @ Pp @ H.T + kf.R
        return xp, S

    def advance(self):
        self.kf.x = self.kf.F @ self.kf.x
        self.kf.P = self.kf.F @ self.kf.P @ self.kf.F.T + self.kf.Q

    def correct(self, f):
        self.kf.R = np.diag([max(f["var_r"], 1e-6), max(f["var_th"], 1e-12)])
        self.kf.update(f["R"], f["th"])
        self.last_n = f["n"]
        self.az_m, self.r_m = f["th"], f["R"]      # 本圈用于更新的那条融合量测（原始极坐标）

    @property
    def pos(self):
        return float(self.kf.x[0]), float(self.kf.x[1])

    def kn_cog(self):
        vx, vy = float(self.kf.x[2]), float(self.kf.x[3])
        return math.hypot(vx, vy) / KN, (DEG(math.atan2(vx, vy))) % 360.0


def d2_of(xp, S, f):
    """马氏距离 d²，用预测点与量测的极坐标残差"""
    r = math.hypot(float(xp[0]), float(xp[1]))
    th = math.atan2(float(xp[1]), float(xp[0]))
    nu = np.array([f["R"] - r, RAD(f["th"]) - th])
    nu[1] = (nu[1] + math.pi) % (2 * math.pi) - math.pi
    return float(nu @ np.linalg.solve(S, nu))


class Chain:
    """一圈一圈维护航迹状态：预测 → 波门贪心关联 → 更新 → 起批 → 外推 → 合并

    逐束在线（SweepTracker 攒满一圈调一次）和整表批处理（run_chain 循环调）
    共用这一个类，所以两条链路的关联与管理行为不会分叉。
    """

    def __init__(self, dt=2.5, args=None):
        self.dt = float(dt)
        self.args = args if args is not None else argparse.Namespace(
            az_step=1.0, az_tol=3.0, r_gap=120.0, r_sep=80.0, span_max=360.0, coast=4,
            model="ca")
        self.tracks, self.next_id, self.cand = [], 1, []
        self.rows, self.log, self.meas_all = [], [], []
        self.gate_main, self.gate_tent = 9.0, 16.0

    def step(self, k, pk):
        """喂一帧点迹 [(r, az, oid)]，内部状态往前走一帧，返回本帧日志"""
        args, dt = self.args, self.dt
        tracks, cand, rows, log, meas_all = (self.tracks, self.cand, self.rows,
                                             self.log, self.meas_all)
        meas = detect_real(pk, args.r_gap, args.span_max, args.az_step, args.r_sep,
                           args.az_tol)
        for f in meas:
            meas_all.append((k, f["x"], f["y"], f["n"]))
        live = [t for t in tracks if t.status != "deleted"]
        pred = {t.id: t.predict() for t in live}
        for t in live:                      # 本圈是否拿到量测，用来决定表里这一行有没有 az_m/r_m
            t.az_m, t.r_m = None, None

        # ---- 关联：波门 + 贪心全局最近邻 ----
        cost = np.full((len(live), len(meas)), np.inf)
        for i, t in enumerate(live):
            gate = self.gate_tent if t.status == "tentative" else self.gate_main
            xp, S = pred[t.id]
            for j, f in enumerate(meas):
                d2 = d2_of(xp, S, f)
                if d2 <= gate:
                    cost[i, j] = d2
        used_c, pairs = set(), []
        C = cost.copy()
        while C.size and len(pairs) < min(C.shape):
            flat = int(np.argmin(C))
            if not np.isfinite(C.flat[flat]):
                break
            i, j = divmod(flat, C.shape[1])
            pairs.append((i, j))
            used_c.add(j)
            C[i, :] = np.inf
            C[:, j] = np.inf

        n_birth = 0
        assigned = set()
        for i, j in pairs:
            t, f = live[i], meas[j]
            t.correct(f)
            t.hits += 1
            t.miss = 0
            assigned.add(t.id)
            if t.status == "tentative":
                if t.hits >= 3 and (k - t.k0 + 1) <= 4:
                    dup = any(math.hypot(t.pos[0] - o.pos[0], t.pos[1] - o.pos[1]) < 100.0
                              for o in tracks if o.status == "confirmed" and o.id != t.id)
                    t.status = "deleted" if dup else "confirmed"
                    if not dup:
                        t.conv_k = k
                elif (k - t.k0 + 1) >= 4:
                    t.status = "deleted"
            elif t.status == "coasting":
                t.status = "confirmed"

        n_del = 0
        for t in live:
            if t.id in assigned:
                continue
            t.advance()
            t.miss += 1
            if t.status == "tentative" and t.miss >= 1:
                t.status = "deleted"; n_del += 1
            elif t.status == "confirmed" and t.miss >= args.coast:
                t.status = "deleted"; n_del += 1
            elif t.status == "confirmed":
                t.status = "coasting"

        # ---- 起始：本圈落点 + 上一圈候选，两圈对上才起批 ----
        for j, f in enumerate(meas):
            if j in used_c:
                continue
            if any(math.hypot(f["x"] - t.pos[0], f["y"] - t.pos[1]) < 150.0
                   for t in tracks if t.status != "deleted"):
                continue
            hit = next((c for c in cand if c[0] == k - 1
                        and math.hypot(f["x"] - c[1], f["y"] - c[2]) < 120.0), None)
            if hit is not None:
                cand.remove(hit)
                tracks.append(Trk(self.next_id, f, k - 1, dt,
                                  model=getattr(args, "model", "cv")))
                self.next_id += 1
                n_birth += 1
            else:
                cand.append((k, f["x"], f["y"]))
        self.cand = [c for c in cand if k - c[0] <= 1]

        # ---- 重复航迹合并 ----
        conf = [t for t in tracks if t.status == "confirmed"]
        for a in conf:
            for b in conf:
                if a.id >= b.id:
                    continue
                if math.hypot(a.pos[0] - b.pos[0], a.pos[1] - b.pos[1]) < 120.0:
                    b.near_cnt += 1
                    if b.near_cnt >= 3:
                        b.status = "deleted"
                        n_del += 1
                else:
                    b.near_cnt = 0

        for t in tracks:
            if t.status == "deleted":
                continue
            x, y = t.pos
            kn, cog = t.kn_cog()
            rows.append({"k": k, "t": round(k * dt, 2), "id": t.id, "status": t.status,
                         "x": round(x, 1), "y": round(y, 1),
                         "vx": round(float(t.kf.x[2]), 2), "vy": round(float(t.kf.x[3]), 2),
                         "kn": round(kn, 2), "cog": round(cog, 1),
                         "R": round(math.hypot(x, y), 1), "az": round(DEG(math.atan2(y, x)), 2),
                         "az_m": (round(t.az_m, 2) if t.az_m is not None else ""),
                         "r_m": (round(t.r_m, 1) if t.r_m is not None else ""),
                         "n": t.last_n, "miss": t.miss})
        rec = {"k": k, "n_plot": len(pk), "n_meas": len(meas),
               "n_trk": sum(1 for t in tracks if t.status != "deleted"),
               "n_conf": sum(1 for t in tracks if t.status == "confirmed"),
               "n_birth": n_birth, "n_del": n_del}
        log.append(rec)
        return rec


def run_chain(frames, dt, args, on_frame=None):
    """frames 可以是 {k: [(r,az,oid)]}，也可以是逐帧 yield (k, pk) 的生成器"""
    ch = Chain(dt, args)
    items = sorted(frames.items()) if hasattr(frames, "items") else frames
    for k, pk in items:
        rec = ch.step(k, pk)
        if on_frame is not None:
            on_frame(rec)
    return ch.tracks, ch.rows, ch.log, ch.meas_all
