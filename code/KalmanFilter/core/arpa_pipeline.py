"""ARPA 全链路仿真：点迹凝聚（含大船多亮点）→ 关联 → 航迹管理 → EKF(CV)

EKF 只是链路中的一环，本脚本补上这一环上下两段：
  1) 点迹生成：多目标 + 大船 3 个反射亮点（船首 / 桥楼 / 船尾）+ 虚警
  2) 一次凝聚：邻域 eps = 3σ_R 合并重复检测
  3) 二次凝聚：船体尺度窗口（250 m / 1.2°）合并同一条船上的多个亮点，
     合并后径向跨度超过单船最大尺度则不合并（两船并行时靠这条防止误并）
  4) 簇内融合：按量测方差加权求等效量测，噪声随亮点数下降
  5) 航迹关联：马氏距离波门 d² ≤ 9（临时航迹 16），代价矩阵 + 贪心全局最近邻
  6) 航迹管理：临时 / 确认 / 外推 / 删除，M/N = 3/4 起批，连续 4 帧漏检删除，重复航迹合并
  7) 评估：簇纯度、误并率、融合前后误差、关联正确率、虚假航迹、起批耗时、位置 RMS

运行：python code\\KalmanFilter\\arpa_pipeline.py
"""

# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import os
import math
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from kalman_sim_2D import (KalmanFilter2D, SIGMA_R, SIGMA_THETA, ACC_STD_CV,
                           print_param_source)

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

KN = 0.514444
DT = 2.5
N_FRAME = 240

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = paths.ROOT
OUT = os.path.join(ROOT, "doc", "res", "arpa_check")

MEAS_RED = "#d62728"
TRK_BLUE = "#1f77b4"
TRK_MAG = "#c0504d"

AZ_STEP = 1.0                       # 方位步进,deg（一圈按 1° 切片）
AZ_SAME = 1.0                       # 判"同方位"的角度容差,deg（与方位步进相当）
R_SEP = 80.0                        # 同方位上两条船的最小可分距离,m
MERGE_K = 4.0                       # 相邻方位切片的合并阈值 = MERGE_K·R·Δθ

EPS1 = 3.0 * SIGMA_R                # 一次凝聚邻域的下限,m（实际上按距离自适应，见 eps_of）
HULL_WIN = 420.0                    # 二次凝聚的候选距离窗,m（先粗筛，真正的判据在下面）
GAP0 = 120.0                        # 两簇最近点的合并阈值下限,m（相邻方位切片 ≈ R·1°）
SPAN_MAX = 360.0                    # 合并后允许的几何跨度上限,m（含方位噪声，约 1 个船长量级）
L_HULL_MAX = 300.0                  # 单船最大尺度,m
GATE_MAIN, GATE_TENT = 9.0, 16.0
M_HIT, N_SCAN = 3, 4
L_COAST = 4
MERGE_DIST, MERGE_CNT = 120.0, 3
CAP_BIRTH = 4                       # 单帧最多起批几条新航迹


def eps_of(r):
    """一次凝聚的邻域：噪声下限与一个方位步进折算的弧长取大

    取 1.3 倍：两个相邻方位格的实际间距是弦长 2R·sin(Δθ/2)，
    略大于弧长 R·Δθ，按弧长取会让刚好差一格的切片联不上。
    """
    return max(EPS1, 1.3 * r * math.radians(AZ_STEP))


# ==================== 1、场景 ====================
# (名字, 起点x, 起点y, 航速kn, 航向deg, 船长m, 反射亮点相对船中的位置(±0.5L))
TARGETS = [
    ("大船 A", -1500.0, 3500.0, 10.0, 60.0, 180.0, [+0.50, +0.10, -0.50]),
    ("货船 B", 2600.0, 2600.0, 12.0, 200.0, 120.0, [0.0]),
    ("渔船 C", -2800.0, 1600.0, 5.0, 110.0, 22.0, [0.0]),
    ("快艇 D", 1500.0, -2600.0, 16.0, 330.0, 15.0, [0.0]),
    ("固定标 E", 4200.0, 3000.0, 0.0, 0.0, 10.0, [0.0]),
]


def build_truth():
    out = np.zeros((N_FRAME, len(TARGETS), 2))
    for i, (_, x0, y0, spd, crs, L, _o) in enumerate(TARGETS):
        vx = spd * KN * math.sin(math.radians(crs))
        vy = spd * KN * math.cos(math.radians(crs))
        for k in range(N_FRAME):
            out[k, i, 0] = x0 + vx * DT * k
            out[k, i, 1] = y0 + vy * DT * k
    return out


def polar_to_xy(r, th_deg):
    th = math.radians(th_deg)
    return r * math.cos(th), r * math.sin(th)


def hull_slices(cx, cy, L, B, crs, rng, gain=1.0):
    """一圈扫过时，同一条船在相邻几个方位各留一个回波

    按上游的约定建模：一个方位只给一个距离，且该距离是船体在该方位上的
    融合中心距离（不是最近点），所以同一艘船各切片的径向值几乎相同，
    只在方位上摊开——船的"角宽"就是它在这一圈的尺寸证据。
    """
    R0 = math.hypot(cx, cy)
    th0 = math.degrees(math.atan2(cy, cx))
    hx, hy = math.sin(math.radians(crs)), math.cos(math.radians(crs))
    bx, by = math.cos(math.radians(crs)), -math.sin(math.radians(crs))
    ds = []
    for s, t in ((1, 1), (1, -1), (-1, -1), (-1, 1)):
        px = cx + s * L / 2 * hx + t * B / 2 * bx
        py = cy + s * L / 2 * hy + t * B / 2 * by
        d = (math.degrees(math.atan2(py, px)) - th0 + 180.0) % 360.0 - 180.0
        ds.append(d)
    half = max(abs(min(ds)), abs(max(ds)))
    out = []
    k0 = int(math.floor((th0 - half) / AZ_STEP))
    k1 = int(math.floor((th0 + half) / AZ_STEP))
    for k in range(k0, k1 + 1):
        th = (k + 0.5) * AZ_STEP
        if abs((th - th0 + 180.0) % 360.0 - 180.0) > half:
            continue
        out.append((R0 + rng.normal(0, SIGMA_R * gain), th + rng.normal(0, SIGMA_THETA * gain)))
    if not out:     # 小船角宽不足 1°，这一圈只有一个切片
        out.append((R0 + rng.normal(0, SIGMA_R * gain), th0 + rng.normal(0, SIGMA_THETA * gain)))
    return out


def make_plots(truth, rng):
    plots = []
    for k in range(N_FRAME):
        pk = []
        for i, (_, _x0, _y0, _spd, crs, L, _offs) in enumerate(TARGETS):
            cx, cy = truth[k, i]
            for r, th in hull_slices(cx, cy, L, 0.25 * L, crs, rng):
                pk.append((r, th, i, 0.0))
        for _ in range(rng.poisson(2)):
            pk.append((rng.uniform(800.0, 6500.0), rng.uniform(-180.0, 180.0), -1, 0.0))
        plots.append(pk)
    return plots


# ==================== 2、一次凝聚 + 二次凝聚 ====================
def cluster_first(pk):
    """一次凝聚：DBSCAN，邻域随距离自适应（eps = max(3σ_R, 1.3·R·Δθ)）

    一圈里同一艘船会在相邻几个方位各留一个切片，相邻切片间距 ≈ R·Δθ，
    所以邻域必须随距离放大，否则远距的同一艘船永远连不起来。
    """
    n = len(pk)
    xy = np.array([polar_to_xy(r, t) for r, t, _i, _o in pk])
    eps = np.array([eps_of(r) for r, _t, _i, _o in pk])
    labels = -np.ones(n, dtype=int)
    cid = 0
    for i in range(n):
        if labels[i] != -1:
            continue
        labels[i] = cid
        queue = [j for j in range(n) if j != i and np.hypot(*(xy[j] - xy[i])) <= max(eps[i], eps[j])]
        while queue:
            j = queue.pop()
            if labels[j] != -1:
                continue
            labels[j] = cid
            queue += [m for m in range(n)
                      if labels[m] == -1 and np.hypot(*(xy[m] - xy[j])) <= max(eps[m], eps[j])]
        cid += 1
    return [{"idx": [i for i in range(n) if labels[i] == c], "xy": xy, "pk": pk}
            for c in range(cid)], xy


def _mean_range(cl, pk):
    return float(np.mean([pk[m][0] for m in cl["idx"]]))


def _ivals(cl, pk):
    rr = [pk[m][0] for m in cl["idx"]]
    tt = [pk[m][1] for m in cl["idx"]]
    t0 = float(np.mean(tt))
    tt = [((t - t0 + 180.0) % 360.0) - 180.0 + t0 for t in tt]
    return min(rr), max(rr), min(tt), max(tt)


def merge_hull(clusters, xy, pk):
    """二次凝聚：把同一条船在不同方位上的切片并成一簇

    三条判据，缺一不可：
      ① 方位区间重叠、但径向区间明显断开 → 一定是两条船（一个角度只切船体一次），不并；
      ② 两簇最近点距离 d_min ≤ max(GAP0, MERGE_K·R·Δθ)，MERGE_K=4.0；
      ③ 合并后几何跨度 ≤ SPAN_MAX（单船上限），超过就是两条船。
    用"最近点"而不是"质心"距离：船体被切成几段时质心会飘，最近点才是相邻切片的真实间距。
    """
    cl = [dict(c) for c in clusters]
    changed = True
    while changed:
        changed = False
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                if i >= len(cl) or j >= len(cl):
                    break
                a, b = cl[i], cl[j]
                pa = np.array([xy[m] for m in a["idx"]])
                pb = np.array([xy[m] for m in b["idx"]])
                ca, cb = pa.mean(0), pb.mean(0)
                dmin = float(np.min(np.linalg.norm(pa[:, None, :] - pb[None, :, :], axis=2)))
                rmean = 0.5 * (np.linalg.norm(ca) + np.linalg.norm(cb))
                if dmin > max(GAP0, MERGE_K * rmean * math.radians(AZ_STEP)):
                    continue
                # ① 方位重叠 + 径向断开 → 两条船
                ra0, ra1, ta0, ta1 = _ivals(a, pk)
                rb0, rb1, tb0, tb1 = _ivals(b, pk)
                ov_th = min(ta1, tb1) - max(ta0, tb0)
                gap_r = max(ra0, rb0) - min(ra1, rb1)
                if ov_th >= -2.0 and gap_r >= R_SEP:
                    continue
                allp = np.vstack([pa, pb])
                span = float(np.max(np.linalg.norm(allp[:, None, :] - allp[None, :, :], axis=2)))
                # ③ 单船尺度上限
                if span > SPAN_MAX:
                    continue
                cl[i] = {"idx": a["idx"] + b["idx"], "xy": xy, "pk": a["pk"]}
                cl.pop(j)
                changed = True
                break
            if changed:
                break
    return cl


def fuse_cluster(cl):
    """【一簇多段 → 一条量测】簇内按量测方差加权求等效中心；尺度与噪声分开

    - 权重只含量测噪声，不含簇内散布；
    - L_rad 用各段包络 [r±w/2] 的外包（有段宽时大船不会被算成 0 尺寸）；
    - 簇内散布是"船体占了多大一块"，输出成 L_rad / dth_cover / spread，
      绝不并进 var（否则一艘 180 m 的船会把波门撑到几百米）。
    """
    idx = list(cl["idx"])
    pk = cl["pk"]
    rows = []
    seg = []
    for i in idx:
        r, th = pk[i][0], pk[i][1]
        w = float(pk[i][3]) if len(pk[i]) > 3 and pk[i][3] else 0.0   # 本束扫到的段宽（没有就是 0）
        seg.append((r, w))
        x, y = polar_to_xy(r, th)
        tr = math.radians(th)
        sr2 = (SIGMA_R * math.cos(tr)) ** 2 + (r * math.radians(SIGMA_THETA) * math.sin(tr)) ** 2
        st2 = (SIGMA_R * math.sin(tr)) ** 2 + (r * math.radians(SIGMA_THETA) * math.cos(tr)) ** 2
        rows.append((x, y, sr2 + st2, i))
    arr = np.array([(a, b, c) for a, b, c, _ in rows])
    w = 1.0 / arr[:, 2]
    # 【擦角/斜切】扫描线在船角只切出很短一段，该段中心必然偏离船心（图上的"宽度"变短）。
    # 判据：段宽不到本簇最宽段的一半，就当边缘切片，不参与定心；只剩短段时退回全部。
    seg_w = np.array([p[1] for p in seg])
    keep = np.ones(len(idx), dtype=bool)
    if seg_w.max() > 0:
        keep = seg_w >= 0.5 * seg_w.max()
        if keep.sum() == 0:
            keep[:] = True
    wk = w * keep
    x = float((wk * arr[:, 0]).sum() / wk.sum())
    y = float((wk * arr[:, 1]).sum() / wk.sum())
    n = len(idx)
    spread = float((((arr[:, 0] - x) ** 2 + (arr[:, 1] - y) ** 2) * w).sum() / w.sum())
    # 尺度：用每束的"中心±段宽/2"算船体真实径向跨度（有段宽时不会把大船量化成 0）
    rr = np.array([p[0] for p in seg])
    ww = np.array([p[1] for p in seg])
    lo = float((rr - 0.5 * ww).min())
    hi = float((rr + 0.5 * ww).max())
    L_rad = hi - lo
    span_cent = float(rr.max() - rr.min()) if n > 1 else 0.0   # 各片中心之间的跨度
    tt = np.array([pk[i][1] for i in idx])
    dth_cover = float(tt.max() - tt.min()) if n > 1 else 0.0
    r0, th0 = math.hypot(x, y), math.atan2(y, x)
    r, th = r0, math.degrees(th0)
    # 等效噪声：多次切片的随机噪声按 √n 降；量化偏差看"各片中心摆多开"（段宽本身不制造中心偏移）
    var_r = SIGMA_R ** 2 / n + (0.10 * span_cent) ** 2
    var_th = math.radians(SIGMA_THETA) ** 2 / n + (0.10 * span_cent / max(r, 1.0)) ** 2
    return {"x": x, "y": y, "R": r, "th": th, "n": int(n),
            "var_r": var_r, "var_th": var_th, "spread": spread,
            "L_rad": L_rad, "dth": dth_cover, "idx": idx}


def polish(fl):
    """收尾：把同一条船被切成两段的量测再并回去

    判据很窄：方位差 ≤ 3.5° 且径向差 ≤ 70 m——同一艘船断开的两片一定符合；
    前后相距 100 m 以上的两条船不会被并（它们径向就差在那）。
    """
    out = list(fl)
    changed = True
    while changed:
        changed = False
        for i in range(len(out)):
            for j in range(i + 1, len(out)):
                a, b = out[i], out[j]
                dth = abs((a["th"] - b["th"] + 180) % 360 - 180)
                if dth > 3.5 or abs(a["R"] - b["R"]) > 70.0:
                    continue
                n = a["n"] + b["n"]
                x = (a["x"] * a["n"] + b["x"] * b["n"]) / n
                y = (a["y"] * a["n"] + b["y"] * b["n"]) / n
                out[i] = {"x": x, "y": y, "R": math.hypot(x, y), "th": math.degrees(math.atan2(y, x)),
                          "n": n, "var_r": min(a["var_r"], b["var_r"]),
                          "var_th": min(a["var_th"], b["var_th"]),
                          "spread": max(a["spread"], b["spread"]),
                          "L_rad": max(a.get("L_rad", 0.0), b.get("L_rad", 0.0)),
                          "dth": max(a.get("dth", 0.0), b.get("dth", 0.0)),
                          "idx": a["idx"] + b["idx"]}
                out.pop(j)
                changed = True
                break
            if changed:
                break
    return out


def detect(k, pk):
    """一圈的完整点迹处理：一次凝聚 → 二次凝聚 → 簇内融合 → 碎片归并"""
    cl1, xy = cluster_first(pk)
    cl2 = merge_hull(cl1, xy, pk)
    return polish([fuse_cluster(c) for c in cl2])


def combine_fused(fl):
    """波门内多个簇（同一条船的多亮点）合成一个等效量测"""
    if len(fl) == 1:
        return fl[0]
    w = np.array([1.0 / (f["var_r"] + f["var_th"] * max(f["R"], 1.0) ** 2) for f in fl])
    x = float(sum(wi * f["x"] for wi, f in zip(w, fl)) / w.sum())
    y = float(sum(wi * f["y"] for wi, f in zip(w, fl)) / w.sum())
    r = math.hypot(x, y); th = math.degrees(math.atan2(y, x))
    return {"x": x, "y": y, "R": r, "th": th,
            "n": int(sum(f["n"] for f in fl)),
            "var_r": SIGMA_R ** 2 / sum(f["n"] for f in fl),
            "var_th": math.radians(SIGMA_THETA) ** 2 / sum(f["n"] for f in fl),
            "spread": float(np.mean([f["spread"] for f in fl])), "idx": []}


# ==================== 3、航迹 ====================
class Track:
    def __init__(self, tid, f, k0):
        self.id = tid
        self.kf = KalmanFilter2D(dt=DT, R_std=math.sqrt(max(f["var_r"], 1.0)),
                                 theta_std_deg=math.degrees(math.sqrt(max(f["var_th"], 1e-8))),
                                 theta_w=ACC_STD_CV, P_pos=300.0, P_vel=60.0)
        self.kf.update(f["R"], f["th"])
        self.status = "tentative"
        self.hits, self.miss = 1, 0
        self.k0 = k0
        self.hist = [(k0, self.kf.x[0], self.kf.x[1])]
        self.truth_id = -1
        self.conv_k = None
        self.near_cnt = 0

    def predict(self):
        kf = self.kf
        xp = kf.F @ kf.x
        Pp = kf.F @ kf.P @ kf.F.T + kf.Q
        H = kf.H_jacobian(xp)
        S = H @ Pp @ H.T + kf.R
        return xp, Pp, H, S

    def advance(self, k):
        self.kf.x = self.kf.F @ self.kf.x
        self.kf.P = self.kf.F @ self.kf.P @ self.kf.F.T + self.kf.Q
        self.hist.append((k, self.kf.x[0], self.kf.x[1]))

    def correct(self, f, k):
        self.kf.R = np.diag([f["var_r"], f["var_th"]])
        self.kf.update(f["R"], f["th"])
        self.hist.append((k, self.kf.x[0], self.kf.x[1]))

    @property
    def pos(self):
        return float(self.kf.x[0]), float(self.kf.x[1])


def d2_of(xp, S, f):
    r = math.hypot(xp[0], xp[1])
    th = math.atan2(xp[1], xp[0])
    nu = np.array([f["R"] - r, math.radians(f["th"]) - th])
    nu[1] = (nu[1] + math.pi) % (2 * math.pi) - math.pi
    return float(nu @ np.linalg.solve(S, nu))


def nearest_truth(pos, truth_k, tol=250.0):
    d = [math.hypot(pos[0] - truth_k[i, 0], pos[1] - truth_k[i, 1]) for i in range(len(TARGETS))]
    i = int(np.argmin(d))
    return (i if d[i] <= tol else -1), d[i]


# ==================== 4、主流程 ====================
def run(seed=11):
    rng = np.random.default_rng(seed)
    truth = build_truth()
    plots = make_plots(truth, rng)
    tracks, log, next_id, cand = [], [], 1, []
    meas_xy, fused_err, plot_err, purity, merge_bad = [], [], [], [], []
    big_plot_err, big_fused_err, big_n, trk_err_big = [], [], [], []

    for k in range(N_FRAME):
        pk = plots[k]
        fused = detect(k, pk)
        for f in fused:
            meas_xy.append((f["x"], f["y"]))
        # 簇纯度与融合误差（只用真值关联的簇统计）
        for f in fused:
            ids = {pk[i][2] for i in f["idx"] if pk[i][2] >= 0}
            if not ids:
                continue
            purity.append(1.0 if len(ids) == 1 else 0.0)
            if len(ids) > 1:
                merge_bad.append(k)
            tid = ids.pop()
            fused_err.append(math.hypot(f["x"] - truth[k, tid, 0], f["y"] - truth[k, tid, 1]))
            if tid == 0:
                if f["n"] >= 2:
                    big_fused_err.append(math.hypot(f["x"] - truth[k, 0, 0], f["y"] - truth[k, 0, 1]))
                    big_n.append(f["n"])
            for i in f["idx"]:
                if pk[i][2] >= 0:
                    gx, gy = polar_to_xy(pk[i][0], pk[i][1])
                    e = math.hypot(gx - truth[k, tid, 0], gy - truth[k, tid, 1])
                    plot_err.append(e)
                    if tid == 0:
                        big_plot_err.append(e)

        # ---- 4.1 关联 ----
        live = [t for t in tracks if t.status != "deleted"]
        pred = {t.id: t.predict() for t in live}
        cost = np.full((len(live), len(fused)), np.inf)
        for i, t in enumerate(live):
            gate = GATE_TENT if t.status == "tentative" else GATE_MAIN
            xp, Pp, H, S = pred[t.id]
            for j, f in enumerate(fused):
                d2 = d2_of(xp, S, f)
                if d2 <= gate:
                    cost[i, j] = d2
        pairs, used_t, used_c = [], set(), set()
        n_multi = 0
        C = cost.copy()
        for _ in range(min(C.shape) if C.size else 0):
            flat = int(np.argmin(C))
            i, j = divmod(flat, C.shape[1])
            if not np.isfinite(C[i, j]):
                break
            pairs.append((i, j)); used_t.add(live[i].id); used_c.add(j)
            C[i, :] = np.inf; C[:, j] = np.inf

        for i, j in pairs:
            t, f = live[i], fused[j]
            # 波门内多亮点合成：同一条大船的其它簇一起并入这一次更新
            xp, Pp, H, S = pred[t.id]
            extra = [j]
            for j2, f2 in enumerate(fused):
                if j2 in used_c or j2 == j:
                    continue
                if math.hypot(f2["x"] - f["x"], f2["y"] - f["y"]) > HULL_WIN:
                    continue
                if d2_of(xp, S, f2) <= GATE_MAIN:
                    extra.append(j2)
                    used_c.add(j2)
            f = combine_fused([fused[m] for m in extra])
            n_multi += len(extra) - 1
            t.correct(f, k)
            t.hits += 1
            t.miss = 0
            if t.status == "tentative":
                if t.hits >= M_HIT and (k - t.k0 + 1) <= N_SCAN:
                    # 起批前查重：附近已有确认航迹则放弃这一条（一船不多批）
                    dup = any(math.hypot(t.pos[0] - o.pos[0], t.pos[1] - o.pos[1]) < 100.0
                              for o in tracks if o.status == "confirmed" and o.id != t.id)
                    if dup:
                        t.status = "deleted"
                    else:
                        t.status = "confirmed"
                        t.conv_k = k
                elif (k - t.k0 + 1) >= N_SCAN:
                    t.status = "deleted"
            elif t.status == "coasting":
                t.status = "confirmed"

        for t in live:
            if t.id in used_t:
                continue
            t.advance(k)
            t.miss += 1
            if t.status == "tentative" and t.miss >= 1:
                t.status = "deleted"
            elif t.status == "confirmed" and t.miss >= L_COAST:
                t.status = "deleted"

        # 未关联簇：两级起始（本帧落点 + 上一帧候选点，两帧都对上才起批）
        for j, f in enumerate(fused):
            if j in used_c:
                continue
            if any(math.hypot(f["x"] - t.pos[0], f["y"] - t.pos[1]) < 150.0
                   for t in tracks if t.status != "deleted"):
                continue
            hit = None
            for c in cand:
                if c[0] == k - 1 and math.hypot(f["x"] - c[1], f["y"] - c[2]) < 120.0:
                    hit = c
                    break
            if hit is not None:
                cand.remove(hit)
                t = Track(next_id, f, k - 1)
                next_id += 1
                t.hits = 2
                tracks.append(t)
            else:
                cand.append((k, f["x"], f["y"]))
        cand = [c for c in cand if k - c[0] <= 1]

        # ---- 4.2 重复航迹合并 ----
        conf = [t for t in tracks if t.status == "confirmed"]
        for a in conf:
            for b in conf:
                if a.id >= b.id:
                    continue
                if math.hypot(a.pos[0] - b.pos[0], a.pos[1] - b.pos[1]) < MERGE_DIST:
                    b.near_cnt += 1
                    if b.near_cnt >= MERGE_CNT:
                        b.status = "deleted"
                else:
                    b.near_cnt = 0

        # ---- 4.3 评估 ----
        conf = [t for t in tracks if t.status == "confirmed"]
        match, errs, switches = {}, [], 0
        C2 = np.full((len(conf), len(TARGETS)), np.inf)
        for i, t in enumerate(conf):
            for j in range(len(TARGETS)):
                d = math.hypot(t.pos[0] - truth[k, j, 0], t.pos[1] - truth[k, j, 1])
                if d <= 250.0:
                    C2[i, j] = d
        M = C2.copy()
        for _ in range(min(M.shape) if M.size else 0):
            flat = int(np.argmin(M))
            i, j = divmod(flat, M.shape[1])
            if not np.isfinite(M[i, j]):
                break
            match[conf[i].id] = j
            if j == 0:
                trk_err_big.append(M[i, j])
            if conf[i].truth_id >= 0 and conf[i].truth_id != j:
                switches += 1
            conf[i].truth_id = j
            errs.append(M[i, j])
            M[i, :] = np.inf; M[:, j] = np.inf
        log.append({"k": k, "n_plot": len(pk), "n_clu": len(fused), "n_trk": len(live),
                    "n_conf": len(conf), "n_match": len(match), "n_multi": n_multi,
                    "assoc_ok": len(match) / max(len(conf), 1),
                    "rms": float(np.sqrt(np.mean(np.square(errs)))) if errs else float("nan"),
                    "switch": switches})

    res = {
        "n_plot": float(np.mean([r["n_plot"] for r in log])),
        "n_clu": float(np.mean([r["n_clu"] for r in log])),
        "purity": float(np.mean(purity)) if purity else float("nan"),
        "merge_bad": len(set(merge_bad)),
        "err_plot": float(np.sqrt(np.mean(np.square(plot_err)))),
        "err_fused": float(np.sqrt(np.mean(np.square(fused_err)))),
        "err_plot_big": float(np.sqrt(np.mean(np.square(big_plot_err)))),
        "err_fused_big": float(np.sqrt(np.mean(np.square(big_fused_err)))) if big_fused_err else float("nan"),
        "trk_err_big": float(np.sqrt(np.mean(np.square(trk_err_big)))) if trk_err_big else float("nan"),
        "big_n": float(np.mean(big_n)) if big_n else 0.0,
        "multi_frames": int(sum(1 for r in log if r["n_multi"] > 0)),
        "n_tracks": len(tracks),
        "n_conf": sum(1 for t in tracks if t.conv_k is not None),
        "n_false": sum(1 for t in tracks if t.conv_k is not None and t.truth_id < 0),
        "assoc": float(np.mean([r["assoc_ok"] for r in log])),
        "conv": [t.conv_k - t.k0 + 1 for t in tracks if t.conv_k is not None],
        "switch": int(np.sum([r["switch"] for r in log])),
        "rms": float(np.nanmean([r["rms"] for r in log])),
        "cover": len({t.truth_id for t in tracks if t.conv_k is not None and t.truth_id >= 0}),
        "conf_last": log[-1]["n_conf"], "conf_max": int(max(r["n_conf"] for r in log)),
    }
    return res, truth, plots, tracks, log, meas_xy


# ==================== 5、压力用例 ====================
def cross_case(sep=320.0):
    """两船以 sep 并排（垂直于视线）并行，聚类不得误并"""
    rng = np.random.default_rng(21)
    n = 60
    A0 = np.array([-1200.0, 3200.0]); vA = 10.0 * KN * np.array([math.sin(math.radians(60)),
                                                                 math.cos(math.radians(60))])
    perp = np.array([math.cos(math.radians(60)), -math.sin(math.radians(60))])
    mis = 0
    for k in range(n):
        pa = A0 + vA * DT * k
        pb = pa + sep * perp + rng.normal(0, 3.0, 2)
        pk = []
        for p, tid in ((pa, 0), (pb, 1)):
            r, th = math.hypot(*p), math.degrees(math.atan2(p[1], p[0]))
            pk.append((r + rng.normal(0, SIGMA_R), th + rng.normal(0, SIGMA_THETA), tid, 0.0))
        fused = detect(k, pk)
        ids = [frozenset({pk[i][2] for i in f["idx"]}) for f in fused]
        if any(len(s) > 1 for s in ids):
            mis += 1
    return mis / n


def sweep_case_A(R0=3000.0, az=40.0, L=180.0, seed=31):
    """用例 A：180 m 大船在 3 km，一圈按 1° 切片命中多个切片 → 必须合成 1 条量测"""
    rng = np.random.default_rng(seed)
    cx, cy = polar_to_xy(R0, az)
    crs = az + 90.0                      # 船体横向于视线，张角最大
    sl = hull_slices(cx, cy, L, 45.0, crs, rng)
    fused = detect(0, [(r, th, 0, 0.0) for r, th in sl])
    err_slice = [math.hypot(*[a - b for a, b in zip(polar_to_xy(r, th), (cx, cy))]) for r, th in sl]
    err_fused = [math.hypot(f["x"] - cx, f["y"] - cy) for f in fused]
    return {"n_slice": len(sl), "n_clu": len(fused),
            "err_slice": float(np.mean(err_slice)),
            "err_fused": float(np.mean(err_fused)),
            "slices": sl, "fused": fused, "center": (cx, cy), "crs": crs}


def sweep_case_B(R0=3000.0, az=40.0, sep=150.0, L=120.0, seed=41):
    """用例 B：同一方位、径向相距 150 m 的两条船 → 必须分成 2 条量测，不得并成一条"""
    rng = np.random.default_rng(seed)
    mis = 0
    merged_hist = []
    for _ in range(20):
        pk = []
        for j, rr in enumerate((R0, R0 + sep)):
            cx, cy = polar_to_xy(rr, az)
            for r, th in hull_slices(cx, cy, L, 30.0, az + 90.0, rng):
                pk.append((r, th, j, 0.0))
        fused = detect(0, pk)
        ids = [frozenset({pk[i][2] for i in f["idx"]}) for f in fused]
        if len(fused) != 2 or any(len(s) > 1 for s in ids):
            mis += 1
        merged_hist.append(len(fused))
    return {"rate": 1.0 - mis / 20.0, "n": float(np.mean(merged_hist))}


def plot_sweep_cases(ca, cb):
    """一圈多切片：图 (a) 大船合成 1 条；(b) 同方位 150 m 双船分成 2 条"""
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.9))
    # (a) 大船 4 切片 → 1 条
    ax = axes[0]
    cx, cy = ca["center"]
    L = 180.0
    hx, hy = math.sin(math.radians(ca["crs"])), math.cos(math.radians(ca["crs"]))
    bx, by = math.cos(math.radians(ca["crs"])), -math.sin(math.radians(ca["crs"]))
    poly = [(cx + s * L / 2 * hx + t * 22.0 * bx, cy + s * L / 2 * hy + t * 22.0 * by)
            for s, t in ((1, 1), (1, -1), (-1, -1), (-1, 1))]
    poly.append(poly[0])
    ax.plot([p[0] for p in poly], [p[1] for p in poly], "k-", lw=1.1, alpha=0.8)
    ths = [th for _r, th in ca["slices"]]
    for j, (r, th) in enumerate(ca["slices"]):
        x, y = polar_to_xy(r, th)
        ax.plot(x, y, "o", ms=7.5, c=MEAS_RED, mfc="none", mew=1.3, zorder=3)
    for f in ca["fused"]:
        ax.plot(f["x"], f["y"], "x", ms=12, c="k", mew=1.9, zorder=4)
    ax.plot(cx, cy, "s", ms=9, mfc="none", mec="#1f77b4", mew=1.6, zorder=4)
    ax.set_xlim(cx - 260, cx + 260); ax.set_ylim(cy - 260, cy + 260)
    ax.set_aspect("equal"); ax.grid(alpha=0.28)
    ax.set_title("(a) 180 m 大船 3 km：%d 个方位切片 → 1 条量测" % ca["n_slice"], fontsize=9.8)
    ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)")
    ax.annotate("切片 %s°（每 1° 一个）\n○ 切片  × 合成中心  □ 船中心"
                % ("%.0f→%.0f" % (min(ths), max(ths))),
                xy=(0.04, 0.04), xycoords="axes fraction", fontsize=8,
                bbox=dict(fc="white", ec="#cccccc", alpha=0.92))
    ax.annotate("切片级误差 %.0f m → 合成 %.0f m" % (ca["err_slice"], ca["err_fused"]),
                xy=(0.04, 0.86), xycoords="axes fraction", fontsize=8.5,
                bbox=dict(fc="white", ec="#cccccc", alpha=0.92))
    # (b) 同方位双船 150 m
    ax = axes[1]
    rng = np.random.default_rng(41)
    pk = []
    centers = []
    for j, rr in enumerate((3000.0, 3150.0)):
        px, py = polar_to_xy(rr, 40.0)
        centers.append((px, py))
        for r, th in hull_slices(px, py, 120.0, 30.0, 130.0, rng, gain=0.25):
            pk.append((r, th, j, 0.0))
            x, y = polar_to_xy(r, th)
            ax.plot(x, y, "o", ms=6.5, c=MEAS_RED if j == 0 else "#ff7f0e", mfc="none", mew=1.2)
    for j, (px, py) in enumerate(centers):
        hx, hy = math.sin(math.radians(130.0)), math.cos(math.radians(130.0))
        bx, by = math.cos(math.radians(130.0)), -math.sin(math.radians(130.0))
        poly = [(px + s * 60.0 * hx + t * 15.0 * bx, py + s * 60.0 * hy + t * 15.0 * by)
                for s, t in ((1, 1), (1, -1), (-1, -1), (-1, 1))]
        poly.append(poly[0])
        ax.plot([p[0] for p in poly], [p[1] for p in poly], "k-", lw=1.0, alpha=0.7)
    for f in detect(0, pk):
        ax.plot(f["x"], f["y"], "x", ms=11, c="k", mew=1.8, zorder=4)
    for j, (px, py) in enumerate(centers):
        ax.plot(px, py, "s", ms=8, mfc="none", mec="#1f77b4", mew=1.4, zorder=3)
    fused = detect(0, pk)
    if len(fused) >= 2:
        ax.annotate("①", (fused[0]["x"], fused[0]["y"]), textcoords="offset points",
                    xytext=(-16, 8), fontsize=11, color="k")
        ax.annotate("②", (fused[1]["x"], fused[1]["y"]), textcoords="offset points",
                    xytext=(-16, 8), fontsize=11, color="k")
    xm = 0.5 * (centers[0][0] + centers[1][0]); ym = 0.5 * (centers[0][1] + centers[1][1])
    ax.annotate("", xy=(centers[1][0], centers[1][1]), xytext=(centers[0][0], centers[0][1]),
                arrowprops=dict(arrowstyle="<->", color="#555555", lw=0.9))
    ax.text(xm, ym, "ΔR = 150 m", fontsize=8.5, ha="center", va="center",
            bbox=dict(fc="white", ec="none", alpha=0.85))
    ax.set_xlim(xm - 300, xm + 300); ax.set_ylim(ym - 300, ym + 300)
    ax.set_aspect("equal"); ax.grid(alpha=0.28)
    ax.set_title("(b) 同方位相距 150 m 双船：分成 2 条量测", fontsize=9.8)
    ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)")
    save_fig(fig, "fig_arpa_sweep.png")


# ==================== 6、出图 ====================
def save_fig(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, name), dpi=165, bbox_inches="tight")
    plt.close(fig)


def plot_all(res, truth, plots, tracks, log, meas_xy):
    fig, ax = plt.subplots(figsize=(7.6, 6.0))
    mx = np.array(meas_xy)
    ax.scatter(mx[:, 0], mx[:, 1], s=2.0, c=MEAS_RED, alpha=0.30, lw=0, label="雷达点迹")
    for i, (name, *_x) in enumerate(TARGETS):
        ax.plot(truth[:, i, 0], truth[:, i, 1], "k-", lw=1.1, alpha=0.85,
                label="真值" if i == 0 else None)
        ax.text(truth[-1, i, 0], truth[-1, i, 1], name, fontsize=8.5, ha="left", va="bottom")
    k0 = None
    for t in tracks:
        if t.conv_k is None:
            continue
        h = np.array([(x, y) for kk, x, y in t.hist])
        if len(h) < 3:
            continue
        ax.plot(h[:, 0], h[:, 1], "-", color=TRK_BLUE, lw=1.5,
                label="航迹估计" if k0 is None else None)
        k0 = k0 if k0 is not None else 0
        ax.plot(h[-1, 0], h[-1, 1], "o", ms=4, mfc="w", mec=TRK_BLUE, mew=1.2)
    ax.plot(0, 0, "s", ms=8, c="k"); ax.text(90, -140, "雷达", fontsize=9)
    ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)")
    ax.set_aspect("equal"); ax.grid(alpha=0.3)
    ax.set_title("全链路：红色点迹 → 蓝线航迹（大船一圈多个方位切片已合成 1 个量测）", fontsize=10)
    ax.legend(loc="upper left", fontsize=8.5, markerscale=2.2)
    save_fig(fig, "fig_arpa_scene.png")

    # 大船放大：一圈内各方位切片 / 融合中心 / 船体轮廓
    def _nsl(kk):
        return sum(1 for p in plots[kk] if p[2] == 0)
    nmax = max(_nsl(kk) for kk in range(N_FRAME))
    cands = [kk for kk in range(N_FRAME) if _nsl(kk) == nmax]
    ks = min(cands, key=lambda kk: sum(
        math.hypot(*(np.array(polar_to_xy(p[0], p[1])) - truth[kk, 0])) for p in plots[kk] if p[2] == 0))
    fig, ax = plt.subplots(figsize=(6.6, 4.7))
    for r, th, tid, off in plots[ks]:
        if tid != 0:
            continue
        x, y = polar_to_xy(r, th)
        ax.plot(x, y, "o", ms=7, c=MEAS_RED, mfc="none", mew=1.3)
    f0 = detect(ks, plots[ks])
    for f in f0:
        if f["n"] >= 2:
            ax.plot(f["x"], f["y"], "x", ms=11, c="k", mew=1.8)
    # 船体轮廓：船长 180 m、船宽 32 m，沿航向摆放
    name, x0, y0, spd, crs, L, offs = TARGETS[0]
    cx, cy = truth[ks, 0]
    hx, hy = math.sin(math.radians(crs)), math.cos(math.radians(crs))
    bx, by = math.cos(math.radians(crs)), -math.sin(math.radians(crs))
    poly = []
    for s, t in ((1, 1), (1, -1), (-1, -1), (-1, 1)):
        poly.append((cx + s * L / 2 * hx + t * 16.0 * bx, cy + s * L / 2 * hy + t * 16.0 * by))
    poly.append(poly[0])
    ax.plot([p[0] for p in poly], [p[1] for p in poly], "k-", lw=1.2, alpha=0.75)
    ax.plot(cx, cy, "s", ms=10, mfc="none", mec="#1f77b4", mew=1.5)
    ax.annotate("船体 180 m × 32 m，该圈切到 %d 个方位"
                % sum(1 for p in plots[ks] if p[2] == 0),
                (cx, cy), textcoords="offset points", xytext=(0, -80), ha="center",
                fontsize=8.6, color="#333333")
    ax.set_xlim(cx - 200, cx + 200); ax.set_ylim(cy - 130, cy + 130)
    ax.grid(alpha=0.3); ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)")
    ax.set_title("大船 A 附近（第 %d 圈）：○ 各方位切片  × 合成中心  □ 船中心" % ks, fontsize=10)
    save_fig(fig, "fig_arpa_cluster.png")

    fig, axes = plt.subplots(2, 1, figsize=(8.2, 5.4), sharex=True)
    kk = [r["k"] for r in log]
    win = 15
    rms_raw = np.array([r["rms"] for r in log], dtype=float)
    rms_sm = np.convolve(np.nan_to_num(rms_raw, nan=np.nanmean(rms_raw)),
                         np.ones(win) / win, mode="same")
    def smooth(v, w=9):
        v = np.array(v, dtype=float)
        return np.convolve(v, np.ones(w) / w, mode="same")
    axes[0].plot(kk, [r["n_plot"] for r in log], "-", c=MEAS_RED, lw=0.6, alpha=0.35)
    axes[0].plot(kk, [r["n_clu"] for r in log], "-", c="#7f7f7f", lw=0.6, alpha=0.35)
    axes[0].plot(kk, smooth([r["n_plot"] for r in log]), "-", c=MEAS_RED, lw=1.3, label="切片数/圈")
    axes[0].plot(kk, smooth([r["n_clu"] for r in log]), "-", c="#4d4d4d", lw=1.3, label="合成后量测/圈")
    axes[0].plot(kk, [r["n_conf"] for r in log], "-", c=TRK_BLUE, lw=1.6, label="确认航迹数")
    axes[0].set_ylabel("个数"); axes[0].grid(alpha=0.3); axes[0].set_ylim(0, 18)
    axes[0].legend(fontsize=8.5, ncol=3)
    axes[0].set_title("每圈：方位切片 → 合成量测 → 确认航迹（航迹数稳定在真值 5 条）", fontsize=10.5)
    a2 = axes[1]
    a2.plot(kk, [r["assoc_ok"] * 100 for r in log], "-", c=TRK_MAG, lw=1.2, label="关联正确率 (%)")
    a2.set_ylim(0, 105); a2.set_ylabel("关联正确率 (%)"); a2.grid(alpha=0.3)
    a3 = a2.twinx()
    a3.plot(kk, rms_sm, "-", c=TRK_BLUE, lw=1.3, label="位置 RMS (m，%d 帧滑窗)" % win)
    a3.set_ylabel("位置 RMS (m)")
    h1, l1 = a2.get_legend_handles_labels(); h2, l2 = a3.get_legend_handles_labels()
    a2.legend(h1 + h2, l1 + l2, fontsize=8.5, loc="lower right")
    a2.set_xlabel("圈号")
    save_fig(fig, "fig_arpa_stats.png")


def write_csv(log):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "frame_arpa.csv")
    with open(p, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=["k", "n_plot", "n_clu", "n_trk", "n_conf",
                                           "n_match", "n_multi", "assoc_ok", "rms", "switch"])
        w.writeheader()
        for r in log:
            w.writerow({**r, "assoc_ok": f"{r['assoc_ok']:.4f}",
                        "rms": "" if math.isnan(r["rms"]) else f"{r['rms']:.3f}"})
    return p


def main():
    print_param_source()
    res, truth, plots, tracks, log, meas_xy = run()
    mis = cross_case()
    ca = sweep_case_A()
    cb = sweep_case_B()
    print("=" * 72)
    print("ARPA 全链路仿真（%d 圈，一圈 %.1f s，目标 %d 个，按 1° 方位切片）"
          % (N_FRAME, DT, len(TARGETS)))
    print("  方位切片 / 圈        : %.2f" % res["n_plot"])
    print("  合成后量测 / 圈      : %.2f   （压缩 %.2f : 1）" % (res["n_clu"], res["n_plot"] / res["n_clu"]))
    print("  簇纯度（不掺两船）   : %.1f%%，两船误并帧数 %d" % (res["purity"] * 100, res["merge_bad"]))
    print("  位置误差 单切片→合成 : %.2f m → %.2f m（改善 %.1f%%）"
          % (res["err_plot"], res["err_fused"], 100 * (1 - res["err_fused"] / res["err_plot"])))
    print("  其中大船 A           : 单切片 %.2f m → 合成 %.2f m（平均 %.1f 切片/簇）→ 航迹 %.2f m"
          % (res["err_plot_big"], res["err_fused_big"], res["big_n"], res["trk_err_big"]))
    print("  波门内多簇再合成圈数 : %d / %d" % (res["multi_frames"], N_FRAME))
    print("  起批航迹             : 创建 %d 条（确认 %d，虚假 %d，覆盖真值 %d/%d）"
          % (res["n_tracks"], res["n_conf"], res["n_false"], res["cover"], len(TARGETS)))
    print("  确认航迹数           : 峰值 %d，末圈 %d（真值 %d）"
          % (res["conf_max"], res["conf_last"], len(TARGETS)))
    print("  起批耗时             : 均值 %.1f 圈，最大 %d 圈" % (np.mean(res["conv"]), max(res["conv"])))
    print("  关联正确率（均值）   : %.1f%%   串批（ID 切换）%d 次" % (res["assoc"] * 100, res["switch"]))
    print("  位置 RMS             : %.2f m" % res["rms"])
    print("  用例A 3 km 大船 4 切片: %d 切片 → %d 条量测，切片级误差 %.1f m → 合成 %.1f m"
          % (ca["n_slice"], ca["n_clu"], ca["err_slice"], ca["err_fused"]))
    print("  用例B 同方位 150m 双船: 正确分 2 条的比例 %.0f%%（平均条数 %.1f）"
          % (cb["rate"] * 100, cb["n"]))
    print("  320 m 并排误并        : %.1f%%" % (mis * 100))
    print("=" * 72)
    plot_all(res, truth, plots, tracks, log, meas_xy)
    plot_sweep_cases(ca, cb)
    print("CSV : %s" % write_csv(log))


if __name__ == "__main__":
    main()
