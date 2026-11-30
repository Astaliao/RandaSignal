# -*- coding: utf-8 -*-
"""9 工位分步效果图：每步一张，图上标注该步关键输出量。

对应 doc/ARPA算法全解.md §2~§10。仿真数据有真值可着色；滤波/管理段走生产链路
rr.Chain（TrackAPI 内部那份 CA EKF），与真机同一份实现。

输出：doc/res/steps/step1_cluster.png ... step9_output.png
注意：图上数学符号一律用 ASCII 拼写（SimHei 缺 上标/下标/≤≥ 等字形）。
"""
import os
import sys
import math
import io
import contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
KF = os.path.dirname(HERE)
CORE = os.path.join(KF, "core")
for _p in (KF, CORE, os.path.join(KF, "run"), os.path.join(KF, "io")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Polygon, Circle
import numpy as np

import arpa_pipeline as ap
import run_real as rr
from track_api import TrackAPI

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

OUT = os.path.join(ap.ROOT, "doc", "res", "steps")
os.makedirs(OUT, exist_ok=True)

C_SL = "#d62728"
C_FUSE = "#e6550d"
C_TRK = "#1f77b4"
C_TRUTH = "#333333"
CLUSTER = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#8c564b",
           "#17becf", "#bcbd22", "#e377c2", "#7f7f7f"]


# ------------------------- 公共画法 -------------------------
def cov_ellipse(ax, cx, cy, Pxy, n_std=3.0, fc=C_TRK, ec=C_TRK, alpha=0.12,
                lw=1.1, ls="-"):
    vals, vecs = np.linalg.eigh(Pxy)
    vals = np.maximum(vals, 1e-6)
    ang = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))
    w, h = 2 * n_std * np.sqrt(vals)
    e = Ellipse((cx, cy), w, h, angle=ang, fc=fc, ec=ec, lw=lw, ls=ls,
                alpha=alpha, zorder=2)
    ax.add_patch(e)
    return e


def hull(cx, cy, L, B, crs_deg):
    hx, hy = math.sin(math.radians(crs_deg)), math.cos(math.radians(crs_deg))
    bx, by = math.cos(math.radians(crs_deg)), -math.sin(math.radians(crs_deg))
    return [(cx + s * L / 2 * hx + t * B / 2 * bx,
             cy + s * L / 2 * hy + t * B / 2 * by)
            for s, t in ((1, 1), (1, -1), (-1, -1), (-1, 1))]


def valid(p, rmin=200.0, rmax=12000.0):
    return rmin < p[0] < rmax


def history(chain, tid):
    return [(r["k"], r["x"], r["y"]) for r in chain.rows if r["id"] == tid]


def pick_circle(plots, i):
    ns = [sum(1 for p in plots[k] if p[2] == i and valid(p))
          for k in range(ap.N_FRAME)]
    best = max(ns[ap.N_FRAME // 2:])
    cands = [k for k in range(ap.N_FRAME // 2, ap.N_FRAME) if ns[k] == best]
    return (max(cands) if cands else ap.N_FRAME // 2), ns


def setup_ax(ax, title, xlabel="x (m)", ylabel="y (m)"):
    ax.set_title(title, fontsize=10.0, color="#0f3f63")
    ax.grid(alpha=0.25, ls="--", lw=0.5)
    ax.set_aspect("equal")
    ax.set_xlabel(xlabel, fontsize=8.5)
    ax.set_ylabel(ylabel, fontsize=8.5)
    ax.tick_params(labelsize=8)


def note_box(ax, text, xy=(0.03, 0.97), fs=8.2, color="#13456b", ha="left"):
    va = "top" if xy[1] > 0.5 else "bottom"
    ax.text(xy[0], xy[1], text, va=va, ha=ha, fontsize=fs, color=color,
            linespacing=1.55, transform=ax.transAxes,
            bbox=dict(fc="white", ec="#cccccc", alpha=0.93, pad=5))


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("  · %s" % name)


# ------------------------- 数据准备 -------------------------
def load():
    with contextlib.redirect_stdout(io.StringIO()):
        res, truth, plots, _ap_tracks, log, _meas = ap.run()
    api = TrackAPI(dt=ap.DT, model="ca")
    pkts = []
    for k in range(ap.N_FRAME):
        pkts.append(api.frame(plots[k], k=k))
    api.close()
    return res, truth, plots, api.chain, pkts, log


# ==================== S1 一次凝聚 ====================
def fig_s1(plots, truth):
    i = 0
    kk, ns = pick_circle(plots, i)
    pk = [p for p in plots[kk] if valid(p)]
    cl1, xy = ap.cluster_first(pk)
    fig, ax = plt.subplots(figsize=(7.0, 6.6))
    RNG = 5500.0
    ax.set_xlim(-RNG, RNG); ax.set_ylim(-RNG, RNG)
    for ci, cl in enumerate(cl1):
        c = CLUSTER[ci % len(CLUSTER)]
        multi = len(cl["idx"]) >= 2
        for m in cl["idx"]:
            ax.plot(xy[m, 0], xy[m, 1], "o", ms=8 if multi else 5,
                    mfc="none", mec=c, mew=1.4 if multi else 1.0, zorder=3)
        mx = np.mean(xy[cl["idx"], 0]); my = np.mean(xy[cl["idx"], 1])
        if multi:
            ax.text(mx, my, str(ci + 1), ha="center", va="center", fontsize=8.5,
                    color=c, fontweight="bold", zorder=4)
    note_box(ax,
             "S1 一次凝聚（区域生长编组）\n"
             "本圈切片 %d 片 → 簇 %d 个（多片簇标号①②③，单点为虚警）\n"
             "邻域 eps = max(3*sigma_R, 1.3*R*dtheta)，dtheta=1 deg\n"
             "同色同簇；只保证连得上，是否同船交 S2" % (len(pk), len(cl1)))
    setup_ax(ax, "S1 一次凝聚：相邻切片按自适应邻域连成簇（第 %d 圈全景）" % kk)
    save(fig, "step1_cluster.png")


# ==================== S2 二次凝聚 ====================
def fig_s2(plots, truth):
    i = 0
    kk, _ = pick_circle(plots, i)
    pk = [p for p in plots[kk] if valid(p)]
    cl1, xy = ap.cluster_first(pk)
    cl2 = ap.merge_hull(cl1, xy, pk)
    RNG = 5500.0
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.8))
    for ax, cls, ttl in ((axes[0], cl1, "合并前：S1 单链簇"),
                         (axes[1], cl2, "合并后：S2 大簇")):
        ax.set_xlim(-RNG, RNG); ax.set_ylim(-RNG, RNG)
        for ci, cl in enumerate(cls):
            c = CLUSTER[ci % len(CLUSTER)]
            for m in cl["idx"]:
                ax.plot(xy[m, 0], xy[m, 1], "o", ms=7, mfc="none", mec=c, mew=1.3)
        setup_ax(ax, "%s（%d 簇）" % (ttl, len(cls)))
    note_box(axes[0],
             "判据（同时成立才并）:\n"
             "1) 最近点 dmin <= max(120 m, 4*Rbar*dtheta)\n"
             "2) 方位重叠且径向断开 >=80 m -> 两船, 不并\n"
             "3) 合并后跨度 <=360 m")
    note_box(axes[1], "输出：%d 个大簇\n（同船多簇并回一条）" % len(cl2))
    fig.suptitle("S2 二次凝聚：同船断开的多簇按三条判据合并（第 %d 圈全景）" % kk,
                 fontsize=12, color="#0f3f63")
    save(fig, "step2_merge.png")


# ==================== S3 簇内融合 ====================
def fig_s3(plots, truth):
    i = 0
    kk, ns = pick_circle(plots, i)
    cx, cy = truth[kk, i]
    name, _x0, _y0, _spd, crs, L, _off = ap.TARGETS[i]
    fused = ap.detect(kk, plots[kk])
    f0 = min(fused, key=lambda f: math.hypot(f["x"] - cx, f["y"] - cy))
    R = f0["R"]; th = math.radians(f0["th"])
    er = np.array([math.cos(th), math.sin(th)])
    et = np.array([-math.sin(th), math.cos(th)])
    Pxy = (f0["var_r"] * np.outer(er, er)
           + (f0["var_th"] * R * R) * np.outer(et, et))

    fig, ax = plt.subplots(figsize=(6.6, 6.6))
    win = max(260.0, 2.4 * L)
    ax.set_xlim(cx - win, cx + win); ax.set_ylim(cy - win, cy + win)
    ax.add_patch(Polygon(hull(cx, cy, L, 0.25 * L, crs), closed=True,
                         fc="#f2f2f2", ec="#777", lw=1.0, zorder=1))
    for r, thv, tid, _o in plots[kk]:
        if tid != i or not valid((r, thv, tid, _o)):
            continue
        x, y = ap.polar_to_xy(r, thv)
        ax.plot(x, y, "o", ms=8, mfc="none", mec=C_SL, mew=1.4, zorder=3)
    cov_ellipse(ax, f0["x"], f0["y"], Pxy, n_std=2.0, fc=C_FUSE, ec=C_FUSE, alpha=0.16)
    ax.plot(f0["x"], f0["y"], "x", ms=13, mew=2.4, color=C_FUSE, zorder=5)
    ax.plot(cx, cy, "s", ms=10, mfc="none", mec=C_TRK, mew=1.6, zorder=4)
    err = math.hypot(f0["x"] - cx, f0["y"] - cy)
    note_box(ax,
             "S3 簇内融合（加权质心 BLUE）\n"
             "输入：本簇 n = %d 片\n"
             "输出中心: x=%.0f, y=%.0f m\n"
             "sigma_R = %.1f m, sigma_theta = %.2f deg\n"
             "尺度 L_rad=%.0f m, spread=%.1f m (不进方差)\n"
             "合成误差 %.1f m" % (f0["n"], f0["x"], f0["y"],
                                  math.sqrt(f0["var_r"]),
                                  math.degrees(math.sqrt(f0["var_th"])),
                                  f0["L_rad"], math.sqrt(f0["spread"]), err))
    setup_ax(ax, "S3 簇内融合：多片 -> 1 条带方差量测（%s，第 %d 圈）" % (name, kk))
    save(fig, "step3_fuse.png")


# ==================== S4 碎片归并 ====================
def fig_s4(plots):
    best = None
    for kk in range(ap.N_FRAME // 2, ap.N_FRAME):
        cl1, xy = ap.cluster_first(plots[kk])
        cl2 = ap.merge_hull(cl1, xy, plots[kk])
        raw = [ap.fuse_cluster(c) for c in cl2]
        pol = ap.polish(raw)
        best = (kk, raw, pol)
        if len(pol) < len(raw):
            break
    kk, raw, pol = best
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.8))
    for ax, fl, ttl in ((axes[0], raw, "polish 前：融合量测"),
                        (axes[1], pol, "polish 后：碎片归并")):
        for f in fl:
            ax.plot(f["x"], f["y"], "x", ms=11, mew=2.0, color=C_FUSE)
            ax.text(f["x"], f["y"] + 30, "n=%d" % f["n"], ha="center",
                    fontsize=7.5, color="#555")
        setup_ax(ax, "%s（%d 条）" % (ttl, len(fl)))
    note_box(axes[0],
             "S4 碎片归并判据（宁窄勿宽）:\n"
             "|wrap180(th_A-th_B)| <= 3.5 deg\n"
             "且 |R_A-R_B| <= 70 m -> 按片数加权合并\n"
             "前后相距 >=100 m 的两条船不会被并")
    merged = len(pol) < len(raw)
    note_box(axes[1],
             ("输出：%d -> %d 条量测（合并 %d 段）\n交 S5 预测 / S6 关联"
              % (len(raw), len(pol), len(raw) - len(pol))) if merged else
             "本圈无满足判据的碎片\n前后均 %d 条（交 S5 / S6）" % len(pol))
    fig.suptitle("S4 碎片归并：同船被切开的两段再并一次（第 %d 圈）" % kk,
                 fontsize=12, color="#0f3f63")
    save(fig, "step4_polish.png")


# ==================== S5 预测 ====================
def fig_s5(chain, truth, plots):
    trks = [t for t in chain.tracks if t.status == "confirmed"
            and len(history(chain, t.id)) > 30]
    t = trks[0]
    hist = history(chain, t.id)
    kk = hist[-1][0]
    kf = t.kf
    xp = kf.F @ kf.x
    Pp = kf.F @ kf.P @ kf.F.T + kf.Q
    Pxy = Pp[:2, :2]
    h = np.array([(x, y) for _k, x, y in hist])
    fig, ax = plt.subplots(figsize=(6.6, 6.6))
    ax.plot(h[:, 0], h[:, 1], "-", color=C_TRK, lw=1.4, alpha=0.6, label="历史航迹")
    ax.plot(kf.x[0], kf.x[1], "o", ms=9, mfc=C_TRK, mec="w", mew=1.2, label="上一圈估计 x")
    cov_ellipse(ax, xp[0], xp[1], Pxy, n_std=3.0, fc=C_TRK, ec=C_TRK, alpha=0.12)
    ax.plot(xp[0], xp[1], "D", ms=10, mfc="white", mec=C_TRK, mew=1.6, label="预测点 x_pred")
    for f in chain.meas_all:
        if f[0] == kk:
            ax.plot(f[1], f[2], "x", ms=9, color=C_FUSE, alpha=0.5)
    note_box(ax,
             "S5 预测（不改历史）\n"
             "状态预测: x_pred = F*x\n"
             "协方差预测: P_pred = F*P*F^T + Q\n"
             "雅可比 H 在 x_pred 处线性化\n"
             "新息协方差: S = H*P_pred*H^T + R\n"
             "蓝椭圆: P_pred 的 3 sigma 位置不确定度")
    setup_ax(ax, "S5 预测：航迹按模型推到本圈（航迹 %02d，第 %d 圈）" % (t.id, kk))
    ax.legend(loc="best", fontsize=8)
    save(fig, "step5_predict.png")


# ==================== S6 关联 ====================
def fig_s6(chain, truth):
    live = [t for t in chain.tracks if t.status != "deleted"]
    kk = chain.rows[-1]["k"]
    meas = []
    for f in chain.meas_all:
        if f[0] != kk:
            continue
        x, y, n = f[1], f[2], f[3]
        meas.append(dict(x=x, y=y, n=n, R=math.hypot(x, y),
                         th=math.degrees(math.atan2(y, x))))
    pred = {t.id: t.predict() for t in live}
    fig, ax = plt.subplots(figsize=(8.4, 6.4))
    for t in live:
        xp, S = pred[t.id]
        cov_ellipse(ax, xp[0], xp[1], t.kf.P[:2, :2], n_std=3.0,
                    fc=C_TRK, ec=C_TRK, alpha=0.08, ls="--")
        ax.plot(xp[0], xp[1], "D", ms=8, mfc="white", mec=C_TRK, mew=1.4)
    for j, f in enumerate(meas):
        ax.plot(f["x"], f["y"], "x", ms=11, mew=2.0, color="#bbbbbb")
    C = np.full((len(live), len(meas)), np.inf)
    for i, t in enumerate(live):
        xp, S = pred[t.id]
        for j, f in enumerate(meas):
            d2 = rr.d2_of(xp, S, f)
            if d2 <= (chain.gate_tent if t.status == "tentative" else chain.gate_main):
                C[i, j] = d2
    pairs = []
    Cc = C.copy()
    while Cc.size and len(pairs) < min(Cc.shape):
        flat = int(np.argmin(Cc))
        if not np.isfinite(Cc.flat[flat]):
            break
        i, j = divmod(flat, Cc.shape[1])
        pairs.append((i, j, C[i, j]))
        Cc[i, :] = np.inf; Cc[:, j] = np.inf
    for i, j, d2 in pairs:
        xp, _ = pred[live[i].id]
        ax.plot([xp[0], meas[j]["x"]], [xp[1], meas[j]["y"]], "-",
                color=C_TRK, lw=1.2, alpha=0.7)
        ax.plot(meas[j]["x"], meas[j]["y"], "x", ms=11, mew=2.2, color=C_FUSE)
        ax.text(0.5 * (xp[0] + meas[j]["x"]) + 40,
                0.5 * (xp[1] + meas[j]["y"]) + 40,
                "d2=%.1f" % d2, fontsize=7.5, color=C_TRK)
    note_box(ax,
             "S6 关联（马氏波门 + 贪心 1 对 1）\n"
             "残差 nu = z - h(x_pred)，角度环绕到 +/-pi\n"
             "d2 = nu^T * S^-1 * nu\n"
             "门限: 确认航迹 d2<=9 (98.9%)\n"
             "临时航迹 d2<=16 (99.97%)\n"
             "蓝虚线椭圆: 3 sigma 波门；连线: 成功配对；灰叉: 未关联",
             xy=(0.97, 0.03), ha="right")
    setup_ax(ax, "S6 波门关联：预测 <-> 量测 一对一配对（第 %d 圈）" % kk)
    save(fig, "step6_assoc.png")


# ==================== S7 更新 ====================
def fig_s7(chain, truth):
    trks = [t for t in chain.tracks if t.status == "confirmed"
            and len(history(chain, t.id)) > 30]
    t = trks[0]
    kf = t.kf
    hist = history(chain, t.id)
    kk = hist[-1][0]
    xp, S = t.predict()
    meas = [f for f in chain.meas_all if f[0] == kk]
    f = min(meas, key=lambda f: math.hypot(f[1] - xp[0], f[2] - xp[1]))
    z = np.array([f[1], f[2]])
    x_after = kf.x.copy()
    nu = z - xp[:2]
    fig, ax = plt.subplots(figsize=(6.6, 6.6))
    h = np.array([(x, y) for _k, x, y in hist])
    ax.plot(h[:, 0], h[:, 1], "-", color=C_TRK, lw=1.4, alpha=0.55)
    ax.plot(xp[0], xp[1], "D", ms=10, mfc="white", mec="#8a6d3b", mew=1.6, label="预测 x_pred")
    ax.plot(z[0], z[1], "x", ms=12, mew=2.2, color=C_FUSE, label="量测 z")
    ax.annotate("", xy=z, xytext=xp[:2],
                arrowprops=dict(arrowstyle="->", color="#8a6d3b", lw=1.1))
    ax.plot(x_after[0], x_after[1], "o", ms=10, mfc=C_TRK, mec="w", mew=1.3,
            label="更新后 x")
    win = 350.0
    ax.set_xlim(x_after[0] - win, x_after[0] + win)
    ax.set_ylim(x_after[1] - win, x_after[1] + win)
    note_box(ax,
             "S7 更新（最小均方误差）\n"
             "新息协方差: S = H*P_pred*H^T + R\n"
             "增益: K = P_pred*H^T*S^-1\n"
             "状态更新: x = x_pred + K*nu\n"
             "协方差: P=(I-KH)P_pred(I-KH)^T+KRK^T (Joseph)\n"
             "新息 nu = (%.1f, %.1f) m" % (nu[0], nu[1]),
             xy=(0.97, 0.03), ha="right")
    setup_ax(ax, "S7 更新：EKF（Joseph）修正状态（航迹 %02d，第 %d 圈）" % (t.id, kk))
    ax.legend(loc="best", fontsize=8)
    save(fig, "step7_update.png")


# ==================== S8 航迹管理 ====================
def fig_s8(chain, truth):
    st_color = {"confirmed": C_TRK, "tentative": "#e0a214",
                "coasting": "#8c564b", "deleted": "#bbbbbb"}
    fig, ax = plt.subplots(figsize=(8.8, 6.6))
    for j, (_nm, *_) in enumerate(ap.TARGETS):
        ax.plot(truth[:, j, 0], truth[:, j, 1], "--", color="#cccccc", lw=0.9)
    for t in chain.tracks:
        hist = history(chain, t.id)
        if not hist:
            continue
        h = np.array([(x, y) for _k, x, y in hist])
        c = st_color.get(t.status, "#999")
        ax.plot(h[:, 0], h[:, 1], "-", color=c, lw=1.6)
        ax.text(h[-1, 0], h[-1, 1], "%02d" % t.id, fontsize=8, color=c,
                fontweight="bold")
    ax.plot(0, 0, "s", ms=9, color="k")
    note_box(ax,
             "S8 航迹管理（状态机）\n"
             "M/N 起批: 4 圈内命中 3 次 -> confirmed\n"
             "临时漏 1 圈即删；确认漏 %d 圈 -> 删除\n"
             "未关联: advance 外推, 转 coasting\n"
             "查重: 150 m 不起批; 120 m x 3 圈去重\n"
             "线色: 蓝=确认  黄=临时  棕=外推" % ap.L_COAST)
    setup_ax(ax, "S8 航迹管理：起批 / 确认 / 外推 / 删除 / 去重（全程 240 圈）")
    save(fig, "step8_manage.png")


# ==================== S9 输出 ====================
def fig_s9(chain, log):
    kk = [r["k"] for r in log]
    fig, axes = plt.subplots(2, 1, figsize=(9.2, 6.4), sharex=True)
    a1 = axes[0]
    a1.plot(kk, [r["n_plot"] for r in log], "-", c=C_SL, lw=0.7, alpha=0.35)
    a1.plot(kk, [r["n_clu"] for r in log], "-", c="#7f7f7f", lw=0.7, alpha=0.35)
    a1.plot(kk, [r["n_conf"] for r in log], "-", c=C_TRK, lw=1.6, label="确认航迹数")
    a1.set_ylabel("个数"); a1.grid(alpha=0.3); a1.legend(fontsize=8, loc="upper right")
    a1.set_ylim(0, 20)
    a1.set_title("S9 输出：每圈切片 -> 量测 -> 确认航迹（尖峰为原点附近坏数据，已截断）")
    a2 = axes[1]
    a2.plot(kk, [r["assoc_ok"] * 100 for r in log], "-", color=C_TRK, lw=1.2,
            label="关联正确率 (%)")
    a2.set_ylim(0, 105); a2.set_ylabel("关联正确率 %"); a2.grid(alpha=0.3)
    a3 = a2.twinx()
    rms = np.array([r["rms"] for r in log], dtype=float)
    a3.plot(kk, np.convolve(np.nan_to_num(rms, nan=np.nanmean(rms)),
                            np.ones(15) / 15, mode="same"),
            "-", color="#c0504d", lw=1.3, label="位置 RMS (m)")
    a2.set_xlabel("圈号 k")
    h1, l1 = a2.get_legend_handles_labels(); h2, l2 = a3.get_legend_handles_labels()
    a2.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower right")
    fig.text(0.01, 0.01,
             "对外 pkt: plots[] 切片 / meas[] 融合中心 / tracks[] (位置-航速-航向-hits-miss-hist) / stats 计数 / window 量程",
             fontsize=8.2, color="#13456b")
    save(fig, "step9_output.png")


def main():
    print("加载仿真 + 生产链路(CA) ...")
    res, truth, plots, chain, pkts, log = load()
    print("  确认 %d 条 · 关联 %.1f%% · RMS %.1f m"
          % (res["n_conf"], res["assoc"] * 100, res["rms"]))
    fig_s1(plots, truth)
    fig_s2(plots, truth)
    fig_s3(plots, truth)
    fig_s4(plots)
    fig_s5(chain, truth, plots)
    fig_s6(chain, truth)
    fig_s7(chain, truth)
    fig_s8(chain, truth)
    fig_s9(chain, log)
    print("完成：%s" % OUT)


if __name__ == "__main__":
    main()
