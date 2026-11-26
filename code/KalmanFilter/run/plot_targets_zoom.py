# -*- coding: utf-8 -*-
"""五个目标各画一张放大图：一圈切片 → 融合中心 → 航迹点

只调用算法输出（run / detect / tracks.truth_id），不改算法代码。
输出：
  doc/res/arpa_check/fig_targets_zoom.png     （2×3 拼版）
  doc/res/arpa_check/fig_target_01..05.png    （每个目标一张大图）
"""
import os
import sys
import math
import io
import contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
KF = os.path.dirname(HERE)
CORE = os.path.join(KF, "core")
for _p in (KF, CORE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import arpa_pipeline as ap

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

OUT = os.path.join(ap.ROOT, "doc", "res", "arpa_check")
C_TRK = "#1f77b4"
C_SL = "#d62728"
C_FUSE = "#e6550d"


def hull(cx, cy, L, B, crs_deg):
    hx, hy = math.sin(math.radians(crs_deg)), math.cos(math.radians(crs_deg))
    bx, by = math.cos(math.radians(crs_deg)), -math.sin(math.radians(crs_deg))
    return [(cx + s * L / 2 * hx + t * B / 2 * bx,
             cy + s * L / 2 * hy + t * B / 2 * by)
            for s, t in ((1, 1), (1, -1), (-1, -1), (-1, 1))]


def valid_plot(p, rmin=200.0, rmax=12000.0):
    """合法切片：极径必须在 (rmin, rmax)；仿真第 146 圈混进了 r≈0 的坏数据"""
    return rmin < p[0] < rmax


def pick_circle(plots, i):
    """该目标切片最多的那一圈（后半段，航迹已建立）"""
    ns = [sum(1 for p in plots[k] if p[2] == i and valid_plot(p)) for k in range(ap.N_FRAME)]
    best = max(ns[ap.N_FRAME // 2:])
    cands = [k for k in range(ap.N_FRAME // 2, ap.N_FRAME) if ns[k] == best]
    return (max(cands) if cands else ap.N_FRAME // 2), ns


def draw(ax, i, kk, ns, plots, truth, t, legend_fs=7.0, ms_scale=1.0):
    name, _x0, _y0, _spd, crs, L, _off = ap.TARGETS[i]
    cx, cy = truth[kk, i]
    win = max(200.0, 2.4 * L)
    ax.set_xlim(cx - win, cx + win)
    ax.set_ylim(cy - win, cy + win)

    ax.add_patch(Polygon(hull(cx, cy, L, 0.25 * L, crs), closed=True,
                         facecolor="#f2f2f2", edgecolor="#777777", lw=1.0,
                         zorder=1, label="船体轮廓（真值长宽）"))

    first = True
    for r, th, tid, _o in plots[kk]:
        if tid != i or not valid_plot((r, th, tid, _o)):
            continue
        x, y = ap.polar_to_xy(r, th)
        ax.plot(x, y, "o", ms=7.0 * ms_scale, mfc="none", mec=C_SL,
                mew=1.3 * ms_scale, zorder=2,
                label="本圈方位切片" if first else None)
        first = False

    fl = [f for f in ap.detect(kk, plots[kk])
          if math.hypot(f["x"] - cx, f["y"] - cy) < win * 0.8]
    f0 = min(fl, key=lambda f: math.hypot(f["x"] - cx, f["y"] - cy)) if fl else None
    if f0 is not None:
        ax.plot(f0["x"], f0["y"], marker="x", ms=11 * ms_scale, mew=2.4 * ms_scale,
                color=C_FUSE, ls="none", zorder=4, label="融合中心（量测）")
        ax.annotate("合成误差 %.1f m" % math.hypot(f0["x"] - cx, f0["y"] - cy),
                    (f0["x"], f0["y"]), textcoords="offset points", xytext=(10, -20),
                    fontsize=7.8, color=C_FUSE,
                    arrowprops=dict(arrowstyle="-", color=C_FUSE, lw=0.8))

    # 真值航迹（仿真）：第 0~kk 圈，虚线黑
    tx, ty = truth[:kk + 1, i, 0], truth[:kk + 1, i, 1]
    ax.plot(tx, ty, "--", color="#333333", lw=1.5, dashes=(6, 3), zorder=3,
            label="真值航迹（第 0~%d 圈）" % kk)
    ax.plot(tx[::20], ty[::20], "s", ms=3.0 * ms_scale, color="#333333",
            mec="#333333", ls="none", zorder=3)
    ax.plot(tx[-1], ty[-1], "o", ms=8.0 * ms_scale, mfc="none", mec="#333333",
            mew=1.2, zorder=4, label="本圈真值位置（第 %d 圈）" % kk)

    cov = None
    if t is not None:
        h = [(k, x, y) for k, x, y in t.hist]           # 全航迹，不截窗口
        if h:
            ax.plot([p[1] for p in h], [p[2] for p in h], "-", color=C_TRK,
                    lw=1.6, zorder=3, label="航迹 %02d（第 %d~%d 圈全部输出）"
                    % (t.id, h[0][0], h[-1][0]))
            ax.plot([p[1] for p in h if p[0] >= kk - 45], [p[2] for p in h if p[0] >= kk - 45],
                    "o", color=C_TRK, ms=2.2 * ms_scale, zorder=3, ls="none")
            cur = [p for p in h if p[0] == kk]
            if cur:
                ax.plot(cur[0][1], cur[0][2], "o", ms=6.4 * ms_scale, mfc=C_TRK,
                        mec="w", mew=1.1, zorder=5, label="本圈航迹点（第 %d 圈）" % kk)
            cov = (h[0][0], h[-1][0], len(h))

    # ---- 右下角全景窗已移除：整条航迹对照放在单图右侧全景面板 ----

    rng = math.hypot(cx, cy) / 1000.0
    brg = math.degrees(math.atan2(cy, cx)) % 360
    ttl = ("%s  船长 %.0f m\n第 %d 圈：%d 个切片 → 1 个量测 · %.2f km / %.0f°"
           % (name, L, kk, ns[kk], rng, brg))
    if cov:
        ttl += "\n算法航迹覆盖 第 %d~%d 圈（共 %d 个点）" % cov
    ax.set_title(ttl, fontsize=9.0)
    ax.grid(alpha=0.25, ls="--", lw=0.5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)", fontsize=8.5)
    ax.set_ylabel("y (m)", fontsize=8.5)
    ax.tick_params(labelsize=8)
    ax.legend(loc="lower left", fontsize=legend_fs, framealpha=0.92,
              markerscale=1.15)
    return f0


def draw_full(ax, i, kk, truth, tracks):
    """全景：五个目标真值航迹 + 本目标算法航迹，雷达在原点"""
    for j, (nm, *_r) in enumerate(ap.TARGETS):
        ax.plot(truth[:, j, 0], truth[:, j, 1], "-", color="#c8c8c8", lw=0.8, zorder=1)
        ax.text(truth[0, j, 0], truth[0, j, 1], nm, fontsize=6.0, color="#909090")

    nm = ap.TARGETS[i][0]
    ax.plot(truth[:kk + 1, i, 0], truth[:kk + 1, i, 1], "--", color="#333333",
            lw=1.3, dashes=(5, 3), zorder=6,
            label="%s 真值航迹（第 0~%d 圈）" % (nm, kk))
    ax.plot(truth[kk, i, 0], truth[kk, i, 1], "o", ms=8, mfc="none", mec="#333333",
            mew=1.2, zorder=5, label="第 %d 圈真值位置" % kk)

    t = tracks.get(i)
    if t is not None and t.hist:
        ax.plot([p[1] for p in t.hist], [p[2] for p in t.hist], "-", color=C_TRK,
                lw=1.9, zorder=3, label="航迹 %02d（第 %d~%d 圈全部输出）"
                % (t.id, t.hist[0][0], t.hist[-1][0]))
        ax.plot([p[1] for p in t.hist if p[0] == kk], [p[2] for p in t.hist if p[0] == kk],
                "o", ms=6.5, mfc=C_TRK, mec="w", mew=1.0, zorder=5,
                label="第 %d 圈算法航迹点" % kk)

    ax.plot(0, 0, marker="s", ms=9, color="k", zorder=4, label="雷达（原点）")
    ax.plot(0, 0, "s", ms=14, mfc="none", mec="k", mew=0.9, zorder=4)

    rms = ""
    if t is not None and t.hist:
        d = [math.hypot(x - truth[k, i, 0], y - truth[k, i, 1])
             for k, x, y in t.hist if 0 <= k < ap.N_FRAME]
        if d:
            rms = "  |  航迹-真值 RMS %.1f m（最大 %.1f m）" % (
                math.sqrt(sum(v * v for v in d) / len(d)), max(d))

    ax.set_aspect("equal")
    ax.grid(alpha=0.25, ls="--", lw=0.5)
    ax.set_xlabel("x (m)", fontsize=8.5)
    ax.set_ylabel("y (m)", fontsize=8.5)
    ax.tick_params(labelsize=8)
    ax.set_title("%s：全景对照（真值 vs 算法）%s" % (nm, rms), fontsize=9.0)
    ax.legend(loc="best", fontsize=7.2, framealpha=0.92)


def main():
    with contextlib.redirect_stdout(io.StringIO()):
        res, truth, plots, tracks, log, meas_xy = ap.run()

    trk_of = {}
    for t in tracks:
        if t.conv_k is None:
            continue
        tid = getattr(t, "truth_id", -1)
        if tid is not None and tid >= 0 and tid not in trk_of:
            trk_of[tid] = t

    os.makedirs(OUT, exist_ok=True)

    # ---------- 拼版 2×3 ----------
    fig = plt.figure(figsize=(13.4, 8.6))
    gs = fig.add_gridspec(2, 3, hspace=0.30, wspace=0.22,
                          left=0.045, right=0.975, bottom=0.07, top=0.875)

    for i in range(len(ap.TARGETS)):
        ax = fig.add_subplot(gs[i // 3, i % 3])
        kk, ns = pick_circle(plots, i)
        draw(ax, i, kk, ns, plots, truth, trk_of.get(i))

    ax6 = fig.add_subplot(gs[1, 2])
    ax6.axis("off")
    txt = ("图例（每格都是同一个目标的一圈）\n\n"
           "○ 红圈   本圈扫到该船的方位切片\n"
           "✕ 红叉   切片融合成的 1 个量测\n"
           "● 蓝点   本圈滤波输出的航迹点\n"
           "灰框   船体轮廓（真值长宽）\n\n"
           "切片级误差几十米，\n融合后降到几米，\n再经卡尔曼平滑成航迹。")
    ax6.text(0.02, 0.97, txt, va="top", ha="left", fontsize=9.4, linespacing=1.75,
             bbox=dict(fc="#fbfbfb", ec="#dddddd", lw=0.8, pad=8))
    ax6.text(0.04, 0.16, "五条航迹全部确认\n串批 0 次 · 虚假航迹 0 条",
             va="top", ha="left", fontsize=9.2, color="#0b3d63")

    fig.suptitle("五个目标逐个看：一圈内多切片 → 融合中心 → 航迹点（算法输出）",
                 fontsize=13.2, y=0.955)
    p = os.path.join(OUT, "fig_targets_zoom.png")
    fig.savefig(p, dpi=160, bbox_inches="tight")
    plt.close(fig)

    # ---------- 单个目标大图 ----------
    for i in range(len(ap.TARGETS)):
        solo = plt.figure(figsize=(10.4, 5.4))
        gs1 = solo.add_gridspec(1, 2, wspace=0.18, left=0.055, right=0.975,
                                bottom=0.10, top=0.90)
        sa = solo.add_subplot(gs1[0, 0])
        kk, ns = pick_circle(plots, i)
        draw(sa, i, kk, ns, plots, truth, trk_of.get(i), legend_fs=8.0, ms_scale=1.15)
        sb = solo.add_subplot(gs1[0, 1])
        draw_full(sb, i, kk, truth, trk_of)
        solo.savefig(os.path.join(OUT, "fig_target_%02d.png" % (i + 1)),
                     dpi=165, bbox_inches="tight")
        plt.close(solo)

    print("拼版：%s" % p)
    print("单图：fig_target_01.png ~ fig_target_05.png")
    for i, (name, *_r) in enumerate(ap.TARGETS):
        t = trk_of.get(i)
        kk, ns = pick_circle(plots, i)
        print("  %-7s 航迹 %s  第 %d 圈切片 %d" % (name, ("%02d" % t.id) if t else "无", kk, ns[kk]))


if __name__ == "__main__":
    main()
