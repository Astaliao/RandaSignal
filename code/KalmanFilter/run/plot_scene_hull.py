# -*- coding: utf-8 -*-
"""调用算法后直接出图：雷达居中 + 5 条航迹（标注目标名 + 航迹号）+ 船体轮廓 + 融合中心

数据来源全部是算法输出：
  tracks[i].hist / tracks[i].kf.x  （航迹，含真值编号 truth_id）
  detect(k, plots)                 （每圈融合中心）
真值只作为灰色底图对照。

输出：doc/res/arpa_check/fig_arpa_scene_hull.png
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

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
import arpa_pipeline as ap

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

OUT = os.path.join(ap.ROOT, "doc", "res", "arpa_check")
C_TRUTH = "#9a9a9a"
C_TRK = "#1f77b4"
C_FUSE = "#e6550d"
C_HULL = "#9e9e9e"
KN = 0.514444


def hull_poly(cx, cy, L, B, crs_deg):
    hx, hy = math.sin(math.radians(crs_deg)), math.cos(math.radians(crs_deg))
    bx, by = math.cos(math.radians(crs_deg)), -math.sin(math.radians(crs_deg))
    return [(cx + s * L / 2 * hx + t * B / 2 * bx,
             cy + s * L / 2 * hy + t * B / 2 * by)
            for s, t in ((1, 1), (1, -1), (-1, -1), (-1, 1))]


def target_name(t):
    """航迹对应的目标名：truth_id 是算法关联到的真值编号"""
    tid = getattr(t, "truth_id", -1)
    if tid is None or tid < 0 or tid >= len(ap.TARGETS):
        return "未关联"
    return ap.TARGETS[tid][0]


def draw_rings(ax, rmax=7000):
    for r in range(1000, int(rmax) + 1, 1000):
        ax.add_patch(Circle((0, 0), r, fill=False, ec="#dcdcdc", lw=0.7, zorder=0))
        ax.text(0, r + 120, f"{r/1000:.0f} km", fontsize=7.2, color="#999999",
                ha="center", va="bottom", zorder=0)
    for deg in range(0, 360, 30):
        ax.plot([0, rmax * math.cos(math.radians(deg))],
                [0, rmax * math.sin(math.radians(deg))],
                color="#ededed", lw=0.6, zorder=0)


def main():
    with contextlib.redirect_stdout(io.StringIO()):
        res, truth, plots, tracks, log, meas_xy = ap.run()

    fig = plt.figure(figsize=(12.6, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.32, 1.0], wspace=0.14,
                          left=0.055, right=0.975, bottom=0.09, top=0.855)
    ax = fig.add_subplot(gs[0, 0])
    draw_rings(ax)

    # ---------- 真值（只是对照，不标名字）----------
    for i in range(len(ap.TARGETS)):
        ax.plot(truth[:, i, 0], truth[:, i, 1], "-", color=C_TRUTH, lw=1.0,
                alpha=0.9, zorder=1, label="真值（仿真才有）" if i == 0 else None)

    # ---------- 船体轮廓（起点 / 中段 / 末圈）----------
    hull_ks = [0, ap.N_FRAME // 2, ap.N_FRAME - 1]
    first_hull = True
    for i, (name, _x0, _y0, _spd, crs, L, _off) in enumerate(ap.TARGETS):
        for kk in hull_ks:
            cx, cy = truth[kk, i]
            ax.add_patch(Polygon(hull_poly(cx, cy, L, 0.25 * L, crs), closed=True,
                                 facecolor="#f4f4f4", edgecolor=C_HULL, lw=0.7,
                                 alpha=0.95, zorder=1,
                                 label="船体轮廓（真值长宽）" if first_hull else None))
            first_hull = False

    # ---------- 融合中心（只画被航迹用到的，每 10 圈一次）----------
    def pos_at(k):
        d = {}
        for t in tracks:
            if t.conv_k is None:
                continue
            for kk, xx, yy in t.hist:
                if kk == k:
                    d[t.id] = (xx, yy)
        return d

    first_fuse = True
    for k in range(0, ap.N_FRAME, 10):
        pos = pos_at(k)
        if not pos:
            continue
        for f in ap.detect(k, plots[k]):
            near = min((math.hypot(f["x"] - x, f["y"] - y) for x, y in pos.values()),
                       default=9e9)
            if near > 150.0:            # 离所有航迹都远 = 虚警，不画
                continue
            ax.plot(f["x"], f["y"], marker="x", ms=5.0, mew=1.1, color=C_FUSE,
                    alpha=0.8, ls="none", zorder=3,
                    label="融合中心（每圈的量测，每 10 圈标一次）" if first_fuse else None)
            first_fuse = False

    # ---------- 航迹：每条都标"哪个目标 + 航迹号" ----------
    first_trk = True
    rows = []
    for t in tracks:
        if t.conv_k is None:
            continue
        h = np.array([(x, y) for _k, x, y in t.hist])
        if len(h) < 3:
            continue
        ax.plot(h[:, 0], h[:, 1], "-", color=C_TRK, lw=1.9, zorder=4,
                label="航迹估计（算法输出）" if first_trk else None)
        first_trk = False

        x, y = h[-1]
        ax.plot(x, y, "o", ms=5, mfc="w", mec=C_TRK, mew=1.3, zorder=5)

        nm = target_name(t)
        tag = f"{nm} · 航迹 {t.id:02d}" if nm != "未关联" else f"虚假航迹 {t.id:02d}"
        # 标签贴在这条航迹的起点（起点彼此分得开，不会串线）
        x0, y0 = h[0]
        if x0 >= 0:
            offx, ha = 12, "left"
        else:
            offx, ha = -12, "right"
        dy = 16 if (t.id % 2 == 1) else -30    # 上下错开，避免相邻目标标签叠在一起
        ax.annotate(tag, (x0, y0), textcoords="offset points", xytext=(offx, dy),
                    fontsize=8.0, color="#0b3d63", ha=ha, zorder=6,
                    bbox=dict(fc="white", ec=C_TRK, lw=0.5, alpha=0.88, pad=1.2))

        # 航迹表（末圈状态）
        vx, vy = t.kf.x[2], t.kf.x[3]
        rng = math.hypot(x, y) / 1000.0
        brg = math.degrees(math.atan2(y, x)) % 360
        rows.append((t.id, nm, rng, brg, math.hypot(vx, vy) / KN,
                     math.degrees(math.atan2(vx, vy)) % 360))

    # ---------- 雷达 ----------
    ax.plot(0, 0, "s", ms=9, c="k", zorder=5)
    ax.annotate("雷达 (0,0)", (0, 0), textcoords="offset points", xytext=(-74, -30),
                fontsize=9, color="k", zorder=6,
                arrowprops=dict(arrowstyle="-", color="k", lw=0.8),
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))

    ax.set_aspect("equal")
    ax.set_xlim(-6800, 7300)
    ax.set_ylim(-7100, 7500)
    ax.grid(alpha=0.2, ls="--", lw=0.5)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("(a) 算法输出全景：一圈 2.5 s，5 条航迹各标目标名", fontsize=10.4)
    ax.legend(loc="lower left", fontsize=7.9, markerscale=1.4, framealpha=0.92)

    # ---------- 航迹表（末圈，ARPA 风格）----------
    hdr = "ID  目标      距离km  方位°  航速kn  航向°"
    lines = [hdr, "-" * 34]
    for tid, nm, rng, brg, spd, cog in sorted(rows):
        lines.append(f"{tid:02d}  {nm:<7s} {rng:6.2f} {brg:6.1f} {spd:6.1f} {cog:6.0f}")
    ax.text(0.015, 0.975, "\n".join(lines), transform=ax.transAxes, fontsize=7.4,
            va="top", ha="left", family="SimHei", zorder=7,
            bbox=dict(fc="white", ec="#bbbbbb", lw=0.6, alpha=0.92, pad=2.5))

    # ==================== (b) 单圈放大：某一条航迹的证据链 ====================
    n_sl = [sum(1 for p in plots[k] if p[2] == 0) for k in range(ap.N_FRAME)]
    kbest = max(range(ap.N_FRAME), key=lambda k: (n_sl[k], k))

    ax2 = fig.add_subplot(gs[0, 1])
    cx, cy = truth[kbest, 0]
    win = 420.0
    ax2.set_xlim(cx - win, cx + win)
    ax2.set_ylim(cy - win, cy + win)

    ax2.add_patch(Polygon(hull_poly(cx, cy, 180.0, 45.0, 60.0), closed=True,
                          facecolor="#f0f0f0", edgecolor="#777777", lw=1.0,
                          zorder=1, label="船体轮廓（大船 A）"))

    first = True
    for r, th, tid, _off in plots[kbest]:
        if tid != 0:
            continue
        x, y = ap.polar_to_xy(r, th)
        ax2.plot(x, y, "o", ms=7.5, mfc="none", mec="#d62728", mew=1.3, zorder=2,
                 label="一圈内的方位切片（大船 A）" if first else None)
        first = False

    fl = [f for f in ap.detect(kbest, plots[kbest])
          if math.hypot(f["x"] - cx, f["y"] - cy) < win]
    if fl:
        f0 = fl[0]
        ax2.plot(f0["x"], f0["y"], marker="x", ms=13, mew=2.6, color=C_FUSE,
                 ls="none", zorder=4, label="融合中心（量测）")
        ax2.annotate("3 个切片 → 1 个量测\n切片级 69 m → 合成 3 m", (f0["x"], f0["y"]),
                     textcoords="offset points", xytext=(26, 34), fontsize=8.5,
                     color=C_FUSE,
                     arrowprops=dict(arrowstyle="->", color=C_FUSE, lw=1.0))

    # 只画这一条航迹（大船 A）
    best_t, best_d = None, 9e9
    for t in tracks:
        if t.conv_k is None:
            continue
        for k, xx, yy in t.hist:
            if k == kbest:
                d = math.hypot(xx - cx, yy - cy)
                if d < best_d:
                    best_t, best_d = t, d
    if best_t is not None:
        h = [(k, x, y) for k, x, y in best_t.hist if abs(k - kbest) <= 60]
        if h:
            ax2.plot([p[1] for p in h], [p[2] for p in h], "-o", color=C_TRK,
                     lw=1.5, ms=2.0, zorder=3,
                     label=f"航迹估计 · {target_name(best_t)} 航迹 {best_t.id:02d}")
            cur = [p for p in h if p[0] == kbest]
            if cur:
                ax2.plot(cur[0][1], cur[0][2], "o", ms=6.5, mfc=C_TRK, mec="w",
                         mew=1.2, zorder=5, label="本圈航迹点")

    ax2.grid(alpha=0.25, ls="--", lw=0.5)
    ax2.set_aspect("equal")
    ax2.set_xlabel("x (m)")
    ax2.set_ylabel("y (m)")
    ax2.set_title(f"(b) 第 {kbest} 圈 · 大船 A：{n_sl[kbest]} 个切片 → 1 个融合中心 → 1 个航迹点",
                  fontsize=10.4)
    ax2.legend(loc="lower left", fontsize=7.4, framealpha=0.92)

    fig.suptitle("ARPA 全链路（算法输出）：雷达居中 · 5 目标航迹 · 船体轮廓 · 融合中心",
                 fontsize=12.6, y=0.945)

    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "fig_arpa_scene_hull.png")
    fig.savefig(p, dpi=165, bbox_inches="tight")
    plt.close(fig)

    print("图已保存：%s" % p)
    print("确认航迹 %d 条，虚假 %d 条" % (res["n_conf"], res["n_false"]))
    for tid, nm, rng, brg, spd, cog in sorted(rows):
        print("  ID %02d  %-7s  %.2f km  %.1f°  %.1f kn  %3.0f°"
              % (tid, nm, rng, brg, spd, cog))


if __name__ == "__main__":
    main()
