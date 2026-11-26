# -*- coding: utf-8 -*-
"""仿真也走 track_api.TrackAPI：一圈一帧喂切片，再把回出来的 pkt 画成这 6 张图

与真实数据唯一的差别是“切片谁产生”：
  本脚本  → ap 的仿真器出的切片（真值 + 噪声）
  显控    → 雷达送来的切片
接口以后（TrackAPI）完全相同，画图也只看 pkt，不看任何算法内部对象。

输出到 doc/res/arpa_check/api_sim/：
  fig_targets_zoom.png            2×3 拼版
  fig_target_01.png ~ _05.png     单目标：左局部（切片/融合中心/航迹点）+ 右全景（真值 vs 航迹）
"""
import os
import sys
import math
import io
import contextlib

HERE = os.path.dirname(os.path.abspath(__file__))
KF = os.path.dirname(HERE)
for _p in (KF, os.path.join(KF, "io"), HERE, os.path.join(KF, "core")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import arpa_pipeline as ap
from track_api import TrackAPI
import plot_targets_zoom as pt          # 复用同一套画法，保证两种入口出来的图一个样

OUT = os.path.join(ap.ROOT, "doc", "res", "arpa_check", "api_sim")


class _Trk:
    """把 pkt["tracks"] 里的一条航迹折成绘图函数认得的样子（只要 id 和 hist）"""

    def __init__(self, d):
        self.id = d["id"]
        self.hist = [(h["k"], h["x"], h["y"]) for h in d["hist"]]


def run_sim():
    """仿真切片 → TrackAPI → 每圈 pkt"""
    with contextlib.redirect_stdout(io.StringIO()):
        _res, truth, plots, _ap_tracks, _log, _meas = ap.run()

    api = TrackAPI(dt=ap.DT, model="ca")
    pkts = []
    for k in range(ap.N_FRAME):
        pkts.append(api.frame(plots[k], k=k))
    final = api.close()
    return truth, plots, final, pkts


def link_targets(truth, plots, final):
    """真值目标 → 接口回来的航迹：按“该圈离真值最近且 <500 m”认领"""
    trk_of = {}
    kk = ap.N_FRAME - 1
    for i in range(len(ap.TARGETS)):
        cx, cy = truth[kk, i]
        cand = [t for t in final["tracks"] if t["status"] == "confirmed"]
        if not cand:
            continue
        best = min(cand, key=lambda t: math.hypot(t["x"] - cx, t["y"] - cy))
        if math.hypot(best["x"] - cx, best["y"] - cy) < 500.0:
            trk_of[i] = _Trk(best)
    return trk_of


def render(truth, plots, final, outdir=None, suptitle=None, note=None):
    """把接口最后一帧 + 每圈切片画成 6 张图（拼版 + 5 张单图）"""
    outdir = outdir or OUT
    trk_of = link_targets(truth, plots, final)
    os.makedirs(outdir, exist_ok=True)

    # ---------- 拼版 2×3 ----------
    fig = plt.figure(figsize=(13.4, 8.6))
    gs = fig.add_gridspec(2, 3, hspace=0.30, wspace=0.22,
                          left=0.045, right=0.975, bottom=0.07, top=0.875)
    for i in range(len(ap.TARGETS)):
        ax = fig.add_subplot(gs[i // 3, i % 3])
        kk, ns = pt.pick_circle(plots, i)
        pt.draw(ax, i, kk, ns, plots, truth, trk_of.get(i))

    ax6 = fig.add_subplot(gs[1, 2])
    ax6.axis("off")
    txt = ("图例（每格都是同一个目标的一圈）\n\n"
           "○ 红圈   本圈扫到该船的方位切片\n"
           "× 红叉   切片融合成的 1 个量测\n"
           "● 蓝点   本圈滤波输出的航迹点\n"
           "灰框   船体轮廓（真值长宽）")
    ax6.text(0.02, 0.97, txt, va="top", ha="left", fontsize=9.4, linespacing=1.75,
             bbox=dict(fc="#fbfbfb", ec="#dddddd", lw=0.8, pad=8))
    body = note or ("入口 TrackAPI · 第 %d 圈 · 确认 %d 条"
                    % (final["k"], final["stats"]["n_conf"]))
    ax6.text(0.03, 0.06, body, va="bottom", ha="left", fontsize=9.0, color="#0b3d63")

    fig.suptitle(suptitle or "仿真喂 TrackAPI：一圈一帧 → 切片/融合中心/航迹点（全部来自接口返回包）",
                 fontsize=13.0, y=0.955)
    p = os.path.join(outdir, "fig_targets_zoom.png")
    fig.savefig(p, dpi=160, bbox_inches="tight")
    plt.close(fig)

    # ---------- 单个目标大图 ----------
    for i in range(len(ap.TARGETS)):
        solo = plt.figure(figsize=(10.4, 5.4))
        gs1 = solo.add_gridspec(1, 2, wspace=0.18, left=0.055, right=0.975,
                                bottom=0.10, top=0.90)
        sa = solo.add_subplot(gs1[0, 0])
        kk, ns = pt.pick_circle(plots, i)
        pt.draw(sa, i, kk, ns, plots, truth, trk_of.get(i), legend_fs=8.0, ms_scale=1.15)
        sb = solo.add_subplot(gs1[0, 1])
        pt.draw_full(sb, i, kk, truth, trk_of)
        solo.savefig(os.path.join(outdir, "fig_target_%02d.png" % (i + 1)),
                     dpi=165, bbox_inches="tight")
        plt.close(solo)

    print("拼版：%s" % p)
    print("单图：fig_target_01.png ~ fig_target_05.png（目录 %s）" % outdir)
    print("末帧 k=%d  切片 %d  融合 %d  航迹 %d（确认 %d）"
          % (final["k"], final["stats"]["n_plot"], final["stats"]["n_meas"],
             final["stats"]["n_trk"], final["stats"]["n_conf"]))
    for i, (name, *_r) in enumerate(ap.TARGETS):
        t = trk_of.get(i)
        kk, ns = pt.pick_circle(plots, i)
        print("  %-7s 航迹 %s  第 %d 圈切片 %d" % (name, ("%02d" % t.id) if t else "无", kk, ns[kk]))
    return trk_of


def main():
    truth, plots, final, pkts = run_sim()
    render(truth, plots, final)


if __name__ == "__main__":
    main()
