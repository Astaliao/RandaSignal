# -*- coding: utf-8 -*-
"""显控 ↔ 算法 的唯一接口：一圈 = 一帧（2.5 s 雷达扫完一圈的数据）

显控把"这一圈扫到的全部切片"整批送进来，接口回一份能直接画航迹的数据；
仿真也走同一个 frame()，只是切片由仿真器生成。接口只回数据，自己不画图。

内部链路（与生产链同一份实现，直接调 run_real.Chain，不复制不改写）：
  切片 → detect_real（merge_sweep 多段成簇 → fuse_cluster 每船一条量测）
       → EKF 预测（F·x、F·P·Fᵀ+Q、H_jacobian 算 S）
       → 马氏波门 d²≤9（起批中 16）+ 贪心 1 对 1 关联
       → Joseph 更新（KalmanFilterCA / KalmanFilter2D.update）
       → 起批（相邻两圈对上才起批；hits≥3 且 4 圈内 → 确认）
       → 丢失后 coasting 外推（默认 4 圈）→ 重复航迹合并

用法（显控侧）：
    from track_api import TrackAPI
    api = TrackAPI(dt=2.5, model="ca")
    for sweep in 雷达读一圈一帧():          # sweep = [(r, az, w), ...]
        pkt = api.frame(sweep)              # 每圈都回，不会返回 None
        显控.画(pkt)                        # 字段见下，可直接 json.dumps
    api.close()                             # 收尾写航迹表

sweep 每条切片支持：
    (r, az)              只要距离 + 方位（段宽按 0 处理）
    (r, az, w)           距离 + 方位 + 本段径向宽度（推荐，真机一般给这个）
    (r, az, w, obj)      再带上游批号 obj（不参与计算，只透传）
    {"r":…, "az":…, "w":…, "obj":…}   也行

返回 pkt：
    k, t, dt                 圈号、时刻 s、圈周期 s
    unit                     单位：位置 m / 速度 kn / 方位 deg(正北 0，顺时针)
    plots  [{x,y,r,az}]      本圈切片（画红圈）
    meas   [{x,y,r,az,n}]    本圈融合中心（画红叉，n = 这簇用了几片）
    tracks [{id,status,x,y,kn,cog,ax,ay,hits,miss,age,hist:[{k,x,y}]}]
                             status: tentative 起批中 / confirmed 确认 / coasting 外推中
                             ax, ay = CA 状态里的加速度分量（m/s²，CV 模型恒为 0）
                             age = 该航迹从起批到现在第几圈
                             hist = 该航迹全历史点（直接连成航迹线）
    stats  {n_plot,n_meas,n_trk,n_conf}
    window {xmin,xmax,ymin,ymax,min_r}   建议绘图范围（四周留 10%），min_r=200 m 内属近距杂波
"""

import argparse
import contextlib
import io as _io
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KF = os.path.dirname(HERE)                      # code/KalmanFilter
for _p in (KF, os.path.join(KF, "run"), os.path.join(KF, "core")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import run_real as rr


class TrackAPI:
    """一圈一帧的对外接口：喂切片、回航迹（内部不画图）"""

    def __init__(self, dt=2.5, model="ca", tracks_out=None, quiet=True,
                 min_r=200.0, hist_keep=1000,
                 az_step=1.0, az_tol=3.0, r_gap=120.0, r_sep=80.0,
                 span_max=360.0, coast=4):
        self.dt = float(dt)
        self.model = "ca" if str(model).lower() == "ca" else "cv"
        self.tracks_out = tracks_out
        self.quiet = bool(quiet)          # 默认不把逐条 KF 日志打到显控终端
        self.min_r = float(min_r)
        self.hist_keep = int(hist_keep)
        _args = argparse.Namespace(az_step=az_step, az_tol=az_tol, r_gap=r_gap,
                                   r_sep=r_sep, span_max=span_max,
                                   coast=coast, model=self.model)
        self.chain = rr.Chain(self.dt, _args)
        self.k = -1
        self._fh = None
        self._w = None
        self._written = 0
        if tracks_out:
            _d = os.path.dirname(os.path.abspath(tracks_out))
            if _d:
                os.makedirs(_d, exist_ok=True)
            self._fh = open(tracks_out, "w", newline="", encoding="utf-8-sig")
        self._hist = {}                   # id -> [{"k","x","y"}, ...]
        self._row_idx = 0                 # chain.rows 已吸收到第几行
        self._last = None

    # ---------- 喂一帧（一圈） ----------
    def frame(self, sweep, k=None):
        """sweep = 这一圈的全部切片；k 不给就自增。返回可直接画图的 pkt。"""
        self.k = (self.k + 1) if k is None else int(k)
        pk = _norm(sweep)
        if self.quiet:
            with contextlib.redirect_stdout(_io.StringIO()):
                rec = self.chain.step(self.k, pk)
        else:
            rec = self.chain.step(self.k, pk)
        self._absorb_rows()
        self._flush_rows()
        self._last = self._pack(rec, pk)
        return self._last

    # ---------- 收尾 ----------
    def close(self):
        """关掉航迹表文件，返回最后一帧的 pkt（没有就 None）"""
        if getattr(self, "_fh", None) and not self._fh.closed:
            self._fh.close()
        return self._last

    def snapshot(self):
        """不喂新数据也能取上一帧的 pkt（显控定时刷新用）"""
        return self._last

    # ---------- 内部 ----------
    def _pack(self, rec, pk):
        k = rec["k"]
        plots = [_seg(p) for p in pk]
        meas = [_meas_one(row) for row in self.chain.meas_all if row[0] == k]
        tracks = []
        for t in self.chain.tracks:
            if t.status == "deleted":
                continue
            x, y = t.pos
            kn, cog = t.kn_cog()
            sx = t.kf.x
            ax = float(sx[4]) if len(sx) >= 6 else 0.0      # CA：[x,y,vx,vy,ax,ay]
            ay = float(sx[5]) if len(sx) >= 6 else 0.0
            tracks.append({"id": int(t.id), "status": t.status,
                           "x": round(float(x), 1), "y": round(float(y), 1),
                           "kn": round(float(kn), 2), "cog": round(float(cog), 1),
                           "ax": round(ax, 4), "ay": round(ay, 4),
                           "hits": int(t.hits), "miss": int(t.miss),
                           "age": int(k - t.k0 + 1),
                           "hist": list(self._hist.get(t.id, []))[-self.hist_keep:]})
        pkt = {
            "type": "arpa_track",
            "k": int(k), "t": round(k * self.dt, 2), "dt": self.dt,
            "unit": {"pos": "m", "speed": "kn", "az": "deg(正北0,顺时针)"},
            "plots": plots, "meas": meas, "tracks": tracks,
            "stats": {"n_plot": len(plots), "n_meas": len(meas),
                      "n_trk": len(tracks),
                      "n_conf": sum(1 for t in tracks if t["status"] == "confirmed")},
            "window": self._window(plots, tracks),
        }
        return pkt

    def _absorb_rows(self):
        """把 chain.rows 新增行折进 id → 点列，航迹线就靠它"""
        rows = self.chain.rows
        for row in rows[self._row_idx:]:
            h = self._hist.setdefault(int(row["id"]), [])
            if h and h[-1]["k"] == row["k"]:
                h[-1] = {"k": row["k"], "x": row["x"], "y": row["y"]}
                continue
            h.append({"k": row["k"], "x": row["x"], "y": row["y"]})
            if len(h) > self.hist_keep:
                del h[0]
        self._row_idx = len(rows)

    def _flush_rows(self):
        """边跑边把航迹行写盘（显控崩了也留得下轨迹）"""
        if not getattr(self, "_fh", None):
            return
        rows = self.chain.rows
        start = getattr(self, "_written", 0)
        if start >= len(rows):
            return
        if self._w is None:
            import csv as _csv
            self._w = _csv.DictWriter(self._fh, fieldnames=list(rows[0].keys()))
            self._w.writeheader()
        self._w.writerows(rows[start:])
        self._fh.flush()
        self._written = len(rows)

    def _window(self, plots, tracks):
        xs, ys = [], []
        for p in plots:
            if p["r"] >= self.min_r:          # 近距杂波不参与定范围
                xs.append(p["x"])
                ys.append(p["y"])
        for t in tracks:
            xs.append(t["x"])
            ys.append(t["y"])
            for h in t["hist"]:
                xs.append(h["x"])
                ys.append(h["y"])
        if not xs:
            return None
        x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
        dx, dy = max(x1 - x0, 500.0), max(y1 - y0, 500.0)
        return {"xmin": round(x0 - 0.1 * dx), "xmax": round(x1 + 0.1 * dx),
                "ymin": round(y0 - 0.1 * dy), "ymax": round(y1 + 0.1 * dy),
                "min_r": self.min_r}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()


# ==================== 内部小工具 ====================
def _norm(sweep):
    """一圈切片统一成 (r, az, obj, w)；宽缺失按 0 处理"""
    out = []
    for it in sweep or []:
        if isinstance(it, dict):
            out.append((float(it["r"]), float(it["az"]),
                        int(it.get("obj", -1)), float(it.get("w") or 0.0)))
            continue
        seq = list(it)
        r, az = float(seq[0]), float(seq[1])
        if len(seq) >= 4:                      # (r, az, obj, w)
            out.append((r, az, int(seq[2]), float(seq[3] or 0.0)))
        elif len(seq) == 3:                    # (r, az, w)
            out.append((r, az, -1, float(seq[2] or 0.0)))
        else:                                  # (r, az)
            out.append((r, az, -1, 0.0))
    return out


def _seg(p):
    """(r, az, obj, w) → 画图用的 {x,y,r,az}"""
    r, az = float(p[0]), float(p[1])
    x, y = r * math.cos(math.radians(az)), r * math.sin(math.radians(az))
    return {"x": round(x, 1), "y": round(y, 1), "r": round(r, 1), "az": round(az, 2)}


def _meas_one(row):
    """融合量测行 (k, x, y, n) → 画图用的 {x,y,r,az,n}"""
    _k, x, y, n = row
    return {"x": round(float(x), 1), "y": round(float(y), 1),
            "r": round(math.hypot(float(x), float(y)), 1),
            "az": round(math.degrees(math.atan2(float(y), float(x))), 2),
            "n": int(n)}
