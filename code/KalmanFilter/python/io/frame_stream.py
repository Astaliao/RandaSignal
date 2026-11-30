"""逐帧数据流：一帧 = 一个方位束（不是一圈）

真机按方位步进送数：每帧间隔 0.几度，扫完 360° 用 2.5 s。
所以这里的一帧是"某个方位上这一束回波"，一圈要攒满 1200 束（0.3° 步进）才算完：
  束 → 攒满一圈 → 圈内融合 → 关联 → 滤波

三件事都在这个模块：
  1) 仿真出束：BeamSim(seed).beams()   每束现算各船的回波（方位/距离/船长/船宽），可顺带落盘
  2) 真实读束：read_beams("束.csv")    边读边 yield，整表不进内存
  3) 落盘    ：BeamRecorder("out.csv") 一束一束写，供标定 R/Q 与回放

束表列：k(圈号), n(束号), t(s), az(deg), r(段中心距离), len_m(船长), beam_m(船宽), w_m(本束扫到的径向宽度), obj_id
"""

# ---- 模块路径引导 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT

import csv
import math

import numpy as np

import arpa_pipeline as ap          # 只借它的场景（TARGETS / build_truth / 噪声参数）
import realio

W_COLS = ("len_m", "len", "length", "船长", "length_m")
BW_COLS = ("beam_m", "beam", "width", "w", "船宽", "宽度")
SW_COLS = ("w_m", "seg_m", "swath_m", "回波宽度", "剖面宽度")   # 本束扫到的那一段径向宽度

BEAM_HEADER = ("k", "n", "t", "az", "r", "len_m", "beam_m", "w_m", "obj_id")

DT = ap.DT                 # 一圈 2.5 s
N_SWEEP = ap.N_FRAME       # 240 圈
AZ_BEAM = 0.3              # 每束 0.3°，一圈 1200 束


def _contact(az, r, len_m=None, beam_m=None, obj=None, w=None):
    """一条回波：az/r 是中心，w 是本束扫到的径向宽度（真实上游逐帧就给这个）"""
    return {"az": float(az), "r": float(r),
            "len_m": (float(len_m) if len_m is not None else None),
            "beam_m": (float(beam_m) if beam_m is not None else None),
            "w": (float(w) if w is not None else None),
            "obj": (int(obj) if obj is not None else -1)}


def make_beam(k, n, az, t, contacts):
    return {"k": int(k), "n": int(n), "az": round(float(az), 3),
            "t": round(float(t), 3), "contacts": contacts}


def _corners(cx, cy, L, B, crs):
    hx, hy = math.sin(math.radians(crs)), math.cos(math.radians(crs))
    bx, by = math.cos(math.radians(crs)), -math.sin(math.radians(crs))
    return [(cx + s * L / 2 * hx + tt * B / 2 * bx,
             cy + s * L / 2 * hy + tt * B / 2 * by)
            for s, tt in ((1, 1), (1, -1), (-1, -1), (-1, 1))]


def _extent(cx, cy, L, B, crs):
    """船的角宽：四个角在方位上的最大偏离（度）"""
    R0 = math.hypot(cx, cy)
    th0 = math.degrees(math.atan2(cy, cx))
    ds = []
    for px, py in _corners(cx, cy, L, B, crs):
        d = (math.degrees(math.atan2(py, px)) - th0 + 180.0) % 360.0 - 180.0
        ds.append(d)
    return R0, th0, max(abs(min(ds)), abs(max(ds)))


def _chord(cx, cy, L, B, crs, az):
    """这一束扫到的那一段：返回 (段中心距离, 段宽)

    真实雷达每帧给的就是这两个量——沿扫描线切船体，正横切到最长、首尾切到最窄。
    """
    ux, uy = math.cos(math.radians(az)), math.sin(math.radians(az))
    p = [px * ux + py * uy for px, py in _corners(cx, cy, L, B, crs)]
    return 0.5 * (max(p) + min(p)), max(p) - min(p)


def _first_beam_az(th0, half, az_beam):
    """从哪个束号开始扫（让循环只在船角宽内转）"""
    return int(math.floor((th0 - half) / az_beam))


class BeamSim:
    """按方位步进造回波：每束只给该方位上的船（可能没有）

    噪声取 tune_result.json 的 SIGMA_R / SIGMA_THETA，所以改标定就跟着变。
    """

    def __init__(self, seed=11, az_beam=AZ_BEAM, n_sweep=N_SWEEP, sweep_s=DT,
                 gain=1.0, clutter=True):
        self.az_beam = float(az_beam)
        self.n_beam = int(round(360.0 / self.az_beam))
        self.n_sweep = int(n_sweep)
        self.sweep_s = float(sweep_s)
        self.gain = float(gain)
        self.clutter = clutter
        self.rng = np.random.default_rng(seed)
        self.truth = ap.build_truth()
        self.p_clutter = (2.0 / self.n_beam) if clutter else 0.0   # 每圈约 2 颗杂波

    def beams(self, n_sweep=None):
        n = self.n_sweep if n_sweep is None else int(n_sweep)
        for k in range(n):
            for b in range(self.n_beam):
                yield self._beam(k, b)

    def _beam(self, k, b):
        az = b * self.az_beam
        t = k * self.sweep_s + (az / 360.0) * self.sweep_s
        contacts = []
        for i, (_nm, _x0, _y0, _spd, crs, L, _off) in enumerate(ap.TARGETS):
            cx, cy = self.truth[k, i]
            B = 0.25 * L
            R0, th0, half = _extent(cx, cy, L, B, crs)
            if abs((az - th0 + 180.0) % 360.0 - 180.0) > half:
                continue
            rc, w = _chord(cx, cy, L, B, crs, az)
            contacts.append(_contact(az + self.rng.normal(0, ap.SIGMA_THETA),
                                     rc + self.rng.normal(0, ap.SIGMA_R * self.gain),
                                     L, B, i, w=w))
        if self.clutter and self.rng.random() < self.p_clutter:
            contacts.append(_contact(self.rng.uniform(0.0, 360.0),
                                     self.rng.uniform(800.0, 6500.0), None, None, -1))
        return make_beam(k, b, az, t, contacts)


def read_beams(path):
    """束表 → 逐束 yield。只缓存当前一束，整表不进内存

    - 有 n 列：同一 (k,n) 的连续行算一束；
    - 没有 n 列：每一行单独算一束（真机一帧一条时就是这个形态），
      到圈内融合时再按 k 攒成整圈。
    """
    cur, seq, has_n = None, 0, None
    for row in _rows(path):
        if has_n is None:
            has_n = "n" in {(k or "").strip().lower() for k in row.keys()}
        k = int(round(float(row["k"])))
        seq += 1
        n = int(round(float(row["n"]))) if has_n else seq
        az = float(row["az"])
        t = float(row.get("t") or (k * DT + az / 360.0 * DT))
        if cur is None or (cur["k"], cur["n"]) != (k, n):
            if cur is not None:
                yield cur
            cur = make_beam(k, n, az, t, [])
        cur["contacts"].append(_contact(az, float(row["r"]),
                                        realio._pick(row, W_COLS),
                                        realio._pick(row, BW_COLS),
                                        realio._pick(row, realio.OBJ_COLS),
                                        w=realio._pick(row, SW_COLS)))
    if cur is not None:
        yield cur


def _rows(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            if (row.get("az") or "").strip() == "" or (row.get("r") or "").strip() == "":
                continue
            yield row


class BeamRecorder:
    """一束一束落盘，供标定 R/Q 与回放"""

    def __init__(self, path):
        self.path = path
        _d = _os.path.dirname(_os.path.abspath(path))    # 目录不存在就建（产物清空后不用手工 mkdir）
        if _d:
            _os.makedirs(_d, exist_ok=True)
        self._fh = open(path, "w", newline="", encoding="utf-8-sig")
        self._w = csv.DictWriter(self._fh, fieldnames=BEAM_HEADER)
        self._w.writeheader()

    def write(self, beam):
        for c in beam["contacts"]:
            self._w.writerow({"k": beam["k"], "n": beam["n"], "t": beam["t"],
                              "az": round(c["az"], 3), "r": round(c["r"], 1),
                              "len_m": ("" if c["len_m"] is None else round(c["len_m"], 1)),
                              "beam_m": ("" if c["beam_m"] is None else round(c["beam_m"], 1)),
                              "w_m": ("" if c.get("w") is None else round(c["w"], 1)),
                              "obj_id": c["obj"]})
        return self

    def close(self):
        if self._fh and not self._fh.closed:
            self._fh.close()
        self._fh = None

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()
