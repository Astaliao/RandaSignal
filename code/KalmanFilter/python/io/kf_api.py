# -*- coding: utf-8 -*-
"""对外只暴露两个函数：存数据 / 喂一帧做处理

分工：
  采集端（雷达侧）    →  BeamStore.frame(az, r, w)      只落盘，不碰算法
  主程序（本方案）    →  LiveTracker.frame(az, r, w)    攒圈→融合→关联→滤波，返回本圈结果

标定 R/Q 是主程序自己的事（`calibrate()`，见 io/radar_feed.py），采集端不用管。

用法（采集端）：
    from kf_api import BeamStore
    st = BeamStore(r"doc\\res\\sim_data\\beams_real.csv", az_beam=0.3, dt=2.5)
    for az, r, w in 雷达读帧():
        st.frame(az, r, w)            # 没扫到就 st.frame(az)
    st.close()

用法（主程序，要实时结果）：
    from kf_api import LiveTracker
    lt = LiveTracker(r"doc\\res\\sim_data\\beams_real.csv", az_beam=0.3, dt=2.5)
    for az, r, w in 雷达读帧():
        rec = lt.frame(az, r, w)      # 每 2.5 s 返回一次
        if rec:
            print(rec["k"], rec["n_meas"], rec["n_conf"], rec["tracks"])
    lt.close()                        # 收尾把航迹写盘
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KF = os.path.dirname(HERE)                      # code/KalmanFilter
for _p in (KF, os.path.join(KF, "run"), os.path.join(KF, "core")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import paths
from radar_feed import RadarFeed
import online_track as ot
import arpa_pipeline as ap


# ==================== 一、采集端：只存数据 ====================
class BeamStore:
    """一帧一条回波，落盘一根 CSV。圈号自动，写盘自动，别的事都不做。

    frame() 参数：
      az        本帧方位角（度，0~360）
      r         段中心距离（m）；这一帧没扫到就传 None
      w         本束扫到的径向宽度（m），没有就省略
      contacts  一帧多条回波时传 [(r, w), ...]（每条就是段中心距离 + 段宽）
      obj       上游有批号就传，没有就默认 -1
      k/n       上游自己给圈号/束号时传；不传则由方位回绕自动推
                （回放已存束表时把表里的 k 带上：整圈没回波时表里没有行，光靠回绕会少数圈）
    """

    def __init__(self, csv_path, az_beam=0.3, dt=2.5, rotate_every=0, keep_files=0):
        self._feed = RadarFeed(csv_path, az_beam=az_beam, dt=dt, track=False,
                               rotate_every=rotate_every, keep_files=keep_files)
        self.path = csv_path

    def frame(self, az, r=None, w=None, contacts=None, obj=-1, k=None, n=None):
        return self._feed.push(az, r, w=w, obj=obj, contacts=contacts, k=k, n=n)

    def close(self):
        self._feed.close()

    def summary(self):
        return self._feed.summary()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()


# ==================== 二、主程序：一帧进、一圈出结果 ====================
class LiveTracker:
    """既落盘又处理：攒满一圈做融合+关联+滤波，返回这一圈的融合量与航迹快照。

    frame() 返回（攒满一圈时；否则 None）：
      {"k": 圈号, "n_beam": 本圈束数, "n_plot": 本圈回波数, "n_meas": 融合后量测数,
       "n_trk": 在场航迹数, "n_conf": 确认航迹数,
       "meas":  [{"R","th","x","y","n"}, ...]       本圈融合量测
       "tracks":[{"id","status","x","y","kn","cog"}, ...]}
    """

    def __init__(self, csv_path=None, az_beam=0.3, dt=2.5, sigma_json=None,
                 rotate_every=0, keep_files=0, tracks_out=None, model="ca"):
        if sigma_json:
            _load_sigma(sigma_json)
        import argparse
        _args = argparse.Namespace(
            az_step=1.0, az_tol=3.0, r_gap=120.0, r_sep=80.0,
            span_max=360.0, coast=4, model=("ca" if str(model).lower() == "ca" else "cv"))
        self.model = _args.model
        self._feed = RadarFeed(csv_path or os.devnull, az_beam=az_beam, dt=dt,
                               track=True, rotate_every=rotate_every,
                               keep_files=keep_files, chain_kw=_args)
        self.tracks_out = tracks_out

    def frame(self, az, r=None, w=None, contacts=None, obj=-1, k=None, n=None):
        rec = self._feed.push(az, r, w=w, obj=obj, contacts=contacts, k=k, n=n)
        if rec is None:
            return None
        chain = self._feed.trk.chain
        return {"k": rec["k"], "n_beam": self._feed.trk.last_n_beam,
                "n_plot": rec["n_plot"], "n_meas": rec["n_meas"],
                "n_trk": rec["n_trk"], "n_conf": rec["n_conf"],
                "meas": _meas(chain, rec["k"]),
                "tracks": _snap(chain)}

    def tracks(self):
        return _snap(self._feed.trk.chain)

    def close(self):
        rec = self._feed.trk.finish()
        self._feed.close()
        if self.tracks_out:
            ot.write_tracks(self.tracks_out, self._feed.trk.rows)
        return rec

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()


# ==================== 内部小工具 ====================
def _load_sigma(json_path):
    """标定完当场生效：只覆盖融合用的 σ_R/σ_θ（Q 仍在进程启动时按 KF_TUNE_JSON 读）"""
    import json
    with open(json_path, "r", encoding="utf-8") as fh:
        d = json.load(fh)
    if "R" in d and isinstance(d["R"], dict):
        sr, sth = d["R"]["sigma_r_m"], d["R"]["sigma_theta_deg"]
    else:
        sr, sth = d["sigma_r"], d["sigma_theta_deg"]
    ap.SIGMA_R = float(sr)
    ap.SIGMA_THETA = float(sth)
    print(f"[σ 已更新] σ_R={ap.SIGMA_R:.3f} m  σ_θ={ap.SIGMA_THETA:.3f} deg（来源 {json_path}）")


def _meas(chain, k):
    """本圈参与融合的量测（从 chain.meas_all 里取最后这一圈的）"""
    out = []
    for row in chain.meas_all:
        if row[0] == k:
            out.append({"x": round(row[1], 1), "y": round(row[2], 1), "n": row[3]})
    for m in out:                              # 补极坐标，便于直接看
        m["R"] = round((m["x"] ** 2 + m["y"] ** 2) ** 0.5, 1)
        import math
        m["th"] = round(math.degrees(math.atan2(m["y"], m["x"])), 2)
    return out


def _snap(chain):
    """当前所有未删除航迹的快照（给上层直接展示/上报）"""
    out = []
    for t in chain.tracks:
        if t.status == "deleted":
            continue
        x, y = t.pos
        kn, cog = t.kn_cog()
        out.append({"id": t.id, "status": t.status,
                    "x": round(float(x), 1), "y": round(float(y), 1),
                    "kn": round(float(kn), 2), "cog": round(float(cog), 1)})
    return out


# ==================== 三、按圈批量（数据层已聚合时用） ====================
def process_sweep(chain, k, pk):
    """直接喂一圈：pk=[(r, az, obj_id, w), ...]，返回本圈日志（同 LiveTracker.frame 的键）"""
    return chain.step(k, pk)
