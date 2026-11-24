"""对外接口：采集端只调 push()，内部负责攒圈与存盘（可选顺带实时跟踪）

给"别人写采集程序、你只做 R/Q 标定"这种分工用。采集端不需要知道 k/n/圈的概念，
只要每来一束调一次 push(az, r, w)；攒满一圈（默认 1200 束）自动换圈。

最小用法：
    from radar_feed import RadarFeed

    feed = RadarFeed(save_path=r"doc\\res\\sim_data\\beams_real.csv")   # 存盘，不跟踪
    for az, r, w in 雷达回调:          # 一帧一条回波：方位、段中心距离、段宽
        feed.push(az, r, w=w)
    feed.close()
    feed.summary()                        # 存了多少束、多少圈、多少回波、写到哪

一帧里有多条回波时用 contacts（2 元组就是 (r, w)，最常用）：
    feed.push(az, contacts=[(r1, w1), (r2, w2)])

要同时实时出航迹（边收边算），加 track=True，push 的返回值就是本圈日志：
    feed = RadarFeed(save_path=..., track=True)
    rec = feed.push(az, r, L, B)          # 攒满一圈才返回 dict，否则 None

接口约定：
    - az 单位 deg，0~360；r 单位 m，必须是到【船体中心】的距离
    - len_m / beam_m 可给 None（估船体角宽时按缺省处理）
    - 若雷达自己给圈号/束号，可传 k= / n= 覆盖自动计数
    - 每束都要调一次 push（这一束没回波就 push(az) 空着），否则圈号会错位
"""

# ---- 模块路径引导 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths  # noqa: F401  （统一 ROOT / sys.path）

import frame_stream as fs


def _c4(c, w_default=None):
    """把一条回波统一成 (r, len_m, beam_m, w)

    2 元组 (r, w)            —— 真机最常用：段中心距离 + 段宽
    3 元组 (r, len_m, beam_m) —— 老写法，不带段宽
    4 元组 (r, len_m, beam_m, w)
    """
    if len(c) >= 4:
        return (c[0], c[1], c[2], c[3])
    if len(c) == 3:
        return (c[0], c[1], c[2], w_default)
    return (c[0], None, None, c[1])


class RadarFeed:
    """一束进、自动攒圈、自动落盘；track=True 时同时跑融合+关联+航迹管理"""
    def __init__(self, save_path, az_beam=fs.AZ_BEAM, dt=fs.DT, track=False,
                 rotate_every=0, keep_files=0, chain_kw=None):
        """
        save_path    落盘路径（目录不存在会自动建）
        az_beam      每束方位步进 deg（0.3 → 一圈 1200 束）
        dt           一圈几秒（真机 2.5）
        track        True 则顺带实时跟踪（内部就是 online_track.SweepTracker）
        rotate_every 每多少圈切一个文件（0 = 不切；切了标定取其中一份 ≥50 圈的就行）
        keep_files   切文件时最多保留几个（0 = 全留）
        """
        self.save_path = save_path
        self.az_beam = float(az_beam)
        self.n_per_sweep = int(round(360.0 / self.az_beam))
        self.dt = float(dt)
        self.k = 0
        self.n = 0
        self._last_az = None
        self._seen_wrap = False
        self.n_beam = 0
        self.n_contact = 0
        self.parts = []

        self._stem, self._ext = _os.path.splitext(save_path)
        self._rotate_every = int(rotate_every or 0)
        self._keep_files = int(keep_files or 0)
        self._part_idx = 0
        self._part_start_k = 0
        self._rec = self._open(0)

        self.trk = None
        if track:
            from online_track import SweepTracker
            self.trk = SweepTracker(self.dt, chain_kw)

    # ---------- 落盘 ----------
    def _open(self, idx):
        path = (self.save_path if idx == 0 and not self._rotate_every
                else f"{self._stem}_part{idx:03d}{self._ext}")
        self.parts.append(path)
        return fs.BeamRecorder(path)

    def _maybe_rotate(self):
        if not self._rotate_every:
            return
        if self.k and self.k % self._rotate_every == 0 and self.k != self._part_start_k:
            self._rec.close()
            self._part_idx += 1
            self._part_start_k = self.k
            self._rec = self._open(self._part_idx)
            self._prune()

    def _prune(self):
        if self._keep_files and len(self.parts) > self._keep_files + 1:
            old = self.parts.pop(0)
            try:
                _os.remove(old)
            except OSError:
                pass

    # ---------- 对外只调这个 ----------
    def push(self, az, r=None, len_m=None, beam_m=None, w=None, obj=-1,
             contacts=None, k=None, n=None, t=None):
        """喂一束（真机一帧 = 一条回波，或一帧里多条）。

        - 单条回波：push(az, r, w=本束扫到的宽度)
        - 多条回波：push(az, contacts=[(r, w), ...])（同方位两条船就一次传两条）
        - 空束：  push(az)（这一帧没扫到东西也要调，否则圈号会错位）
        返回：track=True 且攒满一圈时返回该圈日志 dict，其余返回 None

        圈号不用你算：k/n 都不传时，靠"方位从 359° 回到 0°"判断新的一圈（快慢、
        每秒多少帧都无所谓，束宽 0.1°/0.3° 都行）；传了 k 就完全听上游的。

        contacts 每条支持 2 元组 (r, w)、3 元组 (r, len_m, beam_m)、4 元组 (r, len_m, beam_m, w)；
        真机只有"段中心距离 + 段宽"时，直接用 (r, w) 两元组。
        """
        if contacts is None:
            contacts = [] if r is None else [(r, len_m, beam_m, w)]
        contacts = [_c4(c, w) for c in contacts]   # 统一成 (r, len_m, beam_m, w)
        prev_az = self._last_az
        # ---- 圈号：方位回绕 = 扫完一圈（比"数够 1200 帧"抗帧率抖动）----
        if (k is None and n is None and prev_az is not None
                and float(az) < prev_az - 180.0):
            self.k += 1
            self.n = 0
            self._seen_wrap = True
            self._maybe_rotate()
        kk = self.k if k is None else int(k)
        nn = self.n if n is None else int(n)

        beam_contacts = [{"az": float(az), "r": float(c[0]),
                          "len_m": (float(c[1]) if len(c) > 1 and c[1] not in (None, "") else None),
                          "beam_m": (float(c[2]) if len(c) > 2 and c[2] not in (None, "") else None),
                          "w": (float(c[3]) if len(c) > 3 and c[3] not in (None, "") else None),
                          "obj": int(obj)}
                         for c in contacts]
        tt = (kk * self.dt + float(az) / 360.0 * self.dt) if t is None else float(t)
        beam = fs.make_beam(k=kk, n=nn, az=az, t=tt, contacts=beam_contacts)

        self._rec.write(beam)
        self.n_beam += 1
        self.n_contact += len(beam_contacts)

        out = None
        self._last_az = float(az)
        if self.trk is not None:
            out = self.trk.push(beam)

        # 束数满一圈的兜底：只在"方位完全不动"（上游不给方位、只给序号）时才按帧数切圈
        if n is None:
            self.n += 1
            if (self.n >= self.n_per_sweep and k is None and not self._seen_wrap
                    and (prev_az is None or abs(float(az) - prev_az) <= 1e-9)):
                self.n = 0
                self.k += 1
                self._maybe_rotate()
        if k is not None:
            self.k = kk
        return out

    # ---------- 收尾 ----------
    def close(self):
        if self._rec is not None:
            self._rec.close()
            self._rec = None

    def summary(self):
        rings = self.k + 1                       # k 是"跨过圈边界"次数，正在进行的那圈也算上
        print(f"存盘：{self.save_path}"
              f"{'（及分片）' if self._rotate_every else ''}")
        print(f"  束 {self.n_beam} 条   回波 {self.n_contact} 条   "
              f"已完成圈 {rings} 圈   {self.n_beam / max(rings, 1):.0f} 束/圈")
        for p in self.parts:
            if _os.path.exists(p):
                print(f"  {p}  {_os.path.getsize(p)} B")
        if self.trk is not None:
            conf = self.trk.confirmed()
            print(f"  实时航迹：确认 {len(conf)} 条")
        return {"beams": self.n_beam, "contacts": self.n_contact,
                "sweeps": rings, "files": list(self.parts)}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()


def calibrate(beams_csv, out_json=None, az_beam=fs.AZ_BEAM, dt=fs.DT,
              min_range=800.0, scan=True):
    """便捷入口：拿一份存好的束表直接标 R/Q（等价 rq_from_beams.py 的命令行）"""
    sys_path = _os.path.join(paths.HERE, "calib")
    if sys_path not in _sys.path:
        _sys.path.append(sys_path)
    import rq_from_beams as rb
    out_json = out_json or paths.TUNE_JSON_REAL
    return rb.calibrate(beams_csv, out_json=out_json, az_beam=az_beam,
                        dt=dt, min_range=min_range, scan=scan)
