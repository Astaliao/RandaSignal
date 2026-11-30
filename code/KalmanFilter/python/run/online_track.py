"""逐帧在线跟踪：一帧 = 一个方位束，攒满一圈才融合、关联、滤波

真机送数：每束 0.几度（默认 0.3°），扫完 360° 用 2.5 s，所以一圈 1200 束。
本脚本两种用法：

  1) 仿真：按这个节拍造束 → 可立刻回放，也可只存盘
     python code\\KalmanFilter\\run\\online_track.py --sim 240 --save-only doc\\res\\sim_data\\beams_sim.csv
     python code\\KalmanFilter\\run\\online_track.py --sim 240 --save doc\\res\\sim_data\\beams_sim.csv

  2) 回放已经存下来的束（仿真或真机同一套代码）
     python code\\KalmanFilter\\run\\online_track.py --beams doc\\res\\sim_data\\beams_sim.csv --tracks-out doc\\res\\sim_data\\online_tracks.csv

处理结构：
  束(az, r, 船长/船宽) → 按圈号攒 → 圈满：圈内融合(run_real.detect_real) → 关联/起批/外推(run_real.Chain) → 航迹表
融合、关联、管理全是 run_real 那一份实现，仿真和真机不会走出两套行为。
"""

# ---- 模块路径引导 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT

import argparse
import csv
import os
import time

import frame_stream as fs
import run_real as rr


def chain_args(ns):
    return argparse.Namespace(dt=ns.dt, az_step=ns.az_step, az_tol=ns.az_tol,
                              r_gap=ns.r_gap, r_sep=ns.r_sep, span_max=ns.span_max,
                              coast=ns.coast, model=ns.model)


class SweepTracker:
    """束进来先攒，攒满一圈再走融合+关联+管理

    用法：
        t = SweepTracker(dt=2.5)
        for beam in 束流:
            rec = t.push(beam)      # 只有攒满一圈才返回这一圈的日志，其余返回 None
    """

    def __init__(self, dt=2.5, args=None):
        self.chain = rr.Chain(dt, args)
        self.cur_k = None
        self.buf = []
        self.n_beam = 0            # 本圈已收束数
        self.n_beam_total = 0      # 全程已收束数
        self.last_n_beam = 0       # 上一圈收了多少束（打印用）

    def push(self, beam, k=None):
        k = beam["k"] if k is None else k
        rec = None
        if self.cur_k is None:
            self.cur_k = k
        if k != self.cur_k:
            # ② 圈号一变 = 一整圈扫完了：这一刻才把 buf 交给融合（多段 → 每船一条中心量测）
            self.last_n_beam = self.n_beam
            rec = self.chain.step(self.cur_k, self.buf)
            for kk in range(self.cur_k + 1, k):     # 中间整圈没数据，也要按空圈推一步
                self.chain.step(kk, [])
            self.cur_k = k
            self.buf = []
            self.n_beam = 0
        for c in beam["contacts"]:
            # ① 本圈先把"同一艘船被扫到的多段"全攒在 buf 里（每段 = az, r, w）
            self.buf.append((c["r"], c["az"], c["obj"], c.get("w")))
        self.n_beam += 1
        self.n_beam_total += 1
        return rec

    def finish(self):
        if self.cur_k is None:
            return None
        self.last_n_beam = self.n_beam
        return self.chain.step(self.cur_k, self.buf)

    @property
    def rows(self):
        return self.chain.rows

    def confirmed(self):
        return [t for t in self.chain.tracks if t.status == "confirmed"]


def write_tracks(path, rows):
    if not rows:
        print("        （没有航迹行，不写表）")
        return
    _d = os.path.dirname(os.path.abspath(path))
    if _d:
        os.makedirs(_d, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sim", type=int, nargs="?", const=240, default=None,
                   help="仿真造多少圈（默认 240 圈，每圈 1200 束）")
    p.add_argument("--beams", help="已落盘的束表 CSV（回放）")
    p.add_argument("--save", help="边跑边把束落盘到这个 CSV")
    p.add_argument("--save-only", help="只造数落盘，不跟踪")
    p.add_argument("--tracks-out", help="航迹表输出路径")
    p.add_argument("--seed", type=int, default=11)
    p.add_argument("--gain", type=float, default=1.0, help="噪声放大倍数（压测用）")
    p.add_argument("--az-beam", type=float, default=fs.AZ_BEAM, help="每束方位步进 deg")
    p.add_argument("--dt", type=float, default=fs.DT, help="一圈周期 s")
    p.add_argument("--quiet", action="store_true", help="只打汇总，不逐圈打印")
    # 与 run_real 同一组关联/管理参数
    p.add_argument("--az-step", type=float, default=1.0)
    p.add_argument("--az-tol", type=float, default=3.0)
    p.add_argument("--r-gap", type=float, default=120.0)
    p.add_argument("--r-sep", type=float, default=80.0)
    p.add_argument("--span-max", type=float, default=360.0)
    p.add_argument("--coast", type=int, default=4)
    p.add_argument("--model", choices=["cv", "ca"], default="ca",
                   help="滤波器模型：cv（匀速，默认）或 ca（匀加速，多估加速度）")
    ns = p.parse_args()

    if ns.sim is None and not ns.beams:
        print("给一个来源：--sim 240（造数）或 --beams 束表.csv（回放）")
        return 1
    if ns.beams and not os.path.exists(ns.beams):
        print(f"找不到束表：{ns.beams}")
        return 1

    # ---------- 只造数落盘 ----------
    if ns.save_only:
        t0 = time.time()
        n_beam, n_ct = 0, 0
        with fs.BeamRecorder(ns.save_only) as rec:
            sim = fs.BeamSim(seed=ns.seed, az_beam=ns.az_beam, n_sweep=ns.sim or 240,
                             sweep_s=ns.dt, gain=ns.gain)
            for beam in sim.beams():
                rec.write(beam)
                n_beam += 1
                n_ct += len(beam["contacts"])
        print(f"已落盘 {ns.save_only}")
        print(f"  束 {n_beam} 条（{n_beam / max(ns.sim or 240, 1):.0f} 束/圈）"
              f"   回波 {n_ct} 条   用时 {time.time() - t0:.1f}s")
        return 0

    # ---------- 造数并回放 / 直接回放 ----------
    trk = SweepTracker(ns.dt, chain_args(ns))
    rec = fs.BeamRecorder(ns.save) if ns.save else None
    src = (fs.BeamSim(seed=ns.seed, az_beam=ns.az_beam, n_sweep=ns.sim or 240,
                      sweep_s=ns.dt, gain=ns.gain).beams()
           if ns.sim is not None else fs.read_beams(ns.beams))

    t0 = time.time()
    for beam in src:
        if rec is not None:
            rec.write(beam)
        lg = trk.push(beam)
        if lg is not None and not ns.quiet:
            print(f"[圈 {lg['k']:03d}] 本圈收束 {trk.last_n_beam:4d}"
                  f"   回波 {lg['n_plot']:3d} → 融合 {lg['n_meas']:2d}"
                  f"   航迹 {lg['n_trk']:2d}（确认 {lg['n_conf']:2d}）"
                  f"   起批 {lg['n_birth']}  删除 {lg['n_del']}")
    last = trk.finish()
    if last is not None and not ns.quiet:
        print(f"[圈 {last['k']:03d}] 收尾    本圈收束 {trk.last_n_beam:4d}"
              f"   回波 {last['n_plot']:3d} → 融合 {last['n_meas']:2d}"
              f"   航迹 {last['n_trk']:2d}（确认 {last['n_conf']:2d}）")
    dur = time.time() - t0
    if rec is not None:
        rec.close()

    log = trk.chain.log
    print("=" * 70)
    print(f"束 {trk.n_beam_total} 条 / {len(log)} 圈   用时 {dur:.1f}s"
          f"（{dur / max(trk.n_beam_total, 1) * 1e6:.0f} µs/束）")
    print(f"确认航迹 {len(trk.confirmed())}   融合量测/圈 "
          f"{sum(l['n_meas'] for l in log) / max(len(log), 1):.2f}")
    if rec is not None:
        print(f"束表    ：{ns.save}")
    if ns.tracks_out:
        write_tracks(ns.tracks_out, trk.rows)
        print(f"航迹表  ：{ns.tracks_out}")
    print("=" * 70)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
