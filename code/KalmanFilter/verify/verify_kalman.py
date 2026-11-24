# -*- coding: utf-8 -*-
"""
kalman_sim_2D.py 的正确性验证脚本（自证，不靠"图看着像"）

分三层验，任一层过不了，仿真就不算正确：
  A 真值生成   —— 用解析式对二阶差分/末速度，纯数学，可严格判
  B 量测生成   —— 噪声的 σ、bias、白性，与给定量测参数互验
  C 滤波实现   —— NIS 一致性（F/Q/R 组合对不对）、协方差合法性、
                 加速度状态能否收敛、初值扰动不影响结果
  D 模型可分   —— CV 吃加速数据必须露馅，CA 吃匀速数据不能露馅

用法：
    python verify_kalman.py
    全部 PASS 才算"仿真正确"；FAIL 行会写清是哪一层、差多少。
"""

# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kalman_sim_2D as m
import sim_gen as g          # 仿真量测生成在这一边（滤波器本身仍在 m）

DT = 2.5
SIG_R = 6.326          # 场景给定量测噪声（也是 R 标定应还原的值）
SIG_TH = 0.996
TOL_SIG = 0.05         # sigma 允许 5% 偏差（600 帧的抽样误差约 3%）
SKIP = 20              # 前 20 帧属收敛过程，不纳入一致性统计

_n_pass = 0
_n_all = 0


def check(tag, name, ok, detail=""):
    global _n_pass, _n_all
    _n_all += 1
    _n_pass += 1 if ok else 0
    print(f"  [{tag}] {name:<34s} {detail:<38s} {'PASS' if ok else 'FAIL'}")


def note(tag, name, detail=""):
    print(f"  [{tag}] {name:<34s} {detail:<38s} INFO")


def rho1(a):
    a = np.asarray(a, float)
    return float(np.corrcoef(a[:-1], a[1:])[0, 1]) if len(a) > 5 else float("nan")


def run(model, data, q_value, **kw):
    if model == "cv":
        kf = m.KalmanFilter2D(dt=DT, R_std=SIG_R, theta_std_deg=SIG_TH,
                              theta_w=q_value, **kw)
    else:
        kf = m.KalmanFilterCA(dt=DT, R_std=SIG_R, theta_std_deg=SIG_TH,
                              sigma_jerk=q_value, **kw)
    est = np.array([kf.update(r, th) for r, th in
                    zip(data["R_meas"], data["theta_meas_deg"])])
    nu = np.array([n for n, s in kf.rec])
    S = np.array([s for n, s in kf.rec])
    return kf, est, nu, S


def nis_series(nu, S):
    eps = np.array([np.linalg.solve(np.linalg.cholesky(s), n) for n, s in zip(nu, S)])
    return np.sum(eps ** 2, axis=1)


def main():
    tuned = m.TUNED
    q_cv = tuned["acc_std"]
    q_ca = tuned["jerk_std"]
    print("=" * 96)
    print("kalman_sim_2D.py 正确性验证")
    print(f"  参数来源：{tuned['source']}")
    print(f"  场景噪声：sigma_R={SIG_R} m, sigma_theta={SIG_TH} deg, dt={DT} s")
    print(f"  当前 Q：CV acc_std={q_cv:.5f} m/s^2, CA jerk_std={q_ca:.5f} m/s^3")
    print("=" * 96)

    cv_data = g.simulate_target(N=300, dt=DT, xθ=1000.0, yθ=500.0,
                                vxθ=10.0, vyθ=-5.0, R_std=SIG_R,
                                theta_std_deg=SIG_TH, seed=42)
    ca_data = g.simulate_target_CA(N=600, dt=DT, xθ=-3000.0, yθ=2500.0,
                                   vxθ=6.0, vyθ=1.5, a=(0.02, 0.005),
                                   segments=(100, 160), R_std=SIG_R,
                                   theta_std_deg=SIG_TH, seed=7)

    # ---------- A 真值生成 ----------
    print("\nA 真值生成（解析可验，纯数学判据）")
    d2x = np.diff(cv_data["true_x"], 2)
    d2y = np.diff(cv_data["true_y"], 2)
    check("A1", "CV 真值二阶差分=0（严格匀速）",
          max(np.abs(d2x).max(), np.abs(d2y).max()) < 1e-6,
          f"max|d2|={max(np.abs(d2x).max(), np.abs(d2y).max()):.2e}")

    ax, ay = 0.02, 0.005
    d2cx = np.diff(ca_data["true_x"], 2)
    d2cy = np.diff(ca_data["true_y"], 2)
    in_seg = np.median(d2cx[100:158]), np.median(d2cy[100:158])
    out_seg = (np.abs(d2cx[:98]).max(), np.abs(d2cy[:98]).max())
    ok_in = (abs(in_seg[0] - ax * DT ** 2) / (ax * DT ** 2) < 0.02
             and abs(in_seg[1] - ay * DT ** 2) / (ay * DT ** 2) < 0.02)
    ok_out = max(out_seg) < 1e-6
    check("A2", "CA 段内二阶差分=a*dt^2，段外=0", ok_in and ok_out,
          f"段内=({in_seg[0]:.4f},{in_seg[1]:.4f}) 期望=({ax * DT ** 2:.4f},{ay * DT ** 2:.4f}) 段外={max(out_seg):.1e}")

    v_end = ((ca_data["true_x"][-1] - ca_data["true_x"][-2]) / DT,
             (ca_data["true_y"][-1] - ca_data["true_y"][-2]) / DT)
    v_ana = (6.0 + ax * (160 - 100) * DT, 1.5 + ay * (160 - 100) * DT)
    check("A3", "CA 末段速度=解析值 v0+a*t",
          abs(v_end[0] - v_ana[0]) < 1e-6 and abs(v_end[1] - v_ana[1]) < 1e-6,
          f"数值=({v_end[0]:.4f},{v_end[1]:.4f}) 解析=({v_ana[0]:.4f},{v_ana[1]:.4f})")

    # ---------- B 量测生成 ----------
    print("\nB 量测生成（噪声统计与给定量测参数互验）")
    for tag, data, name in (("B1", cv_data, "CV 数据"), ("B2", ca_data, "CA 数据")):
        r_true = np.hypot(data["true_x"], data["true_y"])
        th_true = np.rad2deg(np.arctan2(data["true_y"], data["true_x"]))
        e_r = data["R_meas"] - r_true
        e_th = (data["theta_meas_deg"] - th_true + 180) % 360 - 180
        s_r, s_t = e_r.std(), e_th.std()
        ok_s = (abs(s_r / SIG_R - 1) < TOL_SIG) and (abs(s_t / SIG_TH - 1) < TOL_SIG)
        check(tag, f"{name} 噪声 σ 还原",
              ok_s, f"σ_R={s_r:.3f}/{SIG_R}, σ_θ={s_t:.3f}/{SIG_TH}")

    e_r = cv_data["R_meas"] - np.hypot(cv_data["true_x"], cv_data["true_y"])
    b_r = e_r.mean()
    check("B3", "量测无系统偏差 |bias|<3σ/√N",
          abs(b_r) < 3 * SIG_R / math.sqrt(len(e_r)),
          f"bias={b_r:+.4f} m, 阈值={3 * SIG_R / math.sqrt(len(e_r)):.3f} m")

    e_th = ((cv_data["theta_meas_deg"]
             - np.rad2deg(np.arctan2(cv_data["true_y"], cv_data["true_x"])))
            + 180) % 360 - 180
    thr_rho = 3.0 / math.sqrt(len(e_r))   # 白噪声 ρ1 的抽样波动约 1/√N，300 帧约 0.058
    check("B4", "噪声白性 |ρ1|<3/√N",
          abs(rho1(e_r)) < thr_rho and abs(rho1(e_th)) < thr_rho,
          f"ρ1(R)={rho1(e_r):+.4f}, ρ1(θ)={rho1(e_th):+.4f} 阈值={thr_rho:.3f}")

    # ---------- C 滤波实现 ----------
    print("\nC 滤波实现（一致性 + 合法性 + 收敛性）")
    kf_cv, est_cv, nu_cv, S_cv = run("cv", cv_data, q_cv)
    v_cv = nis_series(nu_cv, S_cv)[SKIP:]
    check("C1", "CV 数据：NIS 均值≈2（期望维数）",
          abs(v_cv.mean() - 2) < 0.5,
          f"NIS={v_cv.mean():.3f} p95={np.percentile(v_cv, 95):.2f}")

    kf_ca, est_ca, nu_ca, S_ca = run("ca", ca_data, q_ca)
    v_ca = nis_series(nu_ca, S_ca)[SKIP:]
    check("C2", "CA 数据：NIS 均值≈2",
          abs(v_ca.mean() - 2) < 0.5, f"NIS={v_ca.mean():.3f}")

    check("C3", "归一化残差白性 |ρ1|<0.25",
          abs(rho1(nu_cv[SKIP:, 0])) < 0.25 and abs(rho1(nu_ca[SKIP:, 0])) < 0.25,
          f"CV ρ1={rho1(nu_cv[SKIP:, 0]):+.3f}, CA ρ1={rho1(nu_ca[SKIP:, 0]):+.3f}")

    P = kf_ca.P
    eig_ok = np.all(np.linalg.eigvalsh((P + P.T) / 2) > 0)
    sym_ok = np.abs(P - P.T).max() < 1e-12
    check("C4", "协方差对称正定、无 NaN",
          eig_ok and sym_ok and np.all(np.isfinite(P)),
          f"min_eig={np.linalg.eigvalsh((P + P.T) / 2).min():.2e}, |P-P^T|={np.abs(P - P.T).max():.1e}")

    # CA 加速度状态能否收敛到真值：这是 CA 的验收点（用足够大的 Q 验代码本身）
    # 判据 |Δa| <= max(真值 20%, 0.002 m/s^2)，避免 a_y=0.005 这种小量被相对误差卡死
    def close(est, tru, rel=0.2, abs_tol=0.002):
        return abs(est - tru) <= max(rel * abs(tru), abs_tol)

    _, est_ca_ref, _, _ = run("ca", ca_data, 0.002)
    a_ref = est_ca_ref[130:160, 4].mean(), est_ca_ref[130:160, 5].mean()
    check("C5", "CA 加速度状态收敛（jerk_std=0.002）",
          close(a_ref[0], ax) and close(a_ref[1], ay),
          f"估计=({a_ref[0]:.4f},{a_ref[1]:.4f}) 真值=({ax},{ay})")

    # 初值扰动：换很松的初值，末帧不该偏离
    _, est_pert, _, _ = run("cv", cv_data, q_cv, P_pos=1e6, init_vx=0.0, init_vy=0.0)
    dp = math.hypot(est_pert[-1, 0] - est_cv[-1, 0], est_pert[-1, 1] - est_cv[-1, 1])
    check("C7", "初值/协方差扰动不影响末帧位置", dp < 5.0,
          f"末帧位置差={dp:.3f} m（阈值 5 m）")

    # ---------- D 模型可分 ----------
    print("\nD 模型可分（选错模型必须露馅）")
    # D1 用"加速段中段的速度滞后"判，比 NIS 稳：大 Q 的 CV 会把失配吃掉、NIS 反而正常，
    # 但结构上没有加速度状态，速度一定追不上
    a0 = int(ca_data.get("acc_from", 100))
    a1 = int(ca_data.get("acc_to", 160))
    vtx = (ca_data["true_x"][2:] - ca_data["true_x"][:-2]) / (2 * DT)   # 对应帧 1..N-2
    vty = (ca_data["true_y"][2:] - ca_data["true_y"][:-2]) / (2 * DT)
    _, est_cv_on_ca, _, _ = run("cv", ca_data, q_cv)
    _, est_ca_on_ca, _, _ = run("ca", ca_data, q_ca)

    def vel_rms_err(est):
        # 只看加速轴（x）：CV 结构上没有加速度状态，x 速度必然追不上；
        # y 轴加速度很小（0.005），两模型差别不明显，混进去只会稀释判据
        s0, s1 = a0 + 30, a1                     # 加速段中后段，跳过起始辨识段
        e = est[s0:s1, 2] - vtx[s0 - 1:s1 - 1]
        return float(np.sqrt(np.mean(e ** 2)))

    e_cv, e_ca = vel_rms_err(est_cv_on_ca), vel_rms_err(est_ca_on_ca)
    check("D1", "加速段：CV 沿加速轴速度滞后明显大于 CA",
          e_cv > 2.0 * e_ca and e_cv > 0.2,
          f"CV={e_cv:.3f}, CA={e_ca:.3f} m/s，相差 {e_cv / max(e_ca, 1e-9):.1f} 倍")

    _, _, nu_ca_on_cv, S_ca_on_cv = run("ca", cv_data, q_ca)
    v_super = nis_series(nu_ca_on_cv, S_ca_on_cv)[SKIP:]
    check("D2", "CA 吃匀速数据：NIS 仍≈2（高阶模型可退化）",
          abs(v_super.mean() - 2) < 0.5, f"NIS={v_super.mean():.2f}")

    # ---------- E 参数合理性（不计入"代码是否正确"的判定）----------
    print("\nE 参数合理性（Q 是否偏小，属调参问题，不影响代码正确性判定）")
    a_now = est_ca[130:160, 4].mean(), est_ca[130:160, 5].mean()
    ok_now = close(a_now[0], ax) and close(a_now[1], ay)
    note("E1", f"当前采用 Q 下 CA 加速度估计",
         f"({a_now[0]:.4f},{a_now[1]:.4f}) vs 真值({ax},{ay})"
         + (" ✓ 可观测" if ok_now else " ← Q 偏小，状态被冻死"))

    # ---------- 汇总 ----------
    print("\n" + "=" * 96)
    print(f"结果：{_n_pass}/{_n_all} 通过（A~D 代码正确性）")
    if _n_pass == _n_all:
        print("结论：真值生成、量测生成、滤波实现、模型可分四层全部通过 → 这套仿真可判为正确。")
        print("      注意：这只证明\"代码按设计在工作\"，不证明\"设计适用于真实海况\"；")
        print("      真实数据的失配只能靠实测日志回放（ARPA_RQ_calib.py --csv）暴露。")
    else:
        print("结论：A~D 有检查项失败，先修失败项，别用这套仿真出报告数字。")
        print("      E 区若提示 Q 偏小，属调参问题：把 jerk_std 提到能看见加速度的量级即可。")
    print("=" * 96)
    return 0 if _n_pass == _n_all else 1


if __name__ == "__main__":
    sys.exit(main())

