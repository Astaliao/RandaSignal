"""仿真数据生成与单目标报告图：只造数据、只出图，不含滤波器实现

滤波器在 kalman_sim_2D.py（KalmanFilter2D / KalmanFilterCA），本文件只负责：
  1) 按场景生成 CV / CA 的极坐标量测（含真值）
  2) 跑这两个模型、出 3.1 / 3.2 的四张图与逐帧 CSV
真实数据走 frame_stream / online_track（圈内融合）→ filter_cv_ca，与这里生成的量测格式一致。

运行：python code\\KalmanFilter\\sim_gen.py
"""

# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from kalman_sim_2D import (KN, SIGMA_R, SIGMA_THETA, ACC_STD_CV, JERK_STD_CA,
                           print_param_source, _save_fig,
                           OUT_CV, OUT_CA, _MEAS_RED, SHOW_PLOTS,
                           KalmanFilter2D, KalmanFilterCA)

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

# ============ 3、仿真数据生成（仅仿真用，负责造测量值） ============
"""
生成目标真值轨迹 + 极坐标测量值(模拟雷达输出)

返回 dict:
    true_x, true_y:                             目标真值轨迹，单位：米
    R_meas, theta_meas_deg:                     极坐标测量值(等价雷达输出)，单位：米，度
    x_meas, y_meas:                             直角坐标测量值(极坐标转换后)，单位：米 
"""

def simulate_target(N = 60, dt = 1.0, 
                    xθ = 1000.0, yθ = 500.0, vxθ = 10.0, vyθ = -5.0,
                    R_std = 5.0, theta_std_deg = 1.0, seed = None):
    
    if seed is not None:
        np.random.seed(seed)        # 固定随机种子，确保可重复性

    # 真值与测量 （船从 xθ, yθ 出发， 速度 vxθ, vyθ）
    t = np.arange(N) * dt 
    true_x = xθ + vxθ * t
    true_y = yθ + vyθ * t

    # 雷达测量 （真值 + 噪声 = 测量值）
    R_true = np.sqrt(true_x**2 + true_y**2)
    theta_true = np.arctan2(true_y, true_x)

    # 极坐标 + 噪声 = 雷达测量值
    R_meas = R_true + np.random.normal(0, R_std, N)
    theta_meas = theta_true + np.random.normal(0, np.deg2rad(theta_std_deg), N)

    # 转换为直角坐标
    x_meas = R_meas * np.cos(theta_meas)     # x = R * cos(θ)
    y_meas = R_meas * np.sin(theta_meas)     # y = R * sin(θ)

    return {
        "t": t,
        "true_x": true_x,
        "true_y": true_y,
        "R_meas": R_meas,
        "theta_meas_deg": np.rad2deg(theta_meas),
        "x_meas": x_meas,
        "y_meas": y_meas,
    }

# ============ 3.5、仿真CA数据 ============
def simulate_target_CA(N = 60, dt = 1.0, 
                    xθ = 1000.0, yθ = 500.0, vxθ = 10.0, vyθ = -5.0, a = (0.08,0.03),
                    segments = (100,200),
                    R_std = 6.326, theta_std_deg = 0.996, seed = 42):
    if seed is not None:
        np.random.seed(seed)        # 固定随机种子，确保可重复性

    ax, ay = a
    t = np.arange(N) * dt
    true_x, true_y = np.empty(N), np.empty(N) 
    px,py = xθ, yθ
    vx,vy = vxθ, vyθ
    for k in range(N):
        true_x[k] = px; true_y[k] = py
        if segments[0] <= k < segments[1]:
            px += vx * dt + 0.5 * ax * dt**2
            py += vy * dt + 0.5 * ay * dt**2
            vx += ax * dt
            vy += ay * dt
        else:
            px += vx * dt
            py += vy * dt

    R_true = np.hypot(true_x, true_y)
    theta_true = np.arctan2(true_y, true_x)
    R_meas = R_true + np.random.normal(0, R_std, N)
    theta_meas = theta_true + np.random.normal(0, np.deg2rad(theta_std_deg), N)

    x_meas = R_meas * np.cos(theta_meas)     # x = R * cos(θ)
    y_meas = R_meas * np.sin(theta_meas)     # y = R * sin(θ)

    return {
        "t": t,
        "true_x": true_x,
        "true_y": true_y,
        "R_meas": R_meas,
        "theta_meas_deg": np.rad2deg(theta_meas),
        "x_meas": x_meas,
        "y_meas": y_meas,
    }

# ============ 5、CV vs CA 对比 ============
def compare_cv_ca():
    print_param_source()
    data = simulate_target_CA(N=300, dt=2.5, seed=42,
                              R_std=SIGMA_R, theta_std_deg=SIGMA_THETA)
    N = len(data["R_meas"])
    kf_cv = KalmanFilter2D(dt=2.5, R_std=SIGMA_R, theta_std_deg=SIGMA_THETA,
                           theta_w=ACC_STD_CV)
    kf_ca = KalmanFilterCA(dt=2.5, R_std=SIGMA_R, theta_std_deg=SIGMA_THETA,
                           sigma_jerk=JERK_STD_CA)

    est_cv = np.array([kf_cv.update(r, th) for r, th in
                       zip(data["R_meas"], data["theta_meas_deg"])])
    est_ca = np.array([kf_ca.update(r, th) for r, th in
                       zip(data["R_meas"], data["theta_meas_deg"])])

    # 估计航速
    spd_cv = np.hypot(est_cv[:, 2], est_cv[:, 3]) / KN
    spd_ca = np.hypot(est_ca[:, 2], est_ca[:, 3]) / KN

    # 真值航速（差分，dt 即帧间隔）
    tvx, tvy = np.gradient(data["true_x"], 2.5), np.gradient(data["true_y"], 2.5) 
    spd_true = np.hypot(tvx, tvy) / KN


    def seg_rms(err, a0, a1):
        return np.sqrt(np.mean(err[a0:a1] ** 2))

    e_cv = np.hypot(est_cv[:, 0] - data["true_x"], est_cv[:, 1] - data["true_y"])
    e_ca = np.hypot(est_ca[:, 0] - data["true_x"], est_ca[:, 1] - data["true_y"])

    segs = {"前100帧(匀速)": (0, 100),
            "中100帧(匀加速)": (100, 200),
            "后100帧(匀速)": (200, N)}
    print("-" * 62)
    print("CV vs CA . 位置 RMS(m)")
    print(f"{'分段':<14s} | {'CV':>7s} m | {'CA':>7s} m | 结论")
    for name, (a0, a1) in segs.items():
        r_cv, r_ca = seg_rms(e_cv, a0, a1), seg_rms(e_ca, a0, a1)
        print(f"{name:14s} | {r_cv:7.1f} m | {r_ca:7.1f} m |"
              f" {'CA更优' if r_ca < r_cv else 'CV更优/相等'}")
    a_est = est_ca[190:200, 4:6].mean(axis=0)
    print(f"CA加速度估计(真值0.08 0.03) a_est = {a_est[0]:.3f} {a_est[1]:.3f}m/s²")

    # 对比图(1行 2列 航迹对比+位置误差对比)
    plt.figure(figsize=(14, 6))
    plt.subplot(1, 3, 1)
    plt.plot(data["true_x"], data["true_y"], "g-", lw=2, label="真值(匀速+匀加速)")
    plt.plot(est_cv[:, 0], est_cv[:, 1], "b-", lw=1.5, label="CV估计")
    plt.plot(est_ca[:, 0], est_ca[:, 1], "m-", lw=1.5, label="CA估计")
    plt.xlabel("x(m)")
    plt.ylabel("y(m)")
    plt.title("CV vs CA 航迹对比")
    plt.legend(); plt.grid(True); plt.axis("equal")

    plt.subplot(1, 3, 2)
    k = np.arange(N)
    plt.plot(k, e_cv, "b-", lw=1.5, label="CV位置误差")
    plt.plot(k, e_ca, "m-", lw=1.5, label="CA位置误差")
    plt.axvspan(100, 200, color="r", alpha=0.15, label="匀加速段")
    plt.xlabel("帧号")
    plt.ylabel("位置误差(m)")
    plt.title("CV vs CA 位置误差对比")
    plt.legend(); plt.grid(True)
    plt.tight_layout()

    plt.subplot(1, 3, 3)          # 原来 1×2 改成 1×3
    plt.axvspan(100, 200, color="r", alpha=0.15)
    plt.plot(k, spd_true,   "g--", lw=2,   label="真值航速")
    plt.plot(k, spd_cv, "b-",  lw=1.4, label=f"CV  抖动 {np.std(spd_cv[200:]):.2f} kn")
    plt.plot(k, spd_ca, "m-",  lw=1.4, label=f"CA  抖动 {np.std(spd_ca[200:]):.2f} kn")
    plt.xlabel("帧号"); plt.ylabel("航速 (kn)"); plt.title("航速对比")
    plt.legend(); plt.grid(True)
    plt.show()



# ============ 5.1、CA 仿真报告四元素图：航迹 / x 误差 / y 误差 / 航速 ============
def plot_ca_report(dt=2.5, N=600, sigma_jerk=None, seed=7,
                   csv_path=None, outdir=None):
    """
    CA 模型仿真报告用的四张独立图（与 CV 版一一对应）：
        fig_ca_traj.png  二维航迹（红色为雷达量测散点）
        fig_ca_ex.png    x 方向误差（红色为量测误差）
        fig_ca_ey.png    y 方向误差
        fig_ca_v.png     航速收敛
    场景与报告一致：12.0 kn 直航，第 100~160 帧沿航向加速 0.02 m/s^2
    R / Q 默认取 tune_result.json 的标定值
    """
    print_param_source()
    sigma_jerk = JERK_STD_CA if sigma_jerk is None else sigma_jerk
    outdir = OUT_CA if outdir is None else outdir
    csv_path = (os.path.join(outdir, "frame_data_ca.csv")
                if csv_path is None else csv_path)
    data = simulate_target_CA(N=N, dt=dt, xθ=1000.0, yθ=500.0,
                              vxθ=6.0, vyθ=1.5, a=(0.02, 0.005), segments=(100, 160),
                              R_std=SIGMA_R, theta_std_deg=SIGMA_THETA, seed=seed)
    kf = KalmanFilterCA(dt=dt, R_std=SIGMA_R, theta_std_deg=SIGMA_THETA,
                        sigma_jerk=sigma_jerk)
    est = np.array([kf.update(r, th) for r, th in
                    zip(data["R_meas"], data["theta_meas_deg"])])

    k = np.arange(N)
    tx, ty = data["true_x"], data["true_y"]
    mx, my = data["x_meas"], data["y_meas"]
    ex, ey = est[:, 0] - tx, est[:, 1] - ty

    spd_t = np.hypot(np.gradient(tx, dt), np.gradient(ty, dt)) / KN
    spd_e = np.hypot(est[:, 2], est[:, 3]) / KN

    # 指标打印（对应报告第二节的表）
    rms_m = np.sqrt(np.mean((mx[5:] - tx[5:]) ** 2 + (my[5:] - ty[5:]) ** 2))
    rms_e = np.sqrt(np.mean(ex[5:] ** 2 + ey[5:] ** 2))
    print("-" * 64)
    print("CA 仿真结果（第 5 帧起统计，首帧为初始化）")
    print(f"  位置 RMS：测量 {rms_m:7.2f} m   估计 {rms_e:7.2f} m   改善 {(1 - rms_e / rms_m) * 100:.1f}%")
    print(f"  末帧速度：真值 ({np.gradient(tx, dt)[-1]:.3f}, {np.gradient(ty, dt)[-1]:.3f}) m/s   "
          f"估计 ({est[-1, 2]:.3f}, {est[-1, 3]:.3f}) m/s")
    print(f"  末帧航速：真值 {spd_t[-1]:.2f} kn   估计 {spd_e[-1]:.2f} kn   "
          f"平稳段抖动 {np.std(spd_e[200:]):.2f} kn")
    print(f"  加速度(130~160帧)：真值 (0.020, 0.005)   估计 "
          f"({est[130:160, 4].mean():.3f}, {est[130:160, 5].mean():.3f}) m/s^2")
    print("-" * 64)

    # 逐帧数据存 CSV（真值 / 量测 / 估计 / 误差 / 航速，一并留着便于复核）
    if csv_path:
        try:
            d = os.path.dirname(os.path.abspath(csv_path))
            if d:
                os.makedirs(d, exist_ok=True)
            header = ("frame,t_s,true_x,true_y,R_meas,theta_meas_deg,x_meas,y_meas,"
                      "est_x,est_y,est_vx,est_vy,est_ax,est_ay,"
                      "err_x,err_y,err_pos,spd_true_kn,spd_est_kn")
            arr = np.column_stack([k, data["t"], tx, ty,
                                   data["R_meas"], data["theta_meas_deg"], mx, my,
                                   est[:, 0], est[:, 1], est[:, 2], est[:, 3],
                                   est[:, 4], est[:, 5],
                                   ex, ey, np.hypot(ex, ey), spd_t, spd_e])
            np.savetxt(csv_path, arr, delimiter=",",
                       header=header, comments="",
                       fmt=["%d"] + ["%.4f"] * (arr.shape[1] - 1))
            print(f"  该帧数据已存：{csv_path}（{N} 行 × {arr.shape[1]} 列）")
        except Exception as e:
            print(f"  CSV 保存失败（可改 csv_path）：{e}")

    # ---------- 图 1：二维航迹（红色 = 雷达量测散点）----------
    fig = plt.figure(figsize=(7.4, 5.8))
    plt.plot(tx, ty, "k-", lw=2.2, label="真值")
    plt.plot(mx, my, ".", color=_MEAS_RED, ms=3.0, alpha=0.55, label="雷达量测")
    plt.plot(est[:, 0], est[:, 1], "m-", lw=1.6, label="CA 估计")
    plt.plot(tx[100], ty[100], "^", color="k", ms=8, mfc="none", label="加速起点")
    plt.plot(tx[160], ty[160], "v", color="k", ms=8, mfc="none", label="加速终点")
    plt.plot(tx[0], ty[0], "ks", ms=7, label="起点")
    plt.plot(tx[-1], ty[-1], "ko", ms=7, mfc="none", label="终点")
    plt.xlabel("x (m)"); plt.ylabel("y (m)")
    plt.title("二维航迹（CA 匀加速模型）")
    plt.legend(fontsize=9, loc="upper left"); plt.grid(True, alpha=0.3)
    plt.axis("equal")
    _save_fig(fig, outdir, "fig_ca_traj.png")

    # ---------- 图 2：x 方向误差（红色 = 量测误差）----------
    fig = plt.figure(figsize=(7.4, 5.0))
    plt.axvspan(100, 160, color="r", alpha=0.10, label="加速段")
    plt.plot(k, mx - tx, color=_MEAS_RED, lw=1.0,
             label=f"x 量测误差  RMS {np.sqrt(np.mean((mx[5:] - tx[5:]) ** 2)):.1f} m")
    plt.plot(k, ex, "m-", lw=1.4,
             label=f"x 估计误差  RMS {np.sqrt(np.mean(ex[5:] ** 2)):.1f} m")
    plt.axhline(0, color="k", lw=1)
    plt.xlabel("帧号"); plt.ylabel("误差 (m)"); plt.title("x 方向误差")
    plt.legend(fontsize=9); plt.grid(True, alpha=0.3)
    _save_fig(fig, outdir, "fig_ca_ex.png")

    # ---------- 图 3：y 方向误差 ----------
    fig = plt.figure(figsize=(7.4, 5.0))
    plt.axvspan(100, 160, color="r", alpha=0.10, label="加速段")
    plt.plot(k, my - ty, color=_MEAS_RED, lw=1.0,
             label=f"y 量测误差  RMS {np.sqrt(np.mean((my[5:] - ty[5:]) ** 2)):.1f} m")
    plt.plot(k, ey, "m-", lw=1.4,
             label=f"y 估计误差  RMS {np.sqrt(np.mean(ey[5:] ** 2)):.1f} m")
    plt.axhline(0, color="k", lw=1)
    plt.xlabel("帧号"); plt.ylabel("误差 (m)"); plt.title("y 方向误差")
    plt.legend(fontsize=9); plt.grid(True, alpha=0.3)
    _save_fig(fig, outdir, "fig_ca_ey.png")

    # ---------- 图 4：航速收敛 ----------
    fig = plt.figure(figsize=(7.4, 5.0))
    plt.axvspan(100, 160, color="r", alpha=0.10, label="加速段")
    plt.plot(k, spd_t, "k--", lw=2.0, label="真值航速")
    plt.plot(k, spd_e, "m-", lw=1.4,
             label=f"CA 估计（平稳段抖动 {np.std(spd_e[200:]):.2f} kn）")
    plt.xlabel("帧号"); plt.ylabel("航速 (kn)"); plt.title("速度收敛曲线")
    plt.legend(fontsize=9); plt.grid(True, alpha=0.3)
    plt.ylim(max(0, spd_e[1:].min() - 1), spd_t.max() + 2)
    _save_fig(fig, outdir, "fig_ca_v.png")


# ============ 3.8、CV 四元素图（航迹 / x 误差 / y 误差 / 航速） ============
def plot_cv_report(dt=2.5, N=300, seed=42,
                   xθ=1000.0, yθ=500.0, vxθ=10.0, vyθ=-5.0,
                   R_std=None, theta_std_deg=None, theta_w=None,
                   csv_path=None, outdir=None):
    """CV（匀速）模型：一次跑完，出四张单图落盘。
    与 plot_ca_report 的四张图一一对应：二维航迹 / x 误差 / y 误差 / 航速。
    红色为雷达量测，黑色为真值，蓝色为滤波估计。
    R / Q 默认取 tune_result.json 的标定值，显式传参可临时覆盖。
    """
    print_param_source()
    R_std = SIGMA_R if R_std is None else R_std
    theta_std_deg = SIGMA_THETA if theta_std_deg is None else theta_std_deg
    theta_w = ACC_STD_CV if theta_w is None else theta_w
    outdir = OUT_CV if outdir is None else outdir
    csv_path = (os.path.join(outdir, "frame_data_cv.csv")
                if csv_path is None else csv_path)

    data = simulate_target(N=N, dt=dt, xθ=xθ, yθ=yθ, vxθ=vxθ, vyθ=vyθ,
                           R_std=R_std, theta_std_deg=theta_std_deg, seed=seed)

    # 流式逐帧送入（模拟雷达每圈一帧）
    kf = KalmanFilter2D(dt=dt, R_std=R_std, theta_std_deg=theta_std_deg, theta_w=theta_w)
    est = np.array([kf.update(data["R_meas"][k], data["theta_meas_deg"][k]) for k in range(N)])

    tx, ty = data["true_x"], data["true_y"]
    mx, my = data["x_meas"], data["y_meas"]
    bx, by = est[:, 0], est[:, 1]
    k = np.arange(N)

    err_mx, err_my = mx - tx, my - ty          # 测量误差
    err_ex, err_ey = bx - tx, by - ty          # 估计误差

    spd_t = np.full(N, np.hypot(vxθ, vyθ) / KN)          # 真值航速（匀速，常数）
    spd_e = np.hypot(est[:, 2], est[:, 3]) / KN          # 估计航速

    s = slice(4, None)                                   # 第 5 帧起统计
    rms = lambda a: float(np.sqrt(np.mean(a[s] ** 2)))

    print("-" * 64)
    print("CV 仿真结果（第 5 帧起统计，首帧为初始化）")
    print(f"  x  RMS：测量 {rms(err_mx):7.3f} m   估计 {rms(err_ex):7.3f} m"
          f"   改善 {100 * (1 - rms(err_ex) / rms(err_mx)):.1f}%")
    print(f"  y  RMS：测量 {rms(err_my):7.3f} m   估计 {rms(err_ey):7.3f} m"
          f"   改善 {100 * (1 - rms(err_ey) / rms(err_my)):.1f}%")
    pm = np.sqrt(np.mean(err_mx[s] ** 2 + err_my[s] ** 2))
    pe = np.sqrt(np.mean(err_ex[s] ** 2 + err_ey[s] ** 2))
    print(f"  位置 RMS：测量 {pm:7.3f} m   估计 {pe:7.3f} m   改善 {100 * (1 - pe / pm):.1f}%")
    print(f"  末帧速度：真值 ({vxθ:.3f}, {vyθ:.3f}) m/s   估计 ({est[-1, 2]:.3f}, {est[-1, 3]:.3f}) m/s")
    print(f"  末帧航速：真值 {spd_t[-1]:.2f} kn   估计 {spd_e[-1]:.2f} kn"
          f"   平稳段抖动 {np.std(spd_e[-100:]):.2f} kn")
    print("-" * 64)

    # 逐帧数据存 CSV（与 CA 版同一套列，便于两边对拍）
    if csv_path:
        try:
            d = os.path.dirname(os.path.abspath(csv_path))
            if d:
                os.makedirs(d, exist_ok=True)
            header = ("frame,t_s,true_x,true_y,R_meas,theta_meas_deg,x_meas,y_meas,"
                      "est_x,est_y,est_vx,est_vy,err_x,err_y,err_pos,"
                      "spd_true_kn,spd_est_kn")
            arr = np.column_stack([k, data["t"], tx, ty, data["R_meas"],
                                   data["theta_meas_deg"], mx, my,
                                   bx, by, est[:, 2], est[:, 3],
                                   err_ex, err_ey, np.hypot(err_ex, err_ey),
                                   spd_t, spd_e])
            np.savetxt(csv_path, arr, delimiter=",", header=header, comments="",
                       fmt=["%d"] + ["%.4f"] * (arr.shape[1] - 1))
            print(f"  该帧数据已存：{csv_path}（{N} 行 × {arr.shape[1]} 列）")
        except Exception as e:
            print(f"  CSV 保存失败（可改 csv_path）：{e}")

    # ---------- 图 1：二维航迹（红色 = 雷达量测散点）----------
    fig = plt.figure(figsize=(7.4, 5.8))
    plt.plot(tx, ty, "k-", lw=2.2, label="真值")
    plt.plot(mx, my, ".", color=_MEAS_RED, ms=3.0, alpha=0.55, label="雷达量测")
    plt.plot(bx, by, "b-", lw=1.5, label="EKF 估计")
    plt.plot(tx[0], ty[0], "ks", ms=7, label="起点")
    plt.plot(tx[-1], ty[-1], "ko", ms=7, mfc="none", label="终点")
    plt.xlabel("x (m)"); plt.ylabel("y (m)")
    plt.title("二维航迹（CV 匀速模型）")
    plt.legend(fontsize=9, loc="upper right"); plt.grid(True, alpha=0.3)
    plt.axis("equal")
    _save_fig(fig, outdir, "fig_cv_traj.png")

    # ---------- 图 2：x 方向误差（红色 = 量测误差）----------
    fig = plt.figure(figsize=(7.4, 5.0))
    plt.plot(k, err_mx, color=_MEAS_RED, lw=1.0, label=f"x 量测误差 RMS {rms(err_mx):.1f} m")
    plt.plot(k, err_ex, "b-", lw=1.4, label=f"x 估计误差 RMS {rms(err_ex):.1f} m")
    plt.axhline(0, color="k", lw=1)
    plt.xlabel("帧号"); plt.ylabel("误差 (m)"); plt.title("x 方向误差")
    plt.legend(fontsize=9); plt.grid(True, alpha=0.3)
    _save_fig(fig, outdir, "fig_cv_ex.png")

    # ---------- 图 3：y 方向误差 ----------
    fig = plt.figure(figsize=(7.4, 5.0))
    plt.plot(k, err_my, color=_MEAS_RED, lw=1.0, label=f"y 量测误差 RMS {rms(err_my):.1f} m")
    plt.plot(k, err_ey, "b-", lw=1.4, label=f"y 估计误差 RMS {rms(err_ey):.1f} m")
    plt.axhline(0, color="k", lw=1)
    plt.xlabel("帧号"); plt.ylabel("误差 (m)"); plt.title("y 方向误差")
    plt.legend(fontsize=9); plt.grid(True, alpha=0.3)
    _save_fig(fig, outdir, "fig_cv_ey.png")

    # ---------- 图 4：航速收敛 ----------
    fig = plt.figure(figsize=(7.4, 5.0))
    plt.plot(k, spd_t, "k--", lw=2.0, label="真值航速")
    plt.plot(k, spd_e, "b-", lw=1.4,
             label=f"EKF 估计航速（平稳段抖动 {np.std(spd_e[-100:]):.2f} kn）")
    plt.xlabel("帧号"); plt.ylabel("航速 (kn)"); plt.title("速度收敛曲线")
    plt.legend(fontsize=9); plt.grid(True, alpha=0.3)
    _save_fig(fig, outdir, "fig_cv_v.png")


# ============ 4、主函数 ============
def main():
    print_param_source()
    # 1. 造真值 + 测量值
    data = simulate_target(N=300, dt=2.5, seed=42,
                           R_std=SIGMA_R, theta_std_deg=SIGMA_THETA)
    #data = simulate_circle(N=300, dt=2.5, radius=1000, omega=0.02, seed=42)
    N = len(data["R_meas"])
    # 2a. 极坐标入口
    # x_est, P = kalman_filter_polar(data["R_meas"], data["theta_meas_deg"], dt=2.5, R_std=5.0)

    # 2b. 直角坐标入口
    # x_est, P = kalman_filter_cartesian(data["x_meas"], data["y_meas"], dt=1.0, R_std=5.0)

    # 2c. 创建流式滤波器
    kf = KalmanFilter2D(dt=2.5, R_std=SIGMA_R, theta_std_deg=SIGMA_THETA,
                        theta_w=ACC_STD_CV)
    #kf = KalmanFilterCA(dt=2.5, R_std=SIGMA_R, theta_std_deg=SIGMA_THETA,
    #                    sigma_jerk=JERK_STD_CA)

    # 3. 逐步送入测量，模拟雷达实时数据
    est = []
    for k in range(N):
        R = data["R_meas"][k]               # 本帧距离
        theta = data["theta_meas_deg"][k]   # 本帧角度
        x = kf.update(R, theta)             # 得到本帧 [x, y, vx, vy]
        est.append(x)                       
    x_est = np.array(est)                   # (N, 4)

    est_x = x_est[:, 0]
    est_y = x_est[:, 1]
    est_vx = x_est[:, 2]
    est_vy = x_est[:, 3]

    err_meas_x = data["x_meas"] - data["true_x"]
    err_est_x = est_x - data["true_x"]
    err_meas_y = data["y_meas"] - data["true_y"]
    err_est_y = est_y - data["true_y"]

    print("-" * 72)
    print(f"测量 RMS(x) = {np.sqrt(np.mean(err_meas_x**2)):.3f} m")
    print(f"EKF估计 RMS(x) = {np.sqrt(np.mean(err_est_x**2)):.3f} m")
    print(f"测量 RMS(y) = {np.sqrt(np.mean(err_meas_y**2)):.3f} m")
    print(f"EKF估计 RMS(y) = {np.sqrt(np.mean(err_est_y**2)):.3f} m")
    print(f"速度收敛 vx = {est_vx[-1]:.3f} m/s (真值10 m/s)")
    print(f"速度收敛 vy = {est_vy[-1]:.3f} m/s (真值-5 m/s)")

    plt.figure(figsize=(15, 8))
    # 左上图：x-y平面圆周航迹
    plt.subplot(2, 2, 1)
    plt.plot(data['true_x'], data['true_y'], 'g-', lw=2, label='真值(圆周)')
    plt.plot(data['x_meas'], data['y_meas'], 'r.', ms=3, label='测量')
    plt.plot(est_x, est_y, 'b-', lw=1.5, label='滤波估计')
    plt.xlabel('x (m)'); plt.ylabel('y (m)')
    plt.title('圆周目标 EKF跟踪')
    plt.legend(); plt.grid(True); plt.axis('equal')

    # 右上图：x方向误差
    plt.subplot(2, 2, 2)
    plt.plot(data['t'],err_meas_x, 'r.', ms=3, label= '测量误差(x)')
    plt.plot(data['t'],err_est_x, 'b-', lw=1.5, label= '滤波估计误差(x)')
    plt.xlabel('时间 (s)'); plt.ylabel('误差 (m)')
    plt.title('x方向误差')
    plt.legend(); plt.grid(True)

    # 左下图：y方向误差
    plt.subplot(2, 2, 3)
    plt.plot(data['t'],err_meas_y, 'r.', ms=3, label= '测量误差(y)')
    plt.plot(data['t'],err_est_y, 'b-', lw=1.5, label= '滤波估计误差(y)')
    plt.xlabel('时间 (s)'); plt.ylabel('误差 (m)')
    plt.title('y方向误差')
    plt.legend(); plt.grid(True)

    # 右下图：速度收敛曲线
    plt.subplot(2,2,4)
    plt.plot(data['t'],est_vx, label="est vx")
    plt.plot(data['t'],est_vy, label="est vy")
    plt.axhline(y=10,color='r',ls='--',label="vx真值=10")
    plt.axhline(y=-5,color='g',ls='--',label="vy真值=-5")
    plt.xlabel("时间s");plt.ylabel("速度 m/s")
    plt.title("速度收敛曲线")
    plt.legend();plt.grid(True)

    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    plot_ca_report()     # CA 四元素图：航迹 / x 误差 / y 误差 / 航速
    plot_cv_report()     # CV 四元素图：航迹 / x 误差 / y 误差 / 航速
    #main()             # CV 版 2×2 汇总图（旧版，窗口显示，不存文件）
    # compare_cv_ca()    # CV vs CA 对照（航迹 / 位置误差 / 航速）