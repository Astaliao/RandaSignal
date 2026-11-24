# ---- 模块路径引导：让同包各子目录互相可 import，ROOT 由 paths.py 统一给出 ----
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import paths
ROOT = paths.ROOT
import json
import math
import os
import numpy as np
import matplotlib.pyplot as plt

# 解决 matplotlib 中文显示为方框的问题
plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei']
plt.rcParams['axes.unicode_minus'] = False

KN = 0.514444          # m/s -> kn
print("[KF] 已加载 " + __file__, flush=True)   # 诊断行：确认运行时用的是这份文件


# ============ 0、标定参数：R / Q 一律从 tune_result.json 读 ============
# 由 ARPA_RQ_calib.py 产出（python ARPA_RQ_calib.py --demo 或 --csv ...）
# 真实链路要换成本次标定的结果时，设环境变量 KF_TUNE_JSON 指向那个 json 即可（不用改代码）
_TUNE_JSON = os.environ.get("KF_TUNE_JSON") or paths.TUNE_JSON

# 找不到标定文件时的兜底（与仿真报告当前那版一致）
_FALLBACK = {"sigma_r": 6.326, "sigma_theta_deg": 0.996,
             "acc_std": 0.158, "jerk_std": 0.002}

# False = 只采用标定的 R，Q 退回报告口径（内置仿真数据是"零模型失配"的，
# 在它上面调出来的 Q 会贴到下界，拿去跑真实/机动场景会过刚，故留个开关）
USE_TUNED_Q = True


def load_tuned(path=_TUNE_JSON):
    """读 R/Q 标定结果；返回 dict，附 source 说明便于打印"""
    out = dict(_FALLBACK)
    out["source"] = f"内置默认值（未找到 {os.path.basename(path)}）"
    if path and os.path.exists(path):
        try:
            with open(path, "r", encoding="utf-8") as f:
                d = json.load(f)
            if "R" in d and isinstance(d["R"], dict):          # 嵌套式：ARPA_RQ_calib / 仿真标定
                out["sigma_r"] = float(d["R"]["sigma_r_m"])
                out["sigma_theta_deg"] = float(d["R"]["sigma_theta_deg"])
                if USE_TUNED_Q:
                    qc, qa = d["Q"]["cv"], d["Q"]["ca"]
                    out["acc_std"] = float(qc["q_value"])
                    out["jerk_std"] = float(qa["q_value"])
                    # q_status=boundary 表示扫描值贴在扫描边界，json 里的 q_value 已是回退后的经验值
                    out["q_status"] = {"cv": qc.get("q_status", "ok"),
                                       "ca": qa.get("q_status", "ok")}
                    out["q_raw"] = {"cv": qc.get("q_value_raw"), "ca": qa.get("q_value_raw")}
                    out["source"] = os.path.abspath(path)
                else:
                    out["source"] = (f"{os.path.abspath(path)}（仅 R）"
                                     " + Q 用内置默认值")
            else:                                              # 平铺式：radar_feed.calibrate 写出来的
                out["sigma_r"] = float(d["sigma_r"])
                out["sigma_theta_deg"] = float(d["sigma_theta_deg"])
                if USE_TUNED_Q and "acc_std" in d:
                    out["acc_std"] = float(d["acc_std"])
                    out["jerk_std"] = float(d.get("jerk_std", out["jerk_std"]))
                out["q_status"] = {"cv": "ok", "ca": "ok"}
                out["source"] = os.path.abspath(path)
        except Exception as e:
            out["source"] = f"内置默认值（读 {path} 失败：{e}）"
    return out


TUNED = load_tuned()
SIGMA_R = TUNED["sigma_r"]              # 测距噪声 sigma，m
SIGMA_THETA = TUNED["sigma_theta_deg"]  # 方位噪声 sigma，deg
ACC_STD_CV = TUNED["acc_std"]           # CV 的过程噪声标量，m/s^2
JERK_STD_CA = TUNED["jerk_std"]         # CA 的过程噪声标量，m/s^3


def print_param_source():
    """每次仿真开头打印参数来源，避免改了 json 却不知道有没有生效"""
    print("-" * 72)
    print(f"R/Q 参数来源：{TUNED['source']}")
    print(f"  sigma_R = {SIGMA_R:.4f} m   sigma_theta = {SIGMA_THETA:.4f} deg")
    print(f"  CV acc_std  = {ACC_STD_CV:.5f} m/s^2")
    print(f"  CA jerk_std = {JERK_STD_CA:.5f} m/s^3")
    st = TUNED.get("q_status", {})
    for k, name in (("cv", "acc_std"), ("ca", "jerk_std")):
        if st.get(k) == "boundary":
            raw = (TUNED.get("q_raw") or {}).get(k)
            print(f"  注：{name} 的扫描值 {raw:.5f} 贴扫描边界，已回退经验值，"
                  "不拿它跑机动场景")
    print("-" * 72)


# ---- 出图约定：雷达量测一律红色，真值黑/虚线，滤波估计蓝(CV)/品红(CA) ----
_MEAS_RED = "#d62728"
_ROOT = paths.ROOT
OUT_CV = os.path.join(_ROOT, "doc", "res", "cv_check")
OUT_CA = os.path.join(_ROOT, "doc", "res", "ca_check")
SHOW_PLOTS = False          # True 才弹窗，默认只落盘


def _save_fig(fig, outdir, name):
    os.makedirs(outdir, exist_ok=True)
    p = os.path.join(outdir, name)
    fig.tight_layout()
    try:
        fig.savefig(p, dpi=170, bbox_inches="tight")
    except OSError:                     # 偶发 Errno 22，退回不带 bbox
        fig.savefig(p, dpi=170)
    print(f"  图已存：{p}")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return p

# ============ 1、核心滤波：直角坐标卡尔曼滤波（真实/仿真通用） ============
"""
二维卡尔曼滤波核心（直角坐标测量输入）：

参数：
    x_meas,y_meas:                     测量位置，单位：米
    dt:                                时间间隔，单位：秒
    R_std:                             测量噪声标准差，单位：米
    init_vx,init_vy:                   初始速度，单位：米/s
    P_pos,P_vel:                       初始位置/速度不确定度协方差，单位：米^2

返回：
    x_est:                            (N, 4) 估计状态，[x,y,vx,vy] 单位：米
    P    :                            (4, 4) 估计协方差，单位：米^2
"""
def kalman_filter_cartesian(x_meas, y_meas, 
                            dt = 1.0,
                            R_std = 5.0,
                            init_vx = 0.0, init_vy = 0.0,
                            P_pos = 100.0, P_vel = 1.0):
                            
    x_meas = np.asarray(x_meas, dtype=float)
    y_meas = np.asarray(y_meas, dtype=float)
    N = len(x_meas)

    # ---------- 模型矩阵 ----------
    F = np.array([[1.0, 0.0, dt, 0.0], 
                  [0.0, 1.0, 0.0, dt],
                  [0.0, 0.0, 1.0, 0.0],
                  [0.0, 0.0, 0.0, 1.0]])

    H = np.array([[1.0,  0.0, 0.0, 0.0],
                  [0.0, 1.0, 0.0, 0.0]])
    
    Q = np.eye(4) * 0.01
    Q[0,0] = 0.0
    Q[1,1] = 0.0

    R = np.array([[R_std**2, 0.0],
                  [0.0, R_std**2]])

    # ---------- 初始化(用第一次测量当初始位置) ----------
    x = np.array([x_meas[0], y_meas[0], init_vx, init_vy])
    P = np.diag([P_pos, P_pos, P_vel, P_vel])
    I = np.eye(4)

    x_est = np.zeros((N, 4))   # 保存估计状态

    # ---------- 循环更新(五大核心公式) ----------
    for k in range(N):
        z_k = np.array([x_meas[k], y_meas[k]])      # Z_k = [x,y]ᵀ

        # ---- 预测 ----
        x_pred = F @ x                              # ① 预测状态
        P_pred = F @ P @ F.T + Q                    # ② 预测协方差

        # ---- 更新 ----    
        S = H @ P_pred @ H.T + R                    # ③a 新息协方差（2x2 矩阵）
        K = P_pred @ H.T @ np.linalg.inv(S)         # ③b 卡尔曼增益（4x2 矩阵）
        y = z_k - H @ x_pred                        # ④a 残差：测量值 - 预量值
        x = x_pred + K @ y                          # ④b 更新状态：预测值 + 增益 * 残差
        P = (I - K @ H) @ P_pred                    # ⑤ 更新协方差
        
        x_est[k] = x.flatten()
    
    return x_est, P

# ============ 2、极坐标入口：先转直角坐标，再调核心 ============
"""
极坐标入口：先 (R, θ) -> (x, y) ，再调核心滤波。

参数：
    R_meas:                     测量距离，单位：米
    theta_meas_deg:             测量角度，单位：度
    **kwargs:                   其他核心滤波参数，透传给 kalman_filter_cartesian()
"""
def kalman_filter_polar(R_meas, theta_meas_deg, **kwargs):
    # 转换为直角坐标
    R_meas = np.asarray(R_meas, dtype=float)
    theta = np.deg2rad(np.asarray(theta_meas_deg, dtype=float))

    x_meas = R_meas * np.cos(theta)     # x = R * cos(θ)
    y_meas = R_meas * np.sin(theta)     # y = R * sin(θ)

    # 调用核心滤波
    return kalman_filter_cartesian(x_meas, y_meas, **kwargs)

# ============ 2.5、流式处理（一帧一帧处理） CV模型 ============
"""
流式处理（一帧一帧处理，不知道总帧数也能处理）：

用法：
    kf = KalmanFilter2D(dt=2.5, R_std=5.0)
    while 雷达有数据:
        R, theta = 从雷达获取数据()       # 米，度
        x_est = kf.update(R, theta)      # 返回[x,y,vx,vy]
原理：卡尔曼滤波是递归的，只需保存上一帧的状态 x 和协方差 P，
     每来一帧做一次"预测-更新"，不需要历史数据。
"""
class KalmanFilter2D:
    def __init__(self, dt = 1.0, R_std = 5.0, theta_std_deg = 0.01, theta_w = 0.5,
                 init_vx = 0.0, init_vy = 0.0,
                 P_pos = 100.0, P_vel = 20.0):
        # ---- 模型矩阵（固定不变，只算一次）----
        self.F = np.array([[1.0, 0.0, dt, 0.0], 
                          [0.0, 1.0, 0.0, dt],
                          [0.0, 0.0, 1.0, 0.0],
                          [0.0, 0.0, 0.0, 1.0]])

        # Q：过程噪声
        self.Q = theta_w**2 * np.array([[dt**4/4, 0, dt**3/2, 0],
                                        [0, dt**4/4, 0, dt**3/2],
                                        [dt**3/2,0,dt**2,0],
                                        [0,dt**3/2,0,dt**2]])
        theta_std_rad = np.deg2rad(theta_std_deg)
        self.R = np.diag([R_std**2, theta_std_rad**2])
        self.I = np.eye(4)

        # ---- 内部状态（先不初始化，等第一帧测量）----
        self.x = None    # 状态 [x, y, vx, vy]
        self.P = None    # 协方差 4×4
        self.initialized = False
        self.init_vx, self.init_vy = init_vx, init_vy
        self.P_pos, self.P_vel = P_pos, P_vel
        self.rec = []    # 逐帧 (新息 nu, 新息协方差 S)，供一致性检验用
        self.n_upd = 0   # 调用 update 的次数（打印用）

    def h(self, x):
        px, py = x[0], x[1]
        r = math.hypot(px, py)
        theta = math.atan2(py, px)
        return np.array([r, theta])

    def H_jacobian(self, x):
        px, py = x[0], x[1]
        r2 = px*px + py*py
        r = math.sqrt(r2)
        if r < 1e-6:
            r = 1e-6
            r2 = 1e-12
        return np.array([[px/r, py/r, 0, 0],
                         [-py/r2, px/r2, 0, 0]])
    def update(self, R, theta_deg):
        """输入一帧极坐标，返回一帧估计状态[x,y,vx,vy]"""
        # 1. 极坐标 -> 直角坐标
        theta = np.deg2rad(theta_deg)

        z = np.array([R, theta])

        # 2. 第一帧：用测量值初始化
        if not self.initialized:
            x_meas = R * math.cos(theta)
            y_meas = R * math.sin(theta)
            self.x = np.array([x_meas, y_meas, self.init_vx, self.init_vy])
            self.P = np.diag([self.P_pos, self.P_pos, self.P_vel, self.P_vel])
            self.initialized = True
        else:
            # 3. 预测
            x_pred = self.F @ self.x
            P_pred = self.F @ self.P @ self.F.T + self.Q
            
            H = self.H_jacobian(x_pred)
            z_pred = self.h(x_pred)
            y = z - z_pred
            # 角度残差环绕修正：[0, 2π)，归一化到[-π, π]范围
            y[1] = (y[1] + np.pi) % (2 * np.pi) - np.pi
            # 4. 更新    
            S = H @ P_pred @ H.T + self.R
            K = np.linalg.solve(S, H @ P_pred).T   # 等价于 P*H^T * S^-1
            x_est = x_pred + K @ y
            self.rec.append((y.copy(), S.copy()))

            A = self.I - K @ H
            p_est = A @ P_pred @ A.T + K @ self.R @ K.T
            p_est = (p_est + p_est.T) * 0.5

            self.x = x_est
            self.P = p_est

        self.n_upd += 1
        if True:   # 无条件打印（想静默就改回 KF_VERBOSE 判断）
            vx, vy = float(self.x[2]), float(self.x[3])
            nu = locals().get("y")
            nu_txt = (f"  新息=({nu[0]:+7.1f} m, {math.degrees(nu[1]):+6.2f}°)" if nu is not None else "  首帧初始化")
            print(f"[KF-CV {self.n_upd:4d}] 量测 R={R:8.1f} m θ={theta_deg:7.2f}° → "
                  f"x=({self.x[0]:8.1f},{self.x[1]:8.1f}) "
                  f"v=({vx:6.2f},{vy:6.2f}) m/s ({math.hypot(vx, vy) / KN:5.2f} kn){nu_txt}", flush=True)

        return  self.x.copy()  # 返回 [x, y, vx, vy]

# ============================================================
# 【新增】2.6、CA匀加速运动模型
# 状态: x = [x, y, vx, vy, ax, ay]ᵀ，比CV模型多了加速度项 ax, ay
# 假设: 目标加速度恒定，由 EKF 实时估计加速度
# 用法（与CV模型相同）：
#     kf_ca = KalmanFilterCA(dt=2.5, R_std=6.326, theta_std_deg=0.996, theta_w=0.158)
#     x_est = kf_ca.update(R, theta)      # 返回[x,y,vx,vy,ax,ay]
# ============================================================
class KalmanFilterCA:
    def __init__(self, dt = 1.0, R_std = 5.0, theta_std_deg = 0.01, theta_w = 0.5,
                 init_vx = 0.0, init_vy = 0.0, init_ax = 0.0, init_ay = 0.0,
                 P_pos = 100.0, P_vel = 20.0, P_acc = 0.05,
                 sigma_jerk = 0.002):
        # ---- CA模型矩阵（6*6） ----
        self.F = np.array([
            [1.0, 0.0, dt, 0.0, dt**2/2, 0.0],
            [0.0, 1.0, 0.0, dt, 0.0, dt**2/2],
            [0.0, 0.0, 1.0, 0.0, dt,     0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0,    dt ],
            [0.0, 0.0, 0.0, 0.0, 1.0,    0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0,    1.0]])    

        # ---- CA 过程噪声Q ----
        q = sigma_jerk**2
        q1d = q * np.array([[dt**5/20, dt**4/8, dt**3/6],
                        [dt**4/8,  dt**3/3, dt**2/2],
                        [dt**3/6,  dt**2/2, dt    ]])
        Q = np.zeros((6, 6))
        for idx in ([0, 2, 4], [1, 3, 5]):   # [x,vx,ax] / [y,vy,ay] 在 6 维里的索引
            Q[np.ix_(idx, idx)] = q1d

        self.Q = Q
        theta_std_rad = np.deg2rad(theta_std_deg)
        self.R = np.diag([R_std**2, theta_std_rad**2])
        self.I = np.eye(6)

        # ---- 内部状态 ----
        self.x = None    # 状态 [x, y, vx, vy, ax, ay]
        self.P = None    # 协方差 6×6
        self.initialized = False
        self.init_vx, self.init_vy = init_vx, init_vy
        self.init_ax, self.init_ay = init_ax, init_ay
        self.P_pos, self.P_vel, self.P_acc = P_pos, P_vel, P_acc
        self.rec = []    # 逐帧 (新息 nu, 新息协方差 S)，供一致性检验用
        self.n_upd = 0   # 调用 update 的次数（打印用）

    def h(self, x):
        px, py = x[0], x[1]
        r = math.hypot(px, py)
        theta = math.atan2(py, px)
        return np.array([r, theta])

    def H_jacobian(self, x):    # 2*6: 只对位置分量求偏导
        px, py = x[0], x[1]
        r2 = px*px + py*py
        r = math.sqrt(r2)
        if r < 1e-6:
            r = 1e-6
            r2 = 1e-12
        return np.array([[px/r, py/r, 0, 0, 0, 0],
                         [-py/r2, px/r2, 0, 0, 0, 0]])

    def update(self, R, theta_deg):
        """输入一帧极坐标，返回一帧估计状态[x,y,vx,vy,ax,ay]"""
        # 1. 极坐标 -> 直角坐标
        theta = np.deg2rad(theta_deg)
        z = np.array([R, theta])

        if not self.initialized:
            x_meas = R * math.cos(theta)
            y_meas = R * math.sin(theta)
            self.x = np.array([x_meas, y_meas, self.init_vx, self.init_vy,
                              self.init_ax, self.init_ay])
            self.P = np.diag([self.P_pos, self.P_pos, self.P_vel, self.P_vel, 
                              self.P_acc, self.P_acc])
            self.initialized = True
        else:         
            x_pred = self.F @ self.x
            p_pred = self.F @ self.P @ self.F.T + self.Q

            H = self.H_jacobian(x_pred)
            z_pred = self.h(x_pred)
            y = z - z_pred
            # 角度残差环绕修正：[0, 2π)，归一化到[-π, π]范围
            y[1] = (y[1] + np.pi) % (2 * np.pi) - np.pi
            # 4. 更新    
            S = H @ p_pred @ H.T + self.R
            K = np.linalg.solve(S, H @ p_pred).T   # 等价于 P*H^T * S^-1
            x_est = x_pred + K @ y
            self.rec.append((y.copy(), S.copy()))

            A = self.I - K @ H
            p_est = A @ p_pred @ A.T + K @ self.R @ K.T
            p_est = (p_est + p_est.T) * 0.5
            self.x = x_est
            self.P = p_est  

        self.n_upd += 1
        if True:   # 无条件打印（想静默就改回 KF_VERBOSE 判断）
            vx, vy = float(self.x[2]), float(self.x[3])
            nu = locals().get("y")
            nu_txt = (f"  新息=({nu[0]:+7.1f} m, {math.degrees(nu[1]):+6.2f}°)" if nu is not None else "  首帧初始化")
            print(f"[KF-CA {self.n_upd:4d}] 量测 R={R:8.1f} m θ={theta_deg:7.2f}° → "
                  f"x=({self.x[0]:8.1f},{self.x[1]:8.1f}) "
                  f"v=({vx:6.2f},{vy:6.2f}) m/s ({math.hypot(vx, vy) / KN:5.2f} kn){nu_txt}", flush=True)

        return  self.x.copy()  # 返回 [x, y, vx, vy, ax, ay]

# ============ 6、本文件边界 ============
# 这里只放"算法": 参数、极坐标→直角坐标、一次/流式滤波、CV 与 CA 两个滤波器类。
# 仿真数据生成与报告图在 sim_gen.py；真实数据读入在 realio.py；
# 融合在 run_real.merge_sweep，逐束回放在 online_track.SweepTracker，
# 最后由 filter_cv_ca.py 跑同一套滤波。

if __name__ == "__main__":
    print("kalman_sim_2D.py 提供滤波算法；跑仿真请用 sim_gen.py，跑真实数据请用 filter_cv_ca.py")
