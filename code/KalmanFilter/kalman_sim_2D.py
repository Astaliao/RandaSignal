import math
import numpy as np
import matplotlib.pyplot as plt

# 解决 matplotlib 中文显示为方框的问题
plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei']
plt.rcParams['axes.unicode_minus'] = False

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

# ============ 2.5、流式处理（一帧一帧处理） ============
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

            A = self.I - K @ H
            p_est = A @ P_pred @ A.T + K @ self.R @ K.T
            p_est = (p_est + p_est.T) * 0.5

            self.x = x_est
            self.P = p_est
        
        return  self.x.copy()  # 返回 [x, y, vx, vy]

# ============ 【圆周运动仿真】航迹是圆！ ============
def simulate_circle(N = 300, dt = 2.5, radius=1000, omega=0.02,
                    R_std = 5.0, theta_std_deg = 1.0, seed = 42):
    if seed is not None:
        np.random.seed(seed)
    t = np.arange(N) * dt
    theta = omega * t

    true_x = radius * np.cos(theta)
    true_y = radius * np.sin(theta)

    R_true = np.sqrt(true_x**2 + true_y**2)
    theta_true = np.arctan2(true_y, true_x)

    R_meas = R_true + np.random.normal(0, R_std, N)
    theta_meas = theta_true + np.random.normal(0, np.deg2rad(theta_std_deg), N)

    x_meas = R_meas * np.cos(theta_meas)
    y_meas = R_meas * np.sin(theta_meas)

    return {
        "t": t,
        "true_x": true_x,
        "true_y": true_y,
        "R_meas": R_meas,
        "theta_meas_deg": np.rad2deg(theta_meas),
        "x_meas": x_meas,
        "y_meas": y_meas,
    }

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

# ============ 4、主函数 ============
def main():
    # 1. 造真值 + 测量值
    data = simulate_target(N=300, dt=2.5, seed=42,R_std=6.326, theta_std_deg=0.996)
    #data = simulate_circle(N=300, dt=2.5, radius=1000, omega=0.02, seed=42)
    N = len(data["R_meas"])
    # 2a. 极坐标入口
    # x_est, P = kalman_filter_polar(data["R_meas"], data["theta_meas_deg"], dt=2.5, R_std=5.0)

    # 2b. 直角坐标入口
    # x_est, P = kalman_filter_cartesian(data["x_meas"], data["y_meas"], dt=1.0, R_std=5.0)

    # 2c. 创建流式滤波器
    kf = KalmanFilter2D(dt=2.5, R_std=6.326, theta_std_deg=0.996, theta_w=0.158)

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
    main()