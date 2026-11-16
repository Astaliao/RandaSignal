import numpy as np
import matplotlib.pyplot as plt

# 解决 matplotlib 中文显示为方框的问题
plt.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei']
plt.rcParams['axes.unicode_minus'] = False

np.random.seed(42)

# ========= 1. 初始化 =========
dt = 1.0              # 时间间隔 1s
N = 50                # 仿真步数
noise_std = 5.0       # 测量噪声标准差 5m
R = noise_std ** 2    # 测量噪声方差 25

# 真值与测量 （船从 2000m 出发， 速度 10m/s）
true_pos = 2000.0 + 10.0 * np.arange(N)
true_vel = np.full(N, 10.0)

# 雷达测量 （真值 + 噪声 = 测量值）
z = true_pos + np.random.normal(0, noise_std, N)    # 测量距离

# ================= 卡尔曼滤波 =================
F = np.array([[1.0, dt], [0.0, 1.0]])
H = np.array([[1.0, 0.0]])
Q = np.array([[0.0, 0.0], [0.0, 0.01]])
x = np.array([2000.0, 0.0])
P = np.array([[100.0, 0.0], [0.0, 1.0]])
I = np.eye(2)

# =================== 循环更新 ===================
x_est = np.zeros((N, 2))   # 保存估计状态
for k in range(N):
     z_k = z[k]
     # ---- 预测 ----
     x_pred = F @ x            # ① 预测状态
     P_pred = F @ P @ F.T + Q  # ② 预测协方差

     # ---- 更新 ----    
     S = H @ P_pred @ H.T + R  # ③a 新息协方差（1x1 标量）
     K = P_pred @ H.T / S     # ③b 卡尔曼增益（2x1 矩阵）
     y = z_k - H @ x_pred  # ④a 残差：测量值 - 预量值
     x = x_pred + K @ y  # ④b 更新状态：预测值 + 增益 * 残差
     P = (I - K @ H) @ P_pred  # ⑤ 更新协方差
     x_est[k] = x

# =================== 最终汇总打印 ===================
err_meas = z - true_pos
err_est  = x_est[:, 0] - true_pos
print("-" * 72)
print(f"测量误差 RMS = {np.sqrt(np.mean(err_meas**2)):.3f} m（应≈5）")
print(f"估计误差 RMS = {np.sqrt(np.mean(err_est**2)):.3f} m（应明显小于5）")
print(f"速度估计收敛值 = {x_est[-1,1]:.3f} m/s（真值 10）")
print(f"位置协方差收敛值 P(0,0) = {P[0,0]:.3f}")

# =================== 结果绘图 ===================
plt.figure(figsize=(10, 6))
plt.plot(true_pos, 'g-', label='真值')
plt.plot(z, 'r.', ms=3, label='测量')
plt.plot(x_est[:, 0], 'b-', label='滤波估计')
plt.xlabel('时间 t (s)')      # 时间轴
plt.ylabel('距离 (m)')        # 距离轴
plt.title('卡尔曼滤波：位置跟踪')
plt.legend()
plt.grid(True)
plt.show()