# 船舶雷达 ARPA 跟踪：方案设计与仿真报告（EKF 滤波 + 点迹凝聚 / 关联 / 管理）

<style>
@media print {
@page { size: A4; margin: 18mm 16mm; }
body { font-family: "Microsoft YaHei", "PingFang SC", sans-serif; font-size: 10.5pt;
       line-height: 1.72; color: #1a1a1a; }
h1 { font-size: 19pt; color: #0f3f63; border-bottom: 2px solid #0f3f63;
     padding-bottom: 6px; margin: 0 0 14px 0; }
h2 { font-size: 14.5pt; color: #13456b; border-left: 4px solid #2f7bbf;
     padding-left: 8px; margin: 20px 0 8px; }
h3 { font-size: 12.5pt; color: #13456b; margin: 16px 0 6px; }
h4 { font-size: 11pt; color: #1f4e79; margin: 12px 0 4px; }
p { margin: 6px 0 8px; text-align: justify; }
table { border-collapse: collapse; width: 100%; margin: 8px 0 12px; font-size: 9.5pt; }
table th { background: #eaf1f9; color: #13456b; font-weight: 600;
           border: 1px solid #b9cbe0; padding: 5px 6px; text-align: center; }
table td { border: 1px solid #cddae8; padding: 4px 6px; text-align: center; }
table tr:nth-child(even) td { background: #f7fafd; }
table tr { page-break-inside: avoid; }
table thead { display: table-header-group; }
figure { margin: 10px 0 14px; text-align: center; page-break-inside: avoid; }
figure img { width: 85%; }
figcaption, figure p { font-size: 9pt; color: #5a6b7d; margin-top: 4px; }
code { font-family: Consolas, "Courier New", monospace; font-size: 9.5pt;
       background: #f4f6f8; padding: 0 3px; border-radius: 2px; }
ul, ol { margin: 6px 0 10px 22px; }
li { margin: 3px 0; }
.toc { page-break-after: always; }
.toc ul { font-size: 9.5pt; line-height: 1.38; list-style: none; margin: 0; padding-left: 0; }
.toc ul ul { padding-left: 1.15em; }
.toc li { margin: 1px 0; }
}
</style>

<div class="toc" markdown="1">

- [船舶雷达 ARPA 跟踪：方案设计与仿真报告（EKF 滤波 + 点迹凝聚 / 关联 / 管理）](#船舶雷达-arpa-跟踪方案设计与仿真报告ekf-滤波--点迹凝聚--关联--管理)
  - [一、方案设计](#一方案设计)
    - [1.1 设计输入与目标](#11-设计输入与目标)
    - [1.2 坐标系与状态量](#12-坐标系与状态量)
    - [1.3 跟踪流程设计](#13-跟踪流程设计)
    - [1.4 滤波设计](#14-滤波设计)
      - [1.4.1 CV 模型](#141-cv-模型)
      - [1.4.2 CA 模型](#142-ca-模型)
      - [1.4.3 量测模型与线性化](#143-量测模型与线性化)
      - [1.4.4 数值处理](#144-数值处理)
    - [1.5 单帧滤波流程](#15-单帧滤波流程)
    - [1.6 R 与 Q 的来源与标定](#16-r-与-q-的来源与标定)
    - [1.7 点迹凝聚与融合（大船体积与"一个方位一个距离"）](#17-点迹凝聚与融合大船体积与一个方位一个距离)
    - [1.8 航迹关联](#18-航迹关联)
    - [1.9 航迹管理](#19-航迹管理)
    - [1.10 实测数据接入](#110-实测数据接入)
      - [1.10.1 两种表与四条判据](#1101-两种表与四条判据)
      - [1.10.2 一条链，四步，仿真与真实同构](#1102-一条链四步仿真与真实同构)
      - [1.10.3 逐束在线与 R/Q 的来源](#1103-逐束在线与-rq-的来源)
      - [1.10.4 采集端接口与三步落地](#1104-采集端接口与三步落地)
    - [1.11 航迹输出接口：一圈一帧（TrackAPI）](#111-航迹输出接口一圈一帧trackapi)
  - [二、仿真设置](#二仿真设置)
    - [2.1 代码清单与运行顺序](#21-代码清单与运行顺序)
  - [三、仿真结果](#三仿真结果)
    - [3.1 CV 模型](#31-cv-模型)
    - [3.2 CA 模型](#32-ca-模型)
    - [3.3 全链路仿真：凝聚 + 关联 + 管理](#33-全链路仿真凝聚--关联--管理)
  - [四、结论](#四结论)
  - [附录 A　文件清单与作用](#附录-a文件清单与作用)
  - [附录 B　对外接口：存数据 / 束级结果 / 整圈出图](#附录-b对外接口存数据--束级结果--整圈出图)
    - [B.1 存数据：`BeamStore.frame`](#b1-存数据beamstoreframe)
    - [B.2 喂一帧、出结果：`LiveTracker.frame`](#b2-喂一帧出结果livetrackerframe)
    - [B.3 一圈一帧、出图：`TrackAPI.frame`](#b3-一圈一帧出图trackapiframe)

</div>

## 一、方案设计

### 1.1 设计输入与目标

| 项目 | 条件 |
|---|---|
| 传感器 | 船用导航雷达，天线转速 24 r/min，扫描一圈 2.5 s，每圈按 1° 方位步进输出点迹 |
| 量测形式 | 极坐标 (R, θ)，R 为斜距（m），θ 为相对艏向的方位（°）；一个方位格一条船只上一个距离 |
| 量测精度 | σ_R = 6.326 m，σ_θ = 0.996°（由标定得到，见 1.6 节） |
| 跟踪输出 | 目标位置 (x, y)、航速（kn）、航向、加速度，供 CPA/TCPA 与告警使用 |
| 处理时限 | 单圈处理窗 ≤ 20 ms，占圈周期 0.8%，实时性充裕 |

下文把雷达转一圈称为一帧（2.5 s）；一圈内按 1° 方位步进得到的多个回波称为**切片**，同一条船在一帧里可能有多个切片（见 1.7）。

设计上有三个绕不开的难点，方案的每一步都是针对它们设计的：

1. **极坐标误差随距离横向放大。** σ_R 与距离无关，但 σ_θ 折算的横向误差是 r·σ_θ：3 km 处约 52 m，11 km 处约 191 m。同一套滤波器在不同斜距上的横向误差可以差 3~4 倍，这是几何决定的，不能当成滤波器缺陷。
2. **方位是周期量。** θ 在 ±180° 附近会从 +179° 跳到 −179°，直接相减会得到 358° 的假新息，必须做角度环绕。
3. **量测非线性、状态线性。** 在极坐标下写匀速/匀加速的状态方程，r 与 θ 的微分互相耦合，F 不再是常数矩阵；在直角坐标下 F 是常数，但量测 h(x) 变成非线性。方案选择"直角坐标做状态、极坐标做量测"，用 EKF 只在线性化量测这一步付出代价。

### 1.2 坐标系与状态量

状态量在直角坐标下定义，量测仍用雷达原始的极坐标，二者通过 h(x) 联系：

- **CV 模型**（匀速）：$\mathbf{x} = [x,\ y,\ v_x,\ v_y]^T$，4 维。
- **CA 模型**（匀加速）：$\mathbf{x} = [x,\ y,\ v_x,\ v_y,\ a_x,\ a_y]^T$，6 维，比 CV 多两个加速度状态，可直接把目标的加速/减速读出来。

状态量按 **先位置、再速度、后加速度** 的顺序排列，即 `[x, y, vx, vy, ax, ay]`。这个顺序决定了过程噪声矩阵 Q 的分块索引：x 分量在 0/2/4 位，y 分量在 1/3/5 位。若改成 `[x, vx, ax, y, vy, ay]`（按轴分组），F 和 Q 就变为分块对角形式 $\mathrm{diag}(F_1, F_1)$、$\mathrm{diag}(Q_1, Q_1)$，两种排列数值上完全等价，只是矩阵元素的位置不同——这一点在 1.4.2 节用显式矩阵说明。

### 1.3 跟踪流程设计

整条链路分四层：传感器（天线收发、回波数字化、杂波抑制）→ 信号与点迹（CFAR 检测、一次凝聚、二次凝聚）→ 航迹处理（坐标变换、波门与关联、EKF 滤波、航迹管理）→ 应用输出（航速航向、CPA/TCPA、显示告警）。滤波只是第三层中的一环，本报告只展开到这一层。

![总体数据流](../res/scheme/S1_overall.png)

时间上，一帧 2.5 s 的采集期内不做处理，处理集中在该帧结束后的 ≤20 ms 窗口内完成，下一帧的预测值在上一帧的窗口内就算好，新一帧点迹回来可以直接用来关联，不必现场等预测。

![单帧处理时序](../res/scheme/S2_timing.png)

每帧的处理构成一个闭环，六个环节逐帧迭代：

1. **预测**：用 F 把上一帧状态外推到本帧时刻，协方差同步外推。
2. **波门**：以预测位置为中心、由新息协方差 S 决定的椭圆门。确认航迹用 3σ，判据 $d^2 = \boldsymbol{\nu}^T S^{-1} \boldsymbol{\nu} \le 9$（2 自由度、约 99% 置信）；试探航迹协方差未收敛，门放宽到 4σ（$d^2 \le 16$）。
3. **关联**：落入波门的点迹按"最近邻 + 代价"取最优，代价用归一化统计距离，兼顾距离与方位两项。
4. **更新**：用选中的点迹做 EKF 量测更新（详见 1.4~1.5）。
5. **质量评估**：把新息均值与 $P$ 的迹作为质量观察量随帧输出；当前实现未把它接入门限或删除判决（见 1.9 节），航迹生死由命中/漏检计数驱动。
6. **航迹管理**：起始（两圈配对起批，4 帧内累计 3 次命中即确认）、维持（正常更新）、外推（漏检只预测不更新）、删除（确认航迹连续 4 帧无关联；试探航迹 4 帧内未凑够 3 次命中）。确认后的状态与协方差交回滤波器，作为下一帧预测的初值。

![跟踪闭环](../res/scheme/S3_loop.png)

这条闭环里，第 4 步滤波在 1.4~1.5 展开；R/Q 标定是部署前的一次性配置（1.6 节），运行时只加载 `tune_result*.json`，不参与每帧迭代。闭环之前的"一圈多切片怎么并成一条量测"（凝聚与融合，含船体尺度）在 1.7 节，闭环内第 3 步关联的分配细节在 1.8 节、第 6 步航迹管理在 1.9 节。把它们与滤波连起来跑的全链路仿真见 3.3 节；单模型正确性由 `verify/verify_kalman.py` 的 15 条判据自证（2.1 节 ⑧）。

### 1.4 滤波设计

#### 1.4.1 CV 模型

状态 $[x, y, v_x, v_y]^T$，状态转移矩阵（dt = 2.5 s）：

$$
F_{CV} = \begin{bmatrix}
1 & 0 & dt & 0 \\
0 & 1 & 0 & dt \\
0 & 0 & 1 & 0 \\
0 & 0 & 0 & 1
\end{bmatrix}
$$

过程噪声取"白噪声加速度"模型，两轴独立、结构相同，单轴块为

$$
Q_1 = \sigma_a^2 \begin{bmatrix} dt^4/4 & dt^3/2 \\ dt^3/2 & dt^2 \end{bmatrix},\qquad
Q_{CV} = \mathrm{diag}(Q_1, Q_1)
$$

其中 $\sigma_a = 0.158$ m/s^2 为目标可能的加速度量级。此项的作用是给滤波器留出"允许速度变化"的余地：取太小则跟不上机动，取太大则平滑不足、航速抖动变大。

#### 1.4.2 CA 模型

状态 $[x, y, v_x, v_y, a_x, a_y]^T$，dt = 2.5 s 时

$$
F_{CA} = \begin{bmatrix}
1 & 0 & dt & 0 & dt^2/2 & 0 \\
0 & 1 & 0 & dt & 0 & dt^2/2 \\
0 & 0 & 1 & 0 & dt & 0 \\
0 & 0 & 0 & 1 & 0 & dt \\
0 & 0 & 0 & 0 & 1 & 0 \\
0 & 0 & 0 & 0 & 0 & 1
\end{bmatrix}
$$

逐项核对：第 1 行给出 $x_{k+1} = x_k + v_x dt + a_x dt^2/2$，第 3 行给出 $v_x$ 随 $a_x$ 增长 dt，第 5 行 $a_x$ 保持不变——这正是匀加速假设。y 轴同理在第 2、4、6 行。

过程噪声用"白噪声 jerk（加加速度）"模型。单轴块为

$$
Q_1 = \sigma_{jerk}^2 \begin{bmatrix}
dt^5/20 & dt^4/8 & dt^3/6 \\
dt^4/8 & dt^3/3 & dt^2/2 \\
dt^3/6 & dt^2/2 & dt
\end{bmatrix},\qquad
Q_{CA} = \mathrm{diag}(Q_1, Q_1)
$$

$\sigma_{jerk} = 0.002$ m/s^3。6×6 的 Q 由两个 3×3 块填入 (0,2,4) 与 (1,3,5) 索引位置，两轴之间无耦合。注意这里的强度量纲是 **jerk**（m/s^3），不是加速度：若误把 CV 的 σ_a 直接拿来当 jerk 用，Q 会比正确值小三个量级，滤波器会过度相信模型、机动时严重滞后。这是本方案在调试中修正过的一个关键点。

若把状态改成按轴分组的 `[x, vx, ax, y, vy, ay]`，同一组公式写成

$$
F = \begin{bmatrix} F_1 & 0 \\ 0 & F_1 \end{bmatrix},\quad
F_1 = \begin{bmatrix} 1 & dt & dt^2/2 \\ 0 & 1 & dt \\ 0 & 0 & 1 \end{bmatrix},\quad
Q = \begin{bmatrix} Q_1 & 0 \\ 0 & Q_1 \end{bmatrix}
$$

与上面的 6×6 矩阵做行列置换后完全一致。因此"F 对不对"的判断标准只有一条：**F 的第 1 行必须同时含 dt（乘 vx）与 dt^2/2（乘 ax），第 3 行含 dt（乘 ax），第 5 行为 1**；只要排列与索引对应，两种写法都对。

#### 1.4.3 量测模型与线性化

量测方程把直角坐标状态映射回极坐标：

$$
h(\mathbf{x}) = \begin{bmatrix} r \\ \theta \end{bmatrix} = \begin{bmatrix} \sqrt{x^2 + y^2} \\ \operatorname{atan2}(y, x) \end{bmatrix}
$$

对状态求偏导得到雅可比（只对位置项非零）：

$$
H = \begin{bmatrix}
\dfrac{x}{r} & \dfrac{y}{r} & 0 & 0 & 0 & 0 \\[4pt]
-\dfrac{y}{r^2} & \dfrac{x}{r^2} & 0 & 0 & 0 & 0
\end{bmatrix}
$$

EKF 只在这一步做了线性化：预测用常数 F（精确），更新用 H 在当前预测点处的一阶展开。量测噪声协方差

$$
R = \mathrm{diag}(\sigma_R^2,\ \sigma_\theta^2)
$$

#### 1.4.4 数值处理

工程实现上有四处必须做对，否则仿真看着正常、实装会崩：

- **角度环绕**：新息的方位分量做 $\nu_\theta \leftarrow ((\nu_\theta + \pi) \bmod 2\pi) - \pi$，把 ±180° 附近的跳变折算到 [−π, π]。
- **增益求解**：不解 $S^{-1}$，而用 Cholesky 分解解 $S K^T = P H^T$，数值更稳（本项目代码用 `np.linalg.solve(S, H@P).T` 等价实现）。
- **协方差更新**：用 Joseph 形式 $P = (I-KH)P^-(I-KH)^T + K R K^T$，再做对称化，保证 P 恒对称正定，长时间递推不发散。
- **初始化**：首帧只用测量位置起航迹，速度、加速度置 0，P 取先验 $(P_{pos}, P_{vel}, P_{acc}) = (100, 20, 0.05)$；首帧不做量测更新，从第 2 帧起进入正常的预测-更新循环。

### 1.5 单帧滤波流程

一帧的处理对 CV 与 CA 是同一套九步，差别只在状态维数与矩阵尺寸：CV 为 4 维、F 与 Q 为 4×4；CA 为 6 维、F 与 Q 为 6×6。九步的顺序为：预测状态 → 预测协方差 → 量测预测 h(x) → 新息（角度环绕）→ 新息协方差 S → 增益 K（Cholesky 求解）→ 状态更新 → 协方差更新（Joseph 形式）→ 输出；输出后 $k \leftarrow k+1$ 回到预测，构成逐帧循环。两张流程图沿用 Kalman 算法流程图的画法，便于与既有资料对照。

![CV 单帧滤波流程](../res/scheme/S4_filter_cv.png)

![CA 单帧滤波流程](../res/scheme/S5_filter_ca.png)

CA 相对 CV 只多两个加速度状态：加速段可以直接把 $a$ 读出来，匀速段 $a$ 自动回落到 0，即退化为 CV。这一步的"多"不是精度收益，而是输出能力——位置精度两者只差 1 m 量级（见 3.3 节）。

### 1.6 R 与 Q 的来源与标定

滤波参数只有四个：σ_R、σ_θ、σ_a（CV）、σ_jerk（CA）。前两个来自雷达，后两个来自目标运动特性，不能凭经验随手写，本方案的处理如下。

**输入数据**：雷达侧只需提供三列——帧时间戳 t、斜距 R（m）、方位 θ（°），另配一条独立真值（RTK/差分 GPS、固定目标或 AIS）用于验收。R 与 Q 都从这组序列里标出来，标定结果落到 `code/KalmanFilter/tune_result.json`，仿真与滤波端统一从该文件读取，保证"标定用的数据"与"报告里的数字"是同一份。

**R 的标定**：有真值时直接取残差的标准差与均值（得 σ、bias）；没有真值时用滑动窗口局部二次拟合扣除航迹趋势，再把残差当噪声（`calibrate_R_from_trend`）。当前标定结果为 σ_R = 6.326 m、σ_θ = 0.996°，bias 约 +3 m / +0.3°，与场景给定值一致。

**Q 的标定**：以 NIS 一致性为判据，在对数网格上粗扫 17 点、细化 9 点，评分函数取 $|\mathrm{NIS}-2| + 3\max(0,|\rho_1|-0.25)$，即"卡方均值贴近观测维数"与"残差白"两件事同时满足。CV 扫 σ_a ∈ [0.005, 5] m/s²，CA 扫 σ_jerk ∈ [0.0005, 0.1] m/s³。

| 模型 | 扫描值 | 状态 | 采用值 |
|---|---|---|---|
| CV | 0.005 m/s² | boundary | 0.158 m/s² |
| CA | 0.00028 m/s³ | boundary | 0.002 m/s³ |

### 1.7 点迹凝聚与融合（大船体积与"一个方位一个距离"）

先把上游的数据形态定死，后面的判据才有依据。雷达按方位顺序扫描，一圈 2.5 s、每 1° 一个方位格；**一个方位格上，一艘船只上报一个距离**（多亮点由上游自己融合成一个值）。于是同一个目标在相邻几个方位格会各出现一次，形成"一圈多切片"：

| 目标 | 船长 | 3 km 处张角 | 6 km 处张角 | 3 km 处一圈切片数 |
|---|---|---|---|---|
| 大船 | 180 m | 3.4° | 1.7° | 4 |
| 货船 | 120 m | 2.3° | 1.1° | 2~3 |
| 渔船/快艇 | 15~22 m | 0.4° | 0.2° | 1 |

**距离按船体几何中心传，不按最近点传。** 若上游只能给最近点（或最强点），跟踪端必须补偿
$$
R_{center}\approx R_{near}+\frac{\hat L}{2}\,|\cos\beta|+\frac{\hat B}{2}\,|\sin\beta|
$$
$\beta$ 是船首向与视线夹角。为什么不接受最近点：180 m 的船在 6 km 处 $\hat L/2=90$ m，与 $\sigma_R=6.3$ m 差一个量级，这个偏差是结构性的，靠 R/Q 参数吸收不了，只会把航迹系统性地拉向船首。

真机常给不出几何中心，只给"扫描线切到的那一段的中点"。这个量恰好等价：船体在平面上是中心对称图形，**任何穿过它的直线都被中心平分**，所以弦的中点就落在"过船中心的射线"上，取它的距离即几何中心的径向投影，不需要再做补偿。这条性质也是"融合权重只按雷达噪声分、不按船体大小分"的依据——大船小船的段中心都无偏，船大只让一圈被切到的段数 $n$ 变多，误差按 $1/\sqrt{n}$ 降。

有了这条约定，点迹处理是四级——**这是仿真数据的口径**：仿真按"1° 每格一个点"生成，同一角度上本来就没有重复点，所以第 1 级干的是**跨方位粗聚**，不是"同角度去重"。若上游已经按角度把多亮点融合好（1.10 的实测口径），第 1 级可以省掉，改用沿扫描顺序的链式归并，其余不变：

| 级 | 仿真（3.3 节） | 实测（1.10 节） |
|---|---|---|
| 1 | 一次凝聚：DBSCAN 跨方位粗聚，$\varepsilon$ 随距离放大 | 链式归并：相邻方位格 + 径向连续 + 跨度上限 |
| 2 | 二次凝聚：船级判定（最近点 + 同方位判据 + 跨度） | 并入链式归并的判据里 |
| 3 | 簇内融合：加权求中心、方差按 $\sqrt{n}$ 降 | 同一条 `fuse_cluster`，完全一致 |
| 4 | 碎片归并：3.5°/70 m 再并一次 | 不做，由链式归并的方位连续性与关联波门兜住 |

1. **一次凝聚（跨方位粗聚；上游已按角度融合时本级可省）**：邻域随距离自适应，$\varepsilon=\max(3\sigma_R,\ 1.3\,R\,\Delta\theta)$，$\Delta\theta=1°$。系数 1.3 是必要的：相邻两个方位格的实际间距是**弦长** $2R\sin(\Delta\theta/2)$，比弧长 $R\Delta\theta$ 略大，按弧长取会让刚好差一格的切片联不上。3 km 上 $\varepsilon=68$ m、6 km 上 136 m——同一艘船的相邻切片间距正是这个量级，邻域必须跟着放大，否则远距的船永远连不起来。
2. **二次凝聚（船级判定）**：判据全部换成"切片的几何关系"，不再用固定米数
$$
d_{\min}\le \max\left(120\,\mathrm{m},\ 4\,R\,\Delta\theta\right),\quad \text{合并后跨度}\le 360\,\mathrm{m}
$$
$d_{\min}$ 是两簇**最近点**距离（不是质心距离，船体被切成几段时质心会飘）。再加一条物理判据——**方位区间重叠、但径向区间断开 ≥ 80 m 时判为两条船**：一个方位上一条船只切一次，同方位出现两个距离，只能是两条船。360 m 的跨度上限则兜住"沿径向排成一列"的情况。  
3. **簇内融合**：按量测方差倒数加权求等效中心，$w_i=1/(\sigma_x^2+\sigma_y^2)$。噪声只按切片数下降：
$$
\mathrm{var}_R=\frac{\sigma_R^2}{n}+(0.1\,\mathrm{span})^2,\qquad \mathrm{var}_\theta=\frac{\sigma_\theta^2}{n}+\left(\frac{0.1\,\mathrm{span}}{R}\right)^2
$$
$\mathrm{span}$ 是**各段中心之间的跨度**（$\max r_i-\min r_i$），后一项是"船体被切几刀、各刀中心摆多开"的量化偏差，不是噪声；单段时 $\mathrm{span}=0$，只留 $\sigma_R^2/n$。船体尺寸另出一个量 $\hat L=\max(r_i+w_i/2)-\min(r_i-w_i/2)$（各段包络的外包），只用于聚簇判据与尺寸显示，**绝不并进 $\mathrm{var}$**；否则一艘 180 m 的船会把波门撑到几百米，相邻目标全被吞掉。
4. **碎片归并**：方位噪声（$\sigma_\theta\approx1°$）会把一条船劈成两段，收尾再并一次，判据很窄：方位差 ≤ 3.5° 且径向差 ≤ 70 m。两条前后相距 100 m 以上的船不会被并（它们径向就差在 100 m 以上）。

效果（3.3 节同一口径）：大船 A **单切片 87.95 m → 圈内合成 53.30 m**（平均 2.4 切片合 1）→ **航迹 18.67 m**；全场景切片 11.89 个/圈压到 6.86 个/圈。用例 A（180 m 船在 3 km，一圈 4 切片）合成后中心误差 **3.1 m**；用例 B（同方位相距 150 m 的两条 120 m 船）**95% 的圈正确分成 2 条**。

![图 6 点迹凝聚与融合流程（仿真口径；上游已按角度融合时从第 2 级起，第 1 级换成链式归并）](../res/scheme/S6_cluster.png)

![一圈多切片：大船合成 1 条，同方位 150 m 双船分 2 条](../res/arpa_check/fig_arpa_sweep.png)

**已知边界**：① 两条船在方位上并排、间距小于约 150~250 m 时（并靠、系泊、拖带），角宽与一条大船无异，需要 AIS 或幅度谷点来区分；本方案对 320 m 并排误并率 0%。② 上游只给最近点、且船首向近似指向雷达时，"一条船"与"两条前后船"在单圈内不可分，要靠多圈航迹连续性判。③ 完全遮挡（一条船挡住另一条）不在单雷达能力范围。

### 1.8 航迹关联

关联的任务是决定"这一帧的每个等效量测，属于哪条已有航迹"。做法是标准的波门 + 全局最近邻：

1. **波门**：每条航迹先预测，新息协方差 $S=HP^-H^T+R_{eq}$（$R_{eq}$ 用等效量测的方差），判据 $d^2=\nu^T S^{-1}\nu \le 9$（2 自由度 99.7% 置信）；还没起批的临时航迹用宽门限 16，避免刚起步就丢点。
2. **代价矩阵**：$C_{ij}=d^2_{ij}$，门限外置 $\infty$，得到 $N_{track}\times N_{cluster}$ 矩阵。
3. **分配**：按 $d^2$ 从小到大做 1 对 1 贪心分配（每个量测只能给一条航迹、每条航迹只取一个主量测）。规模很小——本仿真每帧 ≤ 6 条航迹、≤ 10 个量测，贪心的代价可忽略；点迹数上百时换匈牙利算法（$O(n^3)$）或 JPDA，框架不用改。
4. **多切片合成**：主量测确定后，把同一波门内、与它相距不超过 420 m 的其余簇按方差加权合成一个等效量测再更新（本版几乎用不到，240 圈只发生 3 次，留作兜底）。
5. **未关联处理**：剩下的簇进候选池等下一圈配对（两级起始），剩下的航迹只做预测外推，不做更新。

仿真结果：关联正确率 **99.2%**（按"确认航迹是否正确对上一个真值目标"统计），全程**串批 0 次**——即没有出现两条航迹互换目标的情况。

![航迹关联与管理流程](../res/scheme/S7_assoc.png)

### 1.9 航迹管理

管理管的是航迹的生死，四个状态在一帧末尾统一迁移：

| 状态 | 进入条件 | 本帧行为 |
|---|---|---|
| 临时（tentative） | 候选池连续 2 帧在同一位置出现同一条簇 | 参与关联，用宽门限 16 |
| 确认（confirmed） | 4 帧内累计 3 次关联命中（M/N = 3/4） | 正常更新，输出给显示与应用 |
| 外推（coasting） | 确认航迹本帧没有关联上量测 | 只预测不更新，计数器 +1 |
| 删除（deleted） | 连续 4 帧无关联；或临时航迹第 4 帧仍未凑够 3 次命中 | 退出，不再参与后续帧 |

三条工程细节：

- **两级起始**：单圈孤立切片不起批，必须"上一圈候选 + 本圈落点"在 120 m 内配对成功才建临时航迹，再攒够 3/4 才确认。这样虚警几乎不可能起批，实测 240 圈 2 个虚警/圈的场景里没有起出虚假航迹。
- **起批查重与航迹合并**：新航迹确认前查 100 m 内是否已有确认航迹，有就放弃；两条确认航迹距离小于 120 m 且连续 3 圈如此，删掉后建的那条（保留老航迹，编号稳定，显示不闪）。
- **质量与输出**：确认航迹的位置、航速、航向由滤波器状态给出；新息均值与 $P$ 的迹可用于质量打分，本仿真未参与判决，只作为观察量。

实测（3.3 节同一场景）：起批耗时 **3 圈**（7.5 s）；240 圈共创建 5 条航迹、确认 5 条、虚假 0 条，**末圈活跃 5 条，与 5 个真值目标一一对应**。

### 1.10 实测数据接入

真机不是整表给数，是**按方位步进一帧一帧送**：每帧（一束）转 0.几度，一圈 360° 用 2.5 s，所以一圈约 1200 束（默认 $\Delta\theta=0.3^\circ$）。一帧只给三个量——**方位、雷达到船体上这一段的中心距离、这一段沿径向有多宽**。船长船宽上游给不出来，也不需要：扫描线穿过船体时切出的那一段（弦），正横时接近船长、首尾时接近船宽，宽度本身就带了这个信息，融合时用各段包络反推出船体径向跨度。

**数据契约**（一行 = 一束上的一个回波）

| 字段 | 必需 | 列名（任选其一） | 说明 |
|---|---|---|---|
| 圈号 / 束号 | 必需其一 | `k / frame / sweep`、`n / beam` | 有 `n` 列按 (圈,束) 分组；没有就一行当一束；两者都不给时接口按"方位从 359° 回 0°"自动切圈 |
| 时间 | 可选 | `t / t_s / time` | 只有时间时按 `dt`（默认 2.5 s/圈）折算圈号 |
| 方位 | 必需 | `az / az_deg / bearing`，或 `方位` | deg，0~360，基准只要前后一致（整体旋转不影响跟踪） |
| 段中心距离 | 必需 | `r / range / range_m`，或 `距离` | m，相对雷达站；是这一段的中点，不是船中心 |
| 段宽 | 强烈建议 | `w_m / seg_m / swath_m`，或 `回波宽度` | m，本束扫到的那一段径向长度；缺了也能跑，但大船近距容易被切成两簇 |
| 船长 / 船宽 | 可选 | `len_m / beam_m` | 有就存着做诊断（核对 `L_rad` 是否离谱），**不参与融合计算** |
| 目标标签 | 可选 | `obj_id / tid / truth` | 只用于算覆盖率与 RMS，不参与跟踪；没有标签时标定会用"假航迹"串接 |

**一个入口**：仿真与真机都用 `run/online_track.py`（逐束）或 `io/kf_api.py`（一对函数）——束表做回放，航迹表直接标定复核。

**圈内融合怎么做**：数据是规整方位网格，不必用 DBSCAN 在平面上找邻域，直接沿扫描顺序串相邻格子，四条判据都满足才算同一条船：方位连续（差 ≤ 3°）、径向连续（两段包络 $[r\pm w/2]$ 重叠即连通，否则间隔 ≤ $\max(120,\,4R\Delta\theta)$）、同方位两条（方位差 < 0.5Δθ 而径向间隔 ≥ 80 m 则判两条船）、跨度上限（并进来后包络跨度 ≤ 360 m）。扫描接缝（0/360 交界）把最大方位空缺旋转到起点，不会切断跨接缝的船。之后调用 `fuse_cluster` 做加权融合，方差取 $\sigma_R^2/n+(0.10\,\mathrm{span})^2$ 那一套（与 1.7 节一致）。

**擦角 / 斜切的短切片怎么处理**：扫描线在船角处只切出很短一段，这一段的中心必然偏离船心（图上那个"宽度"突然变短就是这种情况）。融合时以本簇最宽段的一半为门限，短于门限的切片只进包络（用于 $\hat L$ 与连通判据），**不参与定心**；整簇都短（只在角上扫到）时才退回全段加权。这样标定和跟踪用的是同一个中心口径，$\sigma$ 只取融合后散度，与 `w` 的绝对值无关。

**一圈的处理顺序**：本圈各束回波 → 链式归并 → 加权融合（得中心量测 + `var_r`/`var_th`）→ 马氏距离波门关联（主航迹 9 / 临时航迹 16）→ EKF 更新 → 状态迁移（3/4 起批、4 圈删除）→ 输出。**卡尔曼只吃融合后的中心量测，不碰切片。**

近距盲区要剔掉：目标进雷达 300 m 内时 $R\approx0$、船体张角接近 360°，一圈会生成几百个"切片"，那是坐标奇点不是回波。

#### 1.10.1 两种表与四条判据

| 表 | 一行是什么 | 必需列 | 入口 |
|---|---|---|---|
| 束表 | 一个方位束上的一个回波 | `k`/`t`、`az`、`r`；可选 `n`、`w_m`、`len_m`、`beam_m`、`obj_id` | `online_track.py --beams 束表.csv` → 回放（默认 CA） |
| 航迹表 | 一艘船在一圈里的一条中心量测（融合已完成） | `k`/`t`、`az`、`r`；可选 `obj_id`、`az_m`/`r_m`、`status` | `filter_cv_ca.py --csv` → 复核（标定走 `real_calib.py --csv`） |

**CV / CA 哪个对，不看误差大小，看新息能不能被噪声假设解释**。四条判据都不需要真值：

1. **NIS 均值 ≈ 2**（二维量测，$E[d^2]=2$）。明显大于 2 说明模型吃不下这批数据，明显小于 2 说明 Q 给大了。
2. **新息是白噪声**：滞后一圈自相关 $|\rho_1|<0.25$。有色说明模型漏掉了运动成分。
3. **$R^\wedge$ 与标定 R 一致**：$\mathrm{ratio}=\overline{\nu^2}/\overline{S}\approx1$。远小于 1 是 R 给大了，远大于 1 是给小了。
4. **换模型立刻失配**：同一段数据换另一个模型跑，NIS 若明显偏离 2，说明模型选择有效；两个都贴 2，就按最小阶数取 CV。

两个工程细节写死在脚本里：断档（连续两圈以上没有该目标量测）按段重启滤波器；近距 $R<800$ m 的量测不进标定。

#### 1.10.2 一条链，四步，仿真与真实同构

仿真不另写一套，也照真机节拍来：**造数存盘 → 拿存下来的束算 R/Q → 再从束表一帧一帧回放（含圈内融合）→ 复核**。

| 步骤 | 仿真 | 真实 |
|---|---|---|
| ① 出量测 | `online_track.py --sim --save-only`：`io/frame_stream.py` 的 `BeamSim` 每束现算（按船体投影出该方位的弦，记段中心与段宽，撒杂波），落盘 | 真机送帧（`RadarFeed.push`），或已有束表 CSV |
| ② 标定 R/Q | `calib/rq_from_beams.py`：束 → 圈内融合 → 融合中心等效方差给 $\sigma$ → 扫 Q | 同一个 `rq_from_beams.py`（已有航迹表可走 `real_calib.py`） |
| ③ 回放跟踪 | `online_track.py --beams`：`SweepTracker` 攒满一圈 → `run_real.merge_sweep` 融合 → `Chain.step` 关联/更新/起批/外推/合并 | 同一个 `online_track.py --beams` |
| ④ 复核 | `eval/filter_cv_ca.py`：CV/CA 各跑一遍，看 NIS、$|\rho_1|$、RMS | 同一个 `filter_cv_ca.py` |

②~④ 是同一份实现（`run_real` 里的 `merge_sweep` / `detect_real` / `Trk` / `Chain`），所以"仿真跑通"和"真机跑通"验的是同一串函数；差别只有第一手数据来自代码还是文件。

分步跑（各自独立，失败点一眼能定位）：

```powershell
python code\KalmanFilter\run\online_track.py --sim 240 --save-only doc\res\sim_data\beams_sim.csv
python code\KalmanFilter\calib\rq_from_beams.py --beams doc\res\sim_data\beams_sim.csv
python code\KalmanFilter\run\online_track.py --beams doc\res\sim_data\beams_sim.csv --tracks-out doc\res\sim_data\online_tracks.csv
python code\KalmanFilter\eval\filter_cv_ca.py --csv doc\res\sim_data\online_tracks.csv --sigma-json code\KalmanFilter\config\tune_result_flow.json
python code\KalmanFilter\run\sim_via_api.py --sweeps 60        # 换成两个对外函数再跑一遍并对账
```

航迹表里有两套极坐标，别混：`az`/`R` 是滤波后状态反算的位置，只能画图看；`az_m`/`r_m` 才是这一圈真正参与更新的那条融合量测。复核读后者，`status` 为试探、外推、已删的行不进复核——外推圈没有量测，硬喂进去 NIS 会掉到 0.3 那种假象。

**仿真链路里两处 CV/CA 结果要分开读**。3.1 / 3.2 那两张表来自 `sim/sim_gen.py` 的单目标场景：一圈一个目标、一条量测，融合是恒等映射，衡量的是"滤波器本身"；`eval/filter_cv_ca.py` 跑的是多目标融合后的航迹表，衡量的是"融合之后滤波器还吃不吃得下"。后者的 NIS 取决于 R 的口径——R 只取单切片噪声会偏小、NIS 冲到 5 以上（3.3 节那组），R 取融合中心等效方差则落到 1.4 量级（本节实测）。

#### 1.10.3 逐束在线与 R/Q 的来源

```powershell
python code\KalmanFilter\run\online_track.py --sim 240 --save-only doc\res\sim_data\beams_sim.csv
python code\KalmanFilter\run\online_track.py --beams doc\res\sim_data\beams_sim.csv --tracks-out doc\res\sim_data\online_tracks.csv
```

控制台每圈一行（束太多，不逐束打）：

```text
[圈 003] 本圈收束   19   回波  19 → 融合  6   航迹 3（确认 3）   起批 0  删除 0
```

采集程序接进来：`SweepTracker.push(束)`，一束进、攒满一圈出结论（`rec` 里 `n_plot/n_meas/n_trk/n_conf`）；内部就是 `run_real.Chain`，批处理和逐束是同一份实现，两条路径不会分叉。

**调 R/Q 的做法**：`--save-only` 把束落盘（列 `k,n,t,az,r,len_m,beam_m,w_m,obj_id`），再 `python code\KalmanFilter\calib\rq_from_beams.py --beams doc\res\sim_data\beams_sim.csv`。它先把同一圈同一条船的多个切片融合，用融合中心的等效方差当 $\sigma$——这一点很关键：标定口径必须与跟踪时塞进 R 的口径一致，否则 NIS 会假性失配（用"趋势残差"估 $\sigma$ 得 3.65、用"单切片散布除以 $\sqrt{n}$"得 1.82，复核 NIS 直接跳到 9.3）。

本报告这组实测：288000 束 / 240 圈，回波 6679 条，融合 6.04 条/圈，确认航迹 4 条；标定 $\sigma_R=5.35$ m、$\sigma_\theta=0.82^\circ$、$\mathrm{acc}=0.158$ m/s²、$\mathrm{jerk}=0.002$ m/s³；复核 NIS 均值 CV 1.42 / CA 1.48，判据落在 CV。NIS 略低于 2 说明这组 R 取得偏保守（融合后方差口径比实际等效噪声大约一两成），要贴 2 可把 $\sigma_R$ 收到 4.4~4.5 m 量级，模型判决不受影响。

确认航迹是 4 条而非 5 条：10 m 的固定标在 0.3° 束宽下角宽只有 0.11°，多数圈没有回波，起不了批。要让 5/5 全起批，把 `--az-beam` 调到 0.1°（3600 束/圈）即可。

![真实轨迹上 CV/CA 的航迹对比](../res/filter_sim/fig_real_traj.png)

![每目标 NIS：贴 2 说明模型与噪声假设都对得上](../res/filter_sim/fig_real_nis.png)

#### 1.10.4 采集端接口与三步落地

真机接入不留手工步骤：采集端只调一个 `push`，圈号、攒圈、落盘、标定、回放都由现成链路做。对外接口在 `io/kf_api.py`（`BeamStore.frame` 存数据、`LiveTracker.frame` 一帧进一圈出，滤波默认 CA），底层是 `io/radar_feed.py` 的 `RadarFeed.push`。若显控要画航迹线（而不只是当前点），用 1.11 的整圈接口 `TrackAPI.frame`。

```python
import sys; sys.path.insert(0, r"code\KalmanFilter\io")
from radar_feed import RadarFeed

feed = RadarFeed(r"doc\res\sim_data\beams_real.csv",
                 az_beam=0.3,      # 每束步进；一圈 = 1200 束
                 dt=2.5,           # 一圈 2.5 s
                 rotate_every=0,   # >0 时每 N 圈切一个文件（长跑用 240）
                 keep_files=0)     # 切文件时保留份数

for az, r, w in 雷达读帧():            # 一帧一条回波；没扫到也要 push(az)
    feed.push(az, r, w=w)              # 自动攒圈、自动写盘
feed.close(); feed.summary()           # 束数 / 回波数 / 圈数 / 文件大小
```

圈号不用上游给：`k`、`n` 都不传时按"方位从 359° 回 0°"判新圈，帧率快慢、束宽 0.1° 还是 0.3° 都不影响（实测 0.1° 束宽的 72000 帧仍切成 20 圈、3600 束/圈）。上游若给 `k`，则完全以它为准。

三步命令（对应"采集端存盘 → 本方案标定 → 逐帧跟踪"，滤波默认 CA）：

```text
python code\KalmanFilter\run\flow_trace.py --collect-only --sweeps 60   # 采集端：只存盘
python code\KalmanFilter\run\flow_trace.py --calibrate                  # 本方案：标 R/Q
$env:KF_TUNE_JSON="E:\lqy\project\code\KalmanFilter\config\tune_result_flow.json"
python code\KalmanFilter\run\flow_trace.py --track                      # 逐帧跟踪（CA，默认）
```

`KF_TUNE_JSON` 只影响"读哪份 R/Q"（`core/kalman_sim_2D.py` 模块导入时读取），不设就用 `config\tune_result.json`；标定 json 的两种格式（嵌套 `R/Q` 与平铺 `sigma_r/sigma_theta_deg`）都能读。标定 60 圈即可定 $\sigma$；Q 在无标签数据上靠 250 m 邻域串出的"假航迹"扫描，值会偏小（实测 $\mathrm{acc}\approx0.008$），真机机动数据没进来之前 Q 仍用 $0.158/0.002$。

**融合发生在哪里（一帧一帧进来时）**：

| 环节 | 位置 | 做什么 |
|---|---|---|
| 落盘 | `io/radar_feed.py` `RadarFeed.push` | 逐帧写一行，不融合 |
| 攒段 | `run/online_track.py:72` | 本圈各段 `(r, az, w)` 进 `buf`，仍不融合 |
| 圈满触发 | `run/online_track.py:63` | 圈号一变 → `Chain.step`，一圈只触发一次 |
| 段→簇 | `run/run_real.py:94` `merge_sweep` | 四条判据判"哪几段是同一条船" |
| 簇→一条量测 | `run/run_real.py:147` `detect_real` → `core/arpa_pipeline.py:233` `fuse_cluster` | 加权中心 + `var_r`/`var_th`，**卡尔曼只吃这个** |
| 关联/更新 | `run/run_real.py:229` `Chain.step` → `Trk` | 波门、EKF、起批/外推/删除 |
| 标定（同链） | `calib/rq_from_beams.py:52-54` | 复用 `merge_sweep`+`fuse_cluster`，σ 与在线 R 同口径 |

标定与跟踪吃同一份融合函数，所以不存在"标定时一套口径、跟踪时另一套"的漂移；`arpa_pipeline.py` 只是这些函数的宿主，其 `main()` 属于 3.3 节的归档演示，不在本链路里。存储量按"一行一条回波"估：仿真 0.3 KB/圈，真实 0.5~1 KB/圈，24 h 约 17~35 MB，按 240 圈（10 分钟）切片、保留 144 份即一天。

自检记录（`--demo --all`）：60 圈采集成 1180 束/圈，标定 $\sigma_R=5.38$ m、$\sigma_\theta=0.83^\circ$，回放跟踪 224 行航迹、确认 3 条，端到端跑通。

### 1.11 航迹输出接口：一圈一帧（TrackAPI）

1.10 的 `LiveTracker.frame` 是"一束进、一圈出"，回的是本圈快照：当前航迹的 `x/y/kn/cog`，**没有历史点、没有本圈切片**。显控拿到它只能画"这一刻的点和矢量"，画不出航迹线，也画不出"一圈几个切片合成一个量测"的过程图。而仿真侧那 6 张图之所以画得出来，是因为它走的是 `ap.run()` 的离线全历史（真值 + 每圈切片 + 航迹对象），与在线接口是两条路。

为此新增第三个接口 `TrackAPI.frame(sweep)`：**一圈的全部切片作为一帧送进来**，返回一个可直接画图的包（切片、融合中心、航迹点、航迹全历史、建议绘图范围），内部不画图。仿真与真实数据调的是同一个方法，差别只有切片来源。

| 谁 | 输入 | 输出 | 位置 |
|---|---|---|---|
| 显控 / 处理端 | 一圈切片 `[(r, az, w), ...]` | 画图包 `pkt` | `io/track_api.py` |
| 仿真 | 仿真器按圈生成的切片 | 同一个 `pkt` | `run/plot_targets_api.py` |

**内部链路与 1.8 / 1.9 完全同一份实现**（直接调 `run_real.Chain`，不复制不改写）：`detect_real`（`merge_sweep` 多段成簇 → `fuse_cluster` 每船一条量测）→ EKF 预测 → 马氏波门 $d^2 \le 9/16$ + 贪心 1 对 1 → Joseph 更新 → 起批（4 圈内 3 次命中）→ coasting 外推 → 重复合并。接口只是把入口改成"整圈"、把出口补全成"能画图的字段"。

返回包字段：

| 字段 | 内容 | 显控用途 |
|---|---|---|
| `type`, `unit` | 固定 `"arpa_track"`；位置 m / 速度 kn / 方位 deg（正北 0、顺时针） | 前端识别与单位换算 |
| `k, t, dt` | 圈号、时刻（s）、圈周期（s） | 时间轴 |
| `plots [{x,y,r,az}]` | 本圈切片 | 画红圈；`r < window.min_r`（200 m）按近距杂波滤掉 |
| `meas [{x,y,r,az,n}]` | 本圈融合中心，$n$ = 该簇用了几片 | 画红叉 |
| `tracks [{id,status,x,y,kn,cog,ax,ay,hits,miss,age,hist}]` | 在场航迹 | 航迹点 + ARPA 表（航速航向由滤波器状态给出；`ax,ay` 为 CA 状态里的加速度分量，m/s²，CV 模型恒为 0） |
| `tracks[].hist [{k,x,y}]` | 该航迹全历史 | 画蓝色航迹线，显控不用自己攒 |
| `stats {n_plot,n_meas,n_trk,n_conf}` | 本圈计数 | 状态栏 |
| `window {xmin,xmax,ymin,ymax,min_r}` | 建议绘图范围（四周留 10%） | 自动缩放 |

**仿真侧：R/Q 重新标定后走同一个接口**

```
python code\KalmanFilter\run\plot_targets_api_calib.py --step collect    # 造 60 圈束表
python code\KalmanFilter\run\plot_targets_api_calib.py --step calibrate  # 标 σ、扫 Q
$env:KF_TUNE_JSON = "E:\lqy\project\code\KalmanFilter\config\tune_result_api.json"
python code\KalmanFilter\run\plot_targets_api_calib.py --step track      # 逐圈 frame → 6 图
```

第 3 步必须**新进程 + 先设环境变量**：Q 在 `import kalman_sim_2D` 时读成常量，同进程改不生效。

本次实跑（60 圈标定、240 圈跟踪、seed=11）：

| 项 | 值 |
|---|---|
| 标定 σ_R / σ_θ | **5.376 m / 0.831°**（标定前 6.326 / 0.996） |
| 标定 Q | `acc_std=0.158`、`jerk_std=0.002`（扫描贴边界，按约定回退经验值） |
| 接口调用 | 240 次（一圈一帧，无空转） |
| EKF 更新 | **累计 1168 次**（每圈 3~5 次，即每圈都进了 `KalmanFilterCA.update`） |
| 航迹 | 5/5 确认，每条 239 点 |

| 目标 | 航迹号 | RMS | 最大偏差 |
|---|---|---|---|
| 大船 A | 04 | 15.1 m | 52.6 m |
| 货船 B | 03 | 14.4 m | 55.1 m |
| 渔船 C | 05 | 13.4 m | 34.4 m |
| 快艇 D | 01 | 16.4 m | 61.0 m |
| 固定标 E | 02 | 27.2 m | 103.3 m |

σ 收紧后单圈合成误差同步下降：大船 A 20.1 → 16.2 m、固定标 E 32.9 → 28.1 m，说明标定值确实进入了链路，而不是"报告里换了个数"。

![TrackAPI 出图：五个目标的一圈切片 → 融合中心 → 航迹点](../res/arpa_check/api_sim_calib/fig_targets_zoom.png)

**真实数据怎么调**（显控侧，与仿真同一方法）：

```python
import sys; sys.path.insert(0, r"code\KalmanFilter\io")
from track_api import TrackAPI

api = TrackAPI(dt=2.5, model="ca",
               tracks_out=r"doc\res\real_track\online_tracks.csv")
while True:
    segs = 雷达.read_sweep()   # 等一圈扫完：[(r, az, w), ...]
    pkt = api.frame(segs)      # 圈号自增；空圈也要 frame([])
    显控.画(pkt)               # pkt 可直接 json 发给前端
```

同时要落盘时，把同一圈切片先交给 `BeamStore.frame`（1.10 采集端），再交 `TrackAPI.frame`，两条互不影响。已有束表 CSV（一束一行）想直接跑一遍，按圈分组喂即可：`for k, g in 束表.groupby("k"): api.frame([(r, az, w), ...], k=k)`。

**调用规约（真实数据尤其注意）**

1. 这一圈**没有目标也要调** `frame([])`，否则 coasting 计步与删除逻辑断档。
2. `k` 不传则自增；上游给圈号就显式传（整圈无回波时自增更稳）。
3. `w`（本段径向宽度）能传就传：`merge_sweep` 用 $[r \pm w/2]$ 判径向重叠，缺省按 0 会偏保守。
4. `tracks_out` 边跑边写盘（每圈 flush），程序异常也留得下航迹表。
5. 真实数据没有真值，图上只画切片/融合中心/航迹；要算误差需另配 AIS/GPS 参考航迹。

**与 `LiveTracker.frame` 的关系**：两者共用同一条 `Chain`，`TrackAPI` 只是"整圈入口 + 画图出口"。若显控只要航迹表、不做图形，`LiveTracker` 仍然够用；要做航迹线与过程图，用 `TrackAPI`。

**已知边界**：`Chain.step` 的删除分支只覆盖 tentative、confirmed 两态，`coasting` 外推满 4 圈后不会删除（仿真"一直命中"从未触发，真实数据丢批后会留幽灵航迹），最小修法是在外推段补一条 `coasting` 的删除判据，属改算法，需评审后再动。

## 二、仿真设置

两组仿真用同一套雷达参数、不同运动模型，分别验证 CV 与 CA：

| 项目 | CV 模型 | CA 模型 |
|---|---|---|
| 运动模型 | 匀速直线 `simulate_target` | 匀加速 `simulate_target_CA` |
| 起点 | (1000, 500) m | (−3000, 2500) m |
| 初速度 | (10, −5) m/s（21.7 kn） | (6.0, 1.5) m/s（12.0 kn） |
| 机动 | 无 | 第 100~160 帧沿航向加速 (0.02, 0.005) m/s^2 |
| 帧数与步长 | N = 300，dt = 2.5 s（747.5 s） | N = 600，dt = 2.5 s（1497.5 s） |
| 距离噪声 | σ_R = 6.326 m（标定 6.3256） | σ_R = 6.326 m（标定 6.3256） |
| 方位噪声 | σ_θ = 0.996°（标定 0.9961） | σ_θ = 0.996°（标定 0.9961） |
| 滤波器 | `KalmanFilter2D`，状态 4 维 | `KalmanFilterCA`，状态 6 维 |
| 过程噪声 | σ_a = 0.158 m/s²（贴边回退值） | σ_jerk = 0.002 m/s³（贴边回退值） |
| 初始协方差 | P_pos = 100，P_vel = 20 | P_pos = 100，P_vel = 20，P_acc = 0.05 |
| 随机种子 | 42 | 7 |
| 斜距跨度 | 1118 m → 9072 m | 3905 m → 11043 m |

统计口径统一为从第 5 帧起（首帧为初始化，不计入）。R 与 Q 全部由 `tune_result.json` 读入，运行开头会打印参数来源；若 Q 为贴边回退，控制台会明示。3.3 节的全链路场景另起一组（5 目标 + 大船一圈 2~4 个方位切片 + 虚警），参数与本节一致。

图上的颜色约定统一：**红色为雷达量测**，黑色为真值，蓝色（CV）/ 品红（CA）为滤波估计。逐圈数据同时落盘为 CSV（`res/cv_check/frame_data_cv.csv`、`res/ca_check/frame_data_ca.csv`），报告中所有 RMS 均由该文件算出。

### 2.1 代码清单与运行顺序

全部脚本在 `code/KalmanFilter` 下按模块分目录：`core/`（滤波器与场景融合库）、`sim/`（单目标基线与自证真值）、`io/`（束级数据流与表解析）、`calib/`（R/Q 标定）、`eval/`（滤波复核与判决）、`run/`（一键入口、逐束在线、融合与管理实现）、`verify/`（判据自证）、`config/`（标定结果 json）。路径与 import 统一由 `paths.py` 给出。

| 序号 | 文件 | 作用 | 产出 |
|---|---|---|---|
| ① | `calib/ARPA_RQ_calib.py` | 造数口径的 R/Q 标定（NIS 一致性 + 残差白检验，粗扫/细扫/贴边回退） | `tune_result.json` |
| ② | `core/kalman_sim_2D.py` | **只放算法**：`KalmanFilter2D`(CV)、`KalmanFilterCA`(CA)、参数读取 | 无（被 import） |
| ③ | `sim/sim_gen.py` | 单目标 CV/CA 基线，出 3.1 / 3.2 的四张图；也是 15 条自证的真值/量测来源 | `res/cv_check/*`、`res/ca_check/*` |
| ④ | `io/frame_stream.py` | 逐束数据流：`BeamSim` 每束现算（按弦切船体，记段中心与段宽）、`read_beams` 边读边 yield、`BeamRecorder` 落盘 | 束表 CSV |
| ④a | `io/radar_feed.py` | **真机接口**：`RadarFeed.push(az, r, w)` 自动攒圈落盘、方位回绕切圈；`calibrate()` 一键标定 | 束表、`tune_result_real.json` |
| ④c | `io/kf_api.py` | **对外只两个函数**：`BeamStore.frame`（只存）、`LiveTracker.frame`（存+融合+跟踪，返回每圈结果），滤波**默认 CA**（`model="cv"` 可切） | 束表、航迹表 |
| ④d | `run/sim_via_api.py` | 仿真也走这两个函数：造束→`BeamStore`→`LiveTracker`，并与逐束链路逐圈对账 | 默认临时文件，`--keep` 留束表/航迹表 |
| ④e | `run/flow_trace.py` | 一条链看流程：采集存盘 → 标定 → 逐圈跟踪，逐圈打印"回波→融合→航迹→EKF 更新次数" | `beams_flow.csv`、`tracks_flow.csv`、`tune_result_flow.json` |
| ④g | `io/track_api.py` | **整圈接口**：`TrackAPI.frame(sweep)` 一圈切片进、画图包出（含航迹全历史），供显控画航迹；内部走 `run_real.Chain` | 航迹表（可选） |
| ④h | `run/plot_targets_api_calib.py` | 仿真一条龙/分步：造束 → R/Q 标定 → 新进程加载 → `TrackAPI` 逐圈 → 6 张图（`--step collect/calibrate/track`）；`run/plot_targets_api.py` 是不带标定的简化版 | `api_sim_calib/*.png`、`tune_result_api.json` |
| ⑤ | `run/online_track.py` | **主链**：`SweepTracker.push(束)` 攒满一圈 → 融合 + 关联 + 管理；默认 CA（`--model cv` 对照）；`--save-only` 造数落盘 | 束表、航迹表 |
| ⑥ | `calib/rq_from_beams.py` | 从束表标定：圈内融合 → 融合中心等效方差给 $\sigma$ → 扫 Q | `tune_result_flow.json` |
| ⑦ | `eval/filter_cv_ca.py` | 同一份航迹表上 CV/CA 各跑一遍，按 NIS、$|\rho_1|$、RMS 判模型 | 三图 + `metrics.csv` |
| ⑧ | `verify/verify_kalman.py` | CV/CA 单模型 15 条判据自证 | 控制台 15/15 PASS |
| ⑨ | `calib/real_calib.py` | 从"一圈一条"的航迹表标定 R/Q（趋势残差 + 扫 Q） | `tune_result_real.json`、`res/rq_real/*` |
| ⑩ | `io/realio.py` | 表解析与统计：按目标分组、断档切段、NIS | 无（被 ⑦⑨ 调用） |
| — | `core/arpa_pipeline.py` | 场景与融合库：目标表、真值、船体角宽、`fuse_cluster`；早期四级全链路仿真的宿主（其图与数字见 3.3 节，产物在 `res/arpa_check/`，已不进主链） | `res/arpa_check/*`（归档） |
| — | `make_scheme_figs.py` | 画本报告七张流程图（S1~S7） | `res/scheme/*.png` |

对应命令（工作目录 `E:\lqy\project`）：
```text
python code\KalmanFilter\run\online_track.py --sim 20            # 仿真主链（默认 CA）
python code\KalmanFilter\run\online_track.py --sim 20 --model cv # 对照 CV
python code\KalmanFilter\run\sim_via_api.py --sweeps 60          # 两个对外函数的对账
python code\KalmanFilter\run\flow_trace.py --all                 # 采集→标定→跟踪，看 EKF 是否在跑
python code\KalmanFilter\run\online_track.py --sim 240 --save-only doc\res\sim_data\beams_sim.csv
python code\KalmanFilter\run\online_track.py --beams doc\res\sim_data\beams_sim.csv --tracks-out doc\res\sim_data\online_tracks.csv
python code\KalmanFilter\calib\rq_from_beams.py --beams doc\res\sim_data\beams_sim.csv
python code\KalmanFilter\run\flow_trace.py --collect-only --sweeps 60  # 真机：采数落盘（=BeamStore）
python code\KalmanFilter\run\flow_trace.py --calibrate                 # 真机：标 R/Q
python code\KalmanFilter\run\flow_trace.py --track                     # 真机：回放跟踪（先设 KF_TUNE_JSON）
python code\KalmanFilter\calib\ARPA_RQ_calib.py                 # ① 改雷达参数后必跑
python code\KalmanFilter\sim\sim_gen.py                         # ③ 单目标 CV/CA 基线与误差图
python code\KalmanFilter\verify\verify_kalman.py                # ⑧ 15 条自证
python code\KalmanFilter\run\plot_targets_api_calib.py --step collect      # 1.11 第 1 步：造 60 圈束表
python code\KalmanFilter\run\plot_targets_api_calib.py --step calibrate    # 1.11 第 2 步：标 σ + 扫 Q
$env:KF_TUNE_JSON = "E:\lqy\project\code\KalmanFilter\config\tune_result_api.json"
python code\KalmanFilter\run\plot_targets_api_calib.py --step track        # 1.11 第 3 步：新进程加载标定值 → TrackAPI → 6 图
python code\KalmanFilter\run\plot_targets_api.py                           # 不标定的简化版（用 config\tune_result.json）
```

`core/kalman_sim_2D.py` 只提供滤波器，不造数据不出图；造数在 `io/frame_stream.py`，融合与航迹管理在 `run/run_real.py`（`online_track.py` 只是逐束外壳）。`run/run_real.py` 已删掉自带命令行（`--csv`/`--selftest`/`--no-plot`）与出图函数，现在是纯库，只暴露 `merge_sweep` / `detect_real` / `Trk` / `Chain` / `chain_args`；原来那套"整表进"的批处理改由 `online_track.py --beams` 承担，避免两套流程漂移。改完参数先跑 ⑧ 自证、再跑 ⑥ 标定、再回放 ⑤ 出图，最后重建本报告——报告里的数字都来自这些 CSV 或控制台输出。

## 三、仿真结果

### 3.1 CV 模型

| 指标 | 测量 | EKF 估计 | 改善 |
|---|---|---|---|
| x RMS (m) | 29.952 | 9.042 | 69.8% |
| y RMS (m) | 88.584 | 26.834 | 69.7% |
| 位置 RMS (m) | 93.510 | 28.316 | 69.7% |
| x 最大误差 (m) | 123.13 | 27.72 | — |
| y 最大误差 (m) | 323.54 | 75.43 | — |
| x 平均偏差 (m) | −2.813 | −2.221 | — |
| y 平均偏差 (m) | −4.691 | −4.239 | — |
| 末帧 vx (m/s) | 真值 10.000 | 估计 10.203 | +0.203 |
| 末帧 vy (m/s) | 真值 −5.000 | 估计 −5.342 | −0.342 |

二维航迹上估计与真值基本重合，红色量测点沿航迹两侧散布，横向偏差随斜距增大而增大，符合 σ_θ 的几何放大规律：

![CV 二维航迹](../res/cv_check/fig_cv_traj.png)

![CV x 方向误差](../res/cv_check/fig_cv_ex.png)

![CV y 方向误差](../res/cv_check/fig_cv_ey.png)

![CV 速度收敛](../res/cv_check/fig_cv_v.png)

### 3.2 CA 模型

| 指标 | 测量 | CA 估计 | 改善 |
|---|---|---|---|
| x RMS (m) | 39.043 | 12.119 | 69.0% |
| y RMS (m) | 139.143 | 40.874 | 70.6% |
| 位置 RMS (m) | 144.517 | 42.632 | 70.5% |
| x 最大误差 (m) | 171.62 | 40.34 | — |
| y 最大误差 (m) | 692.23 | 137.18 | — |
| x 平均偏差 (m) | −1.565 | −0.382 | — |
| y 平均偏差 (m) | +0.404 | +0.159 | — |
| 末帧 vx (m/s) | 真值 9.000 | 估计 8.847 | −0.153 |
| 末帧 vy (m/s) | 真值 2.250 | 估计 2.550 | +0.300 |
| 末帧航速 (kn) | 真值 18.03 | 估计 17.90 | −0.14 |
| 航速 RMS 误差 (kn) | — | 0.40 | — |
| 平稳段航速抖动 (kn) | — | 0.33 | — |
| 加速度（第 130~160 帧） | 真值 (0.020, 0.005) | 估计 (0.0227, 0.0025)，σ (0.0050, 0.0061) | — |

![CA 二维航迹](../res/ca_check/fig_ca_traj.png)

![CA x 方向误差](../res/ca_check/fig_ca_ex.png)

![CA y 方向误差](../res/ca_check/fig_ca_ey.png)

![CA 速度收敛](../res/ca_check/fig_ca_v.png)

### 3.3 全链路仿真：凝聚 + 关联 + 管理

前两节验证的是"单目标、已关联好"的滤波环节。这一节把 EKF 放回真实链路里跑：多目标、大船一圈多切片、虚警共存，逐圈做凝聚 → 关联 → 管理 → 滤波，脚本为 `code/KalmanFilter/core/arpa_pipeline.py`，240 圈、每圈 2.5 s（600 s）。

场景：雷达在原点，5 个目标。每圈按 1° 方位步进生成切片，一个方位格上一个距离（船体几何中心距离）；大船 A 一圈被切到 2~4 个方位格，小船通常只有 1 个。另按泊松分布每圈平均注入 2 个虚警。

| 目标 | 船长 (m) | 航速 (kn) | 航向 (°) | 起点（x, y） | 一圈切片数 |
|---|---|---|---|---|---|
| 大船 A | 180 | 10.0 | 60 | (−1500, 3500) | 2~4 |
| 货船 B | 120 | 12.0 | 200 | (2600, 2600) | 2~3 |
| 渔船 C | 22 | 5.0 | 110 | (−2800, 1600) | 1 |
| 快艇 D | 15 | 16.0 | 330 | (1500, −2600) | 1 |
| 固定标 E | 10 | 0 | — | (4200, 3000) | 1 |

指标（全部由 `doc/res/arpa_check/frame_arpa.csv` 复算）：

| 指标 | 数值 |
|---|---|
| 方位切片数 / 圈 | 11.89 |
| 合成后量测数 / 圈 | 6.86（压缩 1.73 : 1） |
| 簇纯度（一簇不掺两船） | 100%，两船误并圈数 0 |
| 大船 A 位置误差：单切片 → 圈内合成 → 航迹 | 87.95 m → 53.30 m → 18.67 m |
| 波门内多簇再合成 | 0 / 240 圈 |
| 起批耗时（M/N = 3/4） | 均值 3 圈（7.5 s） |
| 航迹创建 / 确认 / 虚假 | 5 条 / 5 条 / 0 条 |
| 末圈活跃确认航迹 | 5 条（真值 5 个目标） |
| 关联正确率 / 串批次数 | 99.2% / 0 次 |
| 位置 RMS：切片 → 航迹 | 59.77 m → 17.91 m（改善 70.0%） |

![全链路场景](../res/arpa_check/fig_arpa_scene.png)

红色切片沿各船航迹铺开，收敛后的蓝线航迹与之重合；虚警散布全场，绝大多数在候选池阶段就被丢弃，没有形成航迹。

![大船一圈内各方位切片与合成](../res/arpa_check/fig_arpa_cluster.png)

放大看大船 A 的一圈：几个红圈是该圈在相邻方位格上的切片，× 是圈内合成的等效量测，蓝 □ 是船中心。切片本身在方位上左右摆动（每片都带 $\sigma_\theta\approx1°$ 的方位噪声，4 km 上折合 70 m），合成后误差落到半个噪声量级——这正是"不能拿单片当目标"的直接证据。

![逐圈统计](../res/arpa_check/fig_arpa_stats.png)

上图为每圈切片数、合成后量测数与确认航迹数——航迹数从第 3 圈起稳定在 5 条；下半为关联正确率与位置 RMS（15 圈滑窗）。RMS 的起伏来自目标距离变化：远距时方位噪声折算的弧长变大，误差跟着抬升，这是极坐标量测的固有特性，不是滤波器发散。

**已知边界**：本版没有起出虚假航迹（两级起始 + 3/4 确认把两个虚警/圈的偶然配对挡掉了）；两船在方位上并排且间距小于约 150~250 m 会被并成一条（见 1.7 边界说明），前后同方位 150 m 的双船用例正确率 95%；另有 0.33% 的"船-圈"出现同船两条量测（方位噪声把两片推到 3.5° 之外），由关联波门兜住，没有产生重复航迹。

## 四、结论

1. **R/Q 有出处、可复核**。σ_R = 6.326 m、σ_θ = 0.996° 由标定得到；Q 的扫描值贴边界时说明"这批数据没给出 Q 的信息"，一律回退经验值（CV 0.158 m/s²、CA 0.002 m/s³），并过四条验收判据。滤波、仿真、报告数字同源。
2. **CV 与 CA 的精度收益不在"多两个状态"上**。同一套 R/Q 下，位置 RMS 分别为 28.32 m 与 42.63 m，CA 反而差 14 m（它多两个状态、对同样的量测噪声没有额外约束，误差自然更大）；CA 真正的价值是能把加速度读出来（估计 (0.0227, 0.0025) 对真值 (0.020, 0.005)），机动段的滞后更小。
3. **滤波只是链路一环**。1.7~1.9 补上凝聚、关联、管理之后，链路才能闭环：切片 11.89 → 6.86 个/圈，航迹 5 条对 5 个目标，关联正确率 99.2%、串批 0 次，位置 RMS 17.91 m（对切片改善 70.0%）。正确性由 `verify/verify_kalman.py` 的 15 条判据支撑（19 条为四级链路的归档结论），不靠单条误差曲线。
4. **大船必须按"扩展目标"处理，且距离要按船体中心传**。180 m 的船在 3 km 张角 3.4°、6 km 张角 1.7°，一圈被切成 2~4 个方位切片；按中心距离、圈内合成、圈间关联，把单切片 87.95 m 的误差压到航迹 18.67 m，320 m 并行误并率 0%。用最近点传则结构性偏掉 $\hat L/2$（6 km 上 90 m），R/Q 吸收不了。
5. **参数是"工况相关"的**。波门 9/16、起批 3/4、删除 4 圈、凝聚 $\max(3\sigma_R,1.3R\Delta\theta)$、跨度 360 m 都按 1° 方位步进、2.5 s 一圈、6 km 量程、0.996° 方位噪声标定；换雷达必须按 $\sigma_\theta R$ 与 $R\Delta\theta$ 重算，不能直接搬。
6. **默认模型是 CA，接口形状不变**。`Chain` / `LiveTracker` / `TrackAPI` / `online_track` 默认 `model="ca"`；束级对外是 `BeamStore.frame` 与 `LiveTracker.frame` 两个函数，整圈出图另加 `TrackAPI.frame`，三者共用同一条 `Chain`。`--model cv` 保留作对照。仿真走同一对函数，`sim_via_api.py` 60 圈对账 0 差异、228 行航迹逐行一致。
7. **实测接入已经契约化，不用改算法**。上游只要给"方位、段中心距离、段宽"三列（一帧一个回波）：采集端调 `BeamStore.frame` 落盘，处理端调 `LiveTracker.frame` 出每圈结果；标定 R/Q、融合、关联、滤波都在本方案内部完成，对外不出现 `calibrate()`。先拿一段现场束表跑通格式，再上实时流；唯一必须与现场对齐的是 `--dt`（一圈几秒）、束宽 `--az-beam`，以及距离是否按"段中点"报。
8. **要画航迹就换整圈接口 `TrackAPI.frame(sweep)`**。一圈切片一次进、画图包一次出（切片 / 融合中心 / 航迹点 / 航迹全历史 / 建议绘图范围），内部仍是 `Chain`，滤波环节一行没改。同一接口跑仿真：σ 标定到 5.376 m / 0.831°，240 圈全部命中、EKF 更新 1168 次、5 条航迹 5/5 确认，RMS 13.4~27.2 m。显控与仿真各调各的切片来源，出图口径一致，不必"跑仿真看一套、上真机再改一套"。

## 附录 A　文件清单与作用

| 路径 | 作用 | 是否随报告更新 |
|---|---|---|
| `code/KalmanFilter/calib/ARPA_RQ_calib.py` | R/Q 标定（NIS + 残差白检验，粗扫/细扫/贴边回退，仿真口径） | 否，改雷达才跑 |
| `code/KalmanFilter/calib/real_calib.py` | 真实轨迹的 R/Q 标定：趋势残差估 σ + NIS 扫 Q，输出 `tune_result_real.json` | 是，换真实数据要重跑 |
| `code/KalmanFilter/eval/filter_cv_ca.py` | 同一份轨迹表上 CV/CA 对比与模型判决（三图 + `metrics.csv`），仿真与真实共用 | 是，对应 1.10.1 / 1.10.2 |
| `code/KalmanFilter/io/realio.py` | 真实数据读入：轨迹/点迹解析、按目标分组、断档切段、NIS 统计 | 否 |
| `code/KalmanFilter/core/kalman_sim_2D.py` | 只放滤波算法：`KalmanFilter2D` / `KalmanFilterCA` 与参数读取，不造数据、不出图 | 否 |
| `code/KalmanFilter/sim/sim_gen.py` | 造仿真量测（CV / CA 两个单目标场景）+ 出 3.1 / 3.2 的四张图 | 是，对应 3.1 / 3.2 |
| `code/KalmanFilter/run/online_track.py` | 逐束在线与造数：`SweepTracker.push(束)` 攒满一圈 → 融合 + 关联 + 管理；滤波默认 CA（`--model cv` 对照）；`--save-only` 造数落盘 | 是，对应 1.10.2 / 1.10.3 |
| `code/KalmanFilter/calib/rq_from_beams.py` | 从束表标定 R/Q：圈内融合 → 融合中心等效方差给 σ → 扫 Q | 是，对应 1.10.2 |
| `code/KalmanFilter/core/arpa_pipeline.py` | 场景与融合库：目标表、真值、船体角宽、`fuse_cluster`；四级全链路仿真的宿主（产物归档在 `res/arpa_check/`，不进主链） | 3.3 节数字为归档结果 |
| `code/KalmanFilter/verify/verify_kalman.py` | CV/CA 15 条判据自证 | 否 |
| `code/KalmanFilter/run/run_real.py` | 融合与航迹管理的纯库（无 CLI）：`merge_sweep` / `detect_real` / `Trk` / `Chain`，被 `online_track` 调用 | 否（被 ⑤ 调用） |
| `code/KalmanFilter/io/frame_stream.py` | 逐束数据流：`BeamSim` 每束现算（0.3°/2.5 s，按弦切船体记段宽/杂波）、`read_beams` 边读边 yield、`BeamRecorder` 落盘 | 否 |
| `code/KalmanFilter/io/radar_feed.py` | 真机接口：`RadarFeed.push(az, r, w)` 攒圈落盘、方位回绕切圈；`calibrate()` 一键标定 | 否，接口稳定 |
| `code/KalmanFilter/io/kf_api.py` | 对外两个函数：`BeamStore.frame` 只存数据、`LiveTracker.frame` 存+融合+跟踪并返回每圈结果；滤波默认 CA（`model="ca"`，可传 `"cv"`） | 否，接口稳定 |
| `code/KalmanFilter/io/track_api.py` | 对外整圈接口 `TrackAPI.frame(sweep)`：一圈切片进、画图包出（plots / meas / tracks[].hist / window）；内部直接调 `run_real.Chain` | 否，接口稳定 |
| `code/KalmanFilter/run/plot_targets_api.py` | 仿真走 `TrackAPI` 出 6 张图（`ap.run()` 只当雷达模拟器产生切片） | 是，对应 1.11 |
| `code/KalmanFilter/run/plot_targets_api_calib.py` | 仿真一条龙/分步：造束 → R/Q 标定 → 新进程 → `TrackAPI` → 6 张图（`--step collect/calibrate/track`） | 是，对应 1.11 |
| `code/KalmanFilter/run/sim_via_api.py` | 仿真走两个对外函数（`BeamStore` → `LiveTracker`），并与逐束链路逐圈、逐行对账 | 是，改接口后跑一遍 |
| `code/KalmanFilter/run/flow_trace.py` | 采集存盘 → 标定 → 逐帧跟踪一条链自检，逐圈打印"回波→融合→航迹→EKF 更新次数" | 是，对应 1.10.4 |
| `code/KalmanFilter/config/tune_result.json` | 造数口径的 R/Q（σ_R=6.33 m、σ_θ=1.0°、Q 0.158 / 0.002） | 否，由 ① 生成 |
| `code/KalmanFilter/config/tune_result_flow.json` | 束表标定的结果（`flow_trace` 自检与分步跑共用，σ 与 Q 随束表变；当前为 30 圈自检值） | 是，重跑 ⑥ 覆盖 |
| `code/KalmanFilter/config/tune_result_real.json` | 真实数据标定结果 | 是，换真实数据重跑 |
| `code/KalmanFilter/config/tune_result_api.json` | 仿真 `--step calibrate` 产出的 R/Q（`TrackAPI` 链路加载的那份） | 是，重跑 1.11 第 2 步覆盖 |
| `doc/res/arpa_check/api_sim_calib/` | `TrackAPI` 链路的 6 张图（拼版 + 5 张单图），报告 1.11 节引用 | 是，重跑 `--step track` 覆盖 |
| `code/make_scheme_figs.py` | 画 S1~S7 七张流程图 | 是，改流程才重画 |
| `doc/报告/Kalman跟踪滤波方案与仿真报告.md` / `.pdf` | 本报告源文件与成品 | 是 |
| `doc/res/cv_check/`、`doc/res/ca_check/` | CV/CA 四张图 + 逐帧 CSV（报告表格与 RMS 的算据） | 是，重跑 `sim/sim_gen.py` 覆盖 |
| `doc/res/arpa_check/` | 四级全链路四张图 + `frame_arpa.csv`（归档对照，报告 3.3 节引用） | 否 |
| `doc/res/sim_data/` | 束表 `beams_flow.csv`、航迹表 `tracks_flow.csv`（`flow_trace.py` 产出），以及 `sim_via_api.py --keep` 留的 `beams_api.csv` / `tracks_api.csv` | 是，重跑对应脚本覆盖 |
| `doc/res/filter_sim/` | 融合后轨迹上的 CV/CA 三图与 `metrics.csv` | 是，重跑 ⑤ 覆盖 |
| `doc/res/scheme/` | S1~S7 流程图 | 是，重跑 `make_scheme_figs.py` 覆盖 |
| `doc/res/rq_real/` | 航迹表标定的两张 Q 扫描图 | 是，重跑 `real_calib.py --csv` 覆盖 |
| `doc/res/real_filter/` | 航迹表 CV/CA 对比三图与 `metrics.csv` | 是，重跑 `filter_cv_ca.py --csv` 覆盖 |
| `doc/res/参考图/`（`极坐标转直角坐标.png`、`ARPA系统组成图.png`、`Kalman算法流程图.png` 及 `.posf` 源文件） | 坐标系示意、系统组成图、流程图版式参照 | 否 |
| `doc/参考资料/`（需求 docx + 两篇参考 PDF） | 需求与参考文献 | 否 |

## 附录 B　对外接口：存数据 / 束级结果 / 整圈出图

对外暴露三个方法：一个**存数据**（`BeamStore.frame`），一个**把每束交进来处理**（`LiveTracker.frame`），一个**把整圈交进来出图**（`TrackAPI.frame`）。标定 R/Q、融合、关联、滤波、航迹管理全部在本方案内部完成。

| 谁 | 调什么 | 频率 | 不做什么 |
|---|---|---|---|
| 采集端 | `BeamStore.frame(az, r, w)` | 每束一次 | 不算圈号、不融合、不滤波、不标定 |
| 处理端（要航迹表） | `LiveTracker.frame(az, r, w)` | 每束一次，每圈返回一次结果 | — |
| 显控（要画航迹） | `TrackAPI.frame(sweep)` | **每圈一次**（整圈切片一起给） | 不画图、不存盘、不管圈号 |

### B.1 存数据：`BeamStore.frame`

```python
# code\KalmanFilter\io\kf_api.py
from kf_api import BeamStore

st = BeamStore(r"doc\res\sim_data\beams_real.csv", az_beam=0.3, dt=2.5)
while True:
    az, r, w = 雷达.get_frame()     # 这一帧没扫到就 az, None, None
    st.frame(az, r, w)
st.close()                          # 收尾：刷盘 + summary()
```

| 参数 | 含义 | 是否必须 |
|---|---|---|
| `az` | 本帧方位角，0~360° | 必须 |
| `r` | 扫描线切到目标那一段的中心距离（m） | 扫到才给，没扫到留空 |
| `w` | 该段的径向宽度（m），即扫描线切船体的那一段长度 | 强烈建议 |
| `contacts=[(r, w), ...]` | 一帧里有多条回波时用 | 可选 |
| `obj` | 上游自带批号 | 可选，默认 -1 |
| `k` / `n` | 上游自带圈号、束号 | 可选，按方位回绕自动推 |

- 圈号、攒圈、写盘、切文件全自动；一圈 2.5 s、0.3° 束宽即 1200 帧一圈。
- 长时间采集用 `rotate_every=N` 每 N 圈切一个文件，`keep_files=M` 只留最近 M 个，单文件不会无限长。
- `close()` 返回存盘统计（束数、回波数、圈数、文件大小），可直接打印给现场确认。

### B.2 喂一帧、出结果：`LiveTracker.frame`

```python
from kf_api import LiveTracker

lt = LiveTracker(r"doc\res\sim_data\beams_real.csv", az_beam=0.3, dt=2.5,
                 tracks_out=r"doc\res\real_track\online_tracks.csv")
while True:
    az, r, w = 雷达.get_frame()
    rec = lt.frame(az, r, w)        # 没满一圈返回 None
    if rec:
        显示(rec["n_meas"], rec["tracks"])
lt.close()                          # 收尾：写航迹表
```

`rec` 满一圈（每 2.5 s）返回一次：

| 键 | 含义 |
|---|---|
| `k` / `n_beam` / `n_plot` | 圈号、本圈束数、本圈回波数 |
| `n_meas` | 融合后的量测条数（这一圈识别出几条船） |
| `n_trk` / `n_conf` | 在场航迹数 / 已确认航迹数 |
| `meas` | 本圈融合量测：`[{"x","y","R","th","n"}]` |
| `tracks` | 航迹快照：`[{"id","status","x","y","kn","cog"}]` |

### B.3 一圈一帧、出图：`TrackAPI.frame`

`LiveTracker.frame` 不给历史和切片，画不出航迹线；要画 1.11 那种"切片 → 融合中心 → 航迹"的图，用 `TrackAPI`（`code\KalmanFilter\io\track_api.py`）。

```python
import sys; sys.path.insert(0, r"code\KalmanFilter\io")
from track_api import TrackAPI

api = TrackAPI(dt=2.5, model="ca",
               tracks_out=r"doc\res\real_track\online_tracks.csv")

for sweep in 雷达读一圈一帧():   # 一圈的全部切片
    pkt = api.frame(sweep)      # 每圈都回，不返回 None
    显控.画(pkt)                # 可直接 json.dumps 给前端
api.close()                     # 收尾；航迹表已边跑边写
```

| 参数 | 含义 | 是否必须 |
|---|---|---|
| `sweep` | 这一圈的全部切片，元素为 `(r, az, w)`、`(r, az, w, obj)`、`(r, az)` 或 `{"r","az","w","obj"}` | 必须（空圈传 `[]`） |
| `k` | 圈号，不传则自增 | 可选 |
| `dt` / `model` | 圈周期 / 滤波模型（`ca` 默认，`cv` 可切） | 可选 |
| `tracks_out` | 航迹表路径，边跑边写 | 可选 |
| `quiet` | 默认 `True`，不把逐条 KF 日志刷到显控终端 | 可选 |
| `min_r` | 定绘图范围时剔除的近距杂波半径，默认 200 m | 可选 |

`pkt` 字段见 1.11 的表（顶层还带 `type="arpa_track"` 与 `unit`，整个 `pkt` 可直接 `json.dumps` 发给显控前端）；另外 `api.snapshot()` 可取上一帧包（显控定时刷新用），`api.close()` 返回末帧包。

仿真也调这个方法：`run\plot_targets_api.py` 用 `ap.run()` 只当"雷达模拟器"（真值 + 每圈切片），跟踪全部走 `TrackAPI`，再把返回包画成 6 张图；`run\plot_targets_api_calib.py` 在此基础上加了 R/Q 标定的三步（`--step collect / calibrate / track`）。

