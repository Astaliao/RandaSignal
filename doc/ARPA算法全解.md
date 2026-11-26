# ARPA 算法全解（公式 · 步骤 · 代码，一册到底）

> 工程：`E:\lqy\project\code\KalmanFilter`
> 口径：一圈 `dt = 2.5 s`（24 rpm），1° 方位切片，一帧 = 一圈，`N_FRAME = 240`
> 本文合并自原《算法公式清单》与《算法流程手册》，**按工位组织：每个工位先讲步骤，紧跟公式，再贴代码**，读的时候不用在两份文件之间来回翻。
> 行号对应当前版本；改代码后以函数名为准。

阅读约定：`AP` = `core\arpa_pipeline.py`（仿真链路，有真值可算误差）、`RR` = `run\run_real.py`（生产链路，吃真实点迹）、`KF` = `core\kalman_sim_2D.py`。两条链路共用 `fuse_cluster` 与 `d2_of` 的算法，差别只在"融合是二次聚类（AP）还是单链合并（RR）"。

---

## 0. 全链路总览：一圈数据走 9 个工位

| 工位 | 干什么 | 输入 → 输出 | 代码 | 章 |
|---|---|---|---|---|
| S1 一次凝聚 | 相邻切片连成簇 | 原始切片 → 簇 | `AP.cluster_first` L147 | §2 |
| S2 二次凝聚 | 同一条船的多个簇并回一条 | 簇 → 大簇 | `AP.merge_hull` L187 | §3 |
| S3 簇内融合 | 多片 → 一条带方差的量测 | 大簇 → 量测 | `AP.fuse_cluster` L233 | §4 |
| S4 碎片归并 | 同船断开的两段再并一次；波门内多簇再合成 | 量测 → 量测 | `AP.polish` L288、`AP.combine_fused` L329 | §5 |
| S5 预测 | 每条在场航迹推到本圈 | 航迹 → (x⁻,P⁻,H,S) | `RR.Trk.predict` L179、`KF` L220–249 | §6 |
| S6 关联 | 预测与量测配对（波门+贪心） | 预测+量测 → 配对 | `RR.Chain.step` L245–264、`d2_of` L206 | §7 |
| S7 更新 | EKF 更新（Joseph 形式） | 配对 → 新状态 | `RR.Trk.correct` L191、`KF.update` L258 | §8 |
| S8 航迹管理 | 确认/删除/起始/去重 | 状态机 | `RR.Chain.step` L268–330 | §9 |
| S9 输出 | 航迹表、日志、评估 | 状态 → 行/指标 | `RR.Chain.step` L332–350、`AP.run` L533–583 | §10 |

**一圈的体感**（实测）：大船 A（180 m，3 km）占 13 片、片段跨度约 250 m；快艇 D 通常 1 片；k=146 快艇穿过原点那圈有 351 片（极径趋 0 使方位量化爆炸）；k=30 那圈 7 片切出 7 簇 → 融合成 5 条量测。

---

## 1. 符号与常量总表

| 符号 | 含义 | 取值 | 位置 |
|---|---|---|---|
| `dt` | 一圈时间 | 2.5 s | `AP` L37 |
| `N_FRAME` | 圈数 | 240 | `AP` L38 |
| `AZ_STEP` | 方位步进 | 1.0° | `AP` L48 |
| `σ_R` | 单束测距标准差 | 6.326 m | `KF` L27 |
| `σ_θ` | 单束测角标准差 | 0.996° | `KF` 同上 |
| `θ_w`（`ACC_STD_CV`） | CV 模型加速度白噪声 | 0.158 m/s² | `KF` 同上 |
| `σ_j`（`jerk_std`） | CA 模型 jerk 白噪声 | 0.002 m/s³ | `KF` 同上 |
| `KN` | 节 ↔ m/s | 0.514444 | `AP` L36 |
| `EPS1` | 一次凝聚 eps 下限 = 3σ_R | 18.98 m | `AP` L53 |
| `GAP0` | 相邻切片合并阈值下限 | 120 m | `AP` L55 |
| `MERGE_K` | 距离自适应合并系数 | 4.0 | `AP` L51 |
| `R_SEP` | 同方位两船最小可分径向距离 | 80 m | `AP` L50 |
| `SPAN_MAX` | 单船几何跨度上限 | 360 m | `AP` L56 |
| `L_HULL_MAX` | 单船最大尺度 | 300 m | `AP` L57 |
| `HULL_WIN` | 波门内多簇合成粗筛窗 | 420 m | `AP` L54 |
| `GATE_MAIN / GATE_TENT` | 关联波门 d²（确认 / 临时） | 9 / 16 | `AP` L58 |
| `M_HIT / N_SCAN` | 起批命中数 / 窗口 | 3 / 4 | `AP` L59 |
| `L_COAST`（`coast`） | 确认航迹外推圈数 | 4 | `AP` L60 |
| `MERGE_DIST / MERGE_CNT` | 重复航迹合并 | 120 m / 3 圈 | `AP` L61 |
| `CAP_BIRTH` | 单帧最多起批 | 4 | `AP` L62 |
| `P_pos / P_vel / P_acc` | 初始化位置/速度/加速度方差 | 300 / 60 / 0.05 | `KF` L270、`RR` L167 |

---

## 2. S1 一次凝聚（点迹编组）

### 2.1 这一步干什么

同一块船体在相邻方位格各留一个回波，这是**采样造成的重复**，不是两个目标。先按"物理上够近"连成一簇。

### 2.2 步骤

1. 全部切片由极坐标转直角坐标 `(x, y)`；
2. 每个切片按自身距离算一个邻域 `eps_i`；
3. 从任一点出发做队列式区域生长：邻点入队，邻点再找它自己的邻点；
4. 一次生长结束后簇号 +1，继续下一个未标注点。

### 2.3 公式

**自适应邻域** —— `eps_of()` L65

$$
\varepsilon_i=\max\bigl(3\sigma_R,\;1.3\,R_i\,\Delta\theta\bigr),\qquad \Delta\theta = 1° = 0.01745\ \text{rad}
$$

3σ_R 是噪声下限；`1.3 R Δθ` 是"相邻两格的固有径向间距"。取 1.3 倍是因为两格实际间距是弦长 `2R sin(Δθ/2)`，略大于弧长 `RΔθ`，按弧长取会让刚好差一格的切片联不上。

**邻接定义** —— `cluster_first()` L147

$$
q\in\mathcal N(p)\ \Longleftrightarrow\ \lVert \mathbf p_q-\mathbf p_p\rVert\le \max(\varepsilon_p,\varepsilon_q)
$$

取 `max` 而不是 `eps_p`：否则远点认近点为邻居、近点不认远点，邻接关系不对称。

### 2.4 代码

```python
# AP L65-71
def eps_of(r):
    return max(EPS1, 1.3 * r * math.radians(AZ_STEP))

# AP L154-171
xy  = np.array([polar_to_xy(r, t) for r, t, _i, _o in pk])
eps = np.array([eps_of(r) for r, _t, _i, _o in pk])       # 逐点 eps
labels = -np.ones(n, dtype=int); cid = 0
for i in range(n):
    if labels[i] != -1: continue
    labels[i] = cid                                       # 起一个新簇
    queue = [j for j in range(n) if j != i and np.hypot(*(xy[j]-xy[i])) <= max(eps[i], eps[j])]
    while queue:                                          # 区域生长
        j = queue.pop()
        if labels[j] != -1: continue
        labels[j] = cid
        queue += [m for m in range(n)
                  if labels[m] == -1 and np.hypot(*(xy[m]-xy[j])) <= max(eps[m], eps[j])]
    cid += 1
```

### 2.5 数值校验

| r | 1.3 r Δθ | 实际 eps |
|---|---|---|
| 500 m | 11.3 m | 18.98 m（下限接管） |
| 2000 m | 45.4 m | 45.4 m |
| 5000 m | 113.5 m | 113.5 m |

复杂度 `O(n²)`：一圈 351 片时约 12 万次距离运算，2.5 s 一圈完全够用。

### 2.6 坑

- **这个实现没有 MinPts，等于单链聚类（single-linkage），不是标准 DBSCAN。** 理由：一条船只有 2~3 片，要求"核心点邻域内有 4 个点"会把所有船判成噪声。抗噪靠后面的 S2 尺度判据和 S8 的 M/N 确认兜。
- eps 若改成 `4RΔθ`（5 km 时 349 m），两条相距 300 m 的船会被连成一簇 —— `sweep_case_B`（同方位 150 m 双船）就是这么暴露的。
- 簇只保证"连得上"，不管"是不是同一条船"，这一判断交给 S2。

---

## 3. S2 二次凝聚（同船的多簇合并）

### 3.1 这一步干什么

S1 只能连相邻格。一条 180 m 的船在 3 km 处占 2~3 格，噪声大时船首段与船尾段会断开成两簇。这里把"同一个目标的多簇"并回一条。

### 3.2 步骤

1. 对每一对簇算三项：最近点距离 `d_min`、方位区间重叠量 `ov_θ`、径向断开量 `gap_r`；
2. 判据②命中则**拒绝合并**（两条船的证据）；
3. 判据①③都通过才合并；
4. 合并后重新扫描（`while changed`），因为一次合并可能让新簇满足更多合并。

### 3.3 公式

`merge_hull()` L187，三条判据**同时成立**才并：

**(1) 最近点距离**

$$
d_{\min}=\min_{p\in A,\,q\in B}\lVert p-q\rVert\;\le\;\max\bigl(GAP_0,\;4\bar R\,\Delta\theta\bigr)
$$

`R̄` 为两簇质心斜距的均值（L209）。

**(2) 同方位两船判据**（命中则**不并**，L217）

$$
\operatorname{ov}_\theta=\min(\theta_{A,\max},\theta_{B,\max})-\max(\theta_{A,\min},\theta_{B,\min})\ge -2°,
\quad
\text{gap}_r=\max(r_{A,\min},r_{B,\min})-\min(r_{A,\max},r_{B,\max})\ge R_{SEP}
$$

物理依据：**一个方位只能切船体一次**。两簇在方位上重叠、径向却断开 ≥80 m，只可能是一前一后两条船。

**(3) 单船尺度上限**（L222）

$$
\text{span}=\max_{p,q\in A\cup B}\lVert p-q\rVert\le SPAN_{MAX}=360\ \text{m}
$$

### 3.4 代码

```python
# AP L205-227
pa = np.array([xy[m] for m in a["idx"]]); pb = np.array([xy[m] for m in b["idx"]])
ca, cb = pa.mean(0), pb.mean(0)
dmin = float(np.min(np.linalg.norm(pa[:,None,:] - pb[None,:,:], axis=2)))   # 最近点
rmean = 0.5 * (np.linalg.norm(ca) + np.linalg.norm(cb))
if dmin > max(GAP0, MERGE_K * rmean * math.radians(AZ_STEP)): continue      # ①
ra0, ra1, ta0, ta1 = _ivals(a, pk)        # 两簇的径向与方位区间
rb0, rb1, tb0, tb1 = _ivals(b, pk)
ov_th = min(ta1, tb1) - max(ta0, tb0)
gap_r = max(ra0, rb0) - min(ra1, rb1)
if ov_th >= -2.0 and gap_r >= R_SEP: continue                              # ② 两条船
allp = np.vstack([pa, pb])
span = float(np.max(np.linalg.norm(allp[:,None,:] - allp[None,:,:], axis=2)))
if span > SPAN_MAX: continue                                               # ③ 太大
cl[i] = {"idx": a["idx"] + b["idx"], "xy": xy, "pk": a["pk"]}; cl.pop(j)
```

### 3.5 数值校验

| R̄ | 4R̄Δθ | 实际用的门限 |
|---|---|---|
| 1500 m | 104.7 m | 120 m（GAP0 接管） |
| 5000 m | 349 m | 349 m |

远距门限很宽，真正拦住误并的是判据②③。

### 3.6 坑

- **用"最近点"而不是"质心距离"**：船体被切两段时质心会飘（大船 A 两侧片各偏 80 m），最近点才是相邻切片的真实间距。这是踩过坑改的。
- 方位容差 `-2°` 是给方位噪声留的余量；调大到 `+2°` 会把"一前一后两条船"当成方位不重叠，误并率立刻上去。
- `SPAN_MAX=360` 与 `L_HULL_MAX=300` 是两个用途：前者限"合并后的几何跨度"，后者是"单船最大尺度"的先验。改一个要同步另一个，否则出现"能合但不该合"。

## 4. S3 簇内融合（多片 → 一条带方差的量测）

### 4.1 这一步干什么

一簇里 N 片，按每片量测方差加权求一个等效中心，并给出等效方差。**船体占多大是"尺度"，不是"噪声"，两者必须分开输出。**

### 4.2 步骤

1. 每片 `(r, θ)` 转 `(x, y)`，并把极坐标方差投影成 `σx²、σy²`；
2. 权重 `w_i = 1/(σx²+σy²)`；
3. 边缘切片（段宽不到最宽段一半）不参与定心；
4. 加权求中心 `(x̄, ȳ)`，再转回极坐标 `(R, θ)`；
5. 另算三个尺度量 `L_rad`、`Δθ_cover`、`spread`（**不并进方差**）；
6. 算等效方差 `var_r, var_th`，交给卡尔曼当这一圈的 `R`。

### 4.3 公式

**坐标与方差投影**（L249–253）

$$
x_i=R_i\cos\theta_i,\qquad y_i=R_i\sin\theta_i
$$

$$
\sigma_{xi}^2=\sigma_R^2\cos^2\theta_i+(R_i\sigma_\theta)^2\sin^2\theta_i,\qquad
\sigma_{yi}^2=\sigma_R^2\sin^2\theta_i+(R_i\sigma_\theta)^2\cos^2\theta_i
$$

即"测距误差沿视线、测角误差垂直视线"两个正交方向，投影到 x/y 后相加。

**权重**（只用随机噪声，不含簇内散布，L255）

$$
w_i=\frac{1}{\sigma_{xi}^2+\sigma_{yi}^2}
$$

**边缘切片剔除**（L256–264）

$$
\text{keep}_i=\begin{cases}1,& w_i\ge 0.5\max_j w_j\\0,&\text{otherwise}\end{cases}
$$

（若全部被剔，退回全保留，避免把自己剔空。）

**加权中心**（L265–266）

$$
\bar x=\frac{\sum_i w_i\,\text{keep}_i\,x_i}{\sum_i w_i\,\text{keep}_i},\qquad
\bar y=\frac{\sum_i w_i\,\text{keep}_i\,y_i}{\sum_i w_i\,\text{keep}_i}
$$

**尺度量（只输出，绝不并进 `var`）**

$$
L_{rad}=\max_i\bigl(r_i+\tfrac{w_i}{2}\bigr)-\min_i\bigl(r_i-\tfrac{w_i}{2}\bigr),\qquad
\Delta\theta_{cover}=\theta_{\max}-\theta_{\min}
$$

$$
\text{spread}=\frac{\sum_i w_i\bigl((x_i-\bar x)^2+(y_i-\bar y)^2\bigr)}{\sum_i w_i}
$$

**等效方差**

$$
\sigma_{R,eq}^2=\frac{\sigma_R^2}{n}+\bigl(0.1\,\Delta r_{span}\bigr)^2,\qquad
\sigma_{\theta,eq}^2=\frac{\sigma_\theta^2}{n}+\Bigl(\frac{0.1\,\Delta r_{span}}{\bar R}\Bigr)^2
$$

`Δr_span = max r_i - min r_i`（各片中心跨度），注意不是 `L_rad`（后者含段宽，是船体尺寸）。

### 4.4 代码

```python
# AP L249-282
for i in idx:
    r, th = pk[i][0], pk[i][1]
    w = float(pk[i][3]) if len(pk[i]) > 3 and pk[i][3] else 0.0    # 本束段宽
    x, y = polar_to_xy(r, th); tr = math.radians(th)
    sr2 = (SIGMA_R*math.cos(tr))**2 + (r*math.radians(SIGMA_THETA)*math.sin(tr))**2
    st2 = (SIGMA_R*math.sin(tr))**2 + (r*math.radians(SIGMA_THETA)*math.cos(tr))**2
    rows.append((x, y, sr2+st2, i))

arr = np.array([(a,b,c) for a,b,c,_ in rows])
w = 1.0 / arr[:, 2]

seg_w = np.array([p[1] for p in seg])                 # 段宽
keep = np.ones(len(idx), dtype=bool)
if seg_w.max() > 0:
    keep = seg_w >= 0.5 * seg_w.max()                  # 边缘切片剔除
    if keep.sum() == 0: keep[:] = True
wk = w * keep
x = float((wk*arr[:,0]).sum() / wk.sum())             # 加权中心
y = float((wk*arr[:,1]).sum() / wk.sum())
spread = float((((arr[:,0]-x)**2 + (arr[:,1]-y)**2) * w).sum() / w.sum())

var_r  = SIGMA_R**2 / n + (0.10 * span_cent)**2       # 等效方差
var_th = math.radians(SIGMA_THETA)**2 / n + (0.10 * span_cent / max(r,1.0))**2
```

### 4.5 数值校验（手算可对账）

大船 A 3 片、片间中心跨度 `Δr_span ≈ 250 m`：

$$
\sigma_{R,eq}^2=\frac{6.326^2}{3}+(0.1\times250)^2=13.3+625=638.3\ \Rightarrow\ \sigma_R\approx25.3\ \text{m}
$$

若某圈只 2 片、跨度 100 m：`σ² = 40/2 + 100 = 120` → `σ_R ≈ 11 m`。**同样一条船，方差在 11~25 m 之间跳**，卡尔曼每一圈的"信任度"随之变化。

### 4.6 坑（本节是全篇最重要的坑）

- **尺度不能进方差。** 若把 250 m 跨度当噪声，S 会变成几百米，波门（`d²≤9`）宽度撑到 ±600 m，两条相距 150 m 的船立刻串批。
- **`var` 里没有系统偏置。** 船首/船尾切片会让中心整体偏离船心，这个偏置是确定性的、不随圈次抵消。实测大船 A 单圈偏差可达 132~135 m（k=165/191/196），而 `var` 只报 25 m —— 于是卡尔曼每一圈都"很自信地把错误值当准的"，图上表现为**台阶**。
- 边缘剔除的阈值是"最宽段一半"，若整簇都是短段（小船）会走 `keep[:] = True` 分支，此时等于全保留。
- 权重里的 `var_th·R²` 换算：`var_th` 单位是 rad²，必须乘 R² 才能与 `var_r`（m²）同量纲相加。

---

## 5. S4 碎片归并 + 波门内多簇合成

### 5.1 这一步干什么

S3 之后仍可能剩两片同船量测（被噪声切开的），用很窄的条件再并一次；到了关联阶段，同一条船的多个簇要一起参与同一次更新。

### 5.2 步骤

1. `polish`：两两比较，方位差 ≤3.5° 且径向差 ≤70 m 就合，按片数加权；
2. 合并后循环重扫（`while changed`）；
3. 关联时把"同一条船的其它簇"一并纳入本次更新（`combine_fused`）。

### 5.3 公式

`polish()` L288：

$$
\bigl|\operatorname{wrap}_{180}(\theta_A-\theta_B)\bigr|\le 3.5°\ \ \text{且}\ \ |R_A-R_B|\le 70\ \text{m}\ \Rightarrow\ \text{合并}
$$

$$
\bar x=\frac{n_Ax_A+n_Bx_B}{n_A+n_B},\qquad \bar y=\frac{n_Ay_A+n_By_B}{n_A+n_B}
$$

`combine_fused()` L329：

$$
w_k=\frac{1}{\text{var}_{r,k}+\text{var}_{\theta,k}R_k^2},\qquad
\bar{\mathbf z}=\frac{\sum_k w_k\mathbf z_k}{\sum_k w_k},\qquad
\text{var}_r=\frac{\sigma_R^2}{\sum_k n_k}
$$

### 5.4 代码

```python
# AP L302（判据）
dth = abs((a["th"] - b["th"] + 180) % 360 - 180)
if dth > 3.5 or abs(a["R"] - b["R"]) > 70.0: continue

# AP L333（波门内合成权重）
w = np.array([1.0/(f["var_r"] + f["var_th"]*max(f["R"],1.0)**2) for f in fl])
```

### 5.5 为什么判据这么窄

同一艘船断开的两片一定满足"方位差 <3.5°、径向差 <70 m"；反过来，前后相距 100 m 以上的两条船径向就差在那，绝不会被误并。这是"宁窄勿宽"的一步。

### 5.6 坑

- `polish` 的合并顺序会影响结果（先合谁后合谁），代码用固定顺序两两扫，结果可复现；若改成随机顺序，同一份数据两次跑出的量测数可能不同。
- `combine_fused` 只在"多簇落在同一波门"时触发，统计里记为 `n_multi`；这一项长期为 0 说明 S2/S3 已经把同船合并干净了。

---

## 6. S5 预测（EKF 预测步）

### 6.1 这一步干什么

每条未删航迹把状态推到本圈，同时算好量测雅可比 H 和量测预测协方差 S，供下一步打波门。**预测不写入 `hist`**，只有 `advance`（S8b 外推）才写。

### 6.2 步骤

1. `x⁻ = F x`，`P⁻ = F P Fᵀ + Q`；
2. 在 `x⁻` 处线性化得 H（不是在上一点）；
3. `S = H P⁻ Hᵀ + R`；
4. 打包 `(x⁻, P⁻, H, S)` 返回给关联。

### 6.3 公式

$$
F=\begin{bmatrix}1&0&dt&0\\0&1&0&dt\\0&0&1&0\\0&0&0&1\end{bmatrix},\qquad
Q=\theta_w^2\begin{bmatrix}\frac{dt^4}{4}&0&\frac{dt^3}{2}&0\\0&\frac{dt^4}{4}&0&\frac{dt^3}{2}\\\frac{dt^3}{2}&0&dt^2&0\\0&\frac{dt^3}{2}&0&dt^2\end{bmatrix}
$$

$$
h(\mathbf x)=\begin{bmatrix}\sqrt{x^2+y^2}\\\operatorname{atan2}(y,x)\end{bmatrix},\qquad
H=\begin{bmatrix}\frac{x}{r}&\frac{y}{r}&0&0\\[3pt]-\frac{y}{r^2}&\frac{x}{r^2}&0&0\end{bmatrix}
$$

**CA 模型（生产默认）**：状态 `[x,y,vx,vy,ax,ay]`，

$$
F=\begin{bmatrix}1&0&dt&0&\frac{dt^2}{2}&0\\0&1&0&dt&0&\frac{dt^2}{2}\\0&0&1&0&dt&0\\0&0&0&1&0&dt\\0&0&0&0&1&0\\0&0&0&0&0&1\end{bmatrix},\qquad
Q_{1d}=\sigma_j^2\begin{bmatrix}\frac{dt^5}{20}&\frac{dt^4}{8}&\frac{dt^3}{6}\\\frac{dt^4}{8}&\frac{dt^3}{3}&\frac{dt^2}{2}\\\frac{dt^3}{6}&\frac{dt^2}{2}&dt\end{bmatrix}
$$

`Q_1d` 按 `[x,vx,ax]`、`[y,vy,ay]` 两块对角装入 6×6。

### 6.4 代码

```python
# RR L179-185
def predict(self):
    xp = kf.F @ kf.x
    Pp = kf.F @ kf.P @ kf.F.T + kf.Q
    H  = kf.H_jacobian(xp)          # 在预测点线性化
    S  = H @ Pp @ H.T + kf.R
    return xp, S

# KF L220-231（CV）
self.F = np.array([[1,0,dt,0],[0,1,0,dt],[0,0,1,0],[0,0,0,1]], float)
self.Q = theta_w**2 * np.array([[dt**4/4,0,dt**3/2,0],
                               [0,dt**4/4,0,dt**3/2],
                               [dt**3/2,0,dt**2,0],
                               [0,dt**3/2,0,dt**2]])
self.R = np.diag([R_std**2, np.deg2rad(theta_std_deg)**2])
```

### 6.5 数值校验

`θ_w=0.158, dt=2.5`：

- `Q_pos = 0.158² × 2.5⁴/4 = 0.244 m²` → σ ≈ 0.49 m/圈
- `Q_vel = 0.158² × 2.5² = 0.156 (m/s)²` → σ ≈ 0.40 m/s/圈

即"一圈允许位置漂 0.5 m、速度漂 0.4 m/s"，物理上就是一条 10 kn 船在一圈内不可能急转。

CA 模型 `σ_j=0.002`：每圈位置噪声约 4 mm，位置项极"硬"，只给曲线机动留余地 —— 这正是生产链路敢用 CA 的原因。

### 6.6 坑

- `Q` 太小 → 航迹滞后（跟不上真值）；`Q` 太大 → 抖动。两个症状方向相反，用五个目标的 RMS 当判据调。
- `H` 必须在 `x⁻` 上算。用上一圈 `x` 算 H，会把波门方向偏一点，远距离（r 大，`-y/r²` 很小）时误差更明显。

---

## 7. S6 关联（马氏距离波门 + 贪心）

### 7.1 这一步干什么

把"每条的预测"与"这一圈的量测"配对：先算代价（马氏距离平方），门外置 ∞ 不参与竞争，再从最小的开始一对对拿走。

### 7.2 步骤

1. 取 `live`（未删航迹）与 `fused`（本圈量测）；
2. 每条航迹按状态选波门（临时 16 / 确认 9）；
3. 逐对算 `d²`，`d² ≤ gate` 才写进代价矩阵；
4. 循环 `argmin`，取到配对后把该行该列置 ∞，直到无有限值；
5. 输出 `pairs`、`used_t`、`used_c`。

### 7.3 公式

**残差（极坐标）**

$$
\boldsymbol\nu=\begin{bmatrix}R-\lVert\mathbf x^-\rVert\\[2pt]\operatorname{wrap}_\pi\bigl(\theta_{meas}-\operatorname{atan2}(y^-,x^-)\bigr)\end{bmatrix}
$$

**马氏距离与波门**

$$
d^2=\boldsymbol\nu^\top S^{-1}\boldsymbol\nu,\qquad
\text{gate}=\begin{cases}16,&\text{tentative}\\9,&\text{confirmed}\end{cases}
$$

**代价矩阵**

$$
C_{ij}=\begin{cases}d^2_{ij},&d^2_{ij}\le\text{gate}\\ \infty,&\text{otherwise}\end{cases}
$$

门限来历：正确关联时 `d²` 近似 2 自由度 χ²，`P(χ²₂≤9)≈98.9%`，`P(χ²₂≤16)≈99.97%`。9 是主航迹的 98.9% 概率门，16 是给新航迹的宽门（它的 P 还大）。

### 7.4 代码

```python
# RR L206-212
def d2_of(xp, S, f):
    r  = math.hypot(float(xp[0]), float(xp[1]))
    th = math.atan2(float(xp[1]), float(xp[0]))
    nu = np.array([f["R"] - r, RAD(f["th"]) - th])
    nu[1] = (nu[1] + np.pi) % (2*np.pi) - np.pi      # 角度环绕
    return float(nu @ np.linalg.solve(S, nu))         # 用 solve，不解逆

# RR L246-264（波门 + 贪心）
for i, t in enumerate(live):
    gate = self.gate_tent if t.status == "tentative" else self.gate_main
    xp, S = pred[t.id]
    for j, f in enumerate(meas):
        d2 = d2_of(xp, S, f)
        if d2 <= gate: cost[i, j] = d2
while C.size and len(pairs) < min(C.shape):
    flat = int(np.argmin(C))
    if not np.isfinite(C.flat[flat]): break
    i, j = divmod(flat, C.shape[1])
    pairs.append((i, j)); used_c.add(j)
    C[i, :] = np.inf; C[:, j] = np.inf                # 保证一对一
```

### 7.5 数值校验

`σ_R = 25 m` 时 `d² ≤ 9` 等价于 `|ΔR| ≤ 3σ_R ≈ ±75 m`。大船 A 船长 180 m，其量测方差 25 m，门宽与船长同量级 —— 说明**门必须靠 S 里的协方差自适应，不能写死成米数**。

### 7.6 贪心 vs 匈牙利

贪心不是全局最优（会出现"次优配对锁死最优配对"），但点数少（5~10）、门限紧，实测 **关联正确率 99.2%、串批 0**。要更稳可直接换 `scipy.optimize.linear_sum_assignment(-cost)`，代价 O(n³)。

### 7.7 坑

- 角度环绕不做，±180° 附近会算出 6.28 rad 的假残差，`d²` 爆炸，航迹在正北方向"丢失"。
- `S` 求逆用 `np.linalg.inv` 在接近奇异时会产生巨大误差；用 `solve` 解 `S⁻¹ν` 更稳。

---

## 8. S7 更新（EKF 更新步 + Joseph 形式）

### 8.1 这一步干什么

用匹配上的量测修正状态；协方差用 Joseph 形式，保证 240 圈长跑后仍对称正定。

### 8.2 步骤

1. 用本圈融合给的方差覆盖 `R`；
2. 预测（若尚未做）→ 新息（角度环绕）→ `S` → `K`；
3. `x = x⁻ + Kν`；
4. Joseph 形式更新 `P`，再强制对称；
5. `hits += 1`、`miss = 0`、`hist` 追加本圈位置。

### 8.3 公式

$$
S=HP^-H^\top+R,\qquad K=P^-H^\top S^{-1},\qquad \mathbf x=\mathbf x^-+K\boldsymbol\nu
$$

$$
P=(I-KH)P^-(I-KH)^\top+KRK^\top\quad\text{（Joseph，保正定）}
$$

$$
R=\operatorname{diag}(\text{var}_r,\ \text{var}_\theta)\quad\text{（每圈由 S3 覆盖，不是常数）}
$$

### 8.4 代码

```python
# RR L191-195
def correct(self, f):
    self.kf.R = np.diag([max(f["var_r"],1e-6), max(f["var_th"],1e-12)])
    self.kf.update(f["R"], f["th"])
    self.last_n  = f["n"]
    self.az_m, self.r_m = f["th"], f["R"]    # 本圈用于更新的原始极坐标

# KF L258-304（核心）
x_pred = self.F @ self.x
P_pred = self.F @ self.P @ self.F.T + self.Q
H = self.H_jacobian(x_pred); z_pred = self.h(x_pred)
y = z - z_pred
y[1] = (y[1] + np.pi) % (2*np.pi) - np.pi
S = H @ P_pred @ H.T + self.R
K = np.linalg.solve(S, H @ P_pred).T
x_est = x_pred + K @ y
A = self.I - K @ H
p_est = A @ P_pred @ A.T + K @ self.R @ K.T
p_est = (p_est + p_est.T) * 0.5
self.x, self.P = x_est, p_est
```

### 8.5 为什么是 Joseph

教科书写 `P=(I-KH)P⁻`，浮点累积误差会让 P 逐渐失去对称性，几千次后滤波发散。Joseph 多两次矩阵乘，换来永远正定。240 圈 × 5 条 = 1200 次更新，必须用 Joseph。

### 8.6 融合与滤波的接口（关键）

**S3 给的 `var_r/var_th` 直接变成这一圈的 `R`。** 大船 A 3 片时 `σ_R/√3` 使 `var_r` 变小 → 更新更"硬"；只有 1 片时 `var_r` 大 → 更新更"软"。这一步是整条链路"自适应"的真正来源，也是台阶问题的放大器（见 §4.6）。

### 8.7 坑

- `R` 忘记覆盖 → 用初始 `R_std` 常数，远距量测会被过度信任。
- `var_th` 下限 `1e-12` 是防 0；若某圈 `n` 很大导致 `var_th` 极小，`S` 会接近奇异，`solve` 报错或给出巨值。

---

## 9. S8 航迹管理（状态机）

### 9.1 这一步干什么

决定每条航迹"活着还是死掉"：新航迹够不够格确认、确认航迹漏检后能撑几圈、没配上的量测要不要起新批、重复的航迹删哪条。

### 9.2 步骤（顺序固定，不能乱）

1. **S8a 已配对的**：更新 → `hits+1`、`miss=0` → 临时航迹判确认（M/N=3/4，且 100 m 内无其他确认航迹）→ 超窗删除 → `coasting` 复活；
2. **S8b 没配对的**：`advance` 外推 → `miss+1` → 临时漏 1 圈删 → 确认漏 `coast` 圈删 → 中间转 `coasting`；
3. **S8c 起始**：未关联量测先做 150 m 查重 → 与上圈 `cand` 120 m 对上则建批 → 否则记候选 → 候选只留最近一圈；
4. **S8d 去重**：两条确认航迹 <120 m 连续 3 圈 → 删后起那条。

### 9.3 状态转移表

| 当前 | 条件 | 下一状态 |
|---|---|---|
| tentative | `hits ≥ 3` 且 `(k-k0+1) ≤ 4`，且 100 m 内无其他确认航迹 | confirmed（记 `conv_k`） |
| tentative | 起批查重命中 / `(k-k0+1) ≥ 4` / 漏 1 圈 | deleted |
| confirmed | 本圈未关联，`miss < 4` | coasting（仍输出外推位置） |
| coasting | 本圈关联上 | confirmed |
| confirmed | `miss ≥ 4` | deleted |
| confirmed ×2 | 连续 3 圈距离 < 120 m | 删除后起的一条 |

### 9.4 公式

**M/N 起批判定**

$$
\text{confirm}\iff hits\ge M_{HIT}=3\ \wedge\ (k-k_0+1)\le N_{SCAN}=4
$$

$$
\text{kill}_{tent}\iff (k-k_0+1)\ge N_{SCAN}\ \vee\ miss\ge1
$$

**外推**（只推状态，不推量测）

$$
\mathbf x\leftarrow F\mathbf x,\qquad P\leftarrow FPF^\top+Q
$$

**两级起始**

$$
\lVert\mathbf z_k-\mathbf z_{k}^{\text{cand}}\rVert<120\ \text{m}\ \Rightarrow\ \text{起临时航迹};\qquad
\exists t:\ \lVert\mathbf z_k-\mathbf x_t\rVert<150\ \text{m}\ \Rightarrow\ \text{不起批}
$$

**重复合并**

$$
\lVert\mathbf x_a-\mathbf x_b\rVert<120\ \text{m},\ \text{连续 }3\text{ 圈}\ \Rightarrow\ \text{删 }b
$$

**航速 / 航向输出**

$$
V=\frac{\sqrt{v_x^2+v_y^2}}{KN}\ [\text{kn}],\qquad
COG=\operatorname{wrap}_{360}\Bigl(\frac{180}{\pi}\operatorname{atan2}(v_x,v_y)\Bigr)
$$

### 9.5 代码

```python
# RR L268-284  S8a
t.correct(f); t.hits += 1; t.miss = 0
if t.status == "tentative":
    if t.hits >= 3 and (k - t.k0 + 1) <= 4:                       # M/N = 3/4
        dup = any(math.hypot(t.pos[0]-o.pos[0], t.pos[1]-o.pos[1]) < 100.0
                  for o in tracks if o.status == "confirmed" and o.id != t.id)
        t.status = "deleted" if dup else "confirmed"              # 一船不多批
    elif (k - t.k0 + 1) >= 4:
        t.status = "deleted"
elif t.status == "coasting":
    t.status = "confirmed"                                        # 复活

# RR L286-297  S8b
t.advance(); t.miss += 1
if   t.status == "tentative" and t.miss >= 1:            t.status = "deleted"
elif t.status == "confirmed" and t.miss >= args.coast:   t.status = "deleted"
elif t.status == "confirmed":                            t.status = "coasting"

# RR L299-316  S8c
if any(math.hypot(f["x"]-t.pos[0], f["y"]-t.pos[1]) < 150.0
       for t in tracks if t.status != "deleted"): continue
hit = next((c for c in cand if c[0] == k-1
            and math.hypot(f["x"]-c[1], f["y"]-c[2]) < 120.0), None)
if hit: cand.remove(hit); tracks.append(Trk(...)); n_birth += 1
else:   cand.append((k, f["x"], f["y"]))

# RR L318-330  S8d
if math.hypot(a.pos[0]-b.pos[0], a.pos[1]-b.pos[1]) < 120.0:
    b.near_cnt += 1
    if b.near_cnt >= 3: b.status = "deleted"
else:
    b.near_cnt = 0
```

### 9.6 状态机图

```
tentative ──hits≥3 且 ≤4圈──► confirmed ──miss=1..3──► coasting ──关联上──► confirmed
   │                             │                        │
   └── miss≥1 或 4圈不足3次 ──► deleted ◄── miss≥4 ───────┘
confirmed ── 与另一条 confirmed <120m 连续 3 圈 ──► deleted
```

### 9.7 参数为什么是这些数（全篇最该记的一段）

| 参数 | 值 | 物理含义 | 调大会怎样 | 调小会怎样 |
|---|---|---|---|---|
| M/N | 3/4 | 4 圈内命中 3 次才确认 = 10 s | 确认慢、虚警少 | 虚警多、确认快 |
| 临时漏检 | 1 圈即删 | 新航迹没资格外推 | 临时航迹活得久、虚警多 | 起批成功率下降 |
| coast | 4 圈 | 确认航迹可盲推 10 s | 目标消失后"幽灵航迹"久 | 遮挡/漏检就断批 |
| 起始查重 | 150 m | 同一船不许起第二条 | 可能漏起真新目标 | ID 重复、一船多批 |
| 两级起始 | 120 m | 上圈候选与本圈量测的距离 | 起批松、虚警多 | 快艇等高速目标起不来 |
| 重复合并 | 120 m / 3 圈 | 两条确认航迹持续挨着 | 真并行船被误合 | 重复航迹长期共存 |

### 9.8 坑

- **顺序不能反。** 先起批再删重 → 新 ID 先建再删，航迹表里出现"闪烁 ID"；先删重再起批 → 需要删的还没确认，删不掉。
- `near_cnt` 一旦离开就清零，防"长期忽近忽远"累积误杀。
- `coasting` 期间仍然写 `hist`（图上的蓝点继续往前），所以看图时"coasting 段的蓝点"没有量测支撑，别误判成算法在测。

---

## 10. S9 输出、评估与五条基线

### 10.1 输出三件事

1. **航迹表**（每圈每航迹一行）：

```python
# RR L332-344
rows.append({"k": k, "t": round(k*dt,2), "id": t.id, "status": t.status,
             "x": ..., "y": ..., "vx": ..., "vy": ..., "kn": ..., "cog": ...,
             "R": ..., "az": ..., "az_m": t.az_m, "r_m": t.r_m,
             "n": t.last_n, "miss": t.miss})
```

2. **本圈日志**（`n_plot / n_meas / n_trk / n_conf / n_birth / n_del`）；
3. **对外 API**（`io\kf_api.LiveTracker.frame()` L101）返回 `meas[]` 与 `tracks[]`。

**航向必须用 `atan2(vx, vy)`**：航海习惯 0° 指北、顺时针；写成 `atan2(vy, vx)` 会让所有航向差 90°。

### 10.2 评估指标

```python
# AP L533-560（确认航迹与真值做 250 m 内一对一最近分配）
d = math.hypot(t.pos[0] - truth[k,j,0], t.pos[1] - truth[k,j,1])
if d <= 250.0: C2[i,j] = d
```

| 指标 | 定义 |
|---|---|
| 位置 RMS | `sqrt(mean(d_k²))`，`d_k` 为该圈确认航迹到最近真值距离 |
| 单点误差 RMS | `err_plot`（原始切片）/ `err_fused`（融合后）/ `trk_err_big`（大船航迹） |
| 簇纯度 | `purity = mean(簇内真值 id 唯一 ? 1 : 0)` |
| 关联正确率 | `assoc = 匹配航迹数 / 确认航迹数` |
| 串批（switch） | 同一航迹的真值匹配 id 变化即 +1 |
| 虚假航迹 | `truth_id < 0` 的确认航迹数 |
| 起批耗时 | `conv_k - k0 + 1`（圈） |

### 10.3 五条基线（改动任何一步都拿这五个数回归）

| 目标 | RMS | 最大误差 |
|---|---|---|
| 大船 A | 18.6 m | 59.8 m |
| 货船 B | 14.1 m | 56.8 m |
| 渔船 C | 16.2 m | 42.2 m |
| 快艇 D | 14.7 m | 68.3 m |
| 固定标 E | 29.0 m | 78.7 m |

全链路另有：240 圈 5/5 覆盖、虚假 0、关联 99.2%、串批 0、接口对账 59 圈 0 不一致、航迹表 228 行一致。

---

## 11. 完整单圈伪代码（公式已嵌入）

```python
def one_circle(k, pk, tracks, cand, next_id):
    # ---------- S1~S4 融合 ----------
    cl1, xy = cluster_first(pk)                 # eps = max(3σ_R, 1.3 R Δθ)
    cl2     = merge_hull(cl1, xy, pk)           # dmin / 同方位-径向断开 / span ≤ 360
    fused   = polish([fuse_cluster(c) for c in cl2])   # var_r = σ_R²/n + (0.1Δr)²

    # ---------- S5 预测 ----------
    live = [t for t in tracks if t.status != "deleted"]
    pred = {t.id: t.predict() for t in live}    # x⁻=Fx, P⁻=FPFᵀ+Q, S=HP⁻Hᵀ+R

    # ---------- S6 关联 ----------
    for i, t in enumerate(live):
        gate = 16 if t.status == "tentative" else 9
        for j, f in enumerate(fused):
            if d2_of(xp, S, f) <= gate: cost[i, j] = d2      # d² = νᵀ S⁻¹ ν
    pairs = greedy_min(cost)                    # argmin → 行列入 ∞

    # ---------- S7 更新 ----------
    for i, j in pairs:
        live[i].correct(fused[j])               # R=diag(var_r,var_θ); Joseph 更新

    # ---------- S8 管理 ----------
    s8a(live, pairs, k)      # hits≥3 且 ≤4圈 → confirmed；否则删
    s8b(live, pairs, k)      # advance; miss≥4 → deleted；中间转 coasting
    s8c(fused, used_c, k)    # 150 m 查重 + 上圈 120 m 两级起始
    s8d(tracks)              # <120 m 连续 3 圈 → 删后起那条

    # ---------- S9 输出 ----------
    write_rows(k); log.append(rec(k))
```

---

## 12. 在线链路：束流怎么变成"一圈"

`radar_feed.RadarFeed.push()` L114、`online_track.SweepTracker.push()` L57。

**时间戳**

$$
t=k\,dt+\frac{az}{360}\,dt
$$

**圈号判定**（三选一，优先级从高到低）：

1. 上游给 `k` → 完全听上游（整圈无回波也不会漏圈）；
2. 不给 → 方位回绕判据 `az < az_prev - 180°` 则 `k += 1`（L134）；
3. 兜底：束数满 `360/AZ_BEAM = 1200` 且方位完全不变时也切圈（L164）。

**整圈一次性到达（2.5 s 批量）**已确认可行：静默圈补空圈、延迟一圈、`dt=2.5` 不需要改。

---

## 13. 生产链路与仿真的公式差异

仿真用"二次聚类（merge_hull）"；生产用"按方位排序后的单链合并（merge_sweep）"，因为真实束流本来就是按方位递增来的。

**四条判据**（`RR.merge_sweep` L132–134）

$$
\Delta az\le az\_tol=3°,\qquad
\text{gap}_r\le\max\bigl(r\_gap_0=120,\ 4R_c\Delta\theta\bigr),\quad R_c=\tfrac12(r_{\min}+r_{\max})
$$

$$
\Delta az<0.5\Delta\theta\ \text{且}\ \text{gap}_r\ge R_{SEP}=80\text{ m}\ \Rightarrow\ \text{两条船（不并）}
$$

$$
\max(r_{\max})-\min(r_{\min})\le span\_max=360\ \text{m}
$$

融合仍调用 `AP.fuse_cluster()`（同一份实现，`RR` L154），公式同 §4；滤波默认 `model="ca"`（`Trk` L159），公式同 §6.3 的 CA 部分。

---

## 14. 变量数据流（读码时对照这张表）

| 变量 | 类型 | 由谁产生 | 被谁消费 |
|---|---|---|---|
| `pk` | list `(r, az, oid, w)` | 上游束/仿真 | `cluster_first` / `merge_sweep` |
| `cl1` / `groups` | list of idx | S1 | S2 |
| `cl2` | list of idx | S2 | S3 |
| `fused` / `meas` | list of dict `(x,y,R,th,n,var_r,var_th,L_rad,dth,spread)` | S3/S4 | S5 的 S、S6 的 d²、S7 的 R |
| `pred` | `{id: (xp, Pp/S, H, S)}` | S5 | S6 |
| `pairs` / `used_c` | list / set | S6 | S7、S8a、S8c |
| `t.kf.x` | `(4,)` 或 `(6,)` | S7 | S9 的 `rows` |
| `t.hist` | list `(k, x, y)` | S7 / S8b | 绘图 |
| `cand` | list `(k, x, y)` | S8c | S8c（只留一圈） |
| `log` / `rows` | dict | S9 | 统计、CSV、图 |

---

## 15. 边界情况手册（真机最容易踩）

| 现象 | 根因 | 处理 |
|---|---|---|
| 快艇 D 第 146 圈 351 片、r 在 −16~21 m | 穿过雷达原点，极径趋 0 使方位量化爆炸 | 非 bug；绘图端 `valid_plot()` 用 `r>200 m` 过滤，算法端靠 S8c 两级起始 |
| 大船 A 航迹出现台阶 | S3 融合中心沿船长有系统偏置，`var` 不含该偏置 | 卡尔曼只压不减；三条改法：船长补偿 / R 随片数自适应 / 沿航向取中位数 |
| 固定标 E 航迹成一坨毛团 | 零速目标反复 coasting→复活，无位移信息 | 属正常输出；E 的 RMS 29 m / 最大 78.7 m 就是这么来的 |
| 一船出两条航迹 | 起始查重太松 / 重复合并未触发 | 查 L303（150 m）、L324（120 m×3） |
| 两条并行船被合成一条 | S2 判据②失效（方位容差太大） | 查 L217 的 `ov_th ≥ -2°` 与 `R_SEP=80` |
| 航迹号来回换 | 起批早于删重 / 分配窗口错 | 固定 S8a→S8b→S8c→S8d 顺序 |

---

## 16. 逐步骤自检：每步该看到什么数

| 工位 | 该看到 | 不对时说明 |
|---|---|---|
| S1 | `len(cl1) ≤ len(pk)`，虚警各自成簇 | 簇数等于切片数 → eps 太小 |
| S2 | 大船 A 3 片 → 1 簇；同方位双船保持 2 簇 | 双船变 1 簇 → 判据②失效 |
| S3 | `n` 与片数一致，`var_r` 在 11~25 m（大船） | `var_r` 上百 → 尺度被并进方差 |
| S4 | `len(fused) ≈ 目标数 + 虚警簇` | `n_multi` 长期 >0 → S2/S3 没合干净 |
| S5 | `S` 对角随距离增大（σ_θ·R 项） | S 与距离无关 → R 没按距离取 |
| S6 | `assoc_ok ≥ 0.99`，`n_multi` 少 | assoc 掉到 0.9 → 波门或 Q 偏 |
| S7 | 新息均值 ≈ 0（`t.kf.rec` 里看） | 新息有偏 → 融合中心有系统偏置（台阶） |
| S8 | 起批 `conv ≈ 3~4` 圈；`n_birth ≤ CAP_BIRTH` | 起批 1 圈就确认 → N_SCAN 错 |
| S9 | 五条 RMS 与 §10.3 基线相差 <5% | 偏差大 → 先回归再改参数 |

---

## 17. 图元素来源对照（哪条线来自哪一步）

| 图上元素 | 来源 | 数据 |
|---|---|---|
| 红圈 | 输入（S1 之前） | `plots[k]` 原始切片 |
| 红叉 | S3/S4 输出 | `detect(k, plots[k])` 的 `x,y` |
| 灰框 / 黑虚线 | 真值（与算法无关） | `truth`、`TARGETS` 的 `L` |
| 蓝点 | S7 输出 | `t.hist` 里 `k` 那一项 |
| 蓝线 | S7 + S8b 输出 | `t.hist` 全序列（含 coasting 外推点） |
| 航迹表（航速/航向） | S9 | `t.kf.x[2:4]` → `kn_cog()` |
| 航迹号 01~05 / 目标名 | S8a + 评估 | `t.id`、`t.truth_id` |

---

## 18. 名词对照：说人话版

| 代码里的名字 | 学术/教材名 | 视觉 MOT 里对应 |
|---|---|---|
| `cluster_first` | 点迹凝聚 / 单链聚类 | 无（检测器已给单框） |
| `merge_hull` / `merge_sweep` | 扩展目标聚类 | 无 |
| `fuse_cluster` | 加权质心 / 最小方差加权（BLUE） | 无 |
| `Trk.predict` | EKF 预测 | Kalman Predict |
| `d2_of` + 贪心 | 最近邻域法（NN/GNN）+ 波门 | IoU + Hungarian |
| `KalmanFilter2D.update` | EKF 更新（Joseph） | KF Update |
| M/N + coast + merge | 航迹质量管理 | `n_init` / `max_age` / 重复剔除 |
| 整条链 | 雷达多目标跟踪（MTT） | SORT 系 TBD 跟踪 |

**汇报时的准确说法**：关联用最近邻域法（马氏波门+贪心）；起始用 M/N 逻辑法（3/4 圈、两点确认）；滤波用极坐标 EKF（CV/CA 双模型）；航迹管理状态机结构参考 SORT；点迹凝聚按方位弧长自适应 eps，二次凝聚按船体尺度判据合并。

---

## 19. 故障 → 症状 → 该看哪一行

| 症状 | 查这里 |
|---|---|
| 一船两条航迹 | L303（150 m 查重）、L324（120 m / 3 圈） |
| 并行船合并 | L217（`ov_th≥-2°`、`R_SEP=80`） |
| 台阶 | L258–266（边缘剔除）、L281（0.10 系数） |
| 航迹滞后 | `KF` L226（Q）、`RR` L192（R 来自 var） |
| 原点附近狂跳 | `valid_plot`（r>200）、L307（两级起始） |
| ID 跳号 | S8 执行顺序 L268→L299→L318 |
| 固定标毛团 | L283（coasting 复活）、L294（miss≥coast 删） |

---

## 20. 自测十问（能答上来就算读懂）

1. `eps_of` 为什么是 1.3 倍而不是 1 倍？（弦长 > 弧长）
2. 一次凝聚为什么没有 MinPts？（切片太稀，MinPts≥4 会把船判成噪声）
3. 二次凝聚为什么用最近点距离？（船体切开时质心会飘）
4. "方位重叠 + 径向断开 → 不并"的物理依据？（一个方位只切船体一次）
5. `var_r` 为什么加 `(0.10*span_cent)²` 而不是 `L_rad`？（尺度不能当噪声）
6. 波门 9 与 16 各对应 χ² 多少概率？（98.9% / 99.97%）
7. 为什么 `K = solve(S, H@P).T`？（不解逆，数值稳）
8. Joseph 形式解决了什么？（长跑中 P 的对称正定性）
9. 为什么 4 圈等于 10 秒？（`dt=2.5 s`）
10. 大船 A 的偏差为什么压不掉？（系统偏置不是零均值噪声）

---

## 21. 一页速查 + 文件索引

**常量速查**：`dt=2.5`｜`σ_R=6.326`｜`σ_θ=0.996°`｜`θ_w=0.158`｜`σ_j=0.002`｜`EPS1=18.98`｜`MERGE_K=4.0`｜`GAP0=120`｜`SPAN_MAX=360`｜`GATE=9/16`｜`M/N=3/4`｜`coast=4`｜`合并=120 m×3`｜`起批查重=150`｜`两级=120`

**文件索引**

| 文件 | 主要算法 |
|---|---|
| `core\arpa_pipeline.py` | 真值/点迹、一次+二次凝聚、簇内融合、polish、关联、航迹管理、评估 |
| `core\kalman_sim_2D.py` | CV / CA 卡尔曼（极坐标 EKF）、参数读取、离线批量滤波 |
| `run\run_real.py` | 生产融合 `merge_sweep`、`Trk`（CA）、`Chain.step`（关联+管理+航迹表） |
| `run\online_track.py` | 束流攒圈、圈界 flush、航迹表写盘 |
| `io\radar_feed.py` | 落盘、圈号推断、时间戳、`calibrate()` |
| `io\frame_stream.py` | 束表 CSV 读写、`BeamSim`、`BeamRecorder` |
| `io\kf_api.py` | 对外 API：`BeamStore.frame()` / `LiveTracker.frame()` |
| `calib\ARPA_RQ_calib.py`、`calib\rq_from_beams.py` | 估 `σ_R / σ_θ / Q` → `tune_result.json` |
| `eval\filter_cv_ca.py` | CV / CA 对比 |
| `verify\verify_kalman.py` | 滤波单元校验 |
| `io\track_api.py` | 对外唯一接口 `TrackAPI.frame(sweep)`：一圈一帧，回可画图的航迹包 |
| `run\plot_targets_api.py` | 仿真走 `TrackAPI` 出 6 张图（不标定，用现有 R/Q） |
| `run\plot_targets_api_calib.py` | 仿真一条龙：造束 → R/Q 标定 → 新进程 → `TrackAPI` → 出图 |

---

## 22. 接口调用：仿真和真实数据走同一条路

### 22.1 一条铁律

**一圈 = 一帧**（2.5 s 扫完 360° 的全部切片，可能含 0~5 个目标）。
显控把这一圈的切片一次性交给 `TrackAPI.frame(sweep)`，拿回一个包，包里全是画图要的东西（切片坐标、融合中心、航迹点、航迹全历史、建议绘图范围）。
仿真与真实数据的差别**只有切片从哪来**：仿真由 `ap.run()` 的仿真器生成，真实由雷达送。接口之后（融合 → 关联 → EKF → 起批/外推/合并）完全同一份 `run_real.Chain`。

```
切片 sweep = [(r, az, w), ...]
      │
      ▼  TrackAPI.frame(sweep)              ← 仿真、真实数据都调这一个
 detect_real（merge_sweep 多段成簇 → fuse_cluster 每船一条量测）
      ▼
 EKF 预测（F·x, F·P·Fᵀ+Q, H_jacobian）→ 波门 d²≤9/16 → 贪心 1 对 1
      ▼
 Joseph 更新（KalmanFilterCA.update）→ 起批 M/N → coasting 外推 → 重复合并
      ▼
 pkt = {plots, meas, tracks[].hist, stats, window}  → 显控画图
```

### 22.2 仿真怎么调（含 R/Q 重新标定）

推荐**分步跑**，每步一条命令、各有明确产物，看清楚了再走下一步（都在 `code\KalmanFilter` 目录下执行）：

**第 1 步 · 造束**

```
python .\run\plot_targets_api_calib.py --step collect
```

预期输出：`72000 束 / 1065 回波，只写盘，没进算法`
产物：`doc\res\sim_data\beams_calib.csv`（60 圈，seed=11）

**第 2 步 · 标定 R/Q**

```
python .\run\plot_targets_api_calib.py --step calibrate
```

预期输出：

```
融合后：σ_R=5.38 m，σ_θ=0.83 deg
CV  acc_std  = 0.1580   NIS=1.08  |rho1|=0.54
CA  jerk_std = 0.0020   NIS=1.03  |rho1|=0.45
已写入 ...\config\tune_result_api.json
```

产物：`code\KalmanFilter\config\tune_result_api.json`（σ_R=5.376 m、σ_θ=0.831°、Q）。
看到中间那几条 `RuntimeWarning: invalid value / Mean of empty slice` 不用管，是 Q 扫描时某组参数下 NIS 全是 inf 的正常噪声。

**第 3 步 · 新进程加载标定结果并跟踪出图**

```
$env:KF_TUNE_JSON = "E:\lqy\project\code\KalmanFilter\config\tune_result_api.json"
python .\run\plot_targets_api_calib.py --step track
```

**必须先设环境变量再起进程**：Q 是在 `import kalman_sim_2D` 时读进常量的，同一个进程里改不生效。
预期输出（关键三行，用来自证“标定生效 + 滤波真在跑”）：

```
R/Q 参数来源：...\config\tune_result_api.json
  sigma_R = 5.3763 m   sigma_theta = 0.8310 deg
        圈 239: 切片  12 → 融合  8 → 航迹  5（确认  5） → EKF 更新  5 次（累计 1168）
        ✓ 每次更新都走 kalman_sim_2D.KalmanFilterCA.update（Joseph 形式）
```

产物：`doc\res\arpa_check\api_sim_calib\fig_targets_zoom.png` + `fig_target_01~05.png`；`doc\res\real_track\api_calib_tracks.csv`（边跑边写）。

**一条龙（确认流程没问题后的快捷方式）**

```
python .\run\plot_targets_api_calib.py
```

内部就是上面三步，只是第 3 步自己 fork 一个带新环境变量的子进程，省去手动设 `KF_TUNE_JSON`。

本次三步实跑（seed=11，60 圈标定）：

| 项 | 值 |
|---|---|
| 标定 σ_R / σ_θ | 5.376 m / 0.831°（原 6.326 / 0.996） |
| 标定 Q | `acc_std=0.158`、`jerk_std=0.002`（扫到贴边界，按代码约定回退经验值） |
| 接口调用次数 | 240 次（一圈一帧，无空转） |
| EKF 更新累计 | 1168 次（每圈 3~5 次，说明 `KalmanFilterCA.update` 真在跑） |
| 航迹 | 5/5 确认，每条 239 点 |
| RMS / 最大 | A 15.1/52.6、B 14.4/55.1、C 13.4/34.4、D 16.4/61.0、E 27.2/103.3（m） |

想标定更多圈：`--step collect --calib-sweeps 120`（第 1 步换圈数即可，后两步不用改）。

### 22.3 真实数据怎么调（显控侧照抄这一段）

**第 1 步：用真机束表标定一次**（换成真实采集的束表即可，其余参数不用动）

```
python .\code\KalmanFilter\calib\rq_from_beams.py --beams 你的束表.csv --json code\KalmanFilter\config\tune_result_real.json
```

**第 2 步：启动显控程序前把环境变量指向这份 json**（Q 只在 import 时读一次，所以必须进程启动前设）

```powershell
$env:KF_TUNE_JSON = "E:\lqy\project\code\KalmanFilter\config\tune_result_real.json"
python 你的显控程序.py
```

**第 3 步：一圈一帧调用**

```python
import sys
sys.path.insert(0, r"E:\lqy\project\code\KalmanFilter\io")
from track_api import TrackAPI

api = TrackAPI(dt=2.5, model="ca",
               tracks_out=r"E:\lqy\project\doc\res\real_track\online_tracks.csv")

for sweep in 雷达读一圈一帧():      # 一圈的全部切片 [(r, az, w), ...]
    pkt = api.frame(sweep)          # 每圈都回，不会 None
    显控.画(pkt)                    # pkt 可直接 json.dumps 走网络
api.close()                         # 收尾，航迹表已边跑边写
```

返回包字段（单位 m / kn / deg）：

| 字段 | 内容 | 显控用途 |
|---|---|---|
| `k, t, dt` | 圈号、时刻 s、周期 s | 时间轴 |
| `plots [{x,y,r,az}]` | 本圈切片 | 红圈；`r<window.min_r`（200 m）是近距杂波，可滤 |
| `meas [{x,y,r,az,n}]` | 本圈融合中心 | 红叉，`n`=该簇用了几片 |
| `tracks [{id,status,x,y,kn,cog,hits,miss,age,hist}]` | 在场航迹 | 航迹点、ARPA 表（航速航向现成） |
| `tracks[].hist [{k,x,y}]` | 该航迹全历史 | 蓝线，不用显控自己攒 |
| `stats {n_plot,n_meas,n_trk,n_conf}` | 本圈计数 | 状态栏 |
| `window {xmin,xmax,ymin,ymax,min_r}` | 建议绘图范围 | 自动缩放，四周留 10% |

**调用规约（容易踩的几条）**

1. 这一圈**一个目标都没有**也要调 `api.frame([])`：要按空圈推一步，让 `coasting` 计数和删除逻辑正常走。
2. `k` 不传就自增；上游自己给圈号就显式传 `k=`（整圈无回波时靠自增更稳）。
3. `w`（本段径向宽度）能传就传：`merge_sweep` 用 `[r±w/2]` 判径向重叠，不传按 0 处理，密集场景合并会偏保守。
4. `tracks_out` 边跑边写盘（每圈 flush），显控崩了也留得下航迹表。
5. 图上的真值层：真实数据没有真值，只画切片/融合中心/航迹；要算误差得另配 AIS/GPS 参考航迹。

**怎么确认真的走了滤波**：`pkt["tracks"][i]["hits"]` 每圈在涨，就说明这一圈进了 `Trk.correct → KalmanFilterCA.update`；或者 `TrackAPI(quiet=False)` 打开，逐条 KF 日志会直接打出来。

**已知风险（真实数据会暴露，仿真不容易触发）**：`Chain.step` 的删除分支只有 `tentative` 和 `confirmed` 两种，`coasting` 状态没有删除出口（`run_real.py` 外推那段）。仿真里靠关联一直命中，从未掉到 `coasting`；真实数据一旦目标丢失，`coasting` 航迹会一直走到进程结束，形成幽灵航迹。要在真实数据上用，最小修法是补一句 `elif t.status == "coasting" and t.miss >= coast: 删除`——这条属于改算法，需你点头才动。


