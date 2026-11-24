"""生成 CA 跟踪滤波方案框图（4 张，存 doc/res/scheme）"""
import math
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams["font.sans-serif"] = ["SimHei", "Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

OUT = r"E:\lqy\project\doc\res\scheme"
os.makedirs(OUT, exist_ok=True)
INK, EDGE = "#16324f", "#2c4a6e"
FILL, FILL2 = "#eef3fa", "#fdf3e7"


def box(ax, x, y, w, h, text, fc=FILL, ec=EDGE, fs=9.5, bold=False):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                boxstyle="round,pad=0.02,rounding_size=1.5",
                                fc=fc, ec=ec, lw=1.2, zorder=2))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs, color=INK,
            zorder=3, fontweight="bold" if bold else "normal", linespacing=1.4)


def arr(ax, p1, p2, rad=0.0, ls="-", color="#54657a"):
    ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=11,
                                 color=color, lw=1.3, linestyle=ls, zorder=1,
                                 connectionstyle=f"arc3,rad={rad}"))


def canvas(w, h, xlim=(0, 100), ylim=(0, 60)):
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    ax.axis("off")
    return fig, ax


# ================= 图 1：总体数据流（四层） =================
fig, ax = canvas(13.2, 7.2)
cols = [(12, "传感器"), (37, "信号与点迹"), (63, "航迹处理"), (88, "应用输出")]
for x, t in cols:
    ax.text(x, 55, t, ha="center", va="center", fontsize=12, color=EDGE, fontweight="bold")

c1 = [(12, 44, "天线收发\n24 r/min / 2.5 s 一帧"),
      (12, 31, "回波数字化\n脉压"),
      (12, 18, "杂波抑制")]
c2 = [(37, 44, "CFAR 检测\n恒虚警"),
      (37, 31, "一次凝聚\n距离向单点化"),
      (37, 18, "二次凝聚\n大船多亮点合并")]
c3 = [(63, 48, "极坐标 → 直角\n(R, θ) → (x, y)"),
      (63, 36, "波门 + 航迹关联"),
      (63, 24, "EKF 滤波（CA）\n预测 / 更新"),
      (63, 11, "航迹管理\n起始 / 维持 / 删除")]
c4 = [(88, 44, "航速 / 航向\n加速度"),
      (88, 31, "CPA / TCPA\n碰撞风险"),
      (88, 18, "显示与告警")]

for x, y, t in c1 + c2 + c3 + c4:
    box(ax, x, y, 22, 9.5, t)
for y in (44, 31, 18):
    arr(ax, (23, y), (26, y))          # 传感器 → 点迹
    arr(ax, (48, y), (52, y))          # 点迹 → 航迹
arr(ax, (74, 44), (77, 44))
arr(ax, (74, 24), (77, 31), rad=-0.15)
arr(ax, (74, 24), (77, 44), rad=0.12)
arr(ax, (63, 44), (63, 41))            # 坐标变换 → 关联
arr(ax, (63, 31), (63, 29))            # 关联 → 滤波
arr(ax, (63, 19), (63, 16))            # 滤波 → 管理
ax.text(63, 2.4, "航迹管理把确认后的状态/协方差交回滤波，作为下一帧预测初值",
        ha="center", fontsize=8.5, color="#8a6d3b")
ax.set_title("图 1  总体数据流（四层：传感器 / 点迹 / 航迹 / 应用）", fontsize=13, color=INK, pad=12)
plt.tight_layout(); plt.savefig(f"{OUT}\\S1_overall.png", dpi=170, bbox_inches="tight"); plt.close()

# ================= 图 2：单帧处理时序 =================
fig, ax = plt.subplots(figsize=(12.4, 2.6))
ax.set_xlim(0, 8.0); ax.set_ylim(0, 2.45); ax.axis("off")
ax.text(0, 2.30, "帧间完成：坐标变换 → 波门/关联 → EKF 预测与更新 → 航迹管理 → 输出",
        fontsize=10.5, color=INK)
ax.text(0, 1.96, "预测在本帧处理窗内先算好，雷达下一圈回来直接用于关联",
        fontsize=9.2, color="#5a6b7d")
for t0, lab in zip((0.0, 2.5, 5.0), ("帧 k-1", "帧 k", "帧 k+1")):
    ax.add_patch(FancyBboxPatch((t0 + 0.04, 0.62), 2.34, 0.62, boxstyle="round,pad=0.02",
                                fc="#dbe7f3", ec=EDGE, lw=1.0))
    ax.text(t0 + 1.21, 0.93, f"{lab}  采集 2.5 s", ha="center", va="center",
            fontsize=9.5, color=INK)
    ax.add_patch(FancyBboxPatch((t0 + 2.40, 0.50), 0.05, 0.86, boxstyle="round,pad=0.01",
                                fc="#c0504d", ec="#c0504d"))
ax.text(0, 0.16, "红色窄条：单帧处理窗 ≤ 20 ms（占 2.5 s 的 0.8%），全图 7.5 s 三帧",
        fontsize=9, color="#c0504d")
ax.set_title("图 2  单帧处理时序（24 r/min，2.5 s 一帧）", fontsize=13, color=INK, pad=10)
plt.tight_layout(); plt.savefig(f"{OUT}\\S2_timing.png", dpi=170, bbox_inches="tight"); plt.close()

# ================= 图 3：跟踪闭环 =================
fig, ax = canvas(9.4, 5.3, (0, 100), (2, 66))
cx, cy, rx, ry = 50, 34, 32, 22
nodes = [(90, "预测", "F 外推 x, P"),
         (30, "波门", "3σ 椭圆"),
         (-30, "关联", "最近邻 + 代价"),
         (-90, "更新", "EKF（CA）"),
         (-150, "质量评估", "P 迹 / 新息"),
         (150, "航迹管理", "起始 / 维持 / 删除")]
pts = []
for deg, t1, t2 in nodes:
    a = math.radians(deg)
    x, y = cx + rx * math.cos(a), cy + ry * math.sin(a)
    pts.append((x, y))
    box(ax, x, y, 22, 7.6, f"{t1}\n{t2}", fs=10.5)
for i in range(6):
    p1, p2 = pts[i], pts[(i + 1) % 6]
    vx, vy = p2[0] - p1[0], p2[1] - p1[1]
    arr(ax, (p1[0] + 0.35 * vx, p1[1] + 0.35 * vy),
        (p1[0] + 0.70 * vx, p1[1] + 0.70 * vy), rad=-0.14)
ax.text(cx, cy, "每帧迭代一次", ha="center", va="center", fontsize=11, color="#5a6b7d")
ax.set_title("图 3  跟踪闭环（预测 → 波门 → 关联 → 更新 → 质量 → 管理）", fontsize=13, color=INK, pad=10)
plt.tight_layout(); plt.savefig(f"{OUT}\\S3_loop.png", dpi=170, bbox_inches="tight"); plt.close()

# ================= 图 5 / 图 6：CV、CA 单帧滤波流程（参照 Kalman 算法流程图版式） =================
BOX_FILL, BOX_EDGE = "#dbe9f7", "#4a6b8a"
TERM_FILL, TERM_EDGE = "#dff0d8", "#7fa06b"
NOTE_FILL, NOTE_EDGE = "#fbf7ee", "#b08d4a"


def ref_canvas(w, h):
    """网格纸背景 + 细边框的流程图画布"""
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    ax.set_facecolor("#fcfdff")
    ax.set_xticks(range(0, 101, 4)); ax.set_yticks(range(0, 101, 4))
    ax.tick_params(length=0, labelbottom=False, labelleft=False)
    ax.grid(color="#e9eff7", lw=0.5)
    for s in ax.spines.values():
        s.set_visible(False)
    return fig, ax


def ref_box(ax, x, y, w, h, text, fc=BOX_FILL, ec=BOX_EDGE, fs=9.0, rs=2.0):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                boxstyle=f"round,pad=0.05,rounding_size={rs}",
                                fc=fc, ec=ec, lw=1.0, zorder=2))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs, color="#13456b",
            zorder=3, linespacing=1.45)


def ref_flow(path, title, sub, dim_note, steps, side_note):
    fig, ax = ref_canvas(7.8, 9.6)
    ax.text(50, 98.5, title, ha="center", va="center", fontsize=12.5,
            color="#0f3f63", fontweight="bold")
    ax.text(50, 94.6, sub, ha="center", va="center", fontsize=8.6, color="#5a6b7d")

    y, dy, xmain, wbox = 88.0, 7.6, 40, 58
    for i, t in enumerate(steps):
        last = (i == len(steps) - 1)
        if i == 0 or last:                      # 起止用绿色圆头框
            ref_box(ax, xmain, y, 26, 6.4, t, fc=TERM_FILL, ec=TERM_EDGE,
                    fs=9.5, rs=3.0)
        else:
            ref_box(ax, xmain, y, wbox, 6.2, t, fs=8.8)
        if i < len(steps) - 1:
            arr(ax, (xmain, y - 3.2), (xmain, y - dy + 3.1), color="#6b7c92")
        y -= dy

    # 右侧回环 k = k + 1（从"输出"回到"预测"）
    y_out = 88.0 - dy * (len(steps) - 2)
    y_pred = 88.0 - dy * 2
    ax.plot([xmain + wbox / 2 + 1, 84], [y_out, y_out], color="#6b7c92", lw=1.0, zorder=1)
    ax.plot([84, 84], [y_out, y_pred], color="#6b7c92", lw=1.0, zorder=1)
    arr(ax, (84, y_pred), (xmain + wbox / 2 + 1, y_pred), color="#6b7c92")
    ax.text(85.5, (y_out + y_pred) / 2, "k = k + 1", rotation=90,
            ha="center", va="center", fontsize=9.5, color="#13456b")

    ref_box(ax, 84, 6.0, 30, 8.6, side_note, fc=NOTE_FILL, ec=NOTE_EDGE, fs=8.0)
    plt.tight_layout()
    plt.savefig(path, dpi=170, bbox_inches="tight")
    plt.close()


CV_STEPS = ["开始（第 k 帧）",
            "输入量测 z_k = (R, θ)",
            "预测状态：x_pred = F·x_prev",
            "预测协方差：P_pred = F·P·F^T + Q",
            "量测预测：h(x_pred) = (r, atan2(y,x))",
            "新息：v = z_k - h(x_pred)，角度环绕到 ±π",
            "新息协方差：S = H·P_pred·H^T + R",
            "增益：K = P_pred·H^T·S^-1（Cholesky 求解）",
            "状态更新：x = x_pred + K·v",
            "协方差更新：P = (I-KH)P_pred(I-KH)^T + K·R·K^T",
            "输出 x, P  →  下一帧",
            "结束"]

CA_STEPS = CV_STEPS[:]      # 步骤与 CV 完全相同，差别在状态维数与 F/Q 结构

ref_flow(f"{OUT}\\S4_filter_cv.png",
         "图 4  CV 单帧滤波流程",
         "状态 4 维 [x, y, vx, vy]，F 与 Q 均为 4×4",
         "CV",
         CV_STEPS,
         "无加速度状态：机动只能靠 Q 的\nσ_a 吸收，加速段的滞后体现在\n速度状态上，位置仍能跟上")

ref_flow(f"{OUT}\\S5_filter_ca.png",
         "图 5  CA 单帧滤波流程",
         "状态 6 维 [x, y, vx, vy, ax, ay]，F 与 Q 均为 6×6",
         "CA",
         CA_STEPS,
         "多出加速度状态：加速段可直接\n读出 a，匀速段 a 回落到 0，\n即退化为 CV")

CLUSTER_STEPS = ["开始（第 k 圈）",
                 "读本圈切片集合 {z_i} = {(R_i, θ_i)}（每 1° 一个）",
                 "极坐标 → 直角坐标：x = R·cosθ, y = R·sinθ",
                 "一次凝聚：邻域 eps = max(3σ_R, 1.3·R·Δθ)，Δθ = 1°",
                 "二次凝聚：两簇最近点 d_min ≤ max(120 m, 4·R·Δθ)",
                 "同方位判据：方位区间重叠、径向断开 ≥ 80 m → 判两船，不并",
                 "跨度校验：合并后跨度 ≤ 360 m，否则判为两船不并",
                 "簇内加权：w_i ∝ 1/σ_i^2，求等效中心 x_eq, y_eq",
                 "噪声只按 √n 降；船体散布单独输出 L_hat / Δθ_cover",
                 "碎片归并：方位差 ≤ 3.5° 且径向差 ≤ 70 m 再并一次",
                 "输出一条等效量测 (R_eq, θ_eq, var) → 关联",
                 "结束"]

ASSOC_STEPS = ["开始（第 k 帧）",
               "输入：等效量测集合 + 全部活航迹",
               "航迹预测：x_pred = F·x，P_pred = F·P·F^T + Q",
               "计算新息协方差 S = H·P_pred·H^T + R_eq",
               "波门筛选：d^2 = ν^T·S^-1·ν ≤ 9（临时航迹 16）",
               "代价矩阵 → 全局最近邻贪心分配（1 对 1）",
               "波门内多亮点合成：同船其余簇并入本次更新",
               "EKF 更新：x = x_pred + K·ν，P 用 Joseph 形式",
               "状态机：起批 3/4、维持、外推 4 帧、删除、合并",
               "输出航迹（位置 / 航速 / 航向）→ 下一帧",
               "结束"]

ref_flow(f"{OUT}\\S6_cluster.png",
         "图 6  点迹凝聚与融合流程",
         "一圈按 1° 切片、一个方位一条船只给一个距离；圈内把同船多片并成一条",
         "CLUSTER",
         CLUSTER_STEPS,
         "判据全部随距离缩放：\n相邻切片间距 = R·Δθ，\n远距必须放大邻域；\n同方位两个距离只能是两条船")

ref_flow(f"{OUT}\\S7_assoc.png",
         "图 7  航迹关联与管理流程",
         "关联（波门 + 分配 + 多亮点合成）与航迹管理（状态机）在同一帧内完成",
         "ASSOC",
         ASSOC_STEPS,
         "管理只在帧末动状态：\n起批要连续 3/4 帧命中，\n漏检只外推、连续 4 帧才删，\n贴太近的重复航迹按老航迹保留")

print("生成完成：S1_overall / S2_timing / S3_loop / S4_filter_cv / S5_filter_ca / S6_cluster / S7_assoc")
