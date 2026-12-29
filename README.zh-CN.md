# pwr-thermohydraulics-sim

**压水堆（PWR）子通道热工水力、圆柱燃料棒多区导热、W-3 临界热流密度（DNBR）安全裕量与失流事故（LOFA）瞬态分析**

[English README](README.md) · [在线仿真与讲义阅读器 (GitHub Pages)](https://zephyr-zzf27.github.io/pwr-thermohydraulics-sim/?lang=zh) · [八章中文热工水力讲义](notes-zh/01-pwr-primary-loop-architecture.md)

---

## 课程体系定位（Tier 04 of 05）

本仓库为哈尔滨工程大学核科学与技术学院核工程与核技术专业（2025 级）五层递进式专业计算软件体系中的 **第 04 层（反应堆热工水力与安全裕量）**。

在反应堆物理—热工耦合流程中，**第 02–03 层**（中子输运/扩散与点堆动力学）所求得的堆芯功率分布与瞬态反应性直接作为本层热工水力方程的源项输入：
- **稳态堆芯功率分布**：第 02–03 层给出的体积释热率 $q'''(r, z)$ 以及轴向峰因子 $F_z$、径向焓升热管因子 $F_{\Delta H}$ 与核热流密度因子 $F_Q$，经由线功率密度 $q'(z) = \bar{q}'\, F_{\Delta H} F_Q^{\text{eng}}\, \psi(z)$ 输入子通道一维能量守恒方程与圆柱燃料棒导热方程。
- **瞬态裂变功率与衰变热**：第 03 层紧急停堆（SCRAM）后的瞬发跳变、缓发中子尾项及裂变产物衰变热，与主冷却剂泵（RCP）飞轮惰转及 $\text{UO}_2$ 燃料热惯性微分方程（$\tau_f \approx 3.81\text{ s}$）耦合，用于求解失流事故（LOFA）下的瞬态 $\text{MDNBR}(t)$ 与包壳峰值温度（PCT）。

---

## 教材依据与工程标准

`thermo/` 中的全部控制方程、本构关联式及安全限值均严格对照以下教材与规范：

1. **于平安、朱瑞安、俞冀阳等**，《核反应堆热工分析》（第三版），上海交通大学出版社 — 中文核心教材，对应子通道能量平衡、燃料元件导热、单相/两相传热、热管因子及反应堆瞬态热工分析。
2. **N. E. Todreas & M. S. Kazimi**，*Nuclear Systems, Volume I: Thermal Hydraulic Fundamentals* & *Volume II: Elements of Thermal Hydraulic Design*（MIT 经典教材）。
3. **IAPWS-IF97** — 第四区饱和温度公式 $T_{\text{sat}}(P)$（误差 $< 0.002\text{ K}$）及 $7\text{–}17\text{ MPa}$ 过冷/饱和水热物性，严格满足热力学恒等式 $\left(\partial h/\partial T\right)_P = c_p$。
4. **J. K. Fink (2000)**，*Journal of Nuclear Materials*, 279(1), 1–18 — 变热导率 $\text{UO}_2$ 导热系数关联式 $k_{\text{UO}_2}(T)$ 及其热导率积分 $\int k_{\text{UO}_2}(T)\,dT$。
5. **L. S. Tong (1967)**，*Journal of Nuclear Energy*, 21(3), 241–248 — 西屋 **W-3 临界热流密度（CHF）关联式**及非均匀轴向热流记忆因子 $F(z)$。
6. **ANSI/ANS-5.1** — 轻水堆裂变产物衰变热标准（并与 Way–Wigner 经验公式对照）。
7. **10 CFR 50.46** — 应急堆芯冷却系统验收准则（包壳峰值温度 $\text{PCT} < 1204^\circ\text{C}$）与 NRC/NNSA 热工安全限值（$\text{MDNBR} \ge 1.30$）。

---

## 模块构成

- **`thermo/water_props.py`**：IAPWS-IF97 第四区饱和曲线及 $7\text{–}17\text{ MPa}$ 压水堆冷却剂热物性（$\rho, c_p, h, \mu, k, \text{Pr}, h_f, h_{fg}$）与牛顿法焓温反演 $T(P, h)$。
- **`thermo/subchannel.py`**：一维平均通道与热通道求解器，包含截断余弦轴向功率归一化、**Dittus–Boelter** 湍流强迫对流、**Thom (1965) / Jens–Lottes (1951)** 过冷核态沸腾、MATPRO 锆-4 包壳导热、氦气隙传热与 **Fink (2000)** $\text{UO}_2$ 热导率积分，输出一维轴向曲线与二维径向–轴向温度场 $T(r, z)$。
- **`thermo/dnbr.py`**：西屋 **W-3** 均匀热流 CHF 关联式与 **Tong (1967)** 非均匀轴向 $F$ 因子，计算 $\text{DNBR}(z)$、最小烧毁比 $\text{MDNBR}$（捕捉上半堆芯偏移现象）、$1.30$ 限值校核及二维功率–流量安全运行包线图。
- **`thermo/transient.py`**：耦合 **LOFA** 主泵飞轮惰转（$\tau_p = 11\text{ s}$）、自动/手动 **SCRAM**、**ANSI/ANS-5.1** 与 **Way–Wigner** 衰变热、燃料热惯性 ODE（$\tau_f \approx 3.81\text{ s}$）以及 DNB 后膜态沸腾包壳超温模型。
- **`docs/`**：静态前端热工水力求解器与离线 **KaTeX + Marked** 八章讲义阅读器，前端计算与 Python `thermo/` 保持 4 位有效数字一致。
- **`notes/` 与 `notes-zh/`**：中英双语八章完整公式推导讲义，涵盖一回路能量平衡、燃料棒导热、强迫对流、过冷泡核沸腾、W-3 临界热流密度、热管因子、LOFA 瞬态及船用核动力/一体化小型堆（SMR）海洋摇摆热工水力（结合哈工程“三海一核”学科方向与阎昌琪《船用核动力装置》）。

---

## 华龙一号（HPR1000）基准算例验证结果

以下全部数值由 `thermo/` 对三环路 **HPR1000** 基准堆芯（$3050\text{ MW}_{\text{th}}$，$15.5\text{ MPa}$，$177 \times 264 = 46{,}728$ 根燃料棒，$17\times 17$ 正方形栅格，$H = 3.66\text{ m}$）直接计算得出，并经 `tests/test_thermo.py`（`21/21` 通过）与 `docs/app.js` 交叉验证：

| 关键热工物理量 | 平均通道 | 热通道（$F_{\Delta H}=1.55, F_z=1.45$） | 安全限值 / 基准对照 |
| :--- | :---: | :---: | :---: |
| 系统压力 $P$ / 饱和温度 $T_{\text{sat}}$ | $15.5\text{ MPa}$ / $344.79^\circ\text{C}$ | $15.5\text{ MPa}$ / $344.79^\circ\text{C}$ | IAPWS-IF97：$344.79^\circ\text{C}$ |
| 水力直径 $D_h$ / 质量流速 $G$ | $11.78\text{ mm}$ / $3604.2\text{ kg/(m}^2\cdot\text{s)}$ | $11.78\text{ mm}$ / $3604.2\text{ kg/(m}^2\cdot\text{s)}$ | $17\times 17$ 栅格（栅距 $12.6\text{ mm}$） |
| 峰值线功率密度 $q'_{\max}$ | $25.19\text{ kW/m}$ | $40.21\text{ kW/m}$ | 堆芯平均 $\bar{q}' = 17.37\text{ kW/m}$ |
| 出口冷却剂温度 $T_{\text{out}}$ | $326.38^\circ\text{C}$ | $342.97^\circ\text{C}$（$x_e = -0.016$） | 额定工况下保持过冷出口 |
| 包壳外壁峰值温度 $T_{co,\max}$ | $338.12^\circ\text{C}$（单相对流） | $349.22^\circ\text{C}$（Thom 过冷沸腾） | $< 1204^\circ\text{C}$（10 CFR 50.46） |
| $\text{UO}_2$ 燃料中心峰值温度 $T_{cl,\max}$ | $1152.9^\circ\text{C}$ | $1939.0^\circ\text{C}$ | $< 2800^\circ\text{C}$（芯块熔化限值） |
| **W-3 + Tong $F$ 最小烧毁比 MDNBR** | **$5.394$** | **$2.607$（$z = 2.56\text{ m}, z/H = 0.70$）** | **$\ge 1.30$**（NRC / NNSA 限值） |
| LOFA + 自动紧急停堆（$1.8\text{ s}$ 延迟，$50\text{ s}$） | — | 最小 MDNBR **$2.136$**（$t = 4.00\text{ s}$），峰值 PCT $349.2^\circ\text{C}$ | 安全恢复（$50\text{ s}$ 时达 $49.9$） |
| 未停堆失流事故 ATWS（无 SCRAM，$50\text{ s}$） | — | 最小 MDNBR **$0.067$**，峰值 PCT **$1619^\circ\text{C}$** | 越过 $1.30$ 与 $1204^\circ\text{C}$ 限值 |

---

## 复现与运行

```bash
# 1. 运行全部 21 项物理与数值验证单元测试
python -m unittest discover -s tests -v

# 2. 基于仿真结果重新生成 5 张矢量 SVG 算例图件
python scripts/generate_figures.py

# 3. 打包八章讲义与离线 KaTeX/Marked 资源至 docs/
node build.mjs

# 4. 本地启动热工水力交互仿真与讲义阅读器
python -m http.server 8080 --directory docs
```

## 作者与许可

**张泽峰（Zefeng Zhang，`Zephyr-zzf27`）**，哈尔滨工程大学核科学与技术学院核工程与核技术专业 2025 级本科生（`3526575431@qq.com`）。

本项目基于 [MIT 协议](LICENSE) 发布 · Copyright © 2026 Zefeng Zhang。
