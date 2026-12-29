# 第七章 · 失流事故（LOFA）、主泵惰转与停堆衰变热瞬态
> **Chapter 07 · Loss-of-Flow Accident (LOFA), Pump Coastdown & Decay Heat Transients** · 参考文献：于平安等《核反应堆热工分析》（第三版）第 9 章 · 阎昌琪《船用核动力装置》· Todreas–Kazimi Vol. I–II · ANSI/ANS-5.1 · 10 CFR 50.46

## 7.1 全厂失流事故（LOFA）的纵深防御物理屏障

当所有主冷却剂泵（RCP）同时丧失电源时，反应堆发生**全失强迫循环流量事故（Complete Loss-of-Flow Accident, LOFA）**。堆芯之所以不会在断电瞬间立即发生毁灭性 DNB 烧毁，归功于三道协同衔接的工程物理屏障：

1. **主泵飞轮转动惯量惰转**：每台主泵转轴上加装的大质量锻钢飞轮储存了数千万焦耳转动动能，迫使一回路流量按双曲线规律缓慢衰减，而非瞬时归零。
2. **反应堆保护系统（RPS）快速紧急停堆（SCRAM）**：低电压或低流量保护通道在 $\Delta t_{\text{trip}} \approx 1.5\text{–}2.0\text{ s}$ 内触发控制棒驱动机构断电脱扣，借重力下落 $\text{Ag–In–Cd}$ / $\text{B}_4\text{C}$ 控制棒组，向堆芯注入约 $-7000\text{ pcm}$（约 $-10\text{ 美元}$，即 $-10\,\beta_{\text{eff}}$）的巨大负反应性。
3. **非能动自然循环排热**：主泵惰转结束后，高温堆芯水（$\rho_{\text{hot}} \approx 660\text{ kg/m}^3$）与高位蒸汽发生器冷却水（$\rho_{\text{cold}} \approx 745\text{ kg/m}^3$）之间的密度差形成持续浮升驱动压头，建立约占额定流量 $5\text{–}7\%$ 的稳态**自然循环流量 $\dot{m}_{\text{nc}}$**，足以长期可靠地导出停堆衰变热。

---

## 7.2 主冷却剂泵飞轮惰转水动力学方程

忽略主泵机械摩擦损失、仅保留回路二次方水力阻力（$\Delta P_{\text{loop}} \propto \dot{m}^2$）时，泵轴转子与回路冷却剂的角动量守恒方程化为：

$$\frac{d\dot{m}}{dt} = -\frac{\dot{m}^2}{\tau_p\,\dot{m}_0} \quad \Longrightarrow \quad \frac{\dot{m}_{\text{forced}}(t)}{\dot{m}_0} = \frac{1}{1 + (t - t_{\text{LOFA}}) / \tau_p}$$

平滑过渡至长期渐近自然循环流量份额 $f_{\text{nc}} \approx 0.06$ 后，全过程流量演化方程为：

$$\frac{\dot{m}(t)}{\dot{m}_0} = f_{\text{nc}} + \frac{1 - f_{\text{nc}}}{1 + (t - t_{\text{LOFA}}) / \tau_p}, \qquad \tau_p \approx 11.0\text{ s}$$

在失流发生后 $t = t_{\text{LOFA}} + 11\text{ s}$ 时，主冷却剂流量仍保持在额定值的 **$53\%$**，为紧急停堆与燃料蓄热释放赢得了决定性的安全时间窗口。

---

## 7.3 Way–Wigner 公式与 ANSI/ANS-5.1 停堆衰变热标准

即便控制棒插入瞬间切断了瞬发链式裂变反应（$k_{\text{eff}} < 0.93$），堆芯内长期累积的裂变产物仍会通过放射性 $\beta^-$ 与 $\gamma$ 衰变持续释放可观的**停堆衰变热（Decay Heat）**：

- **经典 Way–Wigner（1948）经验公式**（满功率运行时间 $T_0$、停堆后时刻 $t_s$）：
  $$\frac{P_{\text{decay}}(t_s)}{P_0} = 0.0622 \left[ t_s^{-0.2} - (t_s + T_0)^{-0.2} \right]$$
- **ANSI/ANS-5.1 多指数和表征**（应用于 `thermo/transient.py` 求解器）：
  $$\frac{P_{\text{decay}}(t_s)}{P_0} = \sum_{k=1}^{5} A_k e^{-\lambda_k t_s}$$
  停堆瞬间 $t_s = 0\text{ s}$ 衰变热即达额定功率的 **$6.6\%$**（华龙一号对应高达 $201\text{ MW}_{\text{th}}$！），停堆 $10\text{ s}$ 时为 **$4.8\%$**，$60\text{ s}$ 时仍达 **$3.5\%$**，停堆 $1\text{ 小时}$ 后尚有 **$\sim 1.0\%$**（约 $30\text{ MW}_{\text{th}}$），因此压水堆停堆后必须保障不间断的余热排出能力。

---

## 7.4 燃料棒蓄热与热惯性滞后时间常数（$\tau_f$）

满功率运行时，$\text{UO}_2$ 芯块体积平均温度高达 $1100\text{–}1300^\circ\text{C}$，储存了极为庞大的显热蓄热！对燃料芯块与包壳建立集总参数能量守恒方程，可得**燃料棒等效热时间常数**：

$$\tau_f = C'_f R'_{\text{th}} = \left(\pi r_f^2 \rho_{\text{UO}_2} c_{p,\text{UO}_2}\right) \left(\frac{1}{8\pi k_{\text{UO}_2}} + \frac{1}{2\pi r_f h_{\text{gap}}} + \frac{\ln(r_{co}/r_{ci})}{2\pi k_{\text{Zr4}}} + \frac{1}{2\pi r_{co} h_{\text{conv}}}\right) \approx 3.81\text{ s}$$

$$\tau_f \frac{dq''_{\text{surf}}}{dt} + q''_{\text{surf}}(t) = q''_{\text{nuc}}(t)$$

### 为何最小 MDNBR 总是出现在紧急停堆*之后*？
对照**图 4(a)–(b)** 的瞬态演化曲线可以清晰揭示这一核心物理规律：
- 主泵在 $t = 2.0\text{ s}$ 断电失流，自动紧急停堆在 $t = 3.8\text{ s}$ 将核裂变功率瞬间拉低。
- 然而，受燃料蓄热与气隙/芯块热阻制约，**棒面热流密度 $q''_{\text{surf}}(t)$ 相对核功率存在 $\tau_f \approx 3.8\text{ s}$ 的显著热惯性滞后**，而同期一回路冷却剂流量正在持续滑落！
- 因此，**$\text{MDNBR}(t)$ 从初始值 $2.61$ 下探至 $t = 4.0\text{ s}$ 时的极小值 $2.14$**（仍远高于 $1.30$ 安全限值），随后随着燃料内部蓄热释放完毕，MDNBR 迅速回升至 $10.0$ 以上并平稳转入自然循环冷却阶段。
- 形成鲜明对比的是**未停堆失流事故（ATWS，无 SCRAM）**：棒面热流居高不下而冷却剂流量持续跌落，MDNBR 迅速击穿 $1.0$ 并诱发绝热膜态沸腾，包壳峰值温度（PCT）在数十秒内飙升突破 **10 CFR 50.46 规定的 $1204^\circ\text{C}$（$2200^\circ\text{F}$）应急堆芯冷却验收限值**！

![图 4：LOFA 主泵惰转与自动停堆 vs. 未停堆（ATWS）瞬态响应对比](../assets/figures/04-lofa-scram-transient.svg)
