# 第三章 · 子通道强迫对流换热与 Dittus–Boelter 关系式
> **Chapter 03 · Subchannel Forced Convection & Dittus–Boelter Correlation** · 参考文献：于平安等《核反应堆热工分析》（第三版）第 4–5 章 · 阎昌琪《船用核动力装置》· Todreas–Kazimi Vol. I, Ch. 9–10

## 3.1 正方形栅格子通道水力几何参数

在 $17 \times 17$ 压水堆燃料组件中，外径 $D_{co} = 9.50\text{ mm}$ 的圆柱形燃料棒按正方形栅距 $p = 12.60\text{ mm}$ 排列。无论是以单根燃料棒为中心划分的“以棒为中心”栅元，还是由相邻四根燃料棒轴心围成的“冷却剂中心”典型内部子通道，其截面水力几何不变量完全一致：

- **单通道流通截面积**：
  $$A_f = p^2 - \frac{\pi}{4} D_{co}^2 = (12.60)^2 - \frac{\pi}{4}(9.50)^2 = 87.88\text{ mm}^2 = 8.788 \times 10^{-5}\text{ m}^2$$
- **润湿周长与加热周长**：
  $$P_w = P_h = \pi D_{co} = \pi (9.50\text{ mm}) = 29.85\text{ mm}$$
- **当量水力直径**：
  $$D_h = \frac{4 A_f}{P_w} = \frac{4 \times 87.88}{29.85} = 11.78\text{ mm}$$

代入单棒平均质量流量 $\dot{m}_{\text{ch}} = 0.3167\text{ kg/s}$，可得子通道冷却剂**质量流速（Mass Flux）**：

$$G = \frac{\dot{m}_{\text{ch}}}{A_f} = 3604.2\ \frac{\text{kg}}{\text{m}^2\cdot\text{s}}$$

按堆芯中部主流冷却剂密度 $\rho \approx 705\text{ kg/m}^3$ 折算，轴向平均流速高达 $v = G / \rho \approx 5.11\text{ m/s}$——该流速既足以维持强湍流高对流换热性能，又严格控制在诱发流致振动（FIV）与定位格架微动磨损的临界流速以下。

---

## 3.2 强迫对流换热的无量纲准则数

高压轻水在棒束子通道内的单相湍流强迫对流换热由三个基于当地主流物性（$\mu_b, c_{p,b}, k_b$）定义的无量纲准则数控制：

1. **雷诺数（Reynolds Number）**（惯性力与黏性力之比）：
   $$\text{Re} = \frac{G D_h}{\mu_b} = \frac{3604.2 \times 0.01178}{8.50 \times 10^{-5}} \approx 5.00 \times 10^5$$
   表明通道内处于高度充分发展的强湍流区（$\text{Re} \gg 10^4$）。
2. **普朗特数（Prandtl Number）**（动量扩散率与热扩散率之比）：
   $$\text{Pr} = \frac{c_{p,b}\,\mu_b}{k_b} \approx 0.84 \text{（入口）} \longrightarrow 1.25 \text{（近饱和）}$$
   由于 $\text{Pr} \approx 1$，流动速度边界层与温度边界层厚度量级相当。
3. **努塞尔数（Nusselt Number）**（无量纲壁面温度梯度）：
   $$\text{Nu} = \frac{h_{\text{1}\phi} D_h}{k_b}$$

---

## 3.3 Dittus–Boelter 关系式与棒束通道几何修正

对于受热管道内充分发展的单相湍流强迫对流（适用范围 $\text{Re} > 10^4$，$0.7 \le \text{Pr} \le 160$，$L/D_h > 60$），经典的 **Dittus–Boelter (1930) 关系式** 给出：

$$\text{Nu} = 0.023\,\text{Re}^{0.8}\,\text{Pr}^{0.4}$$

以华龙一号堆芯中部典型工况（$\text{Re} = 5.0 \times 10^5$，$\text{Pr} = 0.90$，$k_b = 0.541\text{ W/(m}\cdot\text{K)}$）代入校核：

$$\text{Nu} = 0.023 \times (5.0 \times 10^5)^{0.8} \times (0.90)^{0.4} \approx 797$$
$$h_{\text{1}\phi} = \frac{797 \times 0.541}{0.01178} \approx 36{,}600\ \frac{\text{W}}{\text{m}^2\cdot\text{K}}$$

### 棒束几何修正（Weisman 关系式）与定位格架交混效应
与光滑圆管不同，正方形棒束通道的节径比 $p/D = 12.6/9.5 = 1.326$ 较大，子通道中心区流体混合更充分。**Weisman (1959)** 建议将 Dittus–Boelter 系数 $0.023$ 修正为节径比的函数：

$$C_{\text{Weisman}} = 0.042\,(p/D) - 0.024 = 0.042(1.326) - 0.024 = 0.0317$$

工程热工安全分析中常故意采用偏保守的 Dittus–Boelter 系数 $C = 0.023$，因其略微低估单相对流换热系数，从而保守地**高估单相区包壳外壁温度**。此外，实际燃料组件沿轴向每隔约 $0.5\text{ m}$ 布置的**搅混翼定位格架**会周期性破坏热边界层并诱发相邻子通道间的横向搅混，显著强化局部换热并削弱热通道焓升。

---

## 3.4 单相对流段包壳外壁温度的轴向分布特征

在堆芯下部尚未发生沸腾的单相段，由牛顿冷却公式可得包壳外表面温度：

$$T_{co}(z) = T_b(z) + \frac{q''(z)}{h_{\text{1}\phi}(z)}, \qquad q''(z) = \frac{q'(z)}{\pi D_{co}}$$

对于截断余弦轴向热流分布 $q''(z) = q''_{\max}\cos\!\left(\frac{\pi(z - H/2)}{H_e}\right)$，在近似常物性（$h_{\text{1}\phi}, c_p$ 近似常数）条件下对 $T_{co}(z)$ 求一阶导数并令其为零，即可推得单相对流区包壳最高温度所处轴向高度的经典解析解：

$$\tan\!\left(\frac{\pi(z_{\max} - H/2)}{H_e}\right) = \frac{\pi D_{co}\, h_{\text{1}\phi}\, H_e}{\pi \dot{m}_{\text{ch}} c_p} \quad \Longrightarrow \quad z_{\max} > \frac{H}{2}$$

由此可见，即便在**完全没有发生沸腾**的单相强迫对流工况下，包壳最高温度位置也必然向**堆芯上半部偏移**——这是因为越过堆芯中平面后，虽然局部热流密度开始回落，但主流冷却剂温度 $T_b(z)$ 仍在持续攀升。

---

## 3.5 堆芯单相摩擦压降与水力阻力

堆芯流动阻力直接决定主冷却剂泵扬程功耗以及事故工况下的自然循环流量。采用 Darcy–Weisbach 压降公式与 McAdams 光滑管湍流摩阻系数 $f = 0.184\,\text{Re}^{-0.2}$：

$$\Delta P_{\text{fric}} = f \frac{H}{D_h} \frac{G^2}{2\rho} \approx 0.0133 \times \frac{3.66}{0.01178} \times \frac{3604^2}{2 \times 705} \approx 38\text{ kPa}$$

叠加 8–10 层搅混定位格架的局部形阻损失（单层局部阻力系数 $K_{\text{grid}} \approx 0.8\text{–}1.2$）、上下管座局部阻力及重位压降后，压水堆堆芯总压降约为 $0.18\text{–}0.24\text{ MPa}$，这是第七章建立主泵惰转与自然循环动力学模型的关键水力边界条件。
