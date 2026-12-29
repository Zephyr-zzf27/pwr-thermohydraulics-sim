# 第二章 · 圆柱形燃料棒导热与热导率积分
> **Chapter 02 · Cylindrical Fuel Pin Heat Conduction & Conductivity Integral** · 参考文献：于平安等《核反应堆热工分析》（第三版）第 3 章 · 阎昌琪《船用核动力装置》· Todreas–Kazimi Vol. I, Ch. 8 · Fink (2000)

## 2.1 压水堆燃料棒多层串联热阻结构

在标准 $17 \times 17$ 压水堆燃料组件中，烧结二氧化铀（$\text{UO}_2$）陶瓷芯块内部产生的体积裂变热，必须沿径向依次穿越**四层同心串联热阻**，才能最终传递至子通道主流过冷水中：

1. **$\text{UO}_2$ 陶瓷燃料芯块**（$0 \le r \le r_f = 4.095\text{ mm}$）：陶瓷材料热导率极低（$k_{\text{UO}_2} \approx 2.1\text{–}4.8\text{ W/(m}\cdot\text{K)}$），形成了全断面最主要的导热温降（约占 $T_{cl} - T_b$ 总温差的 $75\text{–}80\%$）。
2. **充氦芯块—包壳气隙**（$r_f \to r_{ci} = 4.180\text{ mm}$，冷态间隙厚度 $\delta_{\text{gap}} = 85\ \mu\text{m}$）：由等效气隙传热系数 $h_{\text{gap}} \approx 5000\text{–}10000\text{ W/(m}^2\cdot\text{K)}$ 控制（包含氦气/裂变气体导热、热辐射以及表面微凸体接触传热三部分）。
3. **锆-4（Zircaloy-4）金属包壳**（$r_{ci} \le r \le r_{co} = 4.750\text{ mm}$，壁厚 $t_c = 0.57\text{ mm}$）：金属包壳热导率较高（$k_{\text{Zr4}} \approx 16.5\text{ W/(m}\cdot\text{K)}$），在峰值热流下仅产生约 $50^\circ\text{C}$ 温降。
4. **包壳外壁对流 / 沸腾液膜**（$r \ge r_{co}$）：高雷诺数湍流强迫对流或过冷泡核沸腾提供极高的壁面换热系数（$h_{\text{eff}} \sim 35\text{–}80\text{ kW/(m}^2\cdot\text{K)}$），将包壳外表面温度钳制在饱和温度之上数度以内。

---

## 2.2 $\text{UO}_2$ 芯块一维圆柱导热微分方程与热导率积分

由于燃料棒长径比 $H/r_f \approx 900 \gg 1$，轴向导热可忽略不计。对于均匀体积释热率 $q''' = q' / (\pi r_f^2)$ 且热导率随温度变化的圆柱形燃料芯块，稳态径向导热控制方程为：

$$\frac{1}{r} \frac{d}{dr} \left[ r\, k_{\text{UO}_2}(T) \frac{dT}{dr} \right] + q''' = 0$$

利用中心线对称边界条件 $\left.\frac{dT}{dr}\right|_{r=0} = 0$ 对上式一次积分，可得径向热流密度分布 $q''(r) = -k_{\text{UO}_2}(T)\frac{dT}{dr} = \frac{q''' r}{2}$。分离变量并从任意半径 $r$ 积分至芯块外表面 $r_f$，即得核燃料热工分析中极为经典的 **Kirchhoff 热导率积分方程**：

$$\int_{T_{fs}}^{T(r)} k_{\text{UO}_2}(T')\,dT' = \frac{q'''}{4}\left(r_f^2 - r^2\right) = \frac{q'}{4\pi}\left(1 - \frac{r^2}{r_f^2}\right)$$

令 $r = 0$，即得燃料中心温度 $T_{cl}$ 与线功率密度 $q'$ 之间的核心不变量关系：

$$\int_{T_{fs}}^{T_{cl}} k_{\text{UO}_2}(T')\,dT' = \frac{q'}{4\pi}$$

> **重要的几何尺度不变性**：在芯块表面温度 $T_{fs}$ 与线功率密度 $q'$ [W/m] 给定时，实心圆柱燃料的中心峰值温度 $T_{cl}$ **与燃料芯块半径 $r_f$ 无关**！压水堆燃料组件从早期的 $15 \times 15$ 栅格演进至现代的 $17 \times 17$ 栅格，其本质是增加单组件燃料棒数量、降低单棒线功率密度 $q'$ 与表面热流密度 $q'' = q'/(\pi D_{co})$，从而同步改善燃料中心熔化裕量与偏离泡核沸腾比（DNBR）。

---

## 2.3 Fink (2000) 变温 $\text{UO}_2$ 热导率关联式

针对 $95\%$ 理论密度未辐照 $\text{UO}_2$ 燃料，令无量纲温度 $t = T[\text{K}] / 1000$，国际核材料界广泛采纳的 **Fink (2000)** 关联式同时刻画了高温氧化物陶瓷中两类相互竞争的微观传热机制：

$$k_{\text{UO}_2}(T) = \underbrace{\frac{100}{7.5408 + 17.692\,t + 3.6142\,t^2}}_{\text{声子晶格散射项（随 }T\text{ 升高单调衰减）}} + \underbrace{\frac{6400}{t^{5/2}} \exp\!\left(-\frac{16.35}{t}\right)}_{\text{高温小极化子/电子导热项（}>1900\text{ K 起显）}} \quad \left[\frac{\text{W}}{\text{m}\cdot\text{K}}\right]$$

在 `thermo/subchannel.py` 求解器中，热导率积分 $I(T) = \int_{T_{fs}}^{T} k_{\text{UO}_2}(T')\,dT'$ 通过 8 点 Gauss–Legendre 数值求积精确计算，并利用解析导数 $dI/dT = k_{\text{UO}_2}(T) > 0$ 执行 Newton–Raphson 迭代反演燃料径向温度场。

---

## 2.4 气隙传热温降与锆-4 包壳对数导热分布

由燃料芯块表面沿径向向外推进：

- **充氦气隙温降**：
  $$T_{fs} - T_{ci} = \frac{q'}{2\pi r_f h_{\text{gap}}}$$
  在热棒峰值线功率 $q'_{\max} = 40.21\text{ kW/m}$、$r_f = 4.095\text{ mm}$ 且 $h_{\text{gap}} = 6000\text{ W/(m}^2\cdot\text{K)}$ 时，仅 $85\ \mu\text{m}$ 宽的微米级气隙就造成高达 $\Delta T_{\text{gap}} = 260.5^\circ\text{C}$ 的温差！高燃耗下释放的低导热裂变气体（Xe、Kr）会劣化 $h_{\text{gap}}$，而芯块热膨胀、肿胀与包壳外压蠕变又会促使气隙部分闭合，两者共同决定燃耗寿命期内的气隙传热演化。
- **无内热源空心圆筒包壳导热**：
  $$T_{ci} - T_{co} = \frac{q'}{2\pi \bar{k}_{\text{Zr4}}} \ln\!\left(\frac{r_{co}}{r_{ci}}\right)$$
  代入 MATPRO 锆-4 合金热导率 $k_{\text{Zr4}}(T) \approx 16.5\text{ W/(m}\cdot\text{K)}$ 与几何因子 $\ln(4.75/4.18) = 0.1278$，可得包壳径向温降 $\Delta T_{\text{clad}} = 49.5^\circ\text{C}$。

![图 2：燃料棒径向温度分布与各层热阻占比分解](../assets/figures/02-radial-fuel-pin-profile.svg)

---

## 2.5 燃料中心熔化安全裕量校核

未辐照 $\text{UO}_2$ 熔点约为 $2840^\circ\text{C}$（随燃耗加深每 $10\text{ GWd/tU}$ 约下降 $32^\circ\text{C}$）。核热工设计准则严格要求正常运行与预期运行事件下不得发生燃料中心熔化，即 $T_{cl,\max} < 2800^\circ\text{C}$（高燃耗寿命末期通常收紧至 $< 2590^\circ\text{C}$）。对于华龙一号额定工况热通道峰值截面（$q'_{\max} = 40.21\text{ kW/m}$）：

| 径向界面位置 | 界面温度 | 对应传热层温降 $\Delta T$ | 占总温差百分比 |
| :--- | :---: | :---: | :---: |
| $\text{UO}_2$ 芯块中心 $T_{cl}$ | $1939^\circ\text{C}$ | $1280^\circ\text{C}$（$\text{UO}_2$ 芯块导热） | $79.1\%$ |
| $\text{UO}_2$ 芯块外表面 $T_{fs}$ | $659^\circ\text{C}$ | $261^\circ\text{C}$（充氦气隙传热） | $16.1\%$ |
| 锆-4 包壳内壁 $T_{ci}$ | $399^\circ\text{C}$ | $50^\circ\text{C}$（金属包壳导热） | $3.1\%$ |
| 锆-4 包壳外壁 $T_{co}$ | $349.2^\circ\text{C}$ | $27.7^\circ\text{C}$（冷却剂边界层换热） | $1.7\%$ |
| 峰值截面冷却剂主流 $T_b$ | $321.5^\circ\text{C}$ | 总传热温差 $\Delta T = 1618^\circ\text{C}$ | $100\%$ |

额定工况下燃料中心距离熔点保有超过 **$860^\circ\text{C}$** 的安全裕量；同时可见，$\text{UO}_2$ 变温热导率与气隙传热系数合计贡献了超过 $95\%$ 的总温降，是燃料元件热工性能分析的核心敏感参数。
