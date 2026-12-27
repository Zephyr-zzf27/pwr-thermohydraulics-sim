# Chapter 01 · PWR Primary Loop Architecture & Energy Balance
> **第一章 · 压水堆一回路系统架构与能量平衡** · References: 于平安等《核反应堆热工分析》(第三版) 第1–2章 · Todreas–Kazimi Vol. I, Ch. 1–2 · HPR1000

## 1.1 Pressurized Water Reactor Two-Loop Philosophy

A **Pressurized Water Reactor (PWR)** separates the radioactive reactor coolant from the steam turbine via two closed hydraulic loops coupled across U-tube **Steam Generators (SGs)**:

1. **Primary Loop (Reactor Coolant System, RCS)**: Subcooled light water circulates at high pressure ($P = 15.5\text{ MPa}$, saturation temperature $T_{\text{sat}} = 344.79^\circ\text{C}$) through the Reactor Pressure Vessel (RPV), hot legs, steam generator primary tubes, **Reactor Coolant Pumps (RCPs)** with high-inertia flywheels, and cold legs. A steam-water **Pressurizer (PZR)** maintains system pressure via electric heaters and cold-leg spray nozzles to suppress bulk boiling in the core.
2. **Secondary Loop (Rankine Steam Cycle)**: Feedwater enters the secondary side of the steam generators at $\sim 228^\circ\text{C}$, boils at $P_{\text{sec}} \approx 6.7\text{ MPa}$ ($T_{\text{sat,sec}} \approx 283^\circ\text{C}$), drives high- and low-pressure steam turbines with moisture-separator reheaters (MSRs), condenses in the condenser, and returns via regenerative feedwater heaters.

Because the primary coolant remains subcooled across the average core channel, fission products remain tightly confined behind three physical barriers: the $\text{UO}_2$ ceramic matrix, sealed Zircaloy-4 cladding, and the thick-walled steel primary pressure boundary.

---

## 1.2 HPR1000 (华龙一号) Reference Thermal-Hydraulic Specification

Our simulator is anchored to a **3-loop HPR1000-class PWR** with 177 AFA-3G $17 \times 17$ fuel assemblies:

| Parameter | Symbol | Reference Value | Engineering Significance |
| :--- | :---: | :---: | :--- |
| Rated Core Thermal Power | $Q_{\text{th}}$ | $3050\text{ MW}_{\text{th}}$ | Electric output $\sim 1150\text{ MW}_e$ ($\eta_{\text{th}} \approx 37.7\%$) |
| Fuel-Pin Heat Fraction | $f_{\text{fuel}}$ | $0.974$ | $2.6\%$ deposited directly via $\gamma$/neutron moderation |
| Fuel Assemblies × Rods | $N_{\text{assy}} \times N_r$ | $177 \times 264 = 46{,}728$ | $289 - 24$ guide thimbles $- 1$ instrumentation tube |
| Active Fuel Height | $H$ | $3.66\text{ m}$ | Chopped-cosine axial power distribution |
| Primary Operating Pressure | $P$ | $15.5\text{ MPa}$ | $T_{\text{sat}} = 344.79^\circ\text{C}$ (IAPWS-IF97) |
| Core Inlet / Avg Exit Temp | $T_{\text{in}} \to T_{\text{out}}$ | $291.5^\circ\text{C} \to 326.4^\circ\text{C}$ | Core temperature rise $\Delta T_{\text{avg}} = 34.9^\circ\text{C}$ |
| Active Core Mass Flow | $\dot{m}_{\text{core}}$ | $14{,}800\text{ kg/s}$ | $\sim 95\%$ of total 3-RCP flow ($\sim 5\%$ core bypass) |
| Core-Average Linear Heat Rate | $\bar{q}'$ | $17.37\text{ kW/m}$ | Peak hot-rod LHGR $q'_{\max} = 40.21\text{ kW/m}$ |

---

## 1.3 Steady-State Primary Energy Conservation

Integrating the steady-state 1D enthalpy equation over a closed single subchannel of mass flow rate $\dot{m}_{\text{ch}} = \dot{m}_{\text{core}} / N_{\text{rods}} = 0.3167\text{ kg/s}$ gives:

$$\dot{m}_{\text{ch}} \frac{dh(z)}{dz} = q'(z) \quad \Longrightarrow \quad h(z) = h_{\text{in}} + \frac{1}{\dot{m}_{\text{ch}}} \int_0^z q'(z')\,dz'$$

Because pressurized water near $300\text{–}345^\circ\text{C}$ exhibits strong **pseudocritical specific-heat enhancement** ($c_p$ rises from $5.29\text{ kJ/(kg}\cdot\text{K)}$ at $291.5^\circ\text{C}$ to $8.65\text{ kJ/(kg}\cdot\text{K)}$ at $T_{\text{sat}} = 344.79^\circ\text{C}$), accurate PWR thermal-hydraulics must integrate **specific enthalpy $h(z)$** rather than assuming constant $c_p$, and then invert $T_b(z) = T(P, h(z))$ using IAPWS-IF97 water properties.

### Worked HPR1000 Average-Channel Check
- Channel thermal power transferred from the average rod:
  $$Q_{\text{ch,avg}} = \bar{q}' H = 17.37\text{ kW/m} \times 3.66\text{ m} = 63.57\text{ kW}$$
- Enthalpy rise across the average channel:
  $$\Delta h_{\text{avg}} = \frac{Q_{\text{ch,avg}}}{\dot{m}_{\text{ch}}} = \frac{63.57\text{ kW}}{0.3167\text{ kg/s}} = 200.7\text{ kJ/kg}$$
- With $h_{\text{in}}(15.5\text{ MPa}, 291.5^\circ\text{C}) = 1294.1\text{ kJ/kg}$, the exit enthalpy is $h_{\text{out}} = 1494.8\text{ kJ/kg}$, corresponding to $T_{\text{out,avg}} = 326.38^\circ\text{C}$ and an average subcooling margin $\Delta T_{\text{sub}} = 18.41^\circ\text{C}$ below $T_{\text{sat}}$.

---

## 1.4 Thermodynamic Cycle Efficiency & Carnot Ceiling

With steam generator saturation temperature $T_H \approx 556\text{ K}$ ($283^\circ\text{C}$) and condenser rejection temperature $T_C \approx 308\text{ K}$ ($35^\circ\text{C}$), the Carnot ceiling is:

$$\eta_{\text{Carnot}} = 1 - \frac{T_C}{T_H} = 1 - \frac{308}{556} = 44.6\%$$

Modern Generation III+ PWRs like HPR1000 achieve gross thermal efficiency $\eta_{\text{th}} \approx 37\text{–}38\%$ ($\sim 84\%$ of the Carnot ideal limit) through multi-stage regenerative feedwater heating and moisture separation/reheating.

![Figure 1: HPR1000 Hot-Channel Axial Temperature Profiles](../assets/figures/01-axial-temperature-profiles.svg)

---

## 1.5 Key Takeaways
- Operating at $15.5\text{ MPa}$ raises $T_{\text{sat}}$ to $344.79^\circ\text{C}$, allowing high primary heat transfer density while keeping the bulk core coolant subcooled.
- Enthalpy integration $\dot{m}\,\Delta h = \int q'(z)\,dz$ with temperature-dependent $c_p(P, T)$ is essential because water's $c_p$ increases by $+64\%$ between inlet and saturation.
- Every $10^\circ\text{C}$ increase in primary hot-leg temperature boosts secondary steam pressure and Rankine efficiency, directly trading off against the **DNBR thermal safety margin** studied in Chapter 5.
