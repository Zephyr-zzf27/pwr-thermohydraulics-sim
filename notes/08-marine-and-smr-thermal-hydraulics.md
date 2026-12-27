# Chapter 08 · Marine Nuclear Propulsion & Integral SMR Thermal-Hydraulics
> **第八章 · 船用核动力与一体化小型堆（SMR）热工水力特色** · References: 于平安等《核反应堆热工分析》(第三版) · Harbin Engineering University "三海一核" Curriculum

## 8.1 From Land-Based Gigawatt PWRs to Integral SMRs & Marine Reactors

While gigawatt land-based PWRs like **HPR1000** ($3050\text{ MW}_{\text{th}}$) optimize economy of scale via three external steam-generator loops, **Marine Nuclear Propulsion Systems** (nuclear icebreakers, floating nuclear power plants, naval propulsion) and **Integral Small Modular Reactors (iPWRs / SMRs)** such as **ACP100 (玲龙一号)** and **RITM-200** confront fundamentally different thermal-hydraulic design constraints:

| Design Feature | Gigawatt Land PWR (HPR1000) | Integral SMR / Marine PWR |
| :--- | :--- | :--- |
| Primary Layout | Dispersed 3-loop (hot/cold leg piping) | **Integral RPV** (once-through helical SGs & pressurizer inside vessel) |
| Large-Break LOCA | Design-basis guillotine break of 750 mm cold leg | **Eliminated by design** (no large primary loop pipes!) |
| Core Height & Power Density | $H = 3.66\text{ m}$, $\sim 105\text{ kW/L}$ | Compact $H = 1.5\text{–}2.2\text{ m}$, high maneuverability / load-following |
| Decay Heat Removal | Active + passive emergency feedwater / PRHR | **100% Passive** natural circulation + containment condensation pool |
| Gravity / Inertial Frame | Constant vertical $\vec{g} = -g\hat{z}$ | **Time-varying ocean motion** (rolling, pitching, heaving, inclining!) |

---

## 8.2 Natural Circulation Driving Head in Passive SMRs

For passive decay heat removal or natural-circulation SMR operation (e.g., NuScale, MASLWR, or marine shutdown cooling), the steady-state mass flow rate $\dot{m}_{\text{nc}}$ is determined by balancing the **thermal buoyancy head** against total loop frictional + form pressure drop:

$$\Delta P_{\text{buoy}} = \left(\rho_{\text{cold}} - \rho_{\text{hot}}\right) g\,\Delta Z_{\text{th}} = \frac{\dot{m}_{\text{nc}}^2}{2\rho_0} \sum_i \left(\frac{f_i L_i}{D_{h,i}} + K_i\right) \frac{1}{A_i^2}$$

Using the Boussinesq thermal expansion relation $\rho_{\text{cold}} - \rho_{\text{hot}} \approx \rho_0 \beta_T \Delta T_{\text{core}}$ and energy balance $Q = \dot{m}_{\text{nc}} c_p \Delta T_{\text{core}}$ yields the classic **cubic-root natural circulation scaling law**:

$$\dot{m}_{\text{nc}} \propto \left( \frac{\rho_0^2 \beta_T g\,\Delta Z_{\text{th}}\, Q}{c_p \, R_{\text{loop}}} \right)^{1/3}$$

where $\Delta Z_{\text{th}}$ is the vertical elevation separation between the thermal center of the steam generator (heat sink) and the reactor core (heat source). Maximizing $\Delta Z_{\text{th}}$ inside a compact tall integral RPV — while minimizing core & riser form loss $R_{\text{loop}}$ — enables robust **passive safety without external AC power**.

---

## 8.3 Ocean-Motion Thermal-Hydraulics (Rolling, Pitching & Heaving)

A hallmark research strength of **Harbin Engineering University (哈尔滨工程大学, "三海一核")** is analyzing how six-degree-of-freedom (6-DOF) ship motions perturb marine reactor thermal-hydraulics and CHF margins:

### 1. Heaving Motion (Vertical Acceleration Oscillation)
When a vessel heaves vertically with amplitude $A_h$ and angular frequency $\omega_h$, the effective gravitational acceleration inside the reactor vessel oscillates as:

$$g_{\text{eff}}(t) = g - A_h \omega_h^2 \sin(\omega_h t)$$

- During the downward-accelerating half-cycle ($g_{\text{eff}} < g$), buoyancy force drops — weakening natural circulation flow and **lowering bubble detachment velocity** from heated fuel rods!
- Consequently, **heaving motion induces periodic oscillations in subchannel flow rate and decreases Critical Heat Flux ($q''_{\text{CHF}}$) by up to $10\text{–}25\%$** at low-flow / natural-circulation conditions!

### 2. Rolling & Inclination (Tilted Core Axis)
Under sustained list angle $\theta_0$ or sinusoidal rolling $\theta(t) = \theta_{\max}\sin(\omega_r t)$:
- The axial component of gravity drops to $g\cos\theta(t)$, reducing the buoyancy driving head $\Delta P_{\text{buoy}} \propto \cos\theta$.
- **Centrifugal & tangential inertial forces** drive secondary cross-flows across open rod-bundle subchannels and cause **two-phase stratification** (bubbles migrate preferentially toward the upward-facing side of inclined fuel rods!), creating asymmetric circumferential cladding hot spots and premature local DNB!

---

## 8.4 Implications for Marine & SMR Safety Margins

Because ocean motions introduce oscillatory flow perturbations and asymmetrical vapor accumulation:
1. Marine PWRs typically design with **higher steady-state MDNBR margins** (e.g., $\text{MDNBR} > 2.0\text{–}2.5$ at rated power) and tighter core power-peaking control than equivalent land-based plants.
2. Transient safety codes for floating nuclear power plants (FNPPs) must couple **6-DOF ship hydrodynamics** directly into the 1D/3D two-fluid momentum equations ($\vec{g} \to \vec{g}_{\text{eff}}(\vec{r}, t) - \vec{a}_{\text{frame}} - 2\vec{\omega}\times\vec{v} - \vec{\omega}\times(\vec{\omega}\times\vec{r})$) and incorporate motion-corrected CHF correlations!
3. The modular architecture of `pwr-thermohydraulics-sim` (`water_props.py` $\to$ `subchannel.py` $\to$ `dnbr.py` $\to$ `transient.py`) provides a clean, transparent Python & Web foundation that can be directly extended to oscillatory $g_{\text{eff}}(t)$ natural-circulation transients and compact helical-coil SMR cores.
