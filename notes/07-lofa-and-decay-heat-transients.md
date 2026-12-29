# Chapter 07 · Loss-of-Flow Accident (LOFA), Pump Coastdown & Decay Heat Transients
> **第七章 · 失流事故（LOFA）、主泵惰转与衰变热瞬态分析** · References: 于平安等《核反应堆热工分析》(第三版) 第9章 · Todreas–Kazimi Vol. I–II · ANSI/ANS-5.1 · 10 CFR 50.46

## 7.1 Anatomy of a Complete Loss of Forced Flow (LOFA)

A **Complete Loss of Forced Reactor Coolant Flow (LOFA)** occurs when electrical power to all Reactor Coolant Pumps (RCPs) is lost simultaneously. Why doesn't the core immediately experience catastrophic DNB? Three engineered physics barriers work in tandem:

1. **RCP Flywheel Rotational Inertia**: Heavy forged steel flywheels mounted on each RCP shaft store tens of megajoules of kinetic energy, forcing primary coolant flow to coast down gradually rather than halting instantaneously.
2. **Fast Reactor Protection System (RPS) SCRAM**: Under-voltage / low-flow detectors trip the control rod drive mechanisms within $\Delta t_{\text{trip}} \approx 1.5\text{–}2.0\text{ s}$, inserting $-7000\text{ pcm}$ ($\approx -10\text{ dollars}$, i.e. $-10\,\beta_{\text{eff}}$) of negative reactivity via gravity-dropped $\text{Ag–In–Cd}$ / $\text{B}_4\text{C}$ control rods.
3. **Passive Natural Circulation**: After forced flow coasts down, density difference between hot water in the core ($\rho_{\text{hot}} \approx 660\text{ kg/m}^3$) and cooled water in the elevated steam generator tubes ($\rho_{\text{cold}} \approx 745\text{ kg/m}^3$) drives steady buoyancy-powered circulation ($\dot{m}_{\text{nc}} \approx 5\text{–}7\%$ of nominal flow), easily carrying away long-term fission-product decay heat!

---

## 7.2 Pump Flywheel Coastdown Hydrodynamics

Neglecting pump friction relative to loop quadratic hydraulic drag ($\Delta P_{\text{loop}} \propto \dot{m}^2$), angular momentum conservation on the pump rotor + fluid inertia yields:

$$\frac{d\dot{m}}{dt} = -\frac{\dot{m}^2}{\tau_p\,\dot{m}_0} \quad \Longrightarrow \quad \frac{\dot{m}_{\text{forced}}(t)}{\dot{m}_0} = \frac{1}{1 + (t - t_{\text{LOFA}}) / \tau_p}$$

Blending smoothly into the asymptotic natural-circulation flow fraction $f_{\text{nc}} \approx 0.06$:

$$\frac{\dot{m}(t)}{\dot{m}_0} = f_{\text{nc}} + \frac{1 - f_{\text{nc}}}{1 + (t - t_{\text{LOFA}}) / \tau_p}, \qquad \tau_p \approx 11.0\text{ s}$$

At $t = t_{\text{LOFA}} + 11\text{ s}$, coolant flow is still at **$53\%$** of rated flow — buying precious seconds for control-rod insertion and fuel stored-energy removal.

---

## 7.3 Way–Wigner & ANSI/ANS-5.1 Fission Product Decay Heat

Even after prompt fission chains terminate ($k_{\text{eff}} < 0.93$), radioactive $\beta^-$ and $\gamma$ decay of accumulated fission products continues releasing substantial thermal power!

- **Classic Way–Wigner (1948) Formula** (operating duration $T_0$, shutdown time $t_s$):
  $$\frac{P_{\text{decay}}(t_s)}{P_0} = 0.0622 \left[ t_s^{-0.2} - (t_s + T_0)^{-0.2} \right]$$
- **ANSI/ANS-5.1 Multi-Exponential Representation** (implemented in `thermo/transient.py`):
  $$\frac{P_{\text{decay}}(t_s)}{P_0} = \sum_{k=1}^{5} A_k e^{-\lambda_k t_s}$$
  yielding **$6.6\%$** at $t_s = 0\text{ s}$ ($201\text{ MW}_{\text{th}}$ for HPR1000!), **$4.8\%$** at $10\text{ s}$, **$3.5\%$** at $60\text{ s}$, and **$\sim 1.0\%$** at $1\text{ hour}$ ($30\text{ MW}_{\text{th}}$ — still requiring continuous heat removal!).

---

## 7.4 Fuel-Pin Stored Energy & Thermal Inertia Lag ($\tau_f$)

Because $\text{UO}_2$ sits at a volume-averaged temperature of $\sim 1100\text{–}1300^\circ\text{C}$ during full-power operation, it stores immense sensible heat! A lumped energy balance across the fuel pellet and cladding gives the **fuel thermal time constant**:

$$\tau_f = C'_f R'_{\text{th}} = \left(\pi r_f^2 \rho_{\text{UO}_2} c_{p,\text{UO}_2}\right) \left(\frac{1}{8\pi k_{\text{UO}_2}} + \frac{1}{2\pi r_f h_{\text{gap}}} + \frac{\ln(r_{co}/r_{ci})}{2\pi k_{\text{Zr4}}} + \frac{1}{2\pi r_{co} h_{\text{conv}}}\right) \approx 3.81\text{ s}$$

$$\tau_f \frac{dq''_{\text{surf}}}{dt} + q''_{\text{surf}}(t) = q''_{\text{nuc}}(t)$$

### Why MDNBR Hits a Minimum *After* SCRAM!
Look closely at **Figure 4(a)–(b)**:
- RCP trip occurs at $t = 2.0\text{ s}$; auto-SCRAM drops nuclear fission power sharply at $t = 3.8\text{ s}$.
- Yet **surface heat flux $q''_{\text{surf}}(t)$ lags nuclear power by $\tau_f \approx 3.8\text{ s}$** while primary flow is already falling!
- Consequently, **MDNBR dips from $2.61$ down to a minimum of $2.14$ at $t = 4.0\text{ s}$** (safely above the $1.30$ limit!), before stored thermal energy bleeds out and MDNBR surges above $10.0$ into safe natural-circulation cooldown.
- By stark contrast, in an **unmitigated ATWS (no SCRAM)**, heat flux remains at $100\%$ as flow decays, smashing through $\text{MDNBR} = 1.0$, triggering insulating vapor-film boiling, and driving Peak Cladding Temperature above the **$1204^\circ\text{C}$ ($2200^\circ\text{F}$) 10 CFR 50.46 ECCS acceptance limit**!

![Figure 4: LOFA Pump Coastdown & SCRAM vs ATWS Transient](../assets/figures/04-lofa-scram-transient.svg)
