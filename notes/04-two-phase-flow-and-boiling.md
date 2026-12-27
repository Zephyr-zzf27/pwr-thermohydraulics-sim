# Chapter 04 · Two-Phase Flow, Boiling Curve & Subcooled Nucleate Boiling
> **第四章 · 两相流动、沸腾曲线与过冷核态沸腾** · References: 于平安等《核反应堆热工分析》(第三版) 第6–7章 · Todreas–Kazimi Vol. I, Ch. 11–12

## 4.1 The Nukiyama Boiling Curve & Heat-Flux-Controlled Crisis

Nuclear fuel rods are **heat-flux-controlled** (fission rate sets $q''$ independently of wall temperature $T_w$), NOT temperature-controlled! Walking up the classic **Nukiyama boiling curve** of $q''$ vs. wall superheat $\Delta T_{\text{sat}} = T_w - T_{\text{sat}}$ reveals four distinct regimes:

1. **Single-Phase Forced Convection** ($T_w < T_{\text{ONB}}$): Heat transfers via turbulent liquid eddies ($q'' \propto \Delta T$).
2. **Subcooled & Saturated Nucleate Boiling** ($T_{\text{ONB}} \le T_w < T_{\text{CHF}}$): Microscopic vapor bubbles nucleate inside $\mu\text{m}$-scale surface cavities on the Zircaloy-4 cladding, grow by absorbing latent heat $h_{fg}$, detach (or collapse back into the subcooled core liquid), and induce intense **micro-convection agitation**. Wall heat transfer becomes extraordinarily efficient ($q'' \propto \Delta T_{\text{sat}}^{2\text{ to }4}$), clamping $T_{co}$ just $2\text{–}5^\circ\text{C}$ above $T_{\text{sat}}$!
3. **Critical Heat Flux (CHF / DNB)** ($q'' = q''_{\text{CHF}}$): Vapor generation becomes so dense that bubbles coalesce into an insulating vapor film blanketing the cladding surface.
4. **Film Boiling Jump (Burnout)**: Because nuclear fission continues imposing $q''$ across the low-conductivity vapor blanket ($h_{\text{film}} \sim 900\text{ W/(m}^2\cdot\text{K)}$ vs. $h_{\text{NB}} \sim 10^5\text{ W/(m}^2\cdot\text{K)}$), cladding temperature jumps discontinuously by **$+600\text{ to }+1200^\circ\text{C}$** — risking Zircaloy oxidation, embrittlement, and clad failure!

---

## 4.2 Thermodynamic Equilibrium Quality $x_e(z)$

Across a heated PWR channel, the **thermodynamic equilibrium quality** is defined purely from bulk enthalpy $h(z)$:

$$x_e(z) = \frac{h(z) - h_f(P)}{h_{fg}(P)}$$

- $x_e < 0$: **Subcooled liquid** ($T_b < T_{\text{sat}}$). At HPR1000 inlet ($15.5\text{ MPa}, 291.5^\circ\text{C}$), $x_{e,\text{in}} = (1294.1 - 1629.9)/966.4 = -0.347$.
- $0 \le x_e \le 1$: **Saturated two-phase mixture** ($T_b = T_{\text{sat}}$).

Crucially, **actual flowing vapor quality $x(z)$ can be positive even when $x_e(z) < 0$**! Whenever the cladding outer surface exceeds $T_{\text{sat}}$ by a few degrees while bulk water remains subcooled, bubbles nucleate along the heated wall — this is **Subcooled Nucleate Boiling (SNB)**, which occurs routinely in the upper half of a PWR hot channel!

---

## 4.3 Onset of Nucleate Boiling (ONB) & Thom / Jens–Lottes Correlations

### Bergles–Rohsenow ONB Criterion
Nucleation begins when the liquid thermal boundary layer temperature profile becomes tangent to the Clausius–Clapeyron bubble-equilibrium superheat curve:

$$q''_{\text{ONB}} = 1082\,P_{\text{bar}}^{1.156}\left(1.8\,\Delta T_{\text{sat,ONB}}\right)^{2.16 / P_{\text{bar}}^{0.0234}} \quad [\text{W/m}^2]$$

### Fully Developed Nucleate Boiling Wall Superheat
Once nucleate boiling dominates wall heat transfer, wall superheat $\Delta T_{\text{sat}} = T_{co} - T_{\text{sat}}$ becomes nearly independent of bulk velocity and subcooling, following two landmark high-pressure water correlations:

1. **Thom Correlation (1965)** — preferred for modern PWR design ($5\text{–}17\text{ MPa}$):
   $$\Delta T_{\text{sat,Thom}} = 22.65 \left(\frac{q''}{10^6}\right)^{0.5} \exp\!\left(-\frac{P}{8.7}\right) \quad [^\circ\text{C}]$$
2. **Jens–Lottes Correlation (1951)** — classic early PWR correlation:
   $$\Delta T_{\text{sat,JL}} = 25.0 \left(\frac{q''}{10^6}\right)^{0.25} \exp\!\left(-\frac{P}{6.2}\right) \quad [^\circ\text{C}]$$

where $q''$ is in $\text{W/m}^2$ and $P$ is in $\text{MPa}$.

### HPR1000 Hot-Channel Benchmark Calculation
At the hot-pin peak ($q''_{\max} = 1.347\text{ MW/m}^2$, $P = 15.5\text{ MPa}$, $T_{\text{sat}} = 344.79^\circ\text{C}$):
- **Thom**: $\Delta T_{\text{sat}} = 22.65 \sqrt{1.347}\,e^{-15.5/8.7} = 4.43^\circ\text{C} \implies T_{co,\max} = 349.22^\circ\text{C}$.
- **Jens–Lottes**: $\Delta T_{\text{sat}} = 25.0 (1.347)^{0.25}\,e^{-15.5/6.2} = 2.21^\circ\text{C} \implies T_{co,\max} = 347.00^\circ\text{C}$.
- **ONB Elevation**: In our HPR1000 hot channel, single-phase $T_{co,\text{1}\phi}(z)$ crosses $T_{\text{sat}} + \Delta T_{\text{sat,Thom}}$ at **$z_{\text{ONB}} = 1.56\text{ m}$ ($z/H = 0.425$)**, clamping the cladding surface cleanly around $347\text{–}349^\circ\text{C}$ all the way to core exit!

---

## 4.4 Engineering Significance of Subcooled Boiling in PWRs

- **Beneficial Heat Transfer Clamping**: Nucleate boiling keeps cladding outer temperature virtually flat near $349^\circ\text{C}$ despite high local heat flux, limiting Zircaloy corrosion rate.
- **Crud-Induced Power Shift (CIPS / AOA)**: Prolonged subcooled boiling concentrates dissolved boric acid ($\text{H}_3\text{BO}_3$) and corrosion products (nickel ferrite "crud") inside boiling chimneys on upper-core rods. Boron hideout absorbs thermal neutrons in the upper half of the core, depressing top-core flux and creating **Axial Offset Anomaly (AOA)** — a primary motivation for careful PWR primary water chemistry control and subcooled-boiling modeling.
- **Two-Phase Void Reactivity Feedback**: Even small subcooled boiling void fractions ($\alpha \approx 1\text{–}3\%$) reduce moderator density, providing an instantaneous **negative reactivity feedback** stabilizing PWR core power.
