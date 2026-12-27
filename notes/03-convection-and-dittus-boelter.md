# Chapter 03 · Subchannel Forced Convection & Dittus–Boelter Correlation
> **第三章 · 子通道强迫对流换热与 Dittus–Boelter 关联式** · References: 于平安等《核反应堆热工分析》(第三版) 第4–5章 · Todreas–Kazimi Vol. I, Ch. 9–10

## 3.1 Square-Lattice Subchannel Hydraulic Geometry

In a $17 \times 17$ PWR fuel assembly, cylindrical fuel rods of outer diameter $D_{co} = 9.50\text{ mm}$ are arranged on a square pitch $p = 12.60\text{ mm}$. Isolating one interior unit cell (either centered on a rod or bounded by four adjacent rod centers) gives identical cross-sectional hydraulic invariants:

- **Flow Area**:
  $$A_f = p^2 - \frac{\pi}{4} D_{co}^2 = (12.60)^2 - \frac{\pi}{4}(9.50)^2 = 87.88\text{ mm}^2 = 8.788 \times 10^{-5}\text{ m}^2$$
- **Wetted & Heated Perimeter**:
  $$P_w = P_h = \pi D_{co} = \pi (9.50\text{ mm}) = 29.85\text{ mm}$$
- **Equivalent Hydraulic Diameter**:
  $$D_h = \frac{4 A_f}{P_w} = \frac{4 \times 87.88}{29.85} = 11.78\text{ mm}$$

With per-rod mass flow $\dot{m}_{\text{ch}} = 0.3167\text{ kg/s}$, the subchannel **mass flux** is:

$$G = \frac{\dot{m}_{\text{ch}}}{A_f} = 3604.2\ \frac{\text{kg}}{\text{m}^2\cdot\text{s}}$$

At bulk coolant density $\rho \approx 705\text{ kg/m}^3$, this corresponds to a fierce axial coolant velocity $v = G / \rho \approx 5.11\text{ m/s}$ — high enough to sustain vigorous turbulence while staying below flow-induced vibration and grid-to-rod fretting wear thresholds.

---

## 3.2 Dimensionless Hydrodynamic & Thermal Groups

Turbulent forced convection in pressurized light water is governed by three dimensionless numbers evaluated at local bulk fluid properties $(\mu_b, c_{p,b}, k_b)$:

1. **Reynolds Number** (ratio of inertial to viscous forces):
   $$\text{Re} = \frac{G D_h}{\mu_b} = \frac{3604.2 \times 0.01178}{8.50 \times 10^{-5}} \approx 5.00 \times 10^5$$
   This lies deep in the fully developed turbulent regime ($\text{Re} \gg 10^4$).
2. **Prandtl Number** (ratio of momentum diffusivity to thermal diffusivity):
   $$\text{Pr} = \frac{c_{p,b}\,\mu_b}{k_b} \approx 0.84 \text{ (inlet)} \longrightarrow 1.25 \text{ (near saturation)}$$
   Because $\text{Pr} \approx 1$, the hydrodynamic and thermal boundary layers have nearly equal thickness.
3. **Nusselt Number** (dimensionless wall heat transfer gradient):
   $$\text{Nu} = \frac{h_{\text{1}\phi} D_h}{k_b}$$

---

## 3.3 The Dittus–Boelter Correlation & Rod-Bundle Corrections

For fully developed turbulent flow inside heated channels ($\text{Re} > 10^4$, $0.7 \le \text{Pr} \le 160$, $L/D_h > 60$), the **Dittus–Boelter (1930)** correlation predicts:

$$\text{Nu} = 0.023\,\text{Re}^{0.8}\,\text{Pr}^{0.4}$$

Evaluating at typical HPR1000 mid-core conditions ($\text{Re} = 5.0 \times 10^5$, $\text{Pr} = 0.90$, $k_b = 0.541\text{ W/(m}\cdot\text{K)}$):

$$\text{Nu} = 0.023 \times (5.0 \times 10^5)^{0.8} \times (0.90)^{0.4} \approx 797$$
$$h_{\text{1}\phi} = \frac{797 \times 0.541}{0.01178} \approx 36{,}600\ \frac{\text{W}}{\text{m}^2\cdot\text{K}}$$

### Rod-Bundle Geometry Refinements (Weisman & Presser)
Because a square rod bundle has a higher open pitch-to-diameter ratio ($p/D = 12.6/9.5 = 1.326$) than a circular pipe, **Weisman (1959)** proposed replacing $0.023$ with:

$$C_{\text{Weisman}} = 0.042\,(p/D) - 0.024 = 0.042(1.326) - 0.024 = 0.0317$$

Using conservative Dittus–Boelter ($C = 0.023$) slightly under-predicts single-phase HTC, which conservatively **over-predicts cladding temperature** in single-phase zones — a classic nuclear safety analysis convention. Meanwhile, **mixing-vane spacer grids** installed every $\sim 0.5\text{ m}$ axially disrupt the thermal boundary layer and enhance local heat transfer and cross-flow enthalpy mixing.

---

## 3.4 Axial Cladding Surface Temperature in Single-Phase Flow

In the lower core before boiling onset, Newton's law of cooling yields:

$$T_{co}(z) = T_b(z) + \frac{q''(z)}{h_{\text{1}\phi}(z)}, \qquad q''(z) = \frac{q'(z)}{\pi D_{co}}$$

For a chopped-cosine axial heat flux $q''(z) = q''_{\max}\cos\!\left(\frac{\pi(z - H/2)}{H_e}\right)$ with constant $h_{\text{1}\phi}$ and $c_p$, differentiating $T_{co}(z)$ with respect to $z$ yields the classic analytical location of peak cladding temperature in single-phase convection:

$$\tan\!\left(\frac{\pi(z_{\max} - H/2)}{H_e}\right) = \frac{\pi D_{co}\, h_{\text{1}\phi}\, H_e}{\pi \dot{m}_{\text{ch}} c_p} \quad \Longrightarrow \quad z_{\max} > \frac{H}{2}$$

Thus even **before** boiling begins, the peak cladding temperature shifts into the **upper half of the core** because bulk coolant temperature $T_b(z)$ continues climbing past the core midplane!

---

## 3.5 Frictional Pressure Drop Across the Core

Core hydraulic resistance determines RCP pumping power and natural-circulation flow rate during transients. Using the Darcy–Weisbach equation with the McAdams turbulent friction factor $f = 0.184\,\text{Re}^{-0.2}$:

$$\Delta P_{\text{fric}} = f \frac{H}{D_h} \frac{G^2}{2\rho} \approx 0.0133 \times \frac{3.66}{0.01178} \times \frac{3604^2}{2 \times 705} \approx 38\text{ kPa}$$

Adding form losses from 8–10 mixing-vane spacer grids ($K_{\text{grid}} \approx 0.8\text{–}1.2$ each), inlet/outlet nozzles, and hydrostatic head gives a total core pressure drop of $\sim 0.18\text{–}0.24\text{ MPa}$ — a key parameter in pump coastdown modeling.
