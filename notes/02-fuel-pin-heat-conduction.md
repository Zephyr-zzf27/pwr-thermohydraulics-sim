# Chapter 02 · Cylindrical Fuel Pin Heat Conduction & Conductivity Integral
> **第二章 · 圆柱形燃料棒导热与热导率积分** · References: 于平安等《核反应堆热工分析》(第三版) 第3章 · Todreas–Kazimi Vol. I, Ch. 8 · Fink (2000)

## 2.1 Multi-Layer Thermal Resistance Stack of a PWR Fuel Rod

Inside a standard $17 \times 17$ PWR fuel pin, fission energy generated volumetrically inside sintered uranium dioxide ($\text{UO}_2$) pellets must traverse **four concentric thermal resistances** before entering the bulk subcooled coolant:

1. **$\text{UO}_2$ Ceramic Fuel Pellet** ($0 \le r \le r_f = 4.095\text{ mm}$): Low ceramic thermal conductivity ($k_{\text{UO}_2} \approx 2.1\text{–}4.8\text{ W/(m}\cdot\text{K)}$) produces the largest temperature drop ($\sim 75\%$ of total $T_{cl} - T_b$).
2. **Helium-Filled Pellet–Cladding Gap** ($r_f \to r_{ci} = 4.180\text{ mm}$, $\delta_{\text{gap}} = 85\ \mu\text{m}$): Narrow gas gap governed by effective gap conductance $h_{\text{gap}} \approx 5000\text{–}10000\text{ W/(m}^2\cdot\text{K)}$ (conduction through He/fission gas + radiation + contact spots).
3. **Zircaloy-4 Metallic Cladding** ($r_{ci} \le r \le r_{co} = 4.750\text{ mm}$, $t_c = 0.57\text{ mm}$): Higher metallic conductivity ($k_{\text{Zr4}} \approx 16.5\text{ W/(m}\cdot\text{K)}$) yields a modest $\sim 50^\circ\text{C}$ drop.
4. **Wall-to-Coolant Convection / Boiling Film** ($r \ge r_{co}$): Intense turbulent forced convection or subcooled nucleate boiling ($h_{\text{eff}} \sim 35\text{–}80\text{ kW/(m}^2\cdot\text{K)}$) keeps cladding outer surface within a few degrees of $T_{\text{sat}}$.

---

## 2.2 Cylindrical Heat Conduction Equation in the $\text{UO}_2$ Pellet

Neglecting axial conduction (since $H/r_f \approx 900 \gg 1$), the steady-state radial heat conduction equation with uniform volumetric heat generation $q''' = q' / (\pi r_f^2)$ and temperature-dependent conductivity $k_{\text{UO}_2}(T)$ is:

$$\frac{1}{r} \frac{d}{dr} \left[ r\, k_{\text{UO}_2}(T) \frac{dT}{dr} \right] + q''' = 0$$

Applying centerline symmetry $\left.\frac{dT}{dr}\right|_{r=0} = 0$, integrating once gives the radial heat flux $q''(r) = -k_{\text{UO}_2}(T)\frac{dT}{dr} = \frac{q''' r}{2}$. Separating variables and integrating from radial position $r$ to the pellet surface $r_f$ yields the **Kirchhoff Conductivity Integral**:

$$\int_{T_{fs}}^{T(r)} k_{\text{UO}_2}(T')\,dT' = \frac{q'''}{4}\left(r_f^2 - r^2\right) = \frac{q'}{4\pi}\left(1 - \frac{r^2}{r_f^2}\right)$$

Evaluating at the centerline ($r = 0$) reveals a celebrated invariant of nuclear fuel design:

$$\int_{T_{fs}}^{T_{cl}} k_{\text{UO}_2}(T')\,dT' = \frac{q'}{4\pi}$$

> **Remarkable Geometric Invariance**: For fixed surface temperature $T_{fs}$ and linear heat generation rate $q'$ [W/m], the peak fuel centerline temperature $T_{cl}$ is **independent of the fuel pellet radius $r_f$**! Shrinking the pellet diameter lowers the surface heat flux $q'' = q'/(\pi D_{co})$ needed for DNBR margin only when $q'$ is also reduced by using more, thinner rods per assembly (the shift from $15 \times 15$ to $17 \times 17$ PWR lattices).

---

## 2.3 Fink (2000) Temperature-Dependent $\text{UO}_2$ Thermal Conductivity

For $95\%$ theoretical-density unirradiated $\text{UO}_2$ ($t = T[\text{K}] / 1000$), Fink's widely adopted correlation captures two competing solid-state heat transport mechanisms:

$$k_{\text{UO}_2}(T) = \underbrace{\frac{100}{7.5408 + 17.692\,t + 3.6142\,t^2}}_{\text{Lattice phonon scattering (decreases with }T)} + \underbrace{\frac{6400}{t^{5/2}} \exp\!\left(-\frac{16.35}{t}\right)}_{\text{Small-polaron / electronic upturn } (>1900\text{ K})} \quad \left[\frac{\text{W}}{\text{m}\cdot\text{K}}\right]$$

In `thermo/subchannel.py`, the conductivity integral $\int_{T_{fs}}^{T} k_{\text{UO}_2}(T')\,dT'$ is integrated via 8-point Gauss–Legendre quadrature and inverted via Newton–Raphson using the exact derivative $dI/dT = k_{\text{UO}_2}(T) > 0$.

---

## 2.4 Gap Conductance & Zircaloy-4 Cladding Conduction

Moving radially outward from the pellet surface:

- **Helium Gap Temperature Jump**:
  $$T_{fs} - T_{ci} = \frac{q'}{2\pi r_f h_{\text{gap}}}$$
  At $q'_{\max} = 40.21\text{ kW/m}$, $r_f = 4.095\text{ mm}$, and $h_{\text{gap}} = 6000\text{ W/(m}^2\cdot\text{K)}$, the gap alone accounts for $\Delta T_{\text{gap}} = 260.5^\circ\text{C}$ across just $85\ \mu\text{m}$! Fission-gas release (Xe, Kr with much lower conductivity than He) degrades $h_{\text{gap}}$ at high burnup, whereas pellet thermal expansion and cladding creep-down partially close the gap.
- **Cladding Cylindrical Logarithmic Profile** (source-free hollow cylinder):
  $$T_{ci} - T_{co} = \frac{q'}{2\pi \bar{k}_{\text{Zr4}}} \ln\!\left(\frac{r_{co}}{r_{ci}}\right)$$
  With MATPRO Zircaloy-4 conductivity $k_{\text{Zr4}}(T) \approx 16.5\text{ W/(m}\cdot\text{K)}$ and $\ln(4.75/4.18) = 0.1278$, $\Delta T_{\text{clad}} = 49.5^\circ\text{C}$.

![Figure 2: Radial Fuel Pin Temperature Profile & Thermal Resistance Stack](../assets/figures/02-radial-fuel-pin-profile.svg)

---

## 2.5 Fuel Centerline Melt Margin

Unirradiated $\text{UO}_2$ melts at $\sim 2840^\circ\text{C}$ (decreasing roughly $32^\circ\text{C}$ per $10\text{ GWd/tU}$ burnup). Nuclear design criteria enforce $T_{cl,\max} < 2800^\circ\text{C}$ (and typically $< 2590^\circ\text{C}$ for high-burnup irradiated fuel). In our nominal HPR1000 hot pin ($q'_{\max} = 40.21\text{ kW/m}$):

| Interface | Temperature | Layer Drop $\Delta T$ | Share of Total $\Delta T$ |
| :--- | :---: | :---: | :---: |
| $\text{UO}_2$ Centerline $T_{cl}$ | $1939^\circ\text{C}$ | $1280^\circ\text{C}$ ($\text{UO}_2$ pellet) | $79.1\%$ |
| $\text{UO}_2$ Surface $T_{fs}$ | $659^\circ\text{C}$ | $261^\circ\text{C}$ (He gap) | $16.1\%$ |
| Cladding Inner $T_{ci}$ | $399^\circ\text{C}$ | $50^\circ\text{C}$ (Zircaloy-4) | $3.1\%$ |
| Cladding Outer $T_{co}$ | $349.2^\circ\text{C}$ | $27.7^\circ\text{C}$ (Coolant film) | $1.7\%$ |
| Bulk Coolant $T_b$ (at peak) | $321.5^\circ\text{C}$ | Total $\Delta T = 1618^\circ\text{C}$ | $100\%$ |

Centerline melt margin exceeds **$860^\circ\text{C}$**, demonstrating why fuel thermal performance is simultaneously governed by both $k_{\text{UO}_2}(T)$ and gap conductance.
