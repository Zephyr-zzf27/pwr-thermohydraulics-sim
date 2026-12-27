# Chapter 05 · Critical Heat Flux (CHF), W-3 Correlation & DNBR Safety Margin
> **第五章 · 临界热流密度（CHF）、W-3 关联式与 DNBR 安全裕量** · References: 于平安等《核反应堆热工分析》(第三版) 第7章 · Todreas–Kazimi Vol. I, Ch. 13 · Tong (1967)

## 5.1 Departure from Nucleate Boiling (DNB) vs. Dryout

Boiling crisis in nuclear reactors manifests via two distinct physical mechanisms depending on local equilibrium quality $x_e$:

- **Departure from Nucleate Boiling (DNB)** — *PWR regime* ($x_e \in [-0.15, +0.15]$, high mass flux, high heat flux): Crowded nucleate-boiling bubbles coalesce along the cladding into a continuous vapor blanket, instantaneously collapsing wall heat transfer and driving cladding temperature up by $+600\text{–}1000^\circ\text{C}$.
- **Liquid-Film Dryout** — *BWR regime* ($x_e > 0.25$, annular two-phase flow): Gradual evaporation and droplet entrainment strip away the thin liquid film wetting the fuel rod; temperature excursion is somewhat milder because high-velocity steam core cooling remains active.

To prevent DNB in a PWR with **95% probability at a 95% confidence level (95/95 criterion)**, nuclear regulators (U.S. NRC / China NNSA) enforce a strict design limit on the **Departure from Nucleate Boiling Ratio (DNBR)**:

$$\text{DNBR}(z) = \frac{q''_{\text{CHF,NU}}(z)}{q''(z)}, \qquad \text{MDNBR} = \min_{0 \le z \le H} \text{DNBR}(z) \ge 1.30$$

*(For Westinghouse W-3, the classic licensing limit is $\text{MDNBR} \ge 1.30$; newer assembly-specific correlations like WRB-2/FC have slightly lower statistical limits $\sim 1.17$, though $1.30$ remains the canonical PWR benchmark.)*

---

## 5.2 The Westinghouse W-3 Equivalent-Uniform CHF Correlation

Developed by **L. S. Tong (1967)** from thousands of high-pressure pressurized-water tests, the **W-3 correlation** predicts the equivalent-uniform critical heat flux $q''_{\text{CHF,EU}}$ in US Customary units ($\text{MBtu/(h}\cdot\text{ft}^2\text{)}$, where $1\text{ MBtu/(h}\cdot\text{ft}^2\text{)} = 3.1546\text{ MW/m}^2$):

$$\frac{q''_{\text{CHF,EU}}}{10^6} = \Bigl[(2.022 - 0.0004302\,p) + (0.1722 - 0.0000984\,p)\exp\!\bigl((18.177 - 0.004129\,p)\,x_e\bigr)\Bigr]$$
$$\times \Bigl[(0.1484 - 1.596\,x_e + 0.1729\,x_e|x_e|)\,(G/10^6) + 1.037\Bigr] \times (1.157 - 0.869\,x_e)$$
$$\times \Bigl[0.2664 + 0.8357\exp(-3.151\,D_e)\Bigr] \times \Bigl[0.8258 + 0.000794\,(h_f - h_{\text{in}})\Bigr]$$

### Parametric Sensitivity & Validity Domain
- Pressure $p \in [1000, 2300]\text{ psia}$ ($6.9\text{–}15.9\text{ MPa}$): Higher pressure shrinks $h_{fg}$ and lowers bubble departure diameter, reducing $q''_{\text{CHF}}$ slightly at fixed $x_e$, **but raises $T_{\text{sat}}$**, making local $x_e$ strongly more negative (more subcooled) — net effect: **higher pressure increases MDNBR!**
- Mass flux $G \in [1.0, 5.0] \times 10^6\text{ lbm/(h}\cdot\text{ft}^2\text{)}$ ($1356\text{–}6781\text{ kg/(m}^2\cdot\text{s)}$): Higher flow sweeps bubbles off the wall and reduces enthalpy rise, **strongly raising MDNBR**.
- Local quality $x_e \in [-0.15, +0.15]$: As $x_e$ climbs upward along the channel, $q''_{\text{CHF,EU}}(z)$ drops steeply (from $3.77\text{ MW/m}^2$ at $x_e=-0.15$ down to $2.28\text{ MW/m}^2$ at $x_e = 0.00$ at $15.5\text{ MPa}$).

---

## 5.3 Tong's Non-Uniform Axial Flux Memory $F$-Factor

Because a PWR fuel pin does **not** have uniform axial heat flux, upstream boiling injects vapor bubbles into the superheated wall boundary layer that persist downstream over a relaxation length $1/C$. Tong derived the exact **non-uniformity factor $F(z)$**:

$$q''_{\text{CHF,NU}}(z) = \frac{q''_{\text{CHF,EU}}(z)}{F(z)}$$

$$F(z) = \frac{C}{q''(z)\left[1 - \exp(-C z)\right]} \int_0^z q''(z') \exp\!\bigl[-C(z - z')\bigr]\,dz'$$

where the inverse memory length $C$ (in $\text{in}^{-1}$, converted via $\times 39.37\text{ m}^{-1}$) is:

$$C = \frac{0.15\,(1 - x_e)^{4.31}}{(G_{\text{US}} / 10^6)^{0.478}} \quad [\text{in}^{-1}]$$

### Crucial Mathematical & Physical Properties of $F(z)$
1. **Uniform Flux Identity**: If $q''(z') = q''_0 = \text{const}$, the integral equals $\frac{q''_0}{C}(1 - e^{-Cz})$, giving **$F(z) \equiv 1.0$ identically**.
2. **Lower Core ($z < H/2$)**: Upstream flux $q''(z') < q''(z)$, so $F(z) < 1 \implies q''_{\text{CHF,NU}} > q''_{\text{CHF,EU}}$ (fresher, less bubbly boundary layer tolerates higher local flux!).
3. **Upper Core ($z > H/2$)**: Upstream midplane peak flux $q''(z') > q''(z)$, so **$F(z) > 1 \implies q''_{\text{CHF,NU}} < q''_{\text{CHF,EU}}$** (accumulated upstream vapor film **penalizes** local CHF!).

---

## 5.4 Why Does MDNBR Always Occur Above the Core Midplane?

A classic nuclear engineering exam question asks: *Since a symmetric chopped-cosine power profile peaks at midplane ($z/H = 0.50$), why does Minimum DNBR occur in the upper half of the core ($z/H \approx 0.65\text{–}0.72$)?*

Two compounding thermal-hydraulic mechanisms push the danger point upward:
1. **Rising Bulk Enthalpy**: $h(z)$ and $x_e(z)$ increase monotonically with $z$, driving $q''_{\text{CHF,EU}}(z)$ downward faster than the cosine tail of $q''(z)$ decreases just past midplane.
2. **Boundary-Layer Vapor Memory**: For $z > H/2$, Tong's $F(z) > 1$ further depresses $q''_{\text{CHF,NU}}(z)$ precisely where the coolant carries maximum upstream bubble inventory!

In our HPR1000 hot-channel benchmark ($P = 15.5\text{ MPa}$, $F_{\Delta H} = 1.55$, $F_z = 1.45$):
- Peak heat flux occurs at $z = 1.83\text{ m}$ ($z/H = 0.50$, $q''_{\max} = 1.347\text{ MW/m}^2$).
- **MDNBR = $2.607$** occurs at **$z = 2.56\text{ m}$ ($z/H = 0.700$)** — shifted $+0.73\text{ m}$ above the core midplane, where $F = 1.08$!

![Figure 3: W-3 Critical Heat Flux & DNBR Safety Margin](../assets/figures/03-chf-and-dnbr-margin.svg)
