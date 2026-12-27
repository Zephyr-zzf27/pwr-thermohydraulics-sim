# Chapter 06 · Nuclear & Engineering Hot-Channel Factors
> **第六章 · 核热管因子与工程热管因子** · References: 于平安等《核反应堆热工分析》(第三版) 第8章 · Todreas–Kazimi Vol. II, Ch. 2

## 6.1 From Core-Average Power to the Limiting Hot Rod

A commercial PWR core contains $46{,}728$ fuel rods (HPR1000), yet thermal safety limits ($T_{cl} < 2800^\circ\text{C}$, $\text{MDNBR} \ge 1.30$) must be satisfied at **every single point of the single hottest rod in the single hottest subchannel**.

Neutron leakage at the core periphery, control rod bank insertion, burnable absorber ($\text{Gd}_2\text{O}_3$) loading, inter-assembly water gaps, and manufacturing tolerances all create large spatial variations between core-average conditions and local peak conditions. Nuclear thermal design systematizes these ratios into **Hot-Channel Factors**:

1. **Heat Flux Hot-Channel Factor ($F_Q$)**: Ratio of maximum local heat flux anywhere in the core to core-average heat flux:
   $$F_Q = \frac{q''_{\max}}{\bar{q}''} = F_Q^N \times F_Q^E = F_R^N \cdot F_Z^N \cdot F_Q^E$$
2. **Nuclear Enthalpy-Rise Hot-Channel Factor ($F_{\Delta H}$)**: Ratio of integral power of the hottest fuel rod to the core-average rod power:
   $$F_{\Delta H} = \frac{\Delta h_{\text{hot}}}{\Delta h_{\text{avg}}} = F_{\Delta H}^N \times F_{\Delta H}^E$$

---

## 6.2 Decomposition of Nuclear Peaking Factors ($F^N$)

In a bare cylindrical reactor of radius $R$ and height $H$, one-group neutron diffusion theory yields the separable flux profile $\phi(r, z) = \phi_0 J_0(2.405\,r / R_e)\cos(\pi(z - H/2)/H_e)$:

- **Bare-core theoretical maximum radial peaking**: $F_R^{\text{bare}} = \frac{2.405}{2 J_1(2.405)} = 2.32$.
- **Bare-core theoretical axial peaking**: $F_Z^{\text{bare}} = \frac{\pi}{2} = 1.571$.
- **Multi-Zone Radial Enrichment Flattening**: Real PWRs place lower-enriched / higher-burnup fuel in the core interior and fresh higher-enrichment fuel near the periphery (out-in / low-leakage checkerboard loading), slashing radial peaking from $2.32$ down to **$F_{\Delta H}^N \approx 1.50\text{–}1.65$**!
- **Chopped-Cosine Axial Profile**: Axial water reflectors provide reflector savings $\delta = (H_e - H)/2 \approx 0.17\text{–}0.25\text{ m}$, solving:
  $$F_Z = \frac{\alpha}{\sin\alpha}, \qquad \alpha = \frac{\pi H}{2 H_e}$$
  For HPR1000 nominal $F_Z = 1.45$, $\alpha = 1.4193\text{ rad}$ and $H_e = 4.001\text{ m}$.

---

## 6.3 Engineering Uncertainty Sub-Factors ($F^E$)

Even with identical neutron flux, manufacturing and thermal-hydraulic tolerances cause local hot spots. Following the Westinghouse / Todreas–Kazimi deterministic–statistical methodology:

| Sub-Factor | Physical Cause | Typical Value | Affects |
| :--- | :--- | :---: | :--- |
| $F_{\text{pellet}}$ | $\text{UO}_2$ enrichment, density & diameter tolerance | $1.02$ | $F_Q^E, F_{\Delta H}^E$ |
| $F_{\text{rod}}$ | Cladding OD & active stack length variation | $1.01$ | $F_Q^E$ |
| $F_{\text{pitch}}$ | Local rod bowing / pitch reduction (reduced flow area $A_f$) | $1.02$ | $F_{\Delta H}^E$ |
| $F_{\text{inlet}}$ | Lower-plenum flow maldistribution among assemblies | $1.03$ | $F_{\Delta H}^E$ |
| $F_{\text{mix}}$ | Turbulent cross-flow mixing *credit* between adjacent channels | $0.95\text{–}0.98$ | Reduces $\Delta h_{\text{hot}}$ |

In our conservative **closed single-channel** baseline (`PWRCoreSpec`), we adopt $F_{\Delta H}^N = 1.55$, $F_Z = 1.45$, $F_Q^E = 1.03$, and $F_{\Delta H}^E = 1.03$, giving total heat-flux peaking $F_Q = 2.315$ ($q'_{\max} = 40.21\text{ kW/m}$, vs. core average $17.37\text{ kW/m}$).

---

## 6.4 Power-vs-Flow Core Operating Envelope

Combining $F_Q$, $F_{\Delta H}$, fuel centerline melting ($T_{cl} = 2800^\circ\text{C}$), and W-3 DNB ($\text{MDNBR} = 1.30$) defines the **Core Thermal Operating Envelope** in the $(Q_{\text{th}}, \dot{m}_{\text{core}})$ plane:

- **High-Power / Normal-Flow Boundary**: Constrained by both linear heat rate ($T_{cl} \to 2800^\circ\text{C}$) and overpower DNB (Reactor Protection System Overpower $\Delta T$ trip).
- **Normal-Power / Low-Flow Boundary**: Constrained sharply by the $\text{MDNBR} = 1.30$ curve (RPS Low Primary Flow trip at $\sim 87\%$ flow and Overtemperature $\Delta T$ trip).

![Figure 5: PWR Core Power-vs-Flow Safe Operating Envelope Map](../assets/figures/05-operating-envelope-map.svg)

Notice in **Figure 5** how the white dashed **LOFA + Auto-SCRAM trajectory** starts at the nominal $(100\%, 100\%)$ green beacon, drops vertically slightly during the $1.8\text{ s}$ trip delay, and then curves cleanly left into the deep-margin blue region — staying well clear of the crimson $\text{MDNBR} = 1.30$ cliff!
