# pwr-thermohydraulics-sim

**Pressurized Water Reactor (PWR) Subchannel Thermal-Hydraulics, Cylindrical Fuel-Pin Conduction, W-3 DNBR Margin, and Loss-of-Flow (LOFA) Transient Analysis**

[简体中文](README.zh-CN.md) · [Interactive Simulator & Notes (GitHub Pages)](https://zephyr-zzf27.github.io/pwr-thermohydraulics-sim/) · [Monograph Notes (Ch. 01–08)](notes/01-pwr-primary-loop-architecture.md)

[![Unit Tests](https://img.shields.io/badge/Tests-21%2F21%20Passing-1F6E5C?style=flat-square)](tests/test_thermo.py)
[![Curriculum Tier](https://img.shields.io/badge/Curriculum-Tier%2004%20of%2005-123B5D?style=flat-square)](#curriculum-context-tier-04-of-05)
[![Reference Core](https://img.shields.io/badge/Reference-HPR1000%203050%20MWth-4B5563?style=flat-square)](#hpr1000-verified-benchmarks)
[![License: MIT](https://img.shields.io/badge/License-MIT-6B7280?style=flat-square)](LICENSE)

---

## Curriculum Context (Tier 04 of 05)

This repository constitutes **Tier 04 (Thermal-Hydraulics & Safety Margin)** of a five-tier undergraduate nuclear engineering software sequence developed at the College of Nuclear Science and Technology, **Harbin Engineering University (哈尔滨工程大学)**.

In a coupled PWR analysis workflow, **Tiers 02–03** (reactor physics, neutron diffusion/transport, and point/spatial kinetics) establish the core power distribution and reactivity transient:
- **Steady-state fission power source** $q'''(r, z)$ and normalized axial/radial peaking factors ($F_z$, $F_{\Delta H}$, $F_Q$) from Tiers 02–03 enter Tier 04 as the linear heat generation rate $q'(z) = \bar{q}'\, F_{\Delta H} F_Q^{\text{eng}}\, \psi(z)$ driving the 1D subchannel enthalpy balance and cylindrical fuel-pin heat conduction equations.
- **Post-SCRAM neutron kinetics** (prompt jump, delayed-neutron tail, and fission-product decay heat) from `reactor-physics-atlas` couples directly with the reactor coolant pump (RCP) flywheel coastdown and $\text{UO}_2$ fuel thermal inertia ODE ($\tau_f \approx 3.81\text{ s}$) to evaluate transient $\text{MDNBR}(t)$ and peak cladding temperature (PCT) under Loss-of-Flow Accidents (LOFA).

---

## Primary Textbooks & Engineering Standards

All governing equations, constitutive correlations, and acceptance criteria implemented in `thermo/` and documented in `notes/` follow:

1. **于平安、朱瑞安、俞冀阳等**，《核反应堆热工分析》（第三版），上海交通大学出版社（*Nuclear Reactor Thermal Analysis*, 3rd ed., Shanghai Jiao Tong University Press）— primary Chinese curriculum reference for subchannel enthalpy balance, fuel-element conduction, single/two-phase heat transfer, hot-channel factors, and transient core thermal analysis.
2. **N. E. Todreas & M. S. Kazimi**, *Nuclear Systems, Volume I: Thermal Hydraulic Fundamentals* & *Volume II: Elements of Thermal Hydraulic Design*, CRC Press / MIT.
3. **IAPWS-IF97** — Region 4 saturation temperature equation $T_{\text{sat}}(P)$ ($< 0.002\text{ K}$ accuracy) and thermodynamically consistent subcooled/saturated water properties across $7\text{–}17\text{ MPa}$ satisfying $\left(\partial h/\partial T\right)_P = c_p$ identically.
4. **J. K. Fink (2000)**, "Thermophysical properties of uranium dioxide," *Journal of Nuclear Materials*, 279(1), 1–18 — temperature-dependent $\text{UO}_2$ thermal conductivity $k_{\text{UO}_2}(T)$ and conductivity integral $\int k_{\text{UO}_2}(T)\,dT$.
5. **L. S. Tong (1967)**, "Prediction of Departure from Nucleate Boiling for an Axially Non-Uniform Heat Flux Distribution," *Journal of Nuclear Energy*, 21(3), 241–248 — Westinghouse **W-3 CHF correlation** and non-uniform axial memory factor $F(z)$.
6. **ANSI/ANS-5.1** — Decay heat power in light water reactors (multi-exponential fit paired with Way–Wigner comparison).
7. **10 CFR 50.46** — Emergency core cooling system acceptance criterion ($\text{PCT} < 1204^\circ\text{C} / 2200^\circ\text{F}$) and NRC/NNSA thermal-hydraulic DNB design limit ($\text{MDNBR} \ge 1.30$).

---

## Package Architecture

- **`thermo/water_props.py`**: IAPWS-IF97 Region 4 $T_{\text{sat}}(P)$ and subcooled/saturated pressurized water properties ($\rho, c_p, h, \mu, k, \text{Pr}, h_f, h_{fg}$) with exact Newton enthalpy inversion $T(P, h)$.
- **`thermo/subchannel.py`**: 1D average-channel and hot-channel subchannel solver featuring exact chopped-cosine axial power normalization, **Dittus–Boelter** turbulent forced convection, **Thom (1965) / Jens–Lottes (1951)** subcooled nucleate boiling, MATPRO Zircaloy-4 cladding conduction, helium gap conductance, and **Fink (2000)** $\text{UO}_2$ conductivity integral producing both 1D axial profiles and 2D radial–axial fields $T(r, z)$.
- **`thermo/dnbr.py`**: Westinghouse **W-3** equivalent-uniform CHF correlation with **Tong (1967)** non-uniform axial $F$-factor, $\text{DNBR}(z)$ and $\text{MDNBR}$ evaluation (capturing the upper-half core elevation shift above midplane), $1.30$ limit verification, and 2D Power-vs-Flow operating envelope sweeps.
- **`thermo/transient.py`**: Coupled **LOFA** RCP flywheel coastdown ($\tau_p = 11\text{ s}$), automatic/manual **SCRAM**, **ANSI/ANS-5.1** and **Way–Wigner** decay heat, lumped $\text{UO}_2$ thermal inertia ODE ($\tau_f \approx 3.81\text{ s}$), and post-DNB film-boiling PCT excursion model.
- **`docs/`**: Standalone browser-based solver and offline **KaTeX + Marked** monograph reader maintaining 4-significant-digit numerical parity with Python `thermo/`.
- **`notes/`**: Eight formula-complete chapters covering PWR primary loop energy balance through marine nuclear propulsion and integral SMR ocean-motion thermal-hydraulics (Harbin Engineering University "三海一核" curriculum).

---

## HPR1000 Verified Benchmarks

Computed directly by `thermo/` for the reference 3-loop **HPR1000** core ($3050\text{ MW}_{\text{th}}$, $15.5\text{ MPa}$, $177 \times 264 = 46{,}728$ rods, $17\times 17$ square lattice, $H = 3.66\text{ m}$) and verified by `tests/test_thermo.py` (`21/21` passing) and `docs/app.js`:

| Parameter / Quantity | Average Channel | Hot Channel ($F_{\Delta H}=1.55, F_z=1.45$) | Reference / Safety Limit |
| :--- | :---: | :---: | :---: |
| System Pressure $P$ / $T_{\text{sat}}$ | $15.5\text{ MPa}$ / $344.79^\circ\text{C}$ | $15.5\text{ MPa}$ / $344.79^\circ\text{C}$ | IAPWS-IF97: $344.79^\circ\text{C}$ |
| Hydraulic Diameter $D_h$ / Mass Flux $G$ | $11.78\text{ mm}$ / $3604.2\text{ kg/(m}^2\cdot\text{s)}$ | $11.78\text{ mm}$ / $3604.2\text{ kg/(m}^2\cdot\text{s)}$ | $17\times 17$ lattice ($p = 12.6\text{ mm}$) |
| Peak Linear Heat Rate $q'_{\max}$ | $25.19\text{ kW/m}$ | $40.21\text{ kW/m}$ | Core average $\bar{q}' = 17.37\text{ kW/m}$ |
| Core Exit Coolant Temp $T_{\text{out}}$ | $326.38^\circ\text{C}$ | $342.97^\circ\text{C}$ ($x_e = -0.016$) | Subcooled nominal exit |
| Peak Cladding Outer Temp $T_{co,\max}$ | $338.12^\circ\text{C}$ (1-phase) | $349.22^\circ\text{C}$ (Thom SNB) | $< 1204^\circ\text{C}$ (10 CFR 50.46) |
| Peak $\text{UO}_2$ Centerline $T_{cl,\max}$ | $1152.9^\circ\text{C}$ | $1939.0^\circ\text{C}$ | $< 2800^\circ\text{C}$ (fuel melt limit) |
| **W-3 + Tong $F$ MDNBR** | **$5.394$** | **$2.607$** at **$z = 2.56\text{ m}$ ($z/H = 0.70$)** | **$\ge 1.30$** (NRC / NNSA limit) |
| LOFA + Auto-SCRAM ($1.8\text{ s}$ delay, $50\text{ s}$) | — | Min MDNBR **$2.136$** @ $4.00\text{ s}$, Max PCT $349.2^\circ\text{C}$ | Margin recovered ($49.9$ at $50\text{ s}$) |
| Unmitigated LOFA / ATWS (No SCRAM, $50\text{ s}$) | — | Min MDNBR **$0.067$**, Max PCT **$1619^\circ\text{C}$** | Breaches $1.30$ & $1204^\circ\text{C}$ limits |

---

## Vector Figures (`assets/figures/`)

All five figures are generated programmatically in pure vector SVG directly from `thermo/` via `scripts/generate_figures.py`:

| Axial Temperature Profiles & Subcooled Boiling | Radial Fuel-Pin Thermal Resistance Stack |
| :---: | :---: |
| ![Axial Temperature Profiles](assets/figures/01-axial-temperature-profiles.svg) | ![Radial Fuel Pin Profile](assets/figures/02-radial-fuel-pin-profile.svg) |

| W-3 CHF & Upper-Core MDNBR Shift | LOFA + SCRAM vs. ATWS Transient |
| :---: | :---: |
| ![W-3 CHF and DNBR Margin](assets/figures/03-chf-and-dnbr-margin.svg) | ![LOFA and SCRAM Transient](assets/figures/04-lofa-scram-transient.svg) |

![Power-vs-Flow Safe Operating Envelope Map](assets/figures/05-operating-envelope-map.svg)

---

## Reproduction & Usage

```bash
# 1. Run all 21 physics and numerical verification tests
python -m unittest discover -s tests -v

# 2. Regenerate all 5 vector SVG figures from verified simulations
python scripts/generate_figures.py

# 3. Bundle the 8 chapters and offline KaTeX/Marked assets into docs/
node build.mjs

# 4. Serve the interactive simulator and monograph reader locally
python -m http.server 8080 --directory docs
```

### Python API Example

```python
from thermo import PWRCoreSpec, solve_subchannel, evaluate_dnbr, simulate_lofa_transient

spec = PWRCoreSpec()  # HPR1000: 3050 MWth, 15.5 MPa, 17x17 lattice
hot = solve_subchannel(spec, n_nodes=121, hot_channel=True)
dnbr = evaluate_dnbr(hot)

print(f"Peak UO2 Centerline: {hot.max_fuel_centerline_c:.1f} C")
print(f"MDNBR = {dnbr.mdnbr:.3f} at z = {dnbr.mdnbr_elevation_m:.2f} m ({dnbr.status})")

lofa = simulate_lofa_transient(spec)
print(f"LOFA+SCRAM Min MDNBR = {lofa.min_mdnbr:.3f} at t = {lofa.t_min_mdnbr_s:.2f} s")
```

---

## Repository Structure

```text
pwr-thermohydraulics-sim/
├── thermo/                 # Python package (water_props, subchannel, dnbr, transient)
├── tests/                  # 21-test physics and analytical benchmark verification suite
├── scripts/                # Pure-vector SVG publication figure generator
├── assets/figures/         # 5 vector SVG figures generated directly from thermo/
├── notes/                  # 8 formula-complete English chapters (Ch. 01–08)
├── notes-zh/               # 8 authentic Chinese chapters (Ch. 01–08, 于平安 & 阎昌琪 terminology)
├── docs/                   # Static web simulator and offline KaTeX monograph reader
├── build.mjs               # Asset bundler for docs/
├── CITATION.cff            # Citation metadata
└── LICENSE                 # MIT License
```

## Author & License

**Zefeng Zhang (张泽峰, `Zephyr-zzf27`)**, B.Eng. Candidate in Nuclear Engineering and Nuclear Technology (Class of 2025), College of Nuclear Science and Technology, **Harbin Engineering University (哈尔滨工程大学)**. Contact: `3526575431@qq.com`.

Released under the [MIT License](LICENSE) © 2026 Zefeng Zhang.
