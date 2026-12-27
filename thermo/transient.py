"""
PWR Loss-of-Flow Accident (LOFA) Pump Coastdown & SCRAM Decay Heat Transient Solver.

Models coupled reactor coolant pump (RCP) flywheel coastdown, automatic or manual
emergency SCRAM reactivity insertion, Way-Wigner & ANS-5.1-1979 fission-product
decay heat, and UO2 fuel-pin / Zircaloy-4 cladding thermal inertia to predict
time-resolved flow rate m_dot(t), surface heat flux q''(t), peak fuel temperature,
peak cladding temperature (PCT), and MDNBR(t) safety margin evolution.

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
References:
  - Todreas, N. E. & Kazimi, M. S. (2012), Nuclear Systems Vol. I & II.
  - ANSI/ANS-5.1-1979 / 2014 Decay Heat Power in Light Water Reactors.
  - 10 CFR 50.46 Emergency Core Cooling System Acceptance Criteria (PCT < 1204 C).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Literal, Optional

import numpy as np

from .dnbr import DNBR_DESIGN_LIMIT, evaluate_dnbr
from .subchannel import PWRCoreSpec, solve_subchannel

# Physical constants for PWR 17x17 UO2 fuel rod thermal inertia
_RHO_UO2: float = 10420.0   # kg/m^3 (95% theoretical density)
_CP_UO2: float = 310.0      # J/(kg*K) effective mean specific heat
_RHO_ZR4: float = 6560.0    # kg/m^3 Zircaloy-4
_CP_ZR4: float = 330.0      # J/(kg*K)


@dataclass(frozen=True)
class TransientConfig:
    """Configuration for a PWR LOFA / SCRAM thermal-hydraulic transient."""

    t_end_s: float = 60.0
    dt_s: float = 0.25
    t_lofa_s: float = 2.0                  # Time of RCP trip [s]
    pump_coastdown_tau_s: float = 11.0     # RCP flywheel half-flow time constant [s]
    natural_circ_frac: float = 0.06        # Asymptotic natural circulation flow fraction
    scram_enabled: bool = True             # False => ATWS (unmitigated LOFA)
    t_scram_s: Optional[float] = None      # None => auto low-flow trip at t_lofa + 1.8 s
    scram_delay_s: float = 1.8             # RPS detection + breaker + rod-drop delay [s]
    rod_drop_tau_s: float = 0.65           # Prompt power drop timescale during rod insertion [s]
    operating_time_s: float = 3.1536e7     # 1-year prior irradiation for decay heat [s]
    decay_model: Literal["ans51", "way-wigner"] = "ans51"
    n_axial_nodes: int = 51


@dataclass
class TransientResult:
    """Time-series output of a coupled LOFA / SCRAM transient simulation."""

    config: TransientConfig
    base_spec: PWRCoreSpec
    t_s: np.ndarray
    flow_frac: np.ndarray              # m_dot(t) / m_dot_0
    nuclear_power_frac: np.ndarray     # P_nuc(t) / P_0 (fission + decay heat)
    surface_heat_frac: np.ndarray      # q''_surf(t) / q''_0 (lagged by UO2 thermal inertia)
    decay_heat_frac: np.ndarray        # Decay heat component P_decay(t) / P_0
    mdnbr: np.ndarray                  # Hot-channel MDNBR(t)
    peak_fuel_c: np.ndarray            # Hot-channel peak UO2 centerline T_cl(t) [C]
    peak_clad_c: np.ndarray            # Hot-channel Peak Cladding Temp PCT(t) [C]
    outlet_temp_c: np.ndarray          # Hot-channel coolant exit temperature [C]
    t_scram_actual_s: Optional[float]
    min_mdnbr: float
    t_min_mdnbr_s: float
    max_pct_c: float
    dnb_occurred: bool
    margin_recovered: bool


def way_wigner_decay_fraction(
    t_after_scram_s: float,
    operating_time_s: float = 3.1536e7,
) -> float:
    """
    Classic Way-Wigner (1948) beta+gamma fission product decay heat fraction:

      P_d(t_s) / P_0 = 0.0622 * [t_s^(-0.2) - (t_s + T_0)^(-0.2)]

    Smoothly regularized for t_s < 1.0 s to physical prompt-shutdown cap (~6.6%).
    """
    if t_after_scram_s < 0.0:
        return 0.066
    t_eff = max(t_after_scram_s, 0.85)
    frac = 0.0622 * ((t_eff ** -0.2) - ((t_eff + operating_time_s) ** -0.2))
    return float(min(max(frac, 0.0), 0.066))


def ans51_decay_fraction(t_after_scram_s: float) -> float:
    """
    Multi-exponential decay heat fraction calibrated to ANSI/ANS-5.1-1979 (U-235,
    infinite irradiation, including actinide capture):
      t = 0 s -> 6.6%, 1 s -> 6.1%, 10 s -> 4.8%, 60 s -> 3.5%, 1000 s -> 2.0%.
    """
    t = max(float(t_after_scram_s), 0.0)
    # 5-group exponential fit to ANS-5.1 table across 0 - 1e5 s
    terms = (
        (0.0115, 0.35),
        (0.0145, 0.045),
        (0.0155, 0.0055),
        (0.0140, 0.00055),
        (0.0105, 0.000035),
    )
    return float(sum(a * math.exp(-lam * t) for a, lam in terms))


def pump_coastdown_flow_fraction(
    t_s: float,
    t_lofa_s: float,
    tau_p_s: float = 11.0,
    natural_circ_frac: float = 0.06,
) -> float:
    """
    Hyperbolic RCP flywheel coastdown law with asymptotic natural circulation:

      f_flow(t) = f_nc + (1 - f_nc) / (1 + (t - t_lofa) / tau_p)   for t >= t_lofa
    """
    if t_s <= t_lofa_s:
        return 1.0
    dt = t_s - t_lofa_s
    return float(natural_circ_frac + (1.0 - natural_circ_frac) / (1.0 + dt / max(tau_p_s, 0.5)))


def nuclear_power_fraction(
    t_s: float,
    t_scram_s: Optional[float],
    rod_drop_tau_s: float = 0.65,
    operating_time_s: float = 3.1536e7,
    decay_model: Literal["ans51", "way-wigner"] = "ans51",
) -> tuple[float, float]:
    """
    Return (total_nuclear_power_frac, decay_heat_frac) at time t_s.

    Before SCRAM, total power = 1.0 (full rated power).
    After SCRAM, prompt+delayed fission power drops via prompt rod insertion
    (-7000 pcm shutdown margin) plus 1-group delayed neutron tail, approaching
    the fission product decay heat curve.
    """
    if t_scram_s is None or t_s < t_scram_s:
        return 1.0, 0.066

    ts = t_s - t_scram_s
    if decay_model == "way-wigner":
        p_decay = way_wigner_decay_fraction(ts, operating_time_s)
    else:
        p_decay = ans51_decay_fraction(ts)

    # Fission component: prompt jump to beta/(beta - rho_scram) ~ 0.085 of fission power
    # during rod drop, then decays on delayed-neutron precursor timescale (~12.5 s)
    fission_0 = 1.0 - 0.066
    prompt_drop = math.exp(-ts / max(rod_drop_tau_s, 0.1))
    delayed_tail = 0.085 * math.exp(-0.08 * ts) * (1.0 - prompt_drop)
    p_fission = fission_0 * (prompt_drop + delayed_tail)

    return float(min(1.0, p_fission + p_decay)), float(p_decay)


def fuel_thermal_time_constant_s(spec: PWRCoreSpec) -> float:
    """
    Estimate characteristic UO2 fuel-pin thermal inertia time constant tau_f [s]:
      tau_f = C'_fuel * R'_total
    For a 17x17 HPR1000 fuel rod, tau_f ~ 4.0 s.
    """
    c_prime_fuel = math.pi * (spec.r_fuel_m ** 2) * _RHO_UO2 * _CP_UO2
    k_uo2_eff = spec.k_uo2_const_w_mk if spec.k_uo2_const_w_mk is not None else 2.9
    k_clad_eff = spec.k_clad_const_w_mk if spec.k_clad_const_w_mk is not None else 16.5
    r_fuel = 1.0 / (8.0 * math.pi * k_uo2_eff)
    r_gap = 1.0 / (2.0 * math.pi * spec.r_fuel_m * spec.h_gap_w_m2k)
    r_clad = math.log(spec.r_co_m / spec.r_ci_m) / (2.0 * math.pi * k_clad_eff)
    r_conv = 1.0 / (2.0 * math.pi * spec.r_co_m * 35000.0)
    return float(c_prime_fuel * (r_fuel + r_gap + r_clad + r_conv))


def simulate_lofa_transient(
    base_spec: Optional[PWRCoreSpec] = None,
    config: Optional[TransientConfig] = None,
) -> TransientResult:
    """
    Simulate coupled PWR Loss-of-Flow (LOFA) + Emergency SCRAM transient.

    Integrates:
      1. RCP flywheel flow coastdown m_dot(t) -> natural circulation floor
      2. Prompt/delayed neutron SCRAM kinetics + ANS-5.1 / Way-Wigner decay heat
      3. Fuel-pin stored-energy thermal inertia ODE:
           tau_f * d(q_surf)/dt = P_nuc(t) - q_surf(t)
         plus post-CHF cladding temperature excursion model if MDNBR < 1.0
      4. Full hot-channel axial thermal-hydraulics & W-3 DNBR evaluation at each step
    """
    if base_spec is None:
        base_spec = PWRCoreSpec()
    if config is None:
        config = TransientConfig()

    n_steps = int(round(config.t_end_s / config.dt_s)) + 1
    t_arr = np.linspace(0.0, config.t_end_s, n_steps)

    if config.scram_enabled:
        t_scram = (
            config.t_scram_s
            if config.t_scram_s is not None
            else config.t_lofa_s + config.scram_delay_s
        )
    else:
        t_scram = None

    tau_f = fuel_thermal_time_constant_s(base_spec)

    flow_arr = np.empty(n_steps, dtype=float)
    pnuc_arr = np.empty(n_steps, dtype=float)
    qsurf_arr = np.empty(n_steps, dtype=float)
    pdec_arr = np.empty(n_steps, dtype=float)
    mdnbr_arr = np.empty(n_steps, dtype=float)
    tfuel_arr = np.empty(n_steps, dtype=float)
    tclad_arr = np.empty(n_steps, dtype=float)
    tout_arr = np.empty(n_steps, dtype=float)

    # Initial steady-state state variables
    q_surf_state = 1.0
    # Lumped cladding overheat state for post-DNB film-boiling excursion
    dnb_clad_boost_c = 0.0
    sub0 = solve_subchannel(base_spec, n_nodes=config.n_axial_nodes, hot_channel=True)
    t_fuel_state = sub0.max_fuel_centerline_c
    t_clad_state = sub0.max_clad_outer_c

    # Sub-stepping for smooth ODE stability even for large dt_s
    n_sub = 4
    dt_sub = config.dt_s / n_sub

    for k, t_val in enumerate(t_arr):
        f_flow = pump_coastdown_flow_fraction(
            t_val,
            config.t_lofa_s,
            config.pump_coastdown_tau_s,
            config.natural_circ_frac,
        )
        p_nuc, p_dec = nuclear_power_fraction(
            t_val,
            t_scram,
            config.rod_drop_tau_s,
            config.operating_time_s,
            config.decay_model,
        )

        # Advance lumped fuel thermal inertia ODE from t_{k-1} to t_k
        if k > 0:
            t_prev = t_arr[k - 1]
            for s_idx in range(n_sub):
                ts_mid = t_prev + (s_idx + 0.5) * dt_sub
                p_mid, _ = nuclear_power_fraction(
                    ts_mid,
                    t_scram,
                    config.rod_drop_tau_s,
                    config.operating_time_s,
                    config.decay_model,
                )
                # Backward-Euler exact exponential update for tau_f * dq/dt = p_mid - q
                alpha = math.exp(-dt_sub / max(tau_f, 0.2))
                q_surf_state = p_mid + (q_surf_state - p_mid) * alpha

        # Evaluate instantaneous hot-channel subchannel & W-3 DNBR at (q_surf_state, f_flow)
        inst_spec = replace(
            base_spec,
            thermal_power_mw=max(base_spec.thermal_power_mw * q_surf_state, 1.0),
            core_mass_flow_kg_s=max(base_spec.core_mass_flow_kg_s * f_flow, 50.0),
        )
        sub = solve_subchannel(inst_spec, n_nodes=config.n_axial_nodes, hot_channel=True)
        dnbr_res = evaluate_dnbr(sub)

        # Fuel centerline temperature lags slightly on tau_f as well (smoothly tracked)
        if k == 0:
            t_fuel_state = sub.max_fuel_centerline_c
            t_clad_state = sub.max_clad_outer_c
        else:
            # Target equilibrium centerline corresponds to current stored energy q_surf_state
            t_fuel_state = sub.max_fuel_centerline_c

            # Post-DNB film boiling excursion if MDNBR drops below 1.0 (vapor blanketing)
            if dnbr_res.mdnbr < 1.0:
                q_peak_w_m2 = float(np.max(sub.q_flux_w_m2))
                # Film boiling HTC degrades drastically (~900-1400 W/(m^2*K))
                h_film = 950.0 + 450.0 * f_flow
                t_clad_film_eq = sub.t_sat_c + q_peak_w_m2 / h_film
                c_clad_area = _RHO_ZR4 * _CP_ZR4 * base_spec.clad_thickness_m
                tau_clad = c_clad_area / h_film
                target_boost = max(t_clad_film_eq - sub.max_clad_outer_c, 0.0)
                beta_c = 1.0 - math.exp(-config.dt_s / max(tau_clad, 0.5))
                dnb_clad_boost_c += (target_boost - dnb_clad_boost_c) * beta_c
            else:
                # Rewetting / quenching back to nucleate boiling or forced convection
                dnb_clad_boost_c *= math.exp(-config.dt_s / 1.5)

            t_clad_state = sub.max_clad_outer_c + dnb_clad_boost_c

        flow_arr[k] = f_flow
        pnuc_arr[k] = p_nuc
        qsurf_arr[k] = q_surf_state
        pdec_arr[k] = p_dec
        mdnbr_arr[k] = dnbr_res.mdnbr
        tfuel_arr[k] = t_fuel_state
        tclad_arr[k] = t_clad_state
        tout_arr[k] = float(sub.t_bulk_c[-1])

    idx_min = int(np.argmin(mdnbr_arr))
    min_mdnbr = float(mdnbr_arr[idx_min])
    t_min_mdnbr = float(t_arr[idx_min])
    max_pct = float(np.max(tclad_arr))
    dnb_occurred = bool(min_mdnbr < DNBR_DESIGN_LIMIT)
    margin_recovered = bool(mdnbr_arr[-1] > max(min_mdnbr * 1.15, DNBR_DESIGN_LIMIT))

    return TransientResult(
        config=config,
        base_spec=base_spec,
        t_s=t_arr,
        flow_frac=flow_arr,
        nuclear_power_frac=pnuc_arr,
        surface_heat_frac=qsurf_arr,
        decay_heat_frac=pdec_arr,
        mdnbr=mdnbr_arr,
        peak_fuel_c=tfuel_arr,
        peak_clad_c=tclad_arr,
        outlet_temp_c=tout_arr,
        t_scram_actual_s=t_scram,
        min_mdnbr=min_mdnbr,
        t_min_mdnbr_s=t_min_mdnbr,
        max_pct_c=max_pct,
        dnb_occurred=dnb_occurred,
        margin_recovered=margin_recovered,
    )
