"""
W-3 Critical Heat Flux (CHF) Correlation, Tong Non-Uniform F-Factor & DNBR Safety Margin.

Implements the Westinghouse W-3 DNB correlation (Tong, 1967; Todreas & Kazimi
Vol. I, Chapter 13) with the Tong non-uniform axial heat flux memory F-factor,
minimum DNBR (MDNBR) detection against the NRC / NNSA 1.30 safety design limit,
and Power-vs-Flow safe operating envelope mapping.

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Literal, Optional, Tuple

import numpy as np

from .subchannel import PWRCoreSpec, SubchannelResult, solve_subchannel
from .water_props import saturation_properties

# Safety Limits (NRC Standard Review Plan / NNSA HPR1000 Acceptance Criteria)
DNBR_DESIGN_LIMIT: float = 1.30
DNBR_CAUTION_LIMIT: float = 1.60
FUEL_MELT_LIMIT_C: float = 2800.0
PCT_ECC_LIMIT_C: float = 1204.0  # 10 CFR 50.46 (2200 F)

# Unit conversion factors (SI <-> US Customary used in original Tong W-3)
_MPA_TO_PSIA: float = 145.03773773
_KG_M2S_TO_LBM_HRFT2: float = 737.33811
_M_TO_IN: float = 39.37007874
_KJ_KG_TO_BTU_LBM: float = 0.429922614
_MBTU_HRFT2_TO_W_M2: float = 3.154590745e6


@dataclass
class DNBRResult:
    """Axial Critical Heat Flux and DNBR safety margin evaluation."""

    z_m: np.ndarray
    q_flux_w_m2: np.ndarray
    q_chf_eu_w_m2: np.ndarray   # Equivalent Uniform (EU) W-3 CHF [W/m^2]
    tong_f_factor: np.ndarray   # Tong non-uniform axial memory factor F(z)
    q_chf_nu_w_m2: np.ndarray   # Non-Uniform (NU) W-3 CHF = q_chf_eu / F [W/m^2]
    dnbr: np.ndarray            # Local DNBR(z) = q_chf_nu(z) / q''(z)
    mdnbr: float                # Minimum DNBR along active channel
    mdnbr_elevation_m: float    # Axial elevation z of MDNBR [m]
    mdnbr_rel_height: float     # z_MDNBR / H
    mdnbr_index: int
    safety_limit: float
    status: Literal["NOMINAL", "CAUTION", "DNB_BREACH"]
    margin_ratio: float         # mdnbr / safety_limit


def w3_chf_equivalent_uniform(
    pressure_mpa: float,
    mass_flux_kg_m2s: float,
    hydraulic_diameter_m: float,
    h_inlet_kj_kg: float,
    x_eq: np.ndarray,
    h_f_kj_kg: Optional[float] = None,
) -> np.ndarray:
    """
    Evaluate Westinghouse W-3 Equivalent Uniform Critical Heat Flux q''_CHF,EU [W/m^2].

    Original Tong (1967) correlation in US Customary units converted cleanly from SI:
      P:   6.9 - 15.9 MPa (1000 - 2300 psia)
      G:   1356 - 6781 kg/(m^2*s) (1.0e6 - 5.0e6 lbm/(hr*ft^2))
      D_h: 5.1 - 17.8 mm (0.2 - 0.7 in)
      x_e: -0.15 to +0.15 (smoothly extended outside nominal range with physical floor)
    """
    if h_f_kj_kg is None:
        h_f_kj_kg = saturation_properties(pressure_mpa).h_f_kj_kg

    p_psia = pressure_mpa * _MPA_TO_PSIA
    g_m = max(mass_flux_kg_m2s * _KG_M2S_TO_LBM_HRFT2 / 1.0e6, 0.15)
    de_in = hydraulic_diameter_m * _M_TO_IN
    hf_btu = h_f_kj_kg * _KJ_KG_TO_BTU_LBM
    hin_btu = h_inlet_kj_kg * _KJ_KG_TO_BTU_LBM

    xe = np.asarray(x_eq, dtype=float)
    xe_eff = np.clip(xe, -0.45, 0.55)

    term_p = (2.022 - 0.0004302 * p_psia) + (0.1722 - 0.0000984 * p_psia) * np.exp(
        (18.177 - 0.004129 * p_psia) * xe_eff
    )
    term_g = (0.1484 - 1.596 * xe_eff + 0.1729 * xe_eff * np.abs(xe_eff)) * g_m + 1.037
    term_x = 1.157 - 0.869 * xe_eff
    term_d = 0.2664 + 0.8357 * math.exp(-3.151 * de_in)
    term_in = 0.8258 + 0.000794 * max(hf_btu - hin_btu, 0.0)

    q_chf_mbtu = term_p * term_g * term_x * term_d * term_in
    q_chf_w_m2 = q_chf_mbtu * _MBTU_HRFT2_TO_W_M2

    # Smooth low-flow scaling below W-3 lower mass flux range (for severe LOFA transients)
    if mass_flux_kg_m2s < 1000.0:
        low_flow_factor = max(mass_flux_kg_m2s / 1000.0, 0.05) ** 0.35
        q_chf_w_m2 = q_chf_w_m2 * low_flow_factor

    return np.maximum(q_chf_w_m2, 8.0e4)


def tong_f_factor(
    z_m: np.ndarray,
    q_flux_w_m2: np.ndarray,
    x_eq: np.ndarray,
    mass_flux_kg_m2s: float,
) -> np.ndarray:
    """
    Compute Tong's non-uniform axial heat flux memory F-factor:

      F(z) = [C / (q''(z) * (1 - exp(-C*z)))] * integral_0^z q''(z') exp(-C*(z - z')) dz'

    with C [1/in] = 0.15 * (1 - x_e)^4.31 / (G_US / 1e6)^0.478 converted to [1/m].
    For uniform axial heat flux, F(z) == 1.0 identically.
    """
    z = np.asarray(z_m, dtype=float)
    q = np.asarray(q_flux_w_m2, dtype=float)
    xe = np.asarray(x_eq, dtype=float)
    n = len(z)
    f_arr = np.ones(n, dtype=float)

    g_m = max(mass_flux_kg_m2s * _KG_M2S_TO_LBM_HRFT2 / 1.0e6, 0.20)
    c_in = 0.15 * (np.clip(1.0 - xe, 0.12, 1.50) ** 4.31) / (g_m ** 0.478)
    c_m = c_in * _M_TO_IN  # [1/m]

    for i in range(1, n):
        zi = z[i]
        qi = q[i]
        ci = c_m[i]
        if zi <= 1.0e-7 or qi <= 1.0e-3:
            f_arr[i] = 1.0
            continue
        # Exact integration of piecewise-linear q''(z') * exp(-ci*(zi - z')) on each sub-interval
        z_sub = z[: i + 1]
        q_sub = q[: i + 1]
        dz = np.diff(z_sub)
        q0 = q_sub[:-1]
        q1 = q_sub[1:]
        slope = (q1 - q0) / dz

        # Analytical integral over [z_k, z_{k+1}] of (q0 + slope*(s - z_k)) * exp(-ci*(zi - s)) ds
        e0 = np.exp(-ci * (zi - z_sub[:-1]))
        e1 = np.exp(-ci * (zi - z_sub[1:]))
        inv_c = 1.0 / ci
        seg_int = inv_c * (q1 * e1 - q0 * e0) - (inv_c * inv_c) * slope * (e1 - e0)
        total_int = float(np.sum(seg_int))

        denom = qi * (1.0 - math.exp(-ci * zi))
        f_val = (ci * total_int) / denom if denom > 1.0e-9 else 1.0
        f_arr[i] = float(np.clip(f_val, 0.45, 2.50))

    return f_arr


def evaluate_dnbr(
    sub_result: SubchannelResult,
    safety_limit: float = DNBR_DESIGN_LIMIT,
    use_tong_f: bool = True,
) -> DNBRResult:
    """Evaluate W-3 CHF, Tong F-factor, DNBR(z), and MDNBR safety margin."""
    spec = sub_result.spec
    sat = saturation_properties(spec.pressure_mpa)

    q_chf_eu = w3_chf_equivalent_uniform(
        pressure_mpa=spec.pressure_mpa,
        mass_flux_kg_m2s=spec.mass_flux_kg_m2s,
        hydraulic_diameter_m=spec.hydraulic_diameter_m,
        h_inlet_kj_kg=sub_result.h_inlet_kj_kg,
        x_eq=sub_result.x_eq,
        h_f_kj_kg=sat.h_f_kj_kg,
    )

    if use_tong_f:
        f_fac = tong_f_factor(
            z_m=sub_result.z_m,
            q_flux_w_m2=sub_result.q_flux_w_m2,
            x_eq=sub_result.x_eq,
            mass_flux_kg_m2s=spec.mass_flux_kg_m2s,
        )
    else:
        f_fac = np.ones_like(q_chf_eu)

    q_chf_nu = q_chf_eu / f_fac
    q_safe = np.maximum(sub_result.q_flux_w_m2, 1.0)
    dnbr = q_chf_nu / q_safe

    # Exclude exact boundaries where cosine flux can drop to zero if unchopped (F_z >= pi/2)
    valid_mask = sub_result.q_flux_w_m2 > 0.05 * float(np.max(sub_result.q_flux_w_m2))
    masked_dnbr = np.where(valid_mask, dnbr, np.inf)
    idx_min = int(np.argmin(masked_dnbr))
    mdnbr = float(dnbr[idx_min])
    z_mdnbr = float(sub_result.z_m[idx_min])

    if mdnbr < safety_limit:
        status: Literal["NOMINAL", "CAUTION", "DNB_BREACH"] = "DNB_BREACH"
    elif mdnbr < DNBR_CAUTION_LIMIT:
        status = "CAUTION"
    else:
        status = "NOMINAL"

    return DNBRResult(
        z_m=sub_result.z_m,
        q_flux_w_m2=sub_result.q_flux_w_m2,
        q_chf_eu_w_m2=q_chf_eu,
        tong_f_factor=f_fac,
        q_chf_nu_w_m2=q_chf_nu,
        dnbr=dnbr,
        mdnbr=mdnbr,
        mdnbr_elevation_m=z_mdnbr,
        mdnbr_rel_height=z_mdnbr / spec.active_height_m,
        mdnbr_index=idx_min,
        safety_limit=safety_limit,
        status=status,
        margin_ratio=mdnbr / safety_limit,
    )


def compute_operating_envelope(
    base_spec: Optional[PWRCoreSpec] = None,
    power_pct_grid: Optional[np.ndarray] = None,
    flow_pct_grid: Optional[np.ndarray] = None,
    n_nodes: int = 61,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Sweep Power (%) vs Primary Flow (%) to compute 2D maps of MDNBR and Peak T_cl [C].

    Returns (power_pct_grid, flow_pct_grid, mdnbr_map[flow, power], tcl_map[flow, power]).
    """
    if base_spec is None:
        base_spec = PWRCoreSpec()
    if power_pct_grid is None:
        power_pct_grid = np.linspace(40.0, 145.0, 29)
    if flow_pct_grid is None:
        flow_pct_grid = np.linspace(40.0, 120.0, 25)

    mdnbr_map = np.empty((len(flow_pct_grid), len(power_pct_grid)), dtype=float)
    tcl_map = np.empty_like(mdnbr_map)

    for j, f_pct in enumerate(flow_pct_grid):
        for i, p_pct in enumerate(power_pct_grid):
            s = replace(
                base_spec,
                thermal_power_mw=base_spec.thermal_power_mw * (p_pct / 100.0),
                core_mass_flow_kg_s=base_spec.core_mass_flow_kg_s * (f_pct / 100.0),
            )
            sub = solve_subchannel(s, n_nodes=n_nodes, hot_channel=True)
            d = evaluate_dnbr(sub)
            mdnbr_map[j, i] = d.mdnbr
            tcl_map[j, i] = sub.max_fuel_centerline_c

    return power_pct_grid, flow_pct_grid, mdnbr_map, tcl_map
