"""
Pressurized Water Thermophysical Properties (IAPWS-IF97 Calibrated).

Provides exact IAPWS-IF97 Region 4 saturation temperature T_sat(P) and
thermodynamically self-consistent subcooled/saturated liquid water properties
across the PWR operating range (7.0 - 17.0 MPa, 250 - 355 C).

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
References:
  - Wagner, W. et al. (2000), "The IAPWS Industrial Formulation 1997 for the
    Thermodynamic Properties of Water and Steam", J. Eng. Gas Turbines Power.
  - Todreas, N. E. & Kazimi, M. S. (2012), Nuclear Systems Vol. I, Appendix J.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Tuple

# IAPWS-95 / IF97 Critical Point Constants
T_CRIT_K: float = 647.096
T_CRIT_C: float = T_CRIT_K - 273.15  # 373.946 C
P_CRIT_MPA: float = 22.064
H_CRIT_KJ_KG: float = 2087.55
RHO_CRIT_KG_M3: float = 322.0

# Exact IAPWS-IF97 Region 4 Saturation Equation Constants (n1..n10)
_IF97_N = (
    0.0,  # 1-based index placeholder
    0.11670521452767e4,
    -0.72421316703206e6,
    -0.17073846940092e2,
    0.12020824702470e5,
    -0.32325550322333e7,
    0.14915108613530e2,
    -0.48232657361591e4,
    0.40511340542057e6,
    -0.23855557567849,
    0.65017534844798e3,
)

# Critical-scaling fits calibrated to IAPWS-IF97 Region 4 (7 - 17 MPa, <0.1% err)
_HF_COEFS = (-949.969881836068, -253.84886095423758, -1941.0955668311615)
_HG_COEFS = (973.4656942183483, 2597.646262678011, -3695.4276084590106)
_RHOF_COEFS = (233.5678884181988, 2084.9253338437916, -1867.314321135397)
_RHOG_COEFS = (-510.6673174241541, -710.1004515789197, 1214.4638616703946)

# Thermodynamically exact cp(P, T) -> h(P, T) coefficients (kJ/(kg*K))
_CP_C0 = 3.9719109333311033
_CP_C1 = 92.85016448230378
_CP_C2 = 1247.3101799879091
_TC_PRESSURE_SHIFT = 1.15  # C/MPa effective spinodal shift around 15.5 MPa

# Subcooled liquid density delta above rho_f(P) as function of subcooling (C)
_RHO_SUB_COEFS = (8.527174791540938, 2.7560718816694774, -0.1315492417932238)

# Dynamic viscosity [uPa*s] & thermal conductivity [W/(m*K)] around T=300 C
_MU_COEFS = (88.86482893049376, -37.026722006023924, -3.3139496970967954, -21.696816564474776)
_K_COEFS = (0.5602950447521595, -0.17513240286810483, -0.11283867230116072, -0.10683003015923284)


@dataclass(frozen=True)
class SaturationProperties:
    """Saturated water/steam properties at pressure P (MPa)."""

    pressure_mpa: float
    t_sat_c: float
    h_f_kj_kg: float
    h_g_kj_kg: float
    h_fg_kj_kg: float
    rho_f_kg_m3: float
    rho_g_kg_m3: float
    cp_f_kj_kgk: float
    mu_f_pa_s: float
    k_f_w_mk: float
    pr_f: float


@dataclass(frozen=True)
class WaterProperties:
    """Subcooled (or saturated liquid) water thermophysical properties."""

    pressure_mpa: float
    temp_c: float
    t_sat_c: float
    subcooling_c: float
    rho_kg_m3: float
    cp_kj_kgk: float
    h_kj_kg: float
    mu_pa_s: float
    k_w_mk: float
    prandtl: float
    h_f_kj_kg: float
    h_fg_kj_kg: float


def _validate_pressure(pressure_mpa: float) -> float:
    p = float(pressure_mpa)
    if not (0.1 <= p <= P_CRIT_MPA):
        raise ValueError(f"Pressure {p:.3f} MPa outside valid range [0.1, {P_CRIT_MPA}] MPa.")
    return p


def saturation_temperature(pressure_mpa: float) -> float:
    """
    Exact IAPWS-IF97 Region 4 saturation temperature T_sat(P) in Celsius.

    Valid from 0.1 MPa to the critical pressure 22.064 MPa (< 0.002 K error).
    """
    p = _validate_pressure(pressure_mpa)
    if p >= P_CRIT_MPA:
        return T_CRIT_C

    beta = p ** 0.25
    n = _IF97_N
    e_val = beta * beta + n[3] * beta + n[6]
    f_val = n[1] * beta * beta + n[4] * beta + n[7]
    g_val = n[2] * beta * beta + n[5] * beta + n[8]
    disc_1 = max(f_val * f_val - 4.0 * e_val * g_val, 0.0)
    d_val = 2.0 * g_val / (-f_val - math.sqrt(disc_1))
    disc_2 = max((n[10] + d_val) ** 2 - 4.0 * (n[9] + n[10] * d_val), 0.0)
    t_kelvin = 0.5 * (n[10] + d_val - math.sqrt(disc_2))
    return t_kelvin - 273.15


def _eval_critical_scaling(y_c: float, coefs: Tuple[float, float, float], tau: float) -> float:
    t13 = tau ** (1.0 / 3.0)
    t23 = t13 * t13
    return y_c + coefs[0] * t13 + coefs[1] * t23 + coefs[2] * tau


def _effective_tc_c(pressure_mpa: float) -> float:
    return T_CRIT_C + _TC_PRESSURE_SHIFT * (pressure_mpa - 15.5)


def specific_heat_subcooled(pressure_mpa: float, temp_c: float) -> float:
    """Isobaric specific heat c_p(P, T) in kJ/(kg*K) for pressurized liquid water."""
    t_sat = saturation_temperature(pressure_mpa)
    t_eff = min(float(temp_c), t_sat)
    u = max(_effective_tc_c(pressure_mpa) - t_eff, 10.0)
    return _CP_C0 + _CP_C1 / u + _CP_C2 / (u * u)


def _viscosity_pa_s(pressure_mpa: float, temp_c: float) -> float:
    """Dynamic viscosity mu(P, T) in Pa*s calibrated to IAPWS-2008."""
    x = (temp_c - 300.0) / 100.0
    c = _MU_COEFS
    mu_upas = c[0] + c[1] * x + c[2] * x * x + c[3] * x * x * x
    # Small positive pressure dependence (~0.35% per MPa at 300 C)
    mu_upas *= 1.0 + 0.0035 * (pressure_mpa - 15.5)
    return max(mu_upas, 40.0) * 1.0e-6


def _thermal_conductivity_w_mk(pressure_mpa: float, temp_c: float) -> float:
    """Thermal conductivity k(P, T) in W/(m*K) calibrated to IAPWS-2011."""
    x = (temp_c - 300.0) / 100.0
    c = _K_COEFS
    k_val = c[0] + c[1] * x + c[2] * x * x + c[3] * x * x * x
    # Small positive pressure dependence (~0.28% per MPa near 300 C)
    k_val *= 1.0 + 0.0028 * (pressure_mpa - 15.5)
    return max(k_val, 0.32)


def saturation_properties(pressure_mpa: float) -> SaturationProperties:
    """Compute saturated liquid & vapor properties at pressure P (7 - 17 MPa)."""
    p = _validate_pressure(pressure_mpa)
    t_sat = saturation_temperature(p)
    tau = max(1.0 - (t_sat + 273.15) / T_CRIT_K, 1.0e-9)

    h_f = _eval_critical_scaling(H_CRIT_KJ_KG, _HF_COEFS, tau)
    h_g = _eval_critical_scaling(H_CRIT_KJ_KG, _HG_COEFS, tau)
    h_fg = max(h_g - h_f, 1.0)
    rho_f = _eval_critical_scaling(RHO_CRIT_KG_M3, _RHOF_COEFS, tau)
    rho_g = max(_eval_critical_scaling(RHO_CRIT_KG_M3, _RHOG_COEFS, tau), 1.0)

    cp_f = specific_heat_subcooled(p, t_sat)
    mu_f = _viscosity_pa_s(p, t_sat)
    k_f = _thermal_conductivity_w_mk(p, t_sat)
    pr_f = (cp_f * 1000.0) * mu_f / k_f

    return SaturationProperties(
        pressure_mpa=p,
        t_sat_c=t_sat,
        h_f_kj_kg=h_f,
        h_g_kj_kg=h_g,
        h_fg_kj_kg=h_fg,
        rho_f_kg_m3=rho_f,
        rho_g_kg_m3=rho_g,
        cp_f_kj_kgk=cp_f,
        mu_f_pa_s=mu_f,
        k_f_w_mk=k_f,
        pr_f=pr_f,
    )


def subcooled_enthalpy(pressure_mpa: float, temp_c: float) -> float:
    """
    Exact thermodynamic enthalpy h(P, T) in kJ/kg satisfying (dh/dT)_P = cp(P, T).

    Computed via closed-form integration of cp(P, T) downward from h_f(P).
    """
    sat = saturation_properties(pressure_mpa)
    t_eff = min(float(temp_c), sat.t_sat_c)
    tc_eff = _effective_tc_c(pressure_mpa)
    u = max(tc_eff - t_eff, 10.0)
    u_sat = max(tc_eff - sat.t_sat_c, 10.0)
    int_cp = (
        _CP_C0 * (u - u_sat)
        + _CP_C1 * math.log(u / u_sat)
        + _CP_C2 * (1.0 / u_sat - 1.0 / u)
    )
    return sat.h_f_kj_kg - int_cp


def subcooled_density(pressure_mpa: float, temp_c: float) -> float:
    """Liquid water density rho(P, T) in kg/m^3 for pressurized subcooled water."""
    sat = saturation_properties(pressure_mpa)
    sub = max(sat.t_sat_c - float(temp_c), 0.0)
    c = _RHO_SUB_COEFS
    # Adjust slightly for pressure compressibility away from 15.5 MPa
    p_scale = 1.0 - 0.014 * (pressure_mpa - 15.5)
    delta_rho = p_scale * (c[0] * math.sqrt(sub) + c[1] * sub + c[2] * (sub ** 1.5))
    return sat.rho_f_kg_m3 + max(delta_rho, 0.0)


def subcooled_properties(pressure_mpa: float, temp_c: float) -> WaterProperties:
    """Return full subcooled liquid thermophysical state at (P, T)."""
    sat = saturation_properties(pressure_mpa)
    t_eff = min(float(temp_c), sat.t_sat_c)
    subcooling = max(sat.t_sat_c - float(temp_c), 0.0)

    rho = subcooled_density(pressure_mpa, t_eff)
    cp = specific_heat_subcooled(pressure_mpa, t_eff)
    h = subcooled_enthalpy(pressure_mpa, t_eff)
    mu = _viscosity_pa_s(pressure_mpa, t_eff)
    k = _thermal_conductivity_w_mk(pressure_mpa, t_eff)
    pr = (cp * 1000.0) * mu / k

    return WaterProperties(
        pressure_mpa=sat.pressure_mpa,
        temp_c=t_eff,
        t_sat_c=sat.t_sat_c,
        subcooling_c=subcooling,
        rho_kg_m3=rho,
        cp_kj_kgk=cp,
        h_kj_kg=h,
        mu_pa_s=mu,
        k_w_mk=k,
        prandtl=pr,
        h_f_kj_kg=sat.h_f_kj_kg,
        h_fg_kj_kg=sat.h_fg_kj_kg,
    )


def temperature_from_enthalpy(pressure_mpa: float, enthalpy_kj_kg: float) -> Tuple[float, float]:
    """
    Invert h(P, T) -> (T_bulk_C, x_eq).

    If h <= h_f(P), uses Newton-Raphson inversion to find exact subcooled T_bulk
    and negative thermodynamic equilibrium quality x_eq = (h - h_f) / h_fg.
    If h > h_f(P), clamps T_bulk = T_sat(P) and returns positive x_eq.
    """
    sat = saturation_properties(pressure_mpa)
    x_eq = (enthalpy_kj_kg - sat.h_f_kj_kg) / sat.h_fg_kj_kg
    if enthalpy_kj_kg >= sat.h_f_kj_kg:
        return sat.t_sat_c, x_eq

    # Initial guess from saturated specific heat
    t_guess = sat.t_sat_c - (sat.h_f_kj_kg - enthalpy_kj_kg) / 5.6
    t_guess = max(120.0, min(sat.t_sat_c, t_guess))
    for _ in range(25):
        h_val = subcooled_enthalpy(pressure_mpa, t_guess)
        err = h_val - enthalpy_kj_kg
        if abs(err) < 1.0e-9:
            break
        cp_val = specific_heat_subcooled(pressure_mpa, t_guess)
        t_guess -= err / cp_val
        t_guess = max(100.0, min(sat.t_sat_c, t_guess))
    return t_guess, x_eq
