"""
1D PWR Subchannel & 2D Cylindrical Fuel Pin Thermal-Hydraulics Solver.

Implements the HPR1000-class Pressurized Water Reactor single-channel and
hot-channel thermal-hydraulic model following Todreas & Kazimi (Nuclear
Systems Vol. I & II):
  - Chopped-cosine / generalized axial linear heat generation rate q'(z)
  - Exact axial enthalpy h(z) and bulk coolant temperature T_b(z) integration
  - Turbulent forced convection via Dittus-Boelter (Nu = 0.023 Re^0.8 Pr^0.4)
  - Subcooled & saturated nucleate boiling via Thom (1965) / Jens-Lottes (1951)
  - Multi-layer cylindrical fuel pin conduction across Zircaloy-4 cladding,
    He gap conductance, and Fink (2000) temperature-dependent UO2 conductivity
  - Full 2D radial-axial fuel temperature field T(r, z)

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal, Optional, Tuple

import numpy as np

from .water_props import (
    saturation_properties,
    subcooled_properties,
    temperature_from_enthalpy,
)

# 8-point Gauss-Legendre nodes/weights on [0, 1] for fast UO2 k(T) integration
_GL8_X = np.array(
    [
        0.019855071751231884,
        0.10166676129318663,
        0.2372337950418355,
        0.4082826787521751,
        0.5917173212478249,
        0.7627662049581645,
        0.8983332387068134,
        0.9801449282487681,
    ],
    dtype=float,
)
_GL8_W = np.array(
    [
        0.05061426814518813,
        0.11119051722668723,
        0.15685332293894364,
        0.18134189168918099,
        0.18134189168918099,
        0.15685332293894364,
        0.11119051722668723,
        0.05061426814518813,
    ],
    dtype=float,
)


@dataclass(frozen=True)
class PWRCoreSpec:
    """Reference HPR1000-class Pressurized Water Reactor core & fuel pin spec."""

    name: str = "HPR1000 Reference PWR (17x17)"
    thermal_power_mw: float = 3050.0
    fuel_heat_fraction: float = 0.974
    n_assemblies: int = 177
    rods_per_assembly: int = 264
    active_height_m: float = 3.66
    pitch_m: float = 0.0126
    clad_od_m: float = 0.00950
    clad_thickness_m: float = 0.00057
    gap_thickness_m: float = 0.000085
    pressure_mpa: float = 15.5
    t_inlet_c: float = 291.5
    core_mass_flow_kg_s: float = 14800.0
    # Hot-channel & nuclear peaking factors
    f_delta_h: float = 1.55       # Radial/enthalpy-rise peaking factor F_dH^N
    f_z: float = 1.45             # Axial peaking factor F_z
    f_q_eng: float = 1.03         # Engineering heat-flux hot-channel factor F_q^E
    f_dh_eng: float = 1.03        # Engineering enthalpy-rise factor F_dH^E
    # Fuel pin material parameters
    h_gap_w_m2k: float = 6000.0   # Pellet-cladding He gap conductance [W/(m^2*K)]
    k_clad_const_w_mk: Optional[float] = None  # None => MATPRO Zircaloy-4 k(T)
    k_uo2_const_w_mk: Optional[float] = None   # None => Fink (2000) 95% TD UO2 k(T)
    boiling_model: Literal["thom", "jens-lottes"] = "thom"

    @property
    def n_rods(self) -> int:
        return self.n_assemblies * self.rods_per_assembly

    @property
    def r_co_m(self) -> float:
        return 0.5 * self.clad_od_m

    @property
    def r_ci_m(self) -> float:
        return self.r_co_m - self.clad_thickness_m

    @property
    def r_fuel_m(self) -> float:
        return self.r_ci_m - self.gap_thickness_m

    @property
    def flow_area_m2(self) -> float:
        """Unit-cell square-lattice subchannel coolant flow area A_f [m^2]."""
        return self.pitch_m ** 2 - 0.25 * math.pi * (self.clad_od_m ** 2)

    @property
    def wetted_perimeter_m(self) -> float:
        """Heated / wetted perimeter of unit-cell fuel rod P_w = pi * D_co [m]."""
        return math.pi * self.clad_od_m

    @property
    def hydraulic_diameter_m(self) -> float:
        """Subchannel equivalent hydraulic diameter D_h = 4 A_f / P_w [m]."""
        return 4.0 * self.flow_area_m2 / self.wetted_perimeter_m

    @property
    def channel_mass_flow_kg_s(self) -> float:
        """Nominal coolant mass flow rate per fuel-rod subchannel [kg/s]."""
        return self.core_mass_flow_kg_s / self.n_rods

    @property
    def mass_flux_kg_m2s(self) -> float:
        """Subchannel coolant mass flux G = m_dot / A_f [kg/(m^2*s)]."""
        return self.channel_mass_flow_kg_s / self.flow_area_m2

    @property
    def avg_linear_heat_rate_w_m(self) -> float:
        """Core-average fuel rod linear heat generation rate q'_avg [W/m]."""
        return (self.thermal_power_mw * 1.0e6 * self.fuel_heat_fraction) / (
            self.n_rods * self.active_height_m
        )

    @property
    def f_q_total(self) -> float:
        """Total heat flux hot-channel factor F_q = F_dH * F_z * F_q^E."""
        return self.f_delta_h * self.f_z * self.f_q_eng


def uo2_thermal_conductivity(temp_c: float) -> float:
    """
    Fink (2000) thermal conductivity of 95% TD unirradiated UO2 [W/(m*K)].

    Captures phonon-scattering decline up to ~1900 K and small-polaron /
    radiative heat transport upturn at high temperature.
    """
    t_k = max(float(temp_c) + 273.15, 300.0)
    t_scaled = t_k / 1000.0
    k_phonon = 100.0 / (7.5408 + 17.692 * t_scaled + 3.6142 * t_scaled * t_scaled)
    k_polaron = (6400.0 / (t_scaled ** 2.5)) * math.exp(-16.35 / t_scaled)
    return k_phonon + k_polaron


def zircaloy4_thermal_conductivity(temp_c: float) -> float:
    """MATPRO correlation for Zircaloy-4 cladding thermal conductivity [W/(m*K)]."""
    t_k = max(float(temp_c) + 273.15, 300.0)
    return 12.767 - 5.4348e-4 * t_k + 8.9818e-6 * (t_k ** 2) - 1.5477e-9 * (t_k ** 3)


def uo2_conductivity_integral(
    t_low_c: float,
    t_high_c: float,
    k_const: Optional[float] = None,
) -> float:
    """Evaluate integral_{t_low}^{t_high} k_UO2(T) dT [W/m] via 8-pt Gauss-Legendre."""
    if k_const is not None:
        return k_const * (t_high_c - t_low_c)
    if t_high_c <= t_low_c:
        return 0.0
    dt = t_high_c - t_low_c
    temps = t_low_c + dt * _GL8_X
    # Vectorized Fink evaluation
    t_k = np.maximum(temps + 273.15, 300.0)
    ts = t_k / 1000.0
    k_vals = 100.0 / (7.5408 + 17.692 * ts + 3.6142 * ts * ts) + (
        6400.0 / (ts ** 2.5)
    ) * np.exp(-16.35 / ts)
    return float(dt * np.dot(_GL8_W, k_vals))


def solve_uo2_temperature(
    t_surface_c: float,
    target_integral_w_m: float,
    k_const: Optional[float] = None,
) -> float:
    """
    Invert integral_{T_fs}^{T} k_UO2(T') dT' = target_integral_w_m for T [C].

    Uses Newton-Raphson with exact analytical derivative dI/dT = k_UO2(T) > 0.
    """
    if target_integral_w_m <= 0.0:
        return t_surface_c
    if k_const is not None:
        return t_surface_c + target_integral_w_m / k_const

    t_guess = t_surface_c + target_integral_w_m / 3.0
    for _ in range(25):
        val = uo2_conductivity_integral(t_surface_c, t_guess)
        err = val - target_integral_w_m
        if abs(err) < 1.0e-7:
            break
        k_local = uo2_thermal_conductivity(t_guess)
        t_guess = max(t_surface_c, t_guess - err / k_local)
    return t_guess


def solve_chopped_cosine_extrapolated_height(height_m: float, f_z: float) -> Tuple[float, float]:
    """
    Determine axial shape parameter for peaking factor F_z = q'_max / q'_avg.

    Returns (mode_extrapolated_height_m, power_exponent):
      - For 1.0 <= F_z <= pi/2: exact chopped cosine cos(pi*(z - H/2)/H_e),
        solving alpha / sin(alpha) = F_z with alpha = pi * H / (2 * H_e).
      - For F_z > pi/2: generalized cosine power cos^gamma(pi*(z - H/2)/H)
        with exact integral normalization.
    """
    if f_z < 1.0:
        raise ValueError(f"Axial peaking factor F_z={f_z} must be >= 1.0.")
    if abs(f_z - 1.0) < 1.0e-6:
        return 1.0e9, 1.0

    half_pi = 0.5 * math.pi
    if f_z <= half_pi + 1.0e-9:
        # Solve alpha / sin(alpha) = f_z on (0, pi/2] via bisection + Newton
        lo, hi = 1.0e-6, half_pi
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            val = mid / math.sin(mid)
            if val < f_z:
                lo = mid
            else:
                hi = mid
        alpha = 0.5 * (lo + hi)
        h_e = half_pi * height_m / alpha
        return h_e, 1.0

    # For F_z > pi/2, use cos^gamma(pi*(z - H/2)/H), mean = Gamma((g+1)/2)/(sqrt(pi)*Gamma(g/2+1))
    lo, hi = 1.0, 20.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        mean_val = math.gamma(0.5 * (mid + 1.0)) / (math.sqrt(math.pi) * math.gamma(0.5 * mid + 1.0))
        if (1.0 / mean_val) < f_z:
            lo = mid
        else:
            hi = mid
    gamma = 0.5 * (lo + hi)
    return height_m, gamma


def axial_power_shape(z_m: np.ndarray, height_m: float, f_z: float) -> np.ndarray:
    """
    Normalized axial power profile f_z(z) such that mean(f_z) = 1 and max(f_z) = F_z.
    """
    z_arr = np.asarray(z_m, dtype=float)
    if abs(f_z - 1.0) < 1.0e-6:
        return np.ones_like(z_arr)
    h_e, gamma = solve_chopped_cosine_extrapolated_height(height_m, f_z)
    arg = math.pi * (z_arr - 0.5 * height_m) / h_e
    raw = np.maximum(np.cos(arg), 0.0) ** gamma
    return f_z * raw


def dittus_boelter_htc(
    mass_flux_kg_m2s: float,
    hydraulic_diameter_m: float,
    mu_pa_s: float,
    k_w_mk: float,
    prandtl: float,
) -> Tuple[float, float, float]:
    """
    Compute Reynolds number, Nusselt number, and single-phase HTC [W/(m^2*K)]
    using the Dittus-Boelter heating correlation: Nu = 0.023 Re^0.8 Pr^0.4.
    """
    re = max(mass_flux_kg_m2s * hydraulic_diameter_m / mu_pa_s, 100.0)
    if re < 2300.0:
        # Laminar fallback for extreme natural-circulation / pump-trip flow
        nu = 4.36
    else:
        nu = 0.023 * (re ** 0.8) * (prandtl ** 0.4)
    htc = nu * k_w_mk / hydraulic_diameter_m
    return re, nu, htc


def nucleate_boiling_superheat(
    heat_flux_w_m2: float,
    pressure_mpa: float,
    model: Literal["thom", "jens-lottes"] = "thom",
) -> float:
    """
    Wall superheat Delta_T_sat = T_wall - T_sat [C] in nucleate boiling.

    - Thom (1965):       Delta_T_sat = 22.65 * (q'' / 1e6)^0.50 * exp(-P / 8.7)
    - Jens-Lottes (1951): Delta_T_sat = 25.00 * (q'' / 1e6)^0.25 * exp(-P / 6.2)
    """
    q_mw = max(heat_flux_w_m2 / 1.0e6, 0.0)
    if q_mw <= 0.0:
        return 0.0
    if model == "jens-lottes":
        return 25.0 * (q_mw ** 0.25) * math.exp(-pressure_mpa / 6.2)
    return 22.65 * math.sqrt(q_mw) * math.exp(-pressure_mpa / 8.7)


@dataclass
class SubchannelResult:
    """Complete axial thermal-hydraulic solution along a PWR subchannel."""

    spec: PWRCoreSpec
    is_hot_channel: bool
    z_m: np.ndarray
    q_prime_w_m: np.ndarray        # Linear heat generation rate q'(z) [W/m]
    q_flux_w_m2: np.ndarray        # Cladding outer surface heat flux q''(z) [W/m^2]
    h_bulk_kj_kg: np.ndarray       # Bulk coolant enthalpy h(z) [kJ/kg]
    x_eq: np.ndarray               # Thermodynamic equilibrium quality x_e(z)
    t_bulk_c: np.ndarray           # Bulk coolant temperature T_b(z) [C]
    t_clad_outer_c: np.ndarray     # Cladding outer surface T_co(z) [C]
    t_clad_inner_c: np.ndarray     # Cladding inner surface T_ci(z) [C]
    t_fuel_surf_c: np.ndarray      # UO2 pellet outer surface T_fs(z) [C]
    t_fuel_center_c: np.ndarray    # UO2 fuel centerline T_cl(z) [C]
    htc_eff_w_m2k: np.ndarray      # Effective wall-to-coolant HTC [W/(m^2*K)]
    reynolds: np.ndarray           # Local Reynolds number Re(z)
    prandtl: np.ndarray            # Local Prandtl number Pr(z)
    nusselt: np.ndarray            # Local Dittus-Boelter Nu(z)
    boiling_flag: np.ndarray       # 0 = single-phase, 1 = subcooled boiling, 2 = sat boiling
    t_sat_c: float
    h_inlet_kj_kg: float
    h_outlet_kj_kg: float
    channel_power_w: float
    extrapolated_height_m: float
    onb_elevation_m: Optional[float]

    @property
    def max_fuel_centerline_c(self) -> float:
        return float(np.max(self.t_fuel_center_c))

    @property
    def max_clad_outer_c(self) -> float:
        return float(np.max(self.t_clad_outer_c))

    @property
    def outlet_subcooling_c(self) -> float:
        return float(self.t_sat_c - self.t_bulk_c[-1])


@dataclass
class RadialPinProfile:
    """2D radial temperature distribution across UO2, He gap, cladding & coolant."""

    z_elevation_m: float
    q_prime_w_m: float
    r_mm: np.ndarray
    temp_c: np.ndarray
    region_labels: Tuple[str, ...]
    t_fuel_center_c: float
    t_fuel_surf_c: float
    t_clad_inner_c: float
    t_clad_outer_c: float
    t_bulk_c: float


def solve_subchannel(
    spec: Optional[PWRCoreSpec] = None,
    n_nodes: int = 121,
    hot_channel: bool = True,
) -> SubchannelResult:
    """
    Solve steady-state 1D PWR subchannel thermal-hydraulics and fuel pin temperatures.

    If `hot_channel=True`, applies nuclear & engineering hot-channel factors:
      - Coolant enthalpy rise scales with F_dH * F_dH^E (conservative closed channel)
      - Local fuel pin heat flux scales with F_dH * F_q^E * f_z(z)
    If `hot_channel=False`, solves the core-average channel (F_dH = F_q^E = F_dH^E = 1).
    """
    if spec is None:
        spec = PWRCoreSpec()
    if n_nodes < 11:
        raise ValueError("n_nodes must be >= 11 for accurate axial integration.")

    z = np.linspace(0.0, spec.active_height_m, n_nodes)
    shape = axial_power_shape(z, spec.active_height_m, spec.f_z)
    h_e, _ = solve_chopped_cosine_extrapolated_height(spec.active_height_m, spec.f_z)

    # Exact discrete-trapezoid renormalization so integral q'(z) dz matches exact channel power
    mean_shape_trap = float(np.trapezoid(shape, z) / spec.active_height_m)
    shape = shape / mean_shape_trap

    q_avg = spec.avg_linear_heat_rate_w_m
    if hot_channel:
        # Local linear heat rate for hot rod conduction & heat flux
        q_prime_rod = q_avg * spec.f_delta_h * spec.f_q_eng * shape
        # Effective linear heat rate entering hot subchannel enthalpy balance
        q_prime_enthalpy = q_avg * spec.f_delta_h * spec.f_dh_eng * shape
    else:
        q_prime_rod = q_avg * shape
        q_prime_enthalpy = q_avg * shape

    q_flux = q_prime_rod / spec.wetted_perimeter_m

    # Inlet fluid state
    sat = saturation_properties(spec.pressure_mpa)
    inlet_props = subcooled_properties(spec.pressure_mpa, spec.t_inlet_c)
    h_in = inlet_props.h_kj_kg
    m_dot = spec.channel_mass_flow_kg_s
    g_flux = spec.mass_flux_kg_m2s
    d_h = spec.hydraulic_diameter_m

    # Cumulative axial enthalpy integration (exact trapezoidal rule)
    dz = np.diff(z)
    dh_steps_kj = 0.5 * (q_prime_enthalpy[:-1] + q_prime_enthalpy[1:]) * dz / (1000.0 * m_dot)
    h_bulk = np.empty(n_nodes, dtype=float)
    h_bulk[0] = h_in
    h_bulk[1:] = h_in + np.cumsum(dh_steps_kj)
    channel_power_w = float(np.trapezoid(q_prime_enthalpy, z))

    # Allocate axial profiles
    x_eq = np.empty(n_nodes, dtype=float)
    t_bulk = np.empty(n_nodes, dtype=float)
    t_co = np.empty(n_nodes, dtype=float)
    t_ci = np.empty(n_nodes, dtype=float)
    t_fs = np.empty(n_nodes, dtype=float)
    t_cl = np.empty(n_nodes, dtype=float)
    htc_eff = np.empty(n_nodes, dtype=float)
    re_arr = np.empty(n_nodes, dtype=float)
    pr_arr = np.empty(n_nodes, dtype=float)
    nu_arr = np.empty(n_nodes, dtype=float)
    boil_flag = np.zeros(n_nodes, dtype=int)

    ln_clad_ratio = math.log(spec.r_co_m / spec.r_ci_m)
    onb_z: Optional[float] = None

    for i in range(n_nodes):
        tb_i, xe_i = temperature_from_enthalpy(spec.pressure_mpa, h_bulk[i])
        t_bulk[i] = tb_i
        x_eq[i] = xe_i

        fluid = subcooled_properties(spec.pressure_mpa, tb_i)
        re_i, nu_i, htc_1p = dittus_boelter_htc(
            g_flux, d_h, fluid.mu_pa_s, fluid.k_w_mk, fluid.prandtl
        )
        re_arr[i] = re_i
        pr_arr[i] = fluid.prandtl
        nu_arr[i] = nu_i

        q_pp = q_flux[i]
        q_p = q_prime_rod[i]

        t_co_1p = tb_i + q_pp / htc_1p
        dt_sat_boil = nucleate_boiling_superheat(q_pp, spec.pressure_mpa, spec.boiling_model)
        t_co_boil = sat.t_sat_c + dt_sat_boil

        if xe_i >= 0.0:
            t_co[i] = t_co_boil
            boil_flag[i] = 2
            htc_eff[i] = q_pp / max(t_co[i] - tb_i, 0.05)
            if onb_z is None:
                onb_z = float(z[i])
        elif t_co_1p > t_co_boil:
            t_co[i] = t_co_boil
            boil_flag[i] = 1
            htc_eff[i] = q_pp / max(t_co[i] - tb_i, 0.05)
            if onb_z is None:
                onb_z = float(z[i])
        else:
            t_co[i] = t_co_1p
            boil_flag[i] = 0
            htc_eff[i] = htc_1p

        # Cylindrical conduction across Zircaloy-4 cladding (2-step Picard for k(T))
        if spec.k_clad_const_w_mk is not None:
            k_clad = spec.k_clad_const_w_mk
            dt_clad = q_p * ln_clad_ratio / (2.0 * math.pi * k_clad)
        else:
            k_c = zircaloy4_thermal_conductivity(t_co[i])
            dt_clad = q_p * ln_clad_ratio / (2.0 * math.pi * k_c)
            k_c = zircaloy4_thermal_conductivity(t_co[i] + 0.5 * dt_clad)
            dt_clad = q_p * ln_clad_ratio / (2.0 * math.pi * k_c)
        t_ci[i] = t_co[i] + dt_clad

        # Pellet-cladding He gap temperature jump
        dt_gap = q_p / (2.0 * math.pi * spec.r_fuel_m * spec.h_gap_w_m2k)
        t_fs[i] = t_ci[i] + dt_gap

        # Cylindrical UO2 pellet conduction via exact conductivity integral
        t_cl[i] = solve_uo2_temperature(
            t_fs[i],
            q_p / (4.0 * math.pi),
            k_const=spec.k_uo2_const_w_mk,
        )

    return SubchannelResult(
        spec=spec,
        is_hot_channel=hot_channel,
        z_m=z,
        q_prime_w_m=q_prime_rod,
        q_flux_w_m2=q_flux,
        h_bulk_kj_kg=h_bulk,
        x_eq=x_eq,
        t_bulk_c=t_bulk,
        t_clad_outer_c=t_co,
        t_clad_inner_c=t_ci,
        t_fuel_surf_c=t_fs,
        t_fuel_center_c=t_cl,
        htc_eff_w_m2k=htc_eff,
        reynolds=re_arr,
        prandtl=pr_arr,
        nusselt=nu_arr,
        boiling_flag=boil_flag,
        t_sat_c=sat.t_sat_c,
        h_inlet_kj_kg=h_in,
        h_outlet_kj_kg=float(h_bulk[-1]),
        channel_power_w=channel_power_w,
        extrapolated_height_m=h_e,
        onb_elevation_m=onb_z,
    )


def compute_radial_pin_profile(
    result: SubchannelResult,
    z_elevation_m: Optional[float] = None,
    n_fuel: int = 40,
    n_clad: int = 12,
    n_coolant: int = 16,
) -> RadialPinProfile:
    """
    Compute exact radial temperature profile T(r) at elevation z across:
      UO2 pellet [0, r_f] -> He gap [r_f, r_ci] -> Zircaloy-4 [r_ci, r_co]
      -> thermal boundary layer [r_co, pitch/2].
    """
    spec = result.spec
    if z_elevation_m is None:
        idx = int(np.argmax(result.t_fuel_center_c))
    else:
        idx = int(np.argmin(np.abs(result.z_m - z_elevation_m)))

    z_val = float(result.z_m[idx])
    q_p = float(result.q_prime_w_m[idx])
    t_fs = float(result.t_fuel_surf_c[idx])
    t_ci = float(result.t_clad_inner_c[idx])
    t_co = float(result.t_clad_outer_c[idx])
    t_b = float(result.t_bulk_c[idx])

    # 1. UO2 pellet radial profile
    r_f_arr = np.linspace(0.0, spec.r_fuel_m, n_fuel)
    t_f_arr = np.empty_like(r_f_arr)
    for j, r_val in enumerate(r_f_arr):
        target = (q_p / (4.0 * math.pi)) * (1.0 - (r_val / spec.r_fuel_m) ** 2)
        t_f_arr[j] = solve_uo2_temperature(t_fs, target, k_const=spec.k_uo2_const_w_mk)

    # 2. He gap (linear drop across narrow gap)
    r_gap = np.array([spec.r_fuel_m, spec.r_ci_m])
    t_gap = np.array([t_fs, t_ci])

    # 3. Zircaloy-4 cladding (logarithmic cylindrical profile)
    r_clad = np.linspace(spec.r_ci_m, spec.r_co_m, n_clad)
    ln_full = math.log(spec.r_co_m / spec.r_ci_m)
    t_clad = t_ci - (t_ci - t_co) * (np.log(r_clad / spec.r_ci_m) / ln_full)

    # 4. Coolant thermal boundary layer exponential relaxation to T_bulk
    r_max = 0.5 * spec.pitch_m
    r_cool = np.linspace(spec.r_co_m, r_max, n_coolant)
    delta_bl = 0.25 * (r_max - spec.r_co_m)
    t_cool = t_b + (t_co - t_b) * np.exp(-(r_cool - spec.r_co_m) / delta_bl)

    r_all_mm = np.concatenate([r_f_arr, r_gap[1:], r_clad[1:], r_cool[1:]]) * 1000.0
    t_all = np.concatenate([t_f_arr, t_gap[1:], t_clad[1:], t_cool[1:]])

    return RadialPinProfile(
        z_elevation_m=z_val,
        q_prime_w_m=q_p,
        r_mm=r_all_mm,
        temp_c=t_all,
        region_labels=("UO2 Pellet", "He Gap", "Zircaloy-4 Clad", "Pressurized H2O"),
        t_fuel_center_c=float(t_f_arr[0]),
        t_fuel_surf_c=t_fs,
        t_clad_inner_c=t_ci,
        t_clad_outer_c=t_co,
        t_bulk_c=t_b,
    )


def compute_2d_pin_temperature_field(
    result: SubchannelResult,
    n_radial: int = 25,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute full 2D radial-axial temperature map T(r, z) inside the fuel pin
    from r = 0 to r = r_co across all axial elevations z.
    """
    spec = result.spec
    n_z = len(result.z_m)
    n_f = max(n_radial - 5, 10)
    n_c = n_radial - n_f
    r_f = np.linspace(0.0, spec.r_fuel_m, n_f)
    r_c = np.linspace(spec.r_ci_m, spec.r_co_m, n_c)
    r_grid = np.concatenate([r_f, r_c])
    temp_2d = np.empty((len(r_grid), n_z), dtype=float)
    ln_full = math.log(spec.r_co_m / spec.r_ci_m)

    for i in range(n_z):
        q_p = float(result.q_prime_w_m[i])
        t_fs = float(result.t_fuel_surf_c[i])
        t_ci = float(result.t_clad_inner_c[i])
        t_co = float(result.t_clad_outer_c[i])
        for j, rv in enumerate(r_f):
            target = (q_p / (4.0 * math.pi)) * (1.0 - (rv / spec.r_fuel_m) ** 2)
            temp_2d[j, i] = solve_uo2_temperature(t_fs, target, k_const=spec.k_uo2_const_w_mk)
        temp_2d[n_f:, i] = t_ci - (t_ci - t_co) * (np.log(r_c / spec.r_ci_m) / ln_full)

    return r_grid, result.z_m, temp_2d
