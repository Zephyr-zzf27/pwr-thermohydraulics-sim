"""
Comprehensive Physics & Numerical Verification Suite for `pwr-thermohydraulics-sim`.

Verifies:
  1. Exact IAPWS-IF97 Region 4 saturation temperatures (0.1 - 22.064 MPa)
  2. Calibrated saturation enthalpies/densities (7 - 17 MPa)
  3. Exact thermodynamic identity (dh/dT)_P = c_p(P, T) and T(P, h) inversion round-trip
  4. Unit-cell 17x17 PWR hydraulic geometry (A_f, D_h = 11.78 mm, G)
  5. Exact integral energy conservation: integral q'(z) dz = m_dot * (h_out - h_in)
  6. Exact chopped-cosine axial peaking factor normalization (mean = 1, max = F_z)
  7. Exact analytical cylindrical fuel-pin conduction match (constant k_clad & k_UO2)
  8. Fink (2000) UO2 conductivity non-monotonic minimum near ~1900 K
  9. Dittus-Boelter single-phase HTC & Thom/Jens-Lottes nucleate boiling superheat
 10. W-3 CHF physical sensitivity to pressure, flow rate, and equilibrium quality
 11. Tong F-factor mathematical identity: F(z) == 1.0 identically for uniform heat flux
 12. HPR1000 nominal hot-channel safety margins (MDNBR > 1.30, T_cl < 2800 C)
 13. Classic upper-half core shift of MDNBR elevation (z_MDNBR > H/2)
 14. Overpower / low-flow DNB breach detection (MDNBR < 1.30)
 15. 2D radial-axial temperature field T(r, z) monotonicity and continuity
 16. Way-Wigner & ANS-5.1 decay heat monotonic decrease and benchmark values
 17. Coupled LOFA + SCRAM transient: initial MDNBR dip followed by thermal margin recovery
 18. Unmitigated LOFA (ATWS without SCRAM): DNB occurrence & PCT excursion > 1204 C

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
"""

from __future__ import annotations

import math
import unittest
from dataclasses import replace

import numpy as np

from thermo import (
    DNBR_DESIGN_LIMIT,
    FUEL_MELT_LIMIT_C,
    PCT_ECC_LIMIT_C,
    PWRCoreSpec,
    TransientConfig,
    ans51_decay_fraction,
    axial_power_shape,
    compute_2d_pin_temperature_field,
    compute_operating_envelope,
    compute_radial_pin_profile,
    dittus_boelter_htc,
    evaluate_dnbr,
    fuel_thermal_time_constant_s,
    nucleate_boiling_superheat,
    pump_coastdown_flow_fraction,
    saturation_properties,
    saturation_temperature,
    simulate_lofa_transient,
    solve_subchannel,
    specific_heat_subcooled,
    subcooled_enthalpy,
    subcooled_properties,
    temperature_from_enthalpy,
    tong_f_factor,
    uo2_thermal_conductivity,
    w3_chf_equivalent_uniform,
    way_wigner_decay_fraction,
)


class TestWaterProperties(unittest.TestCase):
    def test_iapws_if97_saturation_temperatures(self) -> None:
        """Exact IAPWS-IF97 Region 4 saturation benchmarks."""
        benchmarks = [
            (0.101325, 99.9743, 0.02),
            (7.0, 285.83, 0.02),
            (10.0, 311.00, 0.02),
            (12.0, 324.68, 0.02),
            (15.5, 344.79, 0.02),
            (17.0, 352.29, 0.02),
        ]
        for p_mpa, expected_t, tol in benchmarks:
            self.assertAlmostEqual(saturation_temperature(p_mpa), expected_t, delta=tol)

    def test_saturation_enthalpy_and_density_benchmarks(self) -> None:
        """Verify calibrated h_f, h_fg, rho_f against IAPWS-IF97 at 15.5 MPa & 10.0 MPa."""
        sat155 = saturation_properties(15.5)
        self.assertAlmostEqual(sat155.h_f_kj_kg, 1629.9, delta=1.5)
        self.assertAlmostEqual(sat155.h_fg_kj_kg, 966.4, delta=2.0)
        self.assertAlmostEqual(sat155.rho_f_kg_m3, 585.2, delta=1.5)

        sat10 = saturation_properties(10.0)
        self.assertAlmostEqual(sat10.h_f_kj_kg, 1407.9, delta=1.5)
        self.assertAlmostEqual(sat10.h_fg_kj_kg, 1317.6, delta=2.0)
        self.assertAlmostEqual(sat10.rho_f_kg_m3, 688.4, delta=1.5)

    def test_thermodynamic_consistency_dh_dt_equals_cp(self) -> None:
        """Verify exact thermodynamic identity (dh/dT)_P == c_p(P, T) via central difference."""
        eps = 1.0e-4
        for p_mpa in (10.0, 15.5, 17.0):
            for temp_c in (270.0, 300.0, 325.0):
                if temp_c < saturation_temperature(p_mpa) - 2.0:
                    dh_dt = (
                        subcooled_enthalpy(p_mpa, temp_c + eps)
                        - subcooled_enthalpy(p_mpa, temp_c - eps)
                    ) / (2.0 * eps)
                    cp_val = specific_heat_subcooled(p_mpa, temp_c)
                    self.assertAlmostEqual(dh_dt, cp_val, delta=1.0e-5)

    def test_enthalpy_temperature_round_trip(self) -> None:
        """Verify Newton inversion T(P, h(P, T)) == T and saturated clamp."""
        for temp_c in (265.0, 291.5, 320.0, 340.0):
            h_val = subcooled_enthalpy(15.5, temp_c)
            t_back, x_eq = temperature_from_enthalpy(15.5, h_val)
            self.assertAlmostEqual(t_back, temp_c, delta=1.0e-6)
            self.assertLess(x_eq, 0.0)

        sat = saturation_properties(15.5)
        t_two_phase, x_pos = temperature_from_enthalpy(15.5, sat.h_f_kj_kg + 0.1 * sat.h_fg_kj_kg)
        self.assertAlmostEqual(t_two_phase, sat.t_sat_c, delta=1.0e-9)
        self.assertAlmostEqual(x_pos, 0.1, delta=1.0e-9)

    def test_subcooled_transport_properties_reasonable(self) -> None:
        """Verify PWR nominal inlet properties (15.5 MPa, 291.5 C)."""
        props = subcooled_properties(15.5, 291.5)
        self.assertAlmostEqual(props.rho_kg_m3, 743.0, delta=6.0)
        self.assertAlmostEqual(props.cp_kj_kgk, 5.29, delta=0.10)
        self.assertAlmostEqual(props.prandtl, 0.85, delta=0.05)
        self.assertGreater(props.subcooling_c, 50.0)


class TestSubchannelAndConduction(unittest.TestCase):
    def test_hpr1000_unit_cell_geometry(self) -> None:
        """Verify 17x17 square-lattice hydraulic diameter Dh = 11.78 mm."""
        spec = PWRCoreSpec()
        self.assertEqual(spec.n_rods, 46728)
        self.assertAlmostEqual(spec.hydraulic_diameter_m * 1000.0, 11.778, delta=0.02)
        self.assertAlmostEqual(spec.mass_flux_kg_m2s, 3604.2, delta=5.0)

    def test_chopped_cosine_normalization(self) -> None:
        """Verify axial shape has exact mean = 1.0 and peak = F_z."""
        z = np.linspace(0.0, 3.66, 401)
        for f_z in (1.0, 1.25, 1.45, 1.57, 1.75):
            shape = axial_power_shape(z, 3.66, f_z)
            mean_val = float(np.trapezoid(shape, z) / 3.66)
            self.assertAlmostEqual(mean_val, 1.0, delta=2.0e-3)
            self.assertAlmostEqual(float(np.max(shape)), f_z, delta=2.0e-3)

    def test_energy_conservation_integral_qprime_equals_mdot_dh(self) -> None:
        """Verify integral_0^H q'(z) dz == m_dot * (h_out - h_in) to machine precision."""
        spec = PWRCoreSpec()
        for hot in (False, True):
            res = solve_subchannel(spec, n_nodes=121, hot_channel=hot)
            mdot_dh_w = spec.channel_mass_flow_kg_s * (res.h_outlet_kj_kg - res.h_inlet_kj_kg) * 1000.0
            self.assertAlmostEqual(res.channel_power_w, mdot_dh_w, delta=1.0e-6)

    def test_analytical_cylindrical_conduction_exact_match(self) -> None:
        """
        With constant k_clad and k_UO2, verify multi-layer cylindrical temperature
        drops match exact closed-form analytical Fourier conduction formulas.
        """
        k_c = 17.0
        k_f = 3.0
        h_gap = 5500.0
        spec = PWRCoreSpec(
            k_clad_const_w_mk=k_c,
            k_uo2_const_w_mk=k_f,
            h_gap_w_m2k=h_gap,
        )
        res = solve_subchannel(spec, n_nodes=81, hot_channel=True)
        mid = len(res.z_m) // 2
        q_p = float(res.q_prime_w_m[mid])

        dt_clad_exact = q_p * math.log(spec.r_co_m / spec.r_ci_m) / (2.0 * math.pi * k_c)
        dt_gap_exact = q_p / (2.0 * math.pi * spec.r_fuel_m * h_gap)
        dt_fuel_exact = q_p / (4.0 * math.pi * k_f)

        self.assertAlmostEqual(res.t_clad_inner_c[mid] - res.t_clad_outer_c[mid], dt_clad_exact, delta=1.0e-8)
        self.assertAlmostEqual(res.t_fuel_surf_c[mid] - res.t_clad_inner_c[mid], dt_gap_exact, delta=1.0e-8)
        self.assertAlmostEqual(res.t_fuel_center_c[mid] - res.t_fuel_surf_c[mid], dt_fuel_exact, delta=1.0e-8)

        # Verify radial parabolic profile inside UO2 pellet
        rad = compute_radial_pin_profile(res, z_elevation_m=float(res.z_m[mid]))
        self.assertAlmostEqual(rad.t_fuel_center_c, float(res.t_fuel_center_c[mid]), delta=1.0e-6)
        self.assertGreater(rad.t_fuel_center_c, rad.t_fuel_surf_c)
        self.assertGreater(rad.t_fuel_surf_c, rad.t_clad_inner_c)
        self.assertGreater(rad.t_clad_inner_c, rad.t_clad_outer_c)
        self.assertGreater(rad.t_clad_outer_c, rad.t_bulk_c)

    def test_fink_uo2_conductivity_behavior(self) -> None:
        """Fink UO2 k(T) decreases with T up to ~1650 C and turns upward above ~2000 C."""
        k_600 = uo2_thermal_conductivity(600.0)
        k_1200 = uo2_thermal_conductivity(1200.0)
        k_1700 = uo2_thermal_conductivity(1700.0)
        k_2400 = uo2_thermal_conductivity(2400.0)
        self.assertGreater(k_600, k_1200)
        self.assertGreater(k_1200, k_1700)
        self.assertGreater(k_2400, k_1700)

    def test_dittus_boelter_and_boiling_correlations(self) -> None:
        """Verify turbulent Re, Nu, HTC magnitude and Thom/Jens-Lottes superheat."""
        props = subcooled_properties(15.5, 310.0)
        re, nu, htc = dittus_boelter_htc(3600.0, 0.01178, props.mu_pa_s, props.k_w_mk, props.prandtl)
        self.assertGreater(re, 4.0e5)
        self.assertGreater(nu, 600.0)
        self.assertGreater(htc, 25000.0)

        dt_thom = nucleate_boiling_superheat(1.35e6, 15.5, model="thom")
        dt_jl = nucleate_boiling_superheat(1.35e6, 15.5, model="jens-lottes")
        self.assertAlmostEqual(dt_thom, 4.43, delta=0.15)
        self.assertAlmostEqual(dt_jl, 2.21, delta=0.15)

    def test_2d_pin_temperature_field_shape_and_monotonicity(self) -> None:
        """Verify 2D T(r, z) field decreases monotonically from r=0 to r=r_co."""
        res = solve_subchannel(PWRCoreSpec(), n_nodes=41, hot_channel=True)
        r_grid, z_grid, t_2d = compute_2d_pin_temperature_field(res, n_radial=24)
        self.assertEqual(t_2d.shape, (len(r_grid), len(z_grid)))
        mid = len(z_grid) // 2
        self.assertTrue(np.all(np.diff(t_2d[:, mid]) <= 1.0e-9))


class TestW3DNBRAndEnvelope(unittest.TestCase):
    def test_tong_f_factor_unity_for_uniform_heat_flux(self) -> None:
        """Analytical identity: Tong F-factor must equal 1.0 identically for uniform q''."""
        z = np.linspace(0.0, 3.66, 81)
        q_unif = np.full_like(z, 1.0e6)
        x_eq = np.linspace(-0.25, 0.05, 81)
        f_vals = tong_f_factor(z, q_unif, x_eq, mass_flux_kg_m2s=3600.0)
        self.assertTrue(np.allclose(f_vals, 1.0, atol=1.0e-6))

    def test_w3_chf_parametric_trends(self) -> None:
        """CHF must decrease as equilibrium quality x_e increases and rise with mass flux G."""
        xe = np.array([-0.15, -0.05, 0.05, 0.15])
        chf_hi_g = w3_chf_equivalent_uniform(15.5, 4000.0, 0.01178, 1294.0, xe)
        chf_lo_g = w3_chf_equivalent_uniform(15.5, 2500.0, 0.01178, 1294.0, xe)
        # Strictly decreasing with x_e
        self.assertTrue(np.all(np.diff(chf_hi_g) < 0.0))
        # Higher mass flux increases CHF in subcooled/low-quality regime
        self.assertGreater(chf_hi_g[0], chf_lo_g[0])

    def test_hpr1000_nominal_safety_margins_and_upper_core_mdnbr_shift(self) -> None:
        """
        Verify nominal HPR1000 hot-channel satisfies MDNBR > 1.30, T_cl < 2800 C,
        and exhibits the classic upper-half core shift (z_MDNBR > H/2).
        """
        spec = PWRCoreSpec()
        hot = solve_subchannel(spec, n_nodes=121, hot_channel=True)
        dnbr = evaluate_dnbr(hot)

        self.assertGreater(dnbr.mdnbr, DNBR_DESIGN_LIMIT)
        self.assertEqual(dnbr.status, "NOMINAL")
        self.assertLess(hot.max_fuel_centerline_c, FUEL_MELT_LIMIT_C)
        # Classic upper-half core shift above midplane (0.50 < z/H < 0.85)
        self.assertGreater(dnbr.mdnbr_rel_height, 0.52)
        self.assertLess(dnbr.mdnbr_rel_height, 0.85)

    def test_overpower_low_flow_triggers_dnb_breach(self) -> None:
        """Severe overpower + reduced primary flow must push MDNBR below 1.30."""
        stressed = PWRCoreSpec(thermal_power_mw=3050.0 * 1.30, core_mass_flow_kg_s=14800.0 * 0.55)
        hot = solve_subchannel(stressed, n_nodes=81, hot_channel=True)
        dnbr = evaluate_dnbr(hot)
        self.assertLess(dnbr.mdnbr, DNBR_DESIGN_LIMIT)
        self.assertEqual(dnbr.status, "DNB_BREACH")

    def test_operating_envelope_sweep(self) -> None:
        """Operating envelope MDNBR decreases with power and increases with flow."""
        p_grid, f_grid, mdnbr_map, tcl_map = compute_operating_envelope(
            power_pct_grid=np.array([70.0, 100.0, 130.0]),
            flow_pct_grid=np.array([60.0, 100.0]),
            n_nodes=41,
        )
        self.assertEqual(mdnbr_map.shape, (len(f_grid), len(p_grid)))
        # Higher power lowers MDNBR and raises T_cl
        self.assertGreater(mdnbr_map[1, 0], mdnbr_map[1, 2])
        self.assertLess(tcl_map[1, 0], tcl_map[1, 2])
        # Higher flow raises MDNBR
        self.assertGreater(mdnbr_map[1, 1], mdnbr_map[0, 1])


class TestLOFATransientAndDecayHeat(unittest.TestCase):
    def test_decay_heat_models_monotonic_and_calibrated(self) -> None:
        """Verify Way-Wigner and ANS-5.1 decay fractions decay monotonically from ~6.6%."""
        t_pts = [1.0, 10.0, 60.0, 600.0, 3600.0]
        ans_vals = [ans51_decay_fraction(t) for t in t_pts]
        ww_vals = [way_wigner_decay_fraction(t) for t in t_pts]

        self.assertTrue(all(ans_vals[i] > ans_vals[i + 1] for i in range(len(t_pts) - 1)))
        self.assertTrue(all(ww_vals[i] > ww_vals[i + 1] for i in range(len(t_pts) - 1)))
        self.assertAlmostEqual(ans_vals[0], 0.061, delta=0.006)
        self.assertAlmostEqual(ans_vals[1], 0.048, delta=0.006)
        self.assertAlmostEqual(ww_vals[1], 0.039, delta=0.005)

    def test_pump_coastdown_and_fuel_time_constant(self) -> None:
        """Verify RCP flywheel half-flow time constant and PWR fuel tau_f ~ 3-6 s."""
        f_half = pump_coastdown_flow_fraction(13.0, t_lofa_s=2.0, tau_p_s=11.0, natural_circ_frac=0.06)
        self.assertAlmostEqual(f_half, 0.53, delta=0.01)
        tau_f = fuel_thermal_time_constant_s(PWRCoreSpec())
        self.assertGreater(tau_f, 2.5)
        self.assertLess(tau_f, 6.5)

    def test_lofa_with_scram_recovers_thermal_margin(self) -> None:
        """
        LOFA + automatic SCRAM: MDNBR dips initially due to flow coastdown +
        stored fuel heat inertia, stays above 1.30, and recovers strongly.
        """
        res = simulate_lofa_transient(
            PWRCoreSpec(),
            TransientConfig(t_end_s=50.0, dt_s=0.5, scram_enabled=True, n_axial_nodes=41),
        )
        self.assertLess(res.min_mdnbr, res.mdnbr[0])
        self.assertGreater(res.min_mdnbr, DNBR_DESIGN_LIMIT)
        self.assertTrue(res.margin_recovered)
        self.assertFalse(res.dnb_occurred)
        self.assertLess(res.max_pct_c, 500.0)
        self.assertGreater(res.mdnbr[-1], 10.0)

    def test_lofa_without_scram_atws_breaches_dnb_and_pct(self) -> None:
        """Unmitigated LOFA (ATWS without SCRAM) must breach MDNBR < 1.30 and PCT > 1204 C."""
        res = simulate_lofa_transient(
            PWRCoreSpec(),
            TransientConfig(t_end_s=30.0, dt_s=0.5, scram_enabled=False, n_axial_nodes=41),
        )
        self.assertTrue(res.dnb_occurred)
        self.assertLess(res.min_mdnbr, DNBR_DESIGN_LIMIT)
        self.assertGreater(res.max_pct_c, PCT_ECC_LIMIT_C)


if __name__ == "__main__":
    unittest.main()
