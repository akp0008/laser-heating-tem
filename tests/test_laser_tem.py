"""Comprehensive automated verification suite for the laser_tem package.

Compatible with both ``python3 -m unittest`` and ``pytest``.
Checks:
  1. Zero-power exactness (T(t) == 298.0 K identically across all solvers).
  2. Short-time energy balance (dT/dt|_{0+} = P_abs / C).
  3. Long-pulse steady-state limits and exact exponential cooling.
  4. Optical beam quadrature, Bessel azimuthal average, tilt handling, and TMM optics.
  5. Exact discrete energy conservation (E_in = E_stored + E_sink + E_rad) for linear
     and nonlinear (kappa(T), c(T), T^4 radiation) PDEs and 2-node networks.
  6. Analytical vs numerical PDE agreement (parabolic disk & log annulus) + spatial &
     temporal convergence verification + 1D radial vs 2D Cartesian cross-check.
  7. Multi-mode convex hull theorem, collocated vs non-collocated sign of modal
     resistances, and CW non-uniqueness constructor.
"""
from __future__ import annotations

import math
import os
import sys
import unittest
import numpy as np
from scipy import integrate

# Ensure src/ is importable without editable install
_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
_SRC = os.path.join(_ROOT, "src")
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

from laser_tem import (
    Cartesian2DConfig,
    Cartesian2DHeatSolver,
    EllipticalGaussianBeam,
    MultiModeModel,
    OpticalLayer,
    ParameterSpec,
    RadialTwoFieldConfig,
    RadialTwoFieldSolver,
    SingleModeParams,
    TwoNodeModel,
    additive_absorptance,
    apply_tilt_projection,
    construct_cw_matched_family,
    convert_to_1e2_radius,
    deterministic_envelope_lhs,
    holey_grid_power_partition,
    incoherent_cascade_absorptance,
    one_at_a_time_tornado,
    peak_ratio,
    peak_reduction_threshold_table,
    pulse_train_memory_fraction,
    pulse_train_temperature,
    tau_for_peak_reduction,
    temperature_rise_single_pulse,
    temperature_single_pulse,
    thermal_dose_single_pulse,
    transfer_matrix_optics,
)


class TestOptics(unittest.TestCase):
    def test_beam_conventions_and_tilt(self) -> None:
        w = 2.6e-6
        self.assertAlmostEqual(convert_to_1e2_radius(w, "1/e2_radius"), w, places=15)
        self.assertAlmostEqual(convert_to_1e2_radius(2.0 * w, "1/e2_diameter"), w, places=15)
        fwhm = w * math.sqrt(2.0 * math.log(2.0))
        self.assertAlmostEqual(convert_to_1e2_radius(fwhm, "fwhm_diameter"), w, places=15)
        self.assertAlmostEqual(convert_to_1e2_radius(0.5 * w, "sigma"), w, places=15)

        # Tilt must NOT be double-counted when already_projected=True
        a1, b1 = apply_tilt_projection(5.2e-6, 3.7e-6, tilt_deg=40.0, already_projected=True)
        self.assertAlmostEqual(a1, 5.2e-6, places=15)
        self.assertAlmostEqual(b1, 3.7e-6, places=15)

        a2, b2 = apply_tilt_projection(3.7e-6, 3.7e-6, tilt_deg=40.0, already_projected=False)
        self.assertAlmostEqual(a2, 3.7e-6 / math.cos(math.radians(40.0)), places=15)
        self.assertAlmostEqual(b2, 3.7e-6, places=15)

    def test_elliptical_quadrature_vs_dblquad_and_circular_closed_form(self) -> None:
        # Circular beam closed-form check
        beam_circ = EllipticalGaussianBeam(w_x=3.0e-6, w_y=3.0e-6, power_W=9.2e-3)
        r_hole = 1.25e-6
        exact = 1.0 - math.exp(-2.0 * (r_hole / 3.0e-6) ** 2)
        self.assertAlmostEqual(beam_circ.power_fraction_in_disk(r_hole), exact, places=14)

        # Elliptical beam centered: compare Bessel polar quadrature against scipy.integrate.dblquad
        beam_ell = EllipticalGaussianBeam.from_reported(
            5.2e-6, 3.7e-6, convention="1/e2_radius", power_W=1.0
        )
        frac_fast = beam_ell.power_fraction_in_disk(r_hole)
        frac_dbl, err = integrate.dblquad(
            lambda y, x: float(beam_ell.intensity(x, y)),
            -r_hole,
            r_hole,
            lambda x: -math.sqrt(max(0.0, r_hole ** 2 - x ** 2)),
            lambda x: math.sqrt(max(0.0, r_hole ** 2 - x ** 2)),
            epsabs=1e-12,
            epsrel=1e-12,
        )
        self.assertLess(abs(frac_fast - frac_dbl), 1e-11)

        # Off-center elliptical beam check vs dblquad
        beam_off = EllipticalGaussianBeam(w_x=2.6e-6, w_y=1.85e-6, power_W=1.0, x0=0.4e-6, y0=-0.3e-6)
        frac_off = beam_off.power_fraction_in_disk(r_hole)
        frac_off_dbl, _ = integrate.dblquad(
            lambda y, x: float(beam_off.intensity(x, y)),
            -r_hole,
            r_hole,
            lambda x: -math.sqrt(max(0.0, r_hole ** 2 - x ** 2)),
            lambda x: math.sqrt(max(0.0, r_hole ** 2 - x ** 2)),
            epsabs=1e-11,
            epsrel=1e-11,
        )
        self.assertLess(abs(frac_off - frac_off_dbl), 1e-10)

    def test_azimuthal_mean_total_power_and_holey_grid_partition(self) -> None:
        beam = EllipticalGaussianBeam(w_x=5.2e-6, w_y=3.7e-6, power_W=9.2e-3)
        # Total power via Gauss-Legendre on u = r^2 -> exact to < 1e-12
        r_max = 28e-6
        xi, wi = np.polynomial.legendre.leggauss(128)
        u = 0.5 * (r_max ** 2) * (xi + 1.0)
        wu = 0.5 * (r_max ** 2) * wi
        p_int = math.pi * float(np.dot(wu, beam.azimuthal_mean_intensity(np.sqrt(u))))
        self.assertAlmostEqual(p_int / beam.power_W, 1.0, places=11)

        part = holey_grid_power_partition(beam, hole_diameter=2.5e-6, pitch=4.5e-6, lattice="square")
        self.assertAlmostEqual(
            part["central_hole_fraction"] + part["neighbor_holes_fraction"] + part["supported_web_fraction"],
            1.0,
            places=14,
        )
        self.assertAlmostEqual(
            part["porosity_geometric"], math.pi * (1.25 ** 2) / (4.5 ** 2), places=14
        )
        self.assertGreater(part["central_hole_fraction"], 0.0)
        self.assertGreater(part["supported_web_fraction"], 0.0)

    def test_transfer_matrix_energy_conservation_and_absorptance(self) -> None:
        # Lossless 200 nm SiNx slab at 785 nm, 40 deg tilt: R + T = 1, A = 0
        sinx = [OpticalLayer("SiNx", 200e-9, 2.0 + 0.0j)]
        for pol in ("s", "p", "unpolarized"):
            res = transfer_matrix_optics(sinx, wavelength_m=785e-9, angle_deg=40.0, polarization=pol)
            self.assertAlmostEqual(res["R"] + res["T"], 1.0, places=13)
            self.assertLess(abs(res["A"]), 1e-13)

        # Absorbing multilayer stack: 0 <= R, T, A <= 1 and R + T + A == 1
        stack = [
            OpticalLayer("a-WSex", 5e-9, 3.5 + 0.6j),
            OpticalLayer("MoSe2", 0.65e-9, 4.4 + 1.0j),
            OpticalLayer("SiNx", 200e-9, 2.0 + 1e-4j),
        ]
        res_abs = transfer_matrix_optics(stack, wavelength_m=785e-9, angle_deg=40.0)
        self.assertAlmostEqual(res_abs["R"] + res_abs["T"] + res_abs["A"], 1.0, places=13)
        self.assertGreater(res_abs["A"], 0.0)
        self.assertLess(res_abs["A"], 1.0)

        # Additive vs cascade sanity
        self.assertAlmostEqual(additive_absorptance([0.05, 0.06]), 0.11, places=14)
        self.assertAlmostEqual(incoherent_cascade_absorptance([0.05, 0.06]), 1.0 - 0.95 * 0.94, places=14)


class TestLumpedAndMultiMode(unittest.TestCase):
    def test_zero_power_short_time_steady_state_cooling_and_dose(self) -> None:
        C = 2.0e-12  # J/K
        G = 2.0e-6   # W/K -> tau = 1 us
        P_abs = 5.0e-4  # 0.5 mW
        t_pulse = 10e-3
        t = np.array([0.0, 1e-9, 1e-6, 300e-6, 10e-3, 10e-3 + 1e-6, 15e-3])

        # 1. Zero-power exactness
        T_zero = temperature_single_pulse(t, P_abs=0.0, C=C, G=G, t_pulse=t_pulse, T0=298.0)
        np.testing.assert_allclose(T_zero, 298.0, atol=0.0, rtol=0.0)

        # 2. Short-time slope dT/dt|_{0+} = P_abs / C
        dt_small = 1e-11
        dT_small = float(temperature_rise_single_pulse(np.array([dt_small]), P_abs, C, G, t_pulse)[0])
        self.assertAlmostEqual((dT_small / dt_small) / (P_abs / C), 1.0, places=4)

        # 3. Long-pulse steady state (10 ms = 10,000 * tau)
        dT = temperature_rise_single_pulse(t, P_abs=P_abs, C=C, G=G, t_pulse=t_pulse)
        self.assertAlmostEqual(dT[4], P_abs / G, places=12)

        # 4. Exponential cooling after 1 tau
        self.assertAlmostEqual(dT[5] / dT[4], math.exp(-1.0), places=12)

        # 5. Exact thermal dose identity: total int_0^inf dT dt = P_abs * t_pulse / G independent of C
        dose_fast = thermal_dose_single_pulse(P_abs, C=C, G=G, t_pulse=300e-6)
        dose_slow = thermal_dose_single_pulse(P_abs, C=1e4 * C, G=G, t_pulse=300e-6)
        expected_total = P_abs * 300e-6 / G
        self.assertAlmostEqual(dose_fast["total_Ks"], expected_total, places=15)
        self.assertAlmostEqual(dose_slow["total_Ks"], expected_total, places=15)

    def test_peak_ratio_limits_and_thresholds(self) -> None:
        # Fast limit tau << 300 us -> R -> 1
        self.assertAlmostEqual(float(peak_ratio(1e-7, 300e-6, 10e-3)), 1.0, places=12)
        # Slow limit tau >> 10 ms -> R -> 0.03
        self.assertAlmostEqual(float(peak_ratio(1e3, 300e-6, 10e-3)), 0.03, places=6)

        # Threshold root-finder accuracy
        table = peak_reduction_threshold_table((0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90))
        for row in table:
            self.assertAlmostEqual(row["R_verified"], row["target_R"], places=12)
        # Check monotonicity: larger reduction requires larger tau
        taus = [row["tau_s"] for row in table]
        self.assertEqual(taus, sorted(taus))

    def test_pulse_train_matches_single_pulse_and_geometric_carryover(self) -> None:
        C, G = 1e-8, 1e-6  # tau = 10 ms
        P = 1e-4
        t_pulse = 10e-3
        period = 20e-3  # short period to test carryover
        t_eval = np.array([10e-3, 20e-3, 30e-3, 50e-3])
        T_train = pulse_train_temperature(t_eval, P, C, G, t_pulse, period, n_pulses=3, T0=298.0)
        dT_one = (P / G) * (1.0 - math.exp(-1.0))
        # End of pulse 1
        self.assertAlmostEqual(T_train[0] - 298.0, dT_one, places=12)
        # Just before pulse 2 (after 10 ms cooling)
        self.assertAlmostEqual(T_train[1] - 298.0, dT_one * math.exp(-1.0), places=12)
        # End of pulse 2: dT_one * (1 + exp(-period/tau))
        self.assertAlmostEqual(T_train[2] - 298.0, dT_one * (1.0 + math.exp(-2.0)), places=12)
        # End of pulse 3
        self.assertAlmostEqual(
            T_train[3] - 298.0, dT_one * (1.0 + math.exp(-2.0) + math.exp(-4.0)), places=12
        )

    def test_multimode_convex_hull_and_two_node_collocated_vs_noncollocated(self) -> None:
        # 1. Convex hull proof verification for R_i >= 0
        m = MultiModeModel(R_modes=(10e3, 7e3, 3e3), tau_modes=(2e-6, 400e-6, 8e-3), T0=298.0)
        R_multi = m.peak_ratio(300e-6, 10e-3)
        w = m.mode_weights(10e-3)
        self.assertAlmostEqual(float(np.sum(w)), 1.0, places=14)
        self.assertTrue(np.all(w >= 0.0))
        R_weighted = sum(
            float(wi) * float(peak_ratio(ti, 300e-6, 10e-3)) for wi, ti in zip(w, m.tau_modes)
        )
        self.assertAlmostEqual(R_multi, R_weighted, places=14)
        lo, hi = m.convex_hull_bounds(300e-6, 10e-3)
        self.assertLessEqual(lo, R_multi)
        self.assertLessEqual(R_multi, hi)

        # 2. Coupled 2-node: compare exact eigenmode solution against numerical solve_ivp
        net = TwoNodeModel(C1=5e-14, C2=5e-9, G12=5e-7, G20=2e-6, f1=0.02, f2=0.08, T0=298.0)
        M, K, f_vec = net.matrices()
        P = 9.2e-3
        t_pulse = 10e-3
        t_eval = np.geomspace(1e-8, t_pulse, 40)
        sol_exact = net.solve_single_pulse(t_eval, P=P, t_pulse=t_pulse)
        sol_ode = integrate.solve_ivp(
            lambda _t, y: np.linalg.solve(M, f_vec * P - K @ y),
            (0.0, t_pulse),
            np.zeros(2),
            method="Radau",
            t_eval=t_eval,
            rtol=1e-10,
            atol=1e-12,
        )
        np.testing.assert_allclose(sol_exact["dT1_K"], sol_ode.y[0], rtol=1e-7, atol=1e-9)
        np.testing.assert_allclose(sol_exact["dT2_K"], sol_ode.y[1], rtol=1e-7, atol=1e-9)

        # Energy conservation in 2-node network
        eb = net.energy_balance_check(P=P, t_pulse=t_pulse, t_end=20e-3)
        self.assertLess(eb["relative_error"], 1e-4)

        # 3. Collocated vs non-collocated modal resistance sign test
        net_colloc = TwoNodeModel(C1=1e-12, C2=1e-9, G12=1e-6, G20=2e-6, f1=0.05, f2=0.0)
        dec_colloc = net_colloc.eigen_decomposition()
        self.assertTrue(all(r > 0.0 for r in dec_colloc["R_node1_K_per_W"]))

        net_noncolloc = TwoNodeModel(C1=1e-12, C2=1e-9, G12=1e-6, G20=2e-6, f1=0.0, f2=0.05)
        dec_noncolloc = net_noncolloc.eigen_decomposition()
        R_n1 = dec_noncolloc["R_node1_K_per_W"]
        # Non-collocated sensor on node 1 has zero initial slope -> one modal R_i MUST be negative!
        self.assertLess(min(R_n1), 0.0)
        self.assertGreater(sum(R_n1), 0.0)

    def test_cw_nonuniqueness_constructor(self) -> None:
        rows = construct_cw_matched_family(
            R_cw_target=17e3, tau_fast_s=2e-6, tau_slow_grid_s=(10e-3,), f_fast_grid=(0.0, 0.5, 1.0)
        )
        # All have identical CW slope = 17 K/mW
        for r in rows:
            self.assertAlmostEqual(r["R_cw_K_per_mW"], 17.0, places=12)
        # Yet f_fast = 0 has tiny 300 us / 10 ms ratio while f_fast = 1 has ratio ~1
        self.assertLess(rows[0]["R_300us_to_10ms"], 0.1)
        self.assertGreater(rows[2]["R_300us_to_10ms"], 0.999)


class TestSpatialPDEs(unittest.TestCase):
    def test_radial_zero_power_and_analytical_parabolic_disk(self) -> None:
        # Uniform heating inside suspended disk (very wide Gaussian w >> r_hole)
        # with very stiff support (K_support -> inf, g_K -> inf) so T(r_hole) -> T0!
        r_hole = 1.25e-6
        K_film = 1.0e-7
        q0 = 1.0e8  # W/m^2 uniform absorbed flux inside hole
        P_tot = q0 * (math.pi * (100e-6) ** 2) / 2.0  # peak intensity = 2P/(pi w^2) = q0
        beam_wide = EllipticalGaussianBeam(w_x=100e-6, w_y=100e-6, power_W=P_tot)

        cfg = RadialTwoFieldConfig(
            r_hole=r_hole,
            r_sink=10e-6,
            K_film=K_film,
            C_A_film=5e-3,
            K_support=1.0,     # ultra-conductive clamp outside hole -> T_rim ~ T0
            C_A_support=1.0,
            g_K=1e15,          # ultra-stiff clamp
            A_film_hole=1.0,
            A_film_web=0.0,
            A_support_web=0.0,
            n_hole=40,
            n_rim=10,
            n_outer=10,
        )
        solver = RadialTwoFieldSolver(cfg, beam_wide)

        # Zero power check
        sol0 = solver.solve_single_pulse(P=0.0, t_pulse=10e-3)
        np.testing.assert_allclose(sol0["T_center_K"], 298.0, atol=0.0, rtol=0.0)

        # Steady-state parabolic check: Delta T(r) = q0/(4 K) * (r_hole^2 - r^2)
        ss = solver.solve_steady_state(P=P_tot)
        dT_center_exact = q0 * (r_hole ** 2) / (4.0 * K_film)
        dT_mean_exact = 0.5 * dT_center_exact
        # Allow tiny < 0.1% Gaussian taper + finite-volume rim discretization
        self.assertLess(abs(ss["dT_center_K"] / dT_center_exact - 1.0), 1e-3)
        self.assertLess(abs(ss["dT_hole_mean_K"] / dT_mean_exact - 1.0), 1e-3)

    def test_radial_analytical_logarithmic_annulus_convergence(self) -> None:
        # Narrow heating strictly inside r_hole, very high g_K, K_film << K_support:
        # For r in [r_hole, r_sink], exact steady state is Delta T(r) = (Q / (2 pi K_sup)) * ln(r_sink / r)
        r_hole = 1.25e-6
        r_sink = 100e-6
        K_sup = 5.0e-7
        P_in = 1.0e-3
        beam_narrow = EllipticalGaussianBeam(w_x=0.3e-6, w_y=0.3e-6, power_W=P_in)
        dT_rim_exact = (P_in / (2.0 * math.pi * K_sup)) * math.log(r_sink / r_hole)

        errs = []
        for n_out in (20, 40, 80):
            cfg = RadialTwoFieldConfig(
                r_hole=r_hole,
                r_sink=r_sink,
                K_film=1e-9,
                K_support=K_sup,
                g_K=1e11,
                A_film_hole=1.0,
                A_film_web=0.0,
                A_support_web=0.0,
                n_hole=16,
                n_rim=n_out // 2,
                n_outer=n_out,
            )
            ss = RadialTwoFieldSolver(cfg, beam_narrow).solve_steady_state(P=P_in)
            errs.append(abs(ss["dT_support_rim_K"] - dT_rim_exact) / dT_rim_exact)
        self.assertLess(errs[2], 0.01)
        self.assertLess(errs[2], errs[0])

    def test_radial_energy_conservation_linear_and_nonlinear(self) -> None:
        beam = EllipticalGaussianBeam(w_x=2.6e-6, w_y=1.85e-6, power_W=9.2e-3)
        # 1. Linear two-field run (heating + cooling)
        cfg_lin = RadialTwoFieldConfig(
            r_hole=1.25e-6,
            r_sink=250e-6,
            K_film=4.0e-8,
            C_A_film=8.0e-3,
            K_support=4.5e-7,
            C_A_support=3.2e-1,
            g_K=1.5e7,
            A_film_hole=0.11,
            A_film_web=0.11,
            A_support_web=2e-4,
            n_hole=32,
            n_rim=24,
            n_outer=60,
        )
        solver_lin = RadialTwoFieldSolver(cfg_lin, beam)
        sol_lin = solver_lin.solve_single_pulse(P=9.2e-3, t_pulse=10e-3, t_cool_end=20e-3)
        self.assertLess(sol_lin["energy_balance"]["relative_error"], 1e-6)

        # Cross-check exact spectral solver against stiff BDF across heating + cooling!
        sol_spec = solver_lin.solve_single_pulse(
            P=9.2e-3,
            t_pulse=10e-3,
            t_cool_end=20e-3,
            t_eval_heat=sol_lin["t_s"][sol_lin["t_s"] <= 10e-3],
            t_eval_cool=sol_lin["t_s"][sol_lin["t_s"] >= 10e-3],
            method="spectral",
        )
        self.assertLess(sol_spec["energy_balance"]["relative_error"], 1e-7)
        np.testing.assert_allclose(sol_spec["dT_center_K"], sol_lin["dT_center_K"], rtol=1e-5, atol=1e-6)
        np.testing.assert_allclose(sol_spec["dT_hole_mean_K"], sol_lin["dT_hole_mean_K"], rtol=1e-5, atol=1e-6)

        # Verify long-pulse heating approaches steady state
        ss_lin = solver_lin.solve_steady_state(P=9.2e-3)
        sol_long = solver_lin.solve_single_pulse(P=9.2e-3, t_pulse=1.0, t_cool_end=1.0)
        self.assertAlmostEqual(
            sol_long["end_of_pulse"]["dT_center_K"] / ss_lin["dT_center_K"], 1.0, places=4
        )

        # 2. Nonlinear run with kappa(T) ~ 1/T, c(T) increasing, AND T^4 radiation
        cfg_nl = RadialTwoFieldConfig(
            r_hole=1.25e-6,
            r_sink=250e-6,
            K_film=4.0e-8,
            C_A_film=8.0e-3,
            K_support=4.5e-7,
            C_A_support=3.2e-1,
            g_K=1.5e7,
            A_film_hole=0.11,
            A_film_web=0.11,
            A_support_web=2e-4,
            eps_film=0.15,
            eps_support=0.20,
            K_film_fn=lambda T: 4.0e-8 * (298.0 / T) ** 0.7,
            C_A_film_fn=lambda T: 8.0e-3 * (1.0 + 2e-4 * (T - 298.0)),
            n_hole=24,
            n_rim=16,
            n_outer=40,
        )
        solver_nl = RadialTwoFieldSolver(cfg_nl, beam)
        sol_nl = solver_nl.solve_single_pulse(P=9.2e-3, t_pulse=10e-3, t_cool_end=15e-3, rtol=1e-7, atol=1e-9)
        self.assertLess(sol_nl["energy_balance"]["relative_error"], 1e-5)
        self.assertGreater(sol_nl["energy_balance"]["E_rad_J"], 0.0)

    def test_radial_mesh_and_timestep_convergence(self) -> None:
        beam = EllipticalGaussianBeam(w_x=2.6e-6, w_y=1.85e-6, power_W=9.2e-3)
        peaks = []
        for mult in (1, 2, 4):
            cfg = RadialTwoFieldConfig(
                r_hole=1.25e-6,
                r_sink=250e-6,
                K_film=4.0e-8,
                C_A_film=8.0e-3,
                K_support=4.5e-7,
                C_A_support=3.2e-1,
                g_K=1.5e7,
                n_hole=16 * mult,
                n_rim=12 * mult,
                n_outer=30 * mult,
            )
            sol = RadialTwoFieldSolver(cfg, beam).solve_single_pulse(P=9.2e-3, t_pulse=300e-6, t_cool_end=300e-6)
            peaks.append(sol["end_of_pulse"]["dT_center_K"])
        # Successive refinement differences must shrink rapidly (convergent!)
        diff_coarse = abs(peaks[1] - peaks[0])
        diff_fine = abs(peaks[2] - peaks[1])
        self.assertLess(diff_fine, 0.35 * diff_coarse)
        self.assertLess(diff_fine / peaks[2], 1e-3)

        # Temporal tolerance convergence
        cfg_t = RadialTwoFieldConfig(r_hole=1.25e-6, r_sink=250e-6, n_hole=24, n_rim=16, n_outer=40)
        s_t = RadialTwoFieldSolver(cfg_t, beam)
        p_loose = s_t.solve_single_pulse(P=9.2e-3, t_pulse=300e-6, t_cool_end=300e-6, rtol=1e-4, atol=1e-6)["end_of_pulse"]["dT_center_K"]
        p_tight = s_t.solve_single_pulse(P=9.2e-3, t_pulse=300e-6, t_cool_end=300e-6, rtol=1e-9, atol=1e-11)["end_of_pulse"]["dT_center_K"]
        self.assertLess(abs(p_loose - p_tight) / p_tight, 1e-3)

    def test_2d_cartesian_vs_1d_radial_and_elliptical_anisotropy(self) -> None:
        # 1. Circular beam: 2D Cartesian must closely match 1D radial!
        beam_circ = EllipticalGaussianBeam(w_x=2.2e-6, w_y=2.2e-6, power_W=9.2e-3)
        common = dict(
            r_hole=1.25e-6,
            r_sink=50e-6,
            K_film=5.0e-8,
            C_A_film=8.0e-3,
            K_support=4.5e-7,
            C_A_support=3.2e-1,
            g_K=2.0e7,
            A_film_hole=0.11,
            A_film_web=0.11,
            A_support_web=2e-4,
            porosity=0.2424,
            r_solid_rim_end=3.25e-6,
        )
        s1d = RadialTwoFieldSolver(RadialTwoFieldConfig(**common, n_hole=40, n_rim=30, n_outer=60), beam_circ)
        s2d = Cartesian2DHeatSolver(Cartesian2DConfig(**common, r_fine=2.5e-6, n_fine=28, n_outer=20), beam_circ)

        # Zero power check for 2D
        sol2d_0 = s2d.solve_single_pulse(P=0.0, t_pulse=300e-6)
        np.testing.assert_allclose(sol2d_0["dT_center_K"], 0.0, atol=0.0)

        # Compare steady state and 300 us transient
        res1d = s1d.solve_single_pulse(P=9.2e-3, t_pulse=300e-6, t_cool_end=300e-6)
        res2d = s2d.solve_single_pulse(P=9.2e-3, t_pulse=300e-6)
        self.assertLess(res2d["energy_balance"]["relative_error"], 1e-4)

        # Center and hole-mean temperatures agree within ~2% (Cartesian staircasing of circle rim)
        rel_center = abs(res2d["end_of_pulse"]["dT_center_K"] - res1d["end_of_pulse"]["dT_center_K"]) / res1d["end_of_pulse"]["dT_center_K"]
        rel_mean = abs(res2d["end_of_pulse"]["dT_hole_mean_K"] - res1d["end_of_pulse"]["dT_hole_mean_K"]) / res1d["end_of_pulse"]["dT_hole_mean_K"]
        self.assertLess(rel_center, 0.03)
        self.assertLess(rel_mean, 0.03)

        # Circular beam -> rim temperatures along x and y must match identically
        self.assertAlmostEqual(
            res2d["end_of_pulse"]["dT_rim_major_K"],
            res2d["end_of_pulse"]["dT_rim_minor_K"],
            places=10,
        )

        # 2. Elliptical beam (w_x > w_y) -> major-axis rim MUST be hotter than minor-axis rim!
        beam_ell = EllipticalGaussianBeam(w_x=5.2e-6, w_y=3.7e-6, power_W=9.2e-3)
        s2d_ell = Cartesian2DHeatSolver(Cartesian2DConfig(**common, r_fine=2.5e-6, n_fine=24, n_outer=18), beam_ell)
        res_ell = s2d_ell.solve_single_pulse(P=9.2e-3, t_pulse=300e-6)
        self.assertGreater(
            res_ell["end_of_pulse"]["dT_rim_major_K"],
            res_ell["end_of_pulse"]["dT_rim_minor_K"],
        )
        self.assertGreater(res_ell["end_of_pulse"]["center_minus_rim_mean_K"], 0.0)

        # 3. Explicit periodic holey-array 2D mask sanity & energy conservation check
        s2d_holes = Cartesian2DHeatSolver(
            Cartesian2DConfig(
                **common,
                pitch=4.5e-6,
                explicit_hole_array=True,
                K_support_solid=6.0e-7,
                C_A_support_solid=4.2e-1,
                r_fine=5.0e-6,
                n_fine=25,
                n_outer=15,
            ),
            beam_ell,
        )
        res_holes = s2d_holes.solve_single_pulse(P=9.2e-3, t_pulse=300e-6)
        self.assertLess(res_holes["energy_balance"]["relative_error"], 1e-4)
        self.assertGreater(res_holes["end_of_pulse"]["dT_center_K"], 0.0)


class TestSensitivity(unittest.TestCase):
    def test_oat_and_category_separated_envelopes(self) -> None:
        specs = [
            ParameterSpec("P", "P", 9.2e-3, 8.0e-3, 10.0e-3, "W", "measured"),
            ParameterSpec("A", "A", 0.11, 0.09, 0.13, "1", "literature_estimate"),
            ParameterSpec("G", "G", 2.0e-5, 1.0e-5, 4.0e-5, "W/K", "assumed_sensitivity_range"),
        ]

        def eval_fn(d):
            return {"dT": d["P"] * d["A"] / d["G"]}

        oat = one_at_a_time_tornado(specs, eval_fn, ["dT"])
        self.assertEqual(len(oat), 3)
        # Elasticity of dT = P*A/G wrt P is +1, wrt G is -1
        by_name = {r["parameter"]: r for r in oat}
        self.assertAlmostEqual(by_name["P"]["dT_log_elasticity"], 1.0, places=12)
        self.assertAlmostEqual(by_name["G"]["dT_log_elasticity"], -1.0, places=12)

        env_phys = deterministic_envelope_lhs(
            specs, eval_fn, ["dT"], n_samples=64, include_categories={"measured", "literature_estimate"}
        )
        env_all = deterministic_envelope_lhs(specs, eval_fn, ["dT"], n_samples=64)
        # Adding assumed_sensitivity_range must widen or match the envelope
        self.assertLessEqual(env_all["summary"]["dT"]["envelope_min"], env_phys["summary"]["dT"]["envelope_min"])
        self.assertGreaterEqual(env_all["summary"]["dT"]["envelope_max"], env_phys["summary"]["dT"]["envelope_max"])


class TestCLI(unittest.TestCase):
    def test_interactive_cli_mose2_zero_power_and_outputs(self) -> None:
        import json
        import subprocess
        import tempfile

        script = os.path.join(_ROOT, "run_simulation.py")
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_out = os.path.join(tmpdir, "mose2_300us.csv")
            plot_out = os.path.join(tmpdir, "mose2_300us.png")

            # 1. Interactive Case 3 run with JSON + CSV + plot export
            proc = subprocess.run(
                [
                    sys.executable,
                    script,
                    "--substrate",
                    "MoSe2",
                    "--power-mw",
                    "9.2",
                    "--pulse-us",
                    "300",
                    "--out-csv",
                    csv_out,
                    "--out-plot",
                    plot_out,
                    "--json",
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            data = json.loads(proc.stdout)
            self.assertAlmostEqual(data["end_of_pulse_K"]["T_hole_mean_K"], 485.01, places=1)
            self.assertAlmostEqual(data["end_of_pulse_K"]["T_center_K"], 565.13, places=1)
            self.assertLess(data["energy_balance_rel_err"], 1e-6)
            self.assertTrue(os.path.exists(csv_out))
            self.assertTrue(os.path.exists(plot_out))

            # 2. Zero-power CLI check
            proc0 = subprocess.run(
                [
                    sys.executable,
                    script,
                    "--substrate",
                    "graphene",
                    "--power-mw",
                    "0.0",
                    "--pulse-ms",
                    "10",
                    "--json",
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            data0 = json.loads(proc0.stdout)
            self.assertEqual(data0["end_of_pulse_K"]["T_center_K"], 298.0)
            self.assertEqual(data0["end_of_pulse_K"]["T_hole_mean_K"], 298.0)


if __name__ == "__main__":
    unittest.main()
