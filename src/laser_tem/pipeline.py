"""Master reproducible Stage 2 computation and figure-generation pipeline for Challenge 2.9.

Reads verified experimental inputs (`data/processed/verified_experimental_inputs.json`,
`data/raw/starter/figure-s10-cw-mose2-eels.csv`) and the SI physical parameter schema
(`theory/parameters_table.json`), executes all lumped, multi-mode, 1D radial two-field PDE,
2D elliptical Cartesian PDE, CW 77 K calibration, sensitivity, and validation studies,
saves all structured CSV/JSON outputs into `results/`, and generates all 4 publication-quality
vector PDF + 300 dpi PNG figures into `figures/model/`.

Run end-to-end with one command:
    python3 -m laser_tem.pipeline
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
from typing import Dict, List, Optional, Tuple

# Avoid OpenBLAS/OMP oversubscription in multi-core/sandboxed environments before importing numpy
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_laser_tem")

import numpy as np
import pandas as pd
from scipy import optimize

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse

from .optics import (
    EllipticalGaussianBeam,
    OpticalLayer,
    additive_absorptance,
    holey_grid_power_partition,
    incoherent_cascade_absorptance,
    transfer_matrix_optics,
)
from .lumped import (
    peak_ratio,
    peak_reduction_threshold_table,
    pulse_train_memory_fraction,
    temperature_rise_single_pulse,
    thermal_dose_single_pulse,
)
from .multimode import (
    MultiModeModel,
    TwoNodeModel,
    construct_cw_matched_family,
)
from .spatial_pde import (
    Cartesian2DConfig,
    Cartesian2DHeatSolver,
    RadialTwoFieldConfig,
    RadialTwoFieldSolver,
)
from .sensitivity import (
    ParameterSpec,
    deterministic_envelope_lhs,
    one_at_a_time_tornado,
    pulse_width_experiment_design_curves,
)
from .plotting import PALETTE, add_panel_label, apply_publication_style, save_figure


KB_EV_PER_K = 8.617333262e-5  # Boltzmann constant [eV / K]


def _project_root() -> str:
    return os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def load_parameters(root: Optional[str] = None) -> Tuple[Dict[str, Dict], Dict[str, float]]:
    """Load theory/parameters_table.json and return (full_dict_by_id, nominal_by_id)."""
    root = _project_root() if root is None else root
    path = os.path.join(root, "theory", "parameters_table.json")
    with open(path, "r", encoding="utf-8") as f:
        raw = json.load(f)
    by_id = {p["parameter_id"]: p for p in raw["parameters"]}
    nom = {pid: float(p["nominal_value"]) for pid, p in by_id.items()}
    return by_id, nom


def _build_beam(params: Dict[str, float], power_W: float = 1.0) -> EllipticalGaussianBeam:
    return EllipticalGaussianBeam(
        w_x=params["w_major"],
        w_y=params["w_minor"],
        power_W=power_W,
    )


def _porosity(params: Dict[str, float]) -> float:
    return math.pi * (params["r_hole"] ** 2) / (params["p_pitch"] ** 2)


def build_cw77k_solver(
    params: Dict[str, float],
    n_hole: int = 44,
    n_rim: int = 36,
    n_outer: int = 80,
    include_radiation: bool = False,
) -> RadialTwoFieldSolver:
    """Build 1D radial two-field PDE solver for bare suspended 1L MoSe2 at 77 K CW."""
    phi = _porosity(params)
    eta_por = params["eta_porosity_Maxwell"]
    K_mose2 = params["kappa_MoSe2_1L_bare_77K"] * params["t_MoSe2_1L"]
    K_sinx = eta_por * params["kappa_SiNx_77K"] * params["t_SiNx"]
    CA_sinx = (1.0 - phi) * params["rho_cp_SiNx_300K"] * params["t_SiNx"]
    cfg = RadialTwoFieldConfig(
        r_hole=params["r_hole"],
        r_sink=params["R_sink"],
        K_film=K_mose2,
        C_A_film=params["C_areal_MoSe2_1L"],
        K_support=K_sinx,
        C_A_support=CA_sinx,
        g_K=params["g_Kapitza"],
        A_film_hole=params["alpha_MoSe2_1L"],
        A_film_web=params["alpha_MoSe2_1L"],
        A_support_web=params["alpha_SiNx_200nm"],
        porosity=phi,
        r_solid_rim_end=params["r_hole"],
        r_2d_flake=params["R_domain_MoSe2"],
        K_film_outside_flake=1e-13,
        C_A_film_outside_flake=1e-6,
        A_film_outside_flake=0.0,
        eps_film=params["eps_rad_hole"] if include_radiation else 0.0,
        eps_support=params["eps_rad_support"] if include_radiation else 0.0,
        T0=params["T0_cw_77K"],
        n_hole=n_hole,
        n_rim=n_rim,
        n_outer=n_outer,
    )
    return RadialTwoFieldSolver(cfg, _build_beam(params, power_W=1.0))


def build_pulsed_solver(
    params: Dict[str, float],
    substrate: str,
    n_hole: int = 44,
    n_rim: int = 36,
    n_outer: int = 80,
    include_radiation: bool = False,
) -> RadialTwoFieldSolver:
    """Build 1D radial two-field PDE solver for a-WSex on monolayer graphene or MoSe2."""
    phi = _porosity(params)
    eta_por = params["eta_porosity_Maxwell"]
    K_wsex = params["kappa_aWSex"] * params["t_aWSex"]
    CA_wsex = params["C_areal_aWSex"]
    K_sinx = eta_por * params["kappa_SiNx_300K"] * params["t_SiNx"]
    CA_sinx = (1.0 - phi) * params["rho_cp_SiNx_300K"] * params["t_SiNx"]

    sub = substrate.strip().lower()
    if sub == "graphene":
        K_hole = params["kappa_graphene_1L_susp"] * params["t_graphene_1L"] + K_wsex
        K_sup_film = params["kappa_graphene_1L_sup"] * params["t_graphene_1L"] + K_wsex
        CA_film = params["C_areal_graphene_1L"] + CA_wsex
        A_stack = params["alpha_stack_Gr_WSex"]
        cfg = RadialTwoFieldConfig(
            r_hole=params["r_hole"],
            r_sink=params["R_sink"],
            K_film=K_hole,
            C_A_film=CA_film,
            K_support=K_sinx,
            C_A_support=CA_sinx,
            g_K=params["g_Kapitza"],
            A_film_hole=A_stack,
            A_film_web=A_stack,
            A_support_web=params["alpha_SiNx_200nm"],
            porosity=phi,
            r_solid_rim_end=params["r_hole"],
            r_2d_flake=params["r_hole"],
            K_film_outside_flake=K_sup_film,
            C_A_film_outside_flake=CA_film,
            A_film_outside_flake=A_stack,
            eps_film=params["eps_rad_hole"] if include_radiation else 0.0,
            eps_support=params["eps_rad_support"] if include_radiation else 0.0,
            T0=params["T0_pulsed"],
            n_hole=n_hole,
            n_rim=n_rim,
            n_outer=n_outer,
        )
    elif sub == "mose2":
        K_hole = params["kappa_MoSe2_1L_coated"] * params["t_MoSe2_1L"] + K_wsex
        CA_film = params["C_areal_MoSe2_1L"] + CA_wsex
        A_stack = params["alpha_stack_MoSe2_WSex"]
        cfg = RadialTwoFieldConfig(
            r_hole=params["r_hole"],
            r_sink=params["R_sink"],
            K_film=K_hole,
            C_A_film=CA_film,
            K_support=K_sinx,
            C_A_support=CA_sinx,
            g_K=params["g_Kapitza"],
            A_film_hole=A_stack,
            A_film_web=A_stack,
            A_support_web=params["alpha_SiNx_200nm"],
            porosity=phi,
            r_solid_rim_end=params["r_hole"],
            r_2d_flake=params["R_domain_MoSe2"],
            K_film_outside_flake=K_wsex,
            C_A_film_outside_flake=CA_wsex,
            A_film_outside_flake=params["alpha_aWSex_init"],
            eps_film=params["eps_rad_hole"] if include_radiation else 0.0,
            eps_support=params["eps_rad_support"] if include_radiation else 0.0,
            T0=params["T0_pulsed"],
            n_hole=n_hole,
            n_rim=n_rim,
            n_outer=n_outer,
        )
    else:
        raise ValueError(f"Unknown substrate: {substrate!r}")

    return RadialTwoFieldSolver(cfg, _build_beam(params, power_W=1.0))


def build_2d_mose2_solver(
    params: Dict[str, float],
    explicit_hole_array: bool = False,
    n_fine: int = 32,
    n_outer: int = 28,
) -> Cartesian2DHeatSolver:
    """Build true 2D elliptical Gaussian Cartesian PDE solver for a-WSex/MoSe2."""
    phi = _porosity(params)
    eta_por = params["eta_porosity_Maxwell"]
    K_wsex = params["kappa_aWSex"] * params["t_aWSex"]
    CA_wsex = params["C_areal_aWSex"]
    K_hole = params["kappa_MoSe2_1L_coated"] * params["t_MoSe2_1L"] + K_wsex
    CA_film = params["C_areal_MoSe2_1L"] + CA_wsex
    K_sinx = eta_por * params["kappa_SiNx_300K"] * params["t_SiNx"]
    K_sinx_solid = params["kappa_SiNx_300K"] * params["t_SiNx"]
    CA_sinx = (1.0 - phi) * params["rho_cp_SiNx_300K"] * params["t_SiNx"]
    CA_sinx_solid = params["rho_cp_SiNx_300K"] * params["t_SiNx"]

    cfg = Cartesian2DConfig(
        r_hole=params["r_hole"],
        r_sink=params["R_sink"],
        pitch=params["p_pitch"],
        K_film=K_hole,
        C_A_film=CA_film,
        K_support=K_sinx,
        C_A_support=CA_sinx,
        g_K=params["g_Kapitza"],
        A_film_hole=params["alpha_stack_MoSe2_WSex"],
        A_film_web=params["alpha_stack_MoSe2_WSex"],
        A_support_web=params["alpha_SiNx_200nm"],
        porosity=phi,
        r_solid_rim_end=params["r_hole"],
        r_2d_flake=params["R_domain_MoSe2"],
        K_film_outside_flake=K_wsex,
        C_A_film_outside_flake=CA_wsex,
        A_film_outside_flake=params["alpha_aWSex_init"],
        explicit_hole_array=explicit_hole_array,
        K_support_solid=K_sinx_solid,
        C_A_support_solid=CA_sinx_solid,
        T0=params["T0_pulsed"],
        r_fine=4.5e-6 if explicit_hole_array else 2.5e-6,
        n_fine=n_fine,
        n_outer=n_outer,
    )
    return Cartesian2DHeatSolver(cfg, _build_beam(params, power_W=1.0))


def _cooling_decay_time(t_s: np.ndarray, dT_K: np.ndarray, t_pulse: float, frac: float) -> float:
    """Elapsed post-pulse time dt_cool when dT(t_pulse + dt) drops to frac * dT(t_pulse)."""
    mask = t_s >= t_pulse - 1e-15
    tc = t_s[mask] - t_pulse
    yc = dT_K[mask]
    if len(yc) < 2 or yc[0] <= 0.0:
        return 0.0
    target = frac * yc[0]
    idx = np.where(yc <= target)[0]
    if len(idx) == 0:
        return float("nan")
    k = int(idx[0])
    if k == 0:
        return 0.0
    y0, y1 = float(yc[k - 1]), float(yc[k])
    t0, t1 = float(tc[k - 1]), float(tc[k])
    if y0 == y1:
        return t1
    w = (y0 - target) / (y0 - y1)
    return t0 + w * (t1 - t0)


def _arrhenius_dose(t_s: np.ndarray, T_K: np.ndarray, Ea_eV: float) -> float:
    """Compute dimensionless relative Arrhenius integral int exp(-Ea / (k_B T(t))) dt [s]."""
    rate = np.exp(-Ea_eV / (KB_EV_PER_K * np.maximum(T_K, 1.0)))
    return float(np.trapz(rate, t_s))


def compute_cw_77k_analysis(
    root: str,
    params: Dict[str, float],
    by_id: Dict[str, Dict],
) -> Dict[str, object]:
    """Compare 1D two-field PDE against digitized figure-s10-cw-mose2-eels.csv (~17 K/mW)."""
    csv_path = os.path.join(root, "data", "raw", "starter", "figure-s10-cw-mose2-eels.csv")
    df = pd.read_csv(csv_path)

    # O'Donnell-Chen (1991) vibronic relation with Tongay et al. (Nano Lett. 2012) 1L MoSe2 params:
    # Eg(T) = Eg(0) - S * hw * [coth(hw / (2 kB T)) - 1]
    S_tongay = 1.93
    hw_eV = 0.0116
    T_mount = float(params["T0_cw_77K"])
    E_at_77 = float(df.loc[df["reported_laser_power_mW"] == 0.0, "approx_exciton_A_peak_eV"].iloc[0])

    def _coth_term(T: float) -> float:
        x = hw_eV / (2.0 * KB_EV_PER_K * T)
        return 1.0 / math.tanh(x) - 1.0

    E0_shifted = E_at_77 + S_tongay * hw_eV * _coth_term(T_mount)

    def invert_vibronic_T(E_meas: float) -> float:
        if E_meas >= E_at_77 - 1e-12:
            return T_mount
        def f(T: float) -> float:
            return E0_shifted - S_tongay * hw_eV * _coth_term(T) - E_meas
        return float(optimize.brentq(f, T_mount, 3000.0, xtol=1e-10))

    powers_mW = df["reported_laser_power_mW"].to_numpy(dtype=float)
    energies_eV = df["approx_exciton_A_peak_eV"].to_numpy(dtype=float)
    T_exp_vibronic = np.array([invert_vibronic_T(e) for e in energies_eV], dtype=float)
    dT_exp_vibronic = T_exp_vibronic - T_mount

    # OLS linear regressions on digitized points
    slope_E_eV_per_mW, intercept_E = np.polyfit(powers_mW, energies_eV, 1)
    r2_E = float(np.corrcoef(powers_mW, energies_eV)[0, 1] ** 2)
    slope_T_ols, intercept_T_ols = np.polyfit(powers_mW, dT_exp_vibronic, 1)
    slope_T_origin = float(np.dot(powers_mW, dT_exp_vibronic) / np.dot(powers_mW, powers_mW))

    # PDE steady-state evaluations (unfitted eta=1, theory eta=0.2623, exact PDE-fit eta)
    s_cw = build_cw77k_solver(params, n_hole=48, n_rim=40, n_outer=90, include_radiation=False)
    ss_unit_mW = s_cw.solve_steady_state(P=1e-3)
    unfitted_mean_slope = float(ss_unit_mW["dT_hole_mean_K"])
    unfitted_center_slope = float(ss_unit_mW["dT_center_K"])
    unfitted_rim_slope = float(ss_unit_mW["dT_rim_K"])

    eta_theory = float(params["eta_deliv_cw_fitted"])
    eta_pde_exact = 17.0 / unfitted_mean_slope

    # Radiation check at max CW power 27.5 mW (calibrated)
    s_cw_rad = build_cw77k_solver(params, n_hole=40, n_rim=32, n_outer=70, include_radiation=True)
    ss_27_rad = s_cw_rad.solve_steady_state(P=27.5e-3 * eta_theory)
    slope_rad_27 = float(ss_27_rad["dT_hole_mean_K"]) / 27.5

    rows_out = []
    for p_mW, e_eV, t_exp, dt_exp in zip(powers_mW, energies_eV, T_exp_vibronic, dT_exp_vibronic):
        dT_pub = 17.0 * p_mW
        dT_mod_mean_theory = unfitted_mean_slope * eta_theory * p_mW
        dT_mod_ctr_theory = unfitted_center_slope * eta_theory * p_mW
        dT_mod_mean_unfit = unfitted_mean_slope * p_mW
        rows_out.append(
            {
                "reported_laser_power_mW": float(p_mW),
                "approx_exciton_A_peak_eV": float(e_eV),
                "T_exp_vibronic_K": float(t_exp),
                "dT_exp_vibronic_K": float(dt_exp),
                "dT_published_17K_per_mW_K": float(dT_pub),
                "dT_pde_cw_calibrated_mean_K": float(dT_mod_mean_theory),
                "dT_pde_cw_calibrated_center_K": float(dT_mod_ctr_theory),
                "dT_pde_unfitted_eta1_mean_K": float(dT_mod_mean_unfit),
                "T_pde_cw_calibrated_mean_K": float(T_mount + dT_mod_mean_theory),
                "T_adjusted_298K_ref_K": float(298.0 + dT_mod_mean_theory),
            }
        )

    out_csv = os.path.join(root, "results", "cw_77k_comparison.csv")
    pd.DataFrame(rows_out).to_csv(out_csv, index=False)

    summary = {
        "sample": "bare suspended monolayer MoSe2 on 200 nm holey SiNx (T_mount = 77.0 K, CW)",
        "source_csv": "data/raw/starter/figure-s10-cw-mose2-eels.csv",
        "vibronic_inversion": {
            "model": "O'Donnell-Chen (1991) with Tongay et al. (Nano Lett. 2012) 1L MoSe2 parameters",
            "S_huang_rhys": S_tongay,
            "avg_phonon_energy_eV": hw_eV,
            "dE_A_dP_meV_per_mW": float(slope_E_eV_per_mW * 1e3),
            "E_A_linear_R2": r2_E,
            "dT_dP_ols_K_per_mW": float(slope_T_ols),
            "dT_dP_origin_constrained_K_per_mW": float(slope_T_origin),
            "published_slope_K_per_mW": 17.0,
        },
        "pde_comparison": {
            "unfitted_eta1_hole_mean_slope_K_per_mW": unfitted_mean_slope,
            "unfitted_eta1_hole_center_slope_K_per_mW": unfitted_center_slope,
            "unfitted_eta1_hole_rim_slope_K_per_mW": unfitted_rim_slope,
            "fitted_parameter_id": "eta_deliv_cw_fitted",
            "eta_deliv_theory_table": eta_theory,
            "eta_deliv_pde_exact_for_17K_per_mW": eta_pde_exact,
            "pde_cw_calibrated_hole_mean_slope_K_per_mW": unfitted_mean_slope * eta_theory,
            "pde_cw_calibrated_hole_center_slope_K_per_mW": unfitted_center_slope * eta_theory,
            "pde_cw_calibrated_with_radiation_at_27p5mW_slope_K_per_mW": slope_rad_27,
            "cw_consistent_eta_deliv_bounds": [
                float(by_id["eta_deliv_cw_fitted"]["lower_bound"]),
                float(by_id["eta_deliv_cw_fitted"]["upper_bound"]),
            ],
        },
        "anti_circularity_statement": (
            "eta_deliv_cw_fitted (0.2623 nominal; 0.2641 exact PDE inversion) is explicitly fitted "
            "solely to reproduce the independent 77 K bare-MoSe2 CW EELS slope (~17 K/mW) because "
            "specimen_plane_pulse_power_mW is blank in published-exposure-metadata.csv. Therefore, "
            "agreement with 17 K/mW is a calibration anchor rather than an independent validation. "
            "Crucially, the primary pulse-width ratio R = dT(300 us) / dT(10 ms) cancels eta_deliv "
            "algebraically and is strictly invariant between CW-calibrated and unfitted (eta=1) runs."
        ),
        "data_points": rows_out,
    }
    out_json = os.path.join(root, "results", "cw_77k_comparison.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    return summary


def compute_pulsed_cases_and_envelopes(
    root: str,
    params: Dict[str, float],
    by_id: Dict[str, Dict],
) -> Dict[str, object]:
    """Run Cases 1, 2, 3, zero-power, 2D elliptical check, and physical/assumed envelopes."""
    P_nom = params["P_nom"]
    T0 = params["T0_pulsed"]
    eta_nom = params["eta_deliv_cw_fitted"]
    t_long = params["t_p_long"]
    t_short = params["t_p_short"]

    # High-resolution 1D two-field PDE solvers (identical mesh for linear & radiation checks!)
    s_gr = build_pulsed_solver(params, "graphene", n_hole=48, n_rim=40, n_outer=90)
    s_m2 = build_pulsed_solver(params, "mose2", n_hole=48, n_rim=40, n_outer=90)
    s_gr_rad = build_pulsed_solver(params, "graphene", n_hole=48, n_rim=40, n_outer=90, include_radiation=True)
    s_m2_rad = build_pulsed_solver(params, "mose2", n_hole=48, n_rim=40, n_outer=90, include_radiation=True)

    # Common evaluation time grids (dense log-spaced heating + cooling up to t_pulse + 30 ms)
    t_h_10 = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, t_long, 220), [t_long]]))
    t_c_10 = np.unique(np.concatenate([[t_long], t_long + np.geomspace(1e-9, 40e-3, 200), [t_long + 40e-3]]))
    t_h_300 = np.unique(np.concatenate([[0.0], np.geomspace(1e-9, t_short, 200), [t_short]]))
    t_c_300 = np.unique(np.concatenate([[t_short], t_short + np.geomspace(1e-9, 20e-3, 200), [t_short + 20e-3]]))

    # 1. Zero-power verification
    sol_zero = s_m2.solve_single_pulse(P=0.0, t_pulse=t_long, t_cool_end=t_long + 10e-3, t_eval_heat=t_h_10, t_eval_cool=t_c_10)
    zero_max_dev = float(np.max(np.abs(sol_zero["T_center_K"] - T0)))

    # 2. Nominal CW-calibrated runs (exact spectral method -> machine precision!)
    P_eff = P_nom * eta_nom
    sol_c1 = s_gr.solve_single_pulse(P_eff, t_long, t_long + 40e-3, t_eval_heat=t_h_10, t_eval_cool=t_c_10, method="spectral")
    sol_c2 = s_m2.solve_single_pulse(P_eff, t_long, t_long + 40e-3, t_eval_heat=t_h_10, t_eval_cool=t_c_10, method="spectral")
    sol_c3 = s_m2.solve_single_pulse(P_eff, t_short, t_short + 20e-3, t_eval_heat=t_h_300, t_eval_cool=t_c_300, method="spectral")

    # 3. Unfitted (eta_deliv = 1.0) linear reference runs
    sol_c1_unfit = s_gr.solve_single_pulse(P_nom, t_long, t_long + 40e-3, t_eval_heat=t_h_10, t_eval_cool=t_c_10, method="spectral")
    sol_c2_unfit = s_m2.solve_single_pulse(P_nom, t_long, t_long + 40e-3, t_eval_heat=t_h_10, t_eval_cool=t_c_10, method="spectral")
    sol_c3_unfit = s_m2.solve_single_pulse(P_nom, t_short, t_short + 20e-3, t_eval_heat=t_h_300, t_eval_cool=t_c_300, method="spectral")

    # 4. Nonlinear radiative-loss check runs (CW-calibrated, stiff BDF)
    sol_c1_rad = s_gr_rad.solve_single_pulse(P_eff, t_long, t_long + 10e-3, rtol=1e-7, atol=1e-9, method="BDF")
    sol_c2_rad = s_m2_rad.solve_single_pulse(P_eff, t_long, t_long + 10e-3, rtol=1e-7, atol=1e-9, method="BDF")
    sol_c3_rad = s_m2_rad.solve_single_pulse(P_eff, t_short, t_short + 5e-3, rtol=1e-7, atol=1e-9, method="BDF")

    # 5. True 2D elliptical Cartesian PDE check (both homogenized & explicit holey array!)
    s2d_hom = build_2d_mose2_solver(params, explicit_hole_array=False, n_fine=26, n_outer=22)
    sol2d_c3 = s2d_hom.solve_single_pulse(P_eff, t_short)
    sol2d_c2 = s2d_hom.solve_single_pulse(P_eff, t_long)

    s2d_holes = build_2d_mose2_solver(params, explicit_hole_array=True, n_fine=28, n_outer=18)
    sol2d_holes_c3 = s2d_holes.solve_single_pulse(P_eff, t_short)

    # 6. CW-consistent physical envelope via deterministic LHS + physical extremes (co-varying CW calibration!)
    # Vary all literature/measured thermal & optical parameters; for each draw, solve CW 77 K PDE
    # to obtain the CW-consistent eta_deliv(theta) matching S_CW_77K in [15.5, 18.5] K/mW!
    env_param_ids = [
        "w_major",
        "w_minor",
        "R_sink",
        "R_domain_MoSe2",
        "alpha_MoSe2_1L",
        "alpha_stack_Gr_WSex",
        "alpha_stack_MoSe2_WSex",
        "S_CW_77K_ref",
        "C_areal_graphene_1L",
        "C_areal_MoSe2_1L",
        "C_areal_aWSex",
        "kappa_graphene_1L_susp",
        "kappa_graphene_1L_sup",
        "kappa_MoSe2_1L_bare_77K",
        "kappa_MoSe2_1L_coated",
        "kappa_aWSex",
        "g_Kapitza",
        "kappa_SiNx_300K",
        "kappa_SiNx_77K",
        "rho_cp_SiNx_300K",
    ]
    specs_env = [
        ParameterSpec(
            name=pid,
            symbol=by_id[pid]["symbol"],
            nominal=float(by_id[pid]["nominal_value"]),
            low=float(by_id[pid]["lower_bound"]),
            high=float(by_id[pid]["upper_bound"]),
            unit=by_id[pid]["si_units"],
            category=by_id[pid]["category"],
            description=by_id[pid]["description"],
            source=by_id[pid]["primary_source"],
        )
        for pid in env_param_ids
    ]

    # Pre-build fast evaluation helper for LHS envelope (uses medium radial grid: < 0.08 s per draw!)
    def eval_cw_consistent_point(pt: Dict[str, float]) -> Dict[str, float]:
        p_full = dict(params)
        p_full.update(pt)
        # Keep SiNx 300 K >= SiNx 77 K physically (amorphous positive dkappa/dT), enforcing ratio consistency
        s_cw_p = build_cw77k_solver(p_full, n_hole=20, n_rim=18, n_outer=36)
        ss_cw_p = s_cw_p.solve_steady_state(P=1e-3)
        slope_unfit = float(ss_cw_p["dT_hole_mean_K"])
        target_slope_K_per_mW = p_full["S_CW_77K_ref"] * 1e-3
        eta_c = target_slope_K_per_mW / slope_unfit
        # Enforce physical energy conservation eta_deliv <= 1.0
        eta_c = min(max(eta_c, 0.05), 1.0)
        P_loc = p_full["P_nom"] * eta_c

        s_g = build_pulsed_solver(p_full, "graphene", n_hole=20, n_rim=18, n_outer=36)
        s_m = build_pulsed_solver(p_full, "mose2", n_hole=20, n_rim=18, n_outer=36)

        r_g = s_g.solve_single_pulse(P_loc, t_long, t_long, t_eval_heat=np.array([0.0, t_long]), method="spectral")
        r_m2 = s_m.solve_single_pulse(P_loc, t_long, t_long, t_eval_heat=np.array([0.0, t_short, t_long]), method="spectral")

        # Extract t_short and t_long from single continuous MoSe2 heating solve (exact & 2x faster!)
        c1_mean = T0 + float(r_g["dT_hole_mean_K"][-1])
        c1_ctr = T0 + float(r_g["dT_center_K"][-1])
        c1_cr = float(r_g["dT_center_K"][-1] - r_g["dT_rim_K"][-1])

        dT_m2_300_mean = float(r_m2["dT_hole_mean_K"][1])
        dT_m2_10_mean = float(r_m2["dT_hole_mean_K"][2])
        dT_m2_300_ctr = float(r_m2["dT_center_K"][1])
        dT_m2_10_ctr = float(r_m2["dT_center_K"][2])
        dT_m2_300_cr = float(r_m2["dT_center_K"][1] - r_m2["dT_rim_K"][1])

        return {
            "eta_deliv_cw": eta_c,
            "T_mean_c1": c1_mean,
            "T_ctr_c1": c1_ctr,
            "dT_cr_c1": c1_cr,
            "T_mean_c2": T0 + dT_m2_10_mean,
            "T_ctr_c2": T0 + dT_m2_10_ctr,
            "T_mean_c3": T0 + dT_m2_300_mean,
            "T_ctr_c3": T0 + dT_m2_300_ctr,
            "dT_cr_c3": dT_m2_300_cr,
            "R_mean": dT_m2_300_mean / dT_m2_10_mean,
            "R_ctr": dT_m2_300_ctr / dT_m2_10_ctr,
        }

    out_keys_env = [
        "eta_deliv_cw",
        "T_mean_c1",
        "T_ctr_c1",
        "dT_cr_c1",
        "T_mean_c2",
        "T_ctr_c2",
        "T_mean_c3",
        "T_ctr_c3",
        "dT_cr_c3",
        "R_mean",
        "R_ctr",
    ]
    env_lhs = deterministic_envelope_lhs(
        specs_env,
        eval_cw_consistent_point,
        out_keys_env,
        n_samples=96,
        seed=20260209,
        log_scale_params=["g_Kapitza"],
        include_extremes=True,
    )

    # Also add physical worst-case cool/hot directed corners (physically coherent high-K/low-alpha vs low-K/high-alpha!)
    cool_corner = dict(params)
    cool_corner.update(
        {
            "alpha_stack_Gr_WSex": float(by_id["alpha_stack_Gr_WSex"]["lower_bound"]),
            "alpha_stack_MoSe2_WSex": float(by_id["alpha_stack_MoSe2_WSex"]["lower_bound"]),
            "kappa_graphene_1L_susp": float(by_id["kappa_graphene_1L_susp"]["upper_bound"]),
            "kappa_graphene_1L_sup": float(by_id["kappa_graphene_1L_sup"]["upper_bound"]),
            "kappa_MoSe2_1L_coated": float(by_id["kappa_MoSe2_1L_coated"]["upper_bound"]),
            "kappa_SiNx_300K": float(by_id["kappa_SiNx_300K"]["upper_bound"]),
            "kappa_SiNx_77K": float(by_id["kappa_SiNx_77K"]["lower_bound"]),
            "kappa_MoSe2_1L_bare_77K": float(by_id["kappa_MoSe2_1L_bare_77K"]["lower_bound"]),
            "alpha_MoSe2_1L": float(by_id["alpha_MoSe2_1L"]["upper_bound"]),
            "S_CW_77K_ref": float(by_id["S_CW_77K_ref"]["lower_bound"]),
            "R_sink": float(by_id["R_sink"]["lower_bound"]),
            "g_Kapitza": float(by_id["g_Kapitza"]["upper_bound"]),
        }
    )
    hot_corner = dict(params)
    hot_corner.update(
        {
            "alpha_stack_Gr_WSex": float(by_id["alpha_stack_Gr_WSex"]["upper_bound"]),
            "alpha_stack_MoSe2_WSex": float(by_id["alpha_stack_MoSe2_WSex"]["upper_bound"]),
            "kappa_graphene_1L_susp": float(by_id["kappa_graphene_1L_susp"]["lower_bound"]),
            "kappa_graphene_1L_sup": float(by_id["kappa_graphene_1L_sup"]["lower_bound"]),
            "kappa_MoSe2_1L_coated": float(by_id["kappa_MoSe2_1L_coated"]["lower_bound"]),
            "kappa_SiNx_300K": float(by_id["kappa_SiNx_300K"]["lower_bound"]),
            "kappa_SiNx_77K": float(by_id["kappa_SiNx_77K"]["upper_bound"]),
            "kappa_MoSe2_1L_bare_77K": float(by_id["kappa_MoSe2_1L_bare_77K"]["upper_bound"]),
            "alpha_MoSe2_1L": float(by_id["alpha_MoSe2_1L"]["lower_bound"]),
            "S_CW_77K_ref": float(by_id["S_CW_77K_ref"]["upper_bound"]),
            "R_sink": float(by_id["R_sink"]["upper_bound"]),
            "g_Kapitza": float(by_id["g_Kapitza"]["lower_bound"]),
        }
    )
    # Note: in hot_corner, kappa_SiNx_300K should remain >= kappa_SiNx_77K (physically correlated same membrane!)
    # So construct physically coherent SAME-MEMBRANE cool and hot corners!
    cool_phys = dict(params)
    cool_phys.update(
        {
            "alpha_stack_Gr_WSex": float(by_id["alpha_stack_Gr_WSex"]["lower_bound"]),
            "alpha_stack_MoSe2_WSex": float(by_id["alpha_stack_MoSe2_WSex"]["lower_bound"]),
            "alpha_MoSe2_1L": float(by_id["alpha_MoSe2_1L"]["upper_bound"]),
            "kappa_graphene_1L_susp": float(by_id["kappa_graphene_1L_susp"]["upper_bound"]),
            "kappa_graphene_1L_sup": float(by_id["kappa_graphene_1L_sup"]["upper_bound"]),
            "kappa_MoSe2_1L_coated": float(by_id["kappa_MoSe2_1L_coated"]["upper_bound"]),
            "kappa_MoSe2_1L_bare_77K": float(by_id["kappa_MoSe2_1L_bare_77K"]["lower_bound"]),
            "kappa_SiNx_300K": float(by_id["kappa_SiNx_300K"]["upper_bound"]),
            "kappa_SiNx_77K": float(by_id["kappa_SiNx_77K"]["upper_bound"]),
            "S_CW_77K_ref": float(by_id["S_CW_77K_ref"]["lower_bound"]),
            "R_sink": float(by_id["R_sink"]["lower_bound"]),
            "g_Kapitza": float(by_id["g_Kapitza"]["upper_bound"]),
            "rho_cp_SiNx_300K": float(by_id["rho_cp_SiNx_300K"]["upper_bound"]),
        }
    )
    hot_phys = dict(params)
    hot_phys.update(
        {
            "alpha_stack_Gr_WSex": float(by_id["alpha_stack_Gr_WSex"]["upper_bound"]),
            "alpha_stack_MoSe2_WSex": float(by_id["alpha_stack_MoSe2_WSex"]["upper_bound"]),
            "alpha_MoSe2_1L": float(by_id["alpha_MoSe2_1L"]["lower_bound"]),
            "kappa_graphene_1L_susp": float(by_id["kappa_graphene_1L_susp"]["lower_bound"]),
            "kappa_graphene_1L_sup": float(by_id["kappa_graphene_1L_sup"]["lower_bound"]),
            "kappa_MoSe2_1L_coated": float(by_id["kappa_MoSe2_1L_coated"]["lower_bound"]),
            "kappa_MoSe2_1L_bare_77K": float(by_id["kappa_MoSe2_1L_bare_77K"]["upper_bound"]),
            "kappa_SiNx_300K": float(by_id["kappa_SiNx_300K"]["lower_bound"]),
            "kappa_SiNx_77K": float(by_id["kappa_SiNx_77K"]["lower_bound"]),
            "S_CW_77K_ref": float(by_id["S_CW_77K_ref"]["upper_bound"]),
            "R_sink": float(by_id["R_sink"]["upper_bound"]),
            "g_Kapitza": float(by_id["g_Kapitza"]["lower_bound"]),
            "rho_cp_SiNx_300K": float(by_id["rho_cp_SiNx_300K"]["lower_bound"]),
        }
    )
    # Also construct high-R (fastest window) and low-R (slowest window) corners for R envelope
    r_low_corner = dict(params)
    r_low_corner.update(
        {
            "kappa_SiNx_300K": float(by_id["kappa_SiNx_300K"]["lower_bound"]),
            "rho_cp_SiNx_300K": float(by_id["rho_cp_SiNx_300K"]["upper_bound"]),
            "R_sink": float(by_id["R_sink"]["upper_bound"]),
            "kappa_MoSe2_1L_coated": float(by_id["kappa_MoSe2_1L_coated"]["upper_bound"]),
            "g_Kapitza": float(by_id["g_Kapitza"]["upper_bound"]),
        }
    )
    r_high_corner = dict(params)
    r_high_corner.update(
        {
            "kappa_SiNx_300K": float(by_id["kappa_SiNx_300K"]["upper_bound"]),
            "rho_cp_SiNx_300K": float(by_id["rho_cp_SiNx_300K"]["lower_bound"]),
            "R_sink": float(by_id["R_sink"]["lower_bound"]),
            "kappa_MoSe2_1L_coated": float(by_id["kappa_MoSe2_1L_coated"]["lower_bound"]),
            "g_Kapitza": float(by_id["g_Kapitza"]["lower_bound"]),
        }
    )

    # Full-resolution trajectories for cool_phys & hot_phys envelopes (for Case 1, 2, 3 CSV time series!)
    def _solve_envelope_bounds(p_corner: Dict[str, float]):
        s_cw_c = build_cw77k_solver(p_corner, n_hole=32, n_rim=28, n_outer=60)
        eta_c = min(1.0, (p_corner["S_CW_77K_ref"] * 1e-3) / float(s_cw_c.solve_steady_state(1e-3)["dT_hole_mean_K"]))
        P_c = p_corner["P_nom"] * eta_c
        sg = build_pulsed_solver(p_corner, "graphene", n_hole=32, n_rim=28, n_outer=60)
        sm = build_pulsed_solver(p_corner, "mose2", n_hole=32, n_rim=28, n_outer=60)
        return (
            eta_c,
            sg.solve_single_pulse(P_c, t_long, t_long + 40e-3, t_eval_heat=t_h_10, t_eval_cool=t_c_10, method="spectral"),
            sm.solve_single_pulse(P_c, t_long, t_long + 40e-3, t_eval_heat=t_h_10, t_eval_cool=t_c_10, method="spectral"),
            sm.solve_single_pulse(P_c, t_short, t_short + 20e-3, t_eval_heat=t_h_300, t_eval_cool=t_c_300, method="spectral"),
        )

    eta_cool, sol_c1_lo, sol_c2_lo, sol_c3_lo = _solve_envelope_bounds(cool_phys)
    eta_hot, sol_c1_hi, sol_c2_hi, sol_c3_hi = _solve_envelope_bounds(hot_phys)

    res_r_lo = eval_cw_consistent_point(r_low_corner)
    res_r_hi = eval_cw_consistent_point(r_high_corner)

    # Combine LHS physical draws + coherent same-membrane corners (keeping SiNx_300 >= SiNx_77 filter for clean physical bounds)
    coherent_recs = [
        r for r in env_lhs["records"] if r["kappa_SiNx_300K"] >= r["kappa_SiNx_77K"]
    ]
    coherent_recs.extend(
        [
            eval_cw_consistent_point(cool_phys),
            eval_cw_consistent_point(hot_phys),
            res_r_lo,
            res_r_hi,
        ]
    )

    def _bounds(key: str) -> Tuple[float, float]:
        vals = [float(r[key]) for r in coherent_recs]
        return (float(min(vals)), float(max(vals)))

    # Save full time-series CSVs for Cases 1, 2, 3 (pointwise envelope strictly brackets nominal for all t >= 0)
    def _save_case_csv(filename: str, sol_nom, sol_lo, sol_hi, sol_unfit):
        df_c = pd.DataFrame(
            {
                "t_s": sol_nom["t_s"],
                "t_ms": sol_nom["t_s"] * 1e3,
                "T_center_nom_K": sol_nom["T_center_K"],
                "T_hole_mean_nom_K": sol_nom["T_hole_mean_K"],
                "T_rim_nom_K": sol_nom["T_rim_K"],
                "T_support_rim_nom_K": sol_nom["T_support_rim_K"],
                "T_hole_mean_cw_low_K": np.minimum.reduce(
                    [sol_lo["T_hole_mean_K"], sol_nom["T_hole_mean_K"], sol_hi["T_hole_mean_K"]]
                ),
                "T_hole_mean_cw_high_K": np.maximum.reduce(
                    [sol_lo["T_hole_mean_K"], sol_nom["T_hole_mean_K"], sol_hi["T_hole_mean_K"]]
                ),
                "T_center_cw_low_K": np.minimum.reduce(
                    [sol_lo["T_center_K"], sol_nom["T_center_K"], sol_hi["T_center_K"]]
                ),
                "T_center_cw_high_K": np.maximum.reduce(
                    [sol_lo["T_center_K"], sol_nom["T_center_K"], sol_hi["T_center_K"]]
                ),
                "T_hole_mean_unfitted_eta1_K": sol_unfit["T_hole_mean_K"],
                "T_center_unfitted_eta1_K": sol_unfit["T_center_K"],
            }
        )
        df_c.to_csv(os.path.join(root, "results", filename), index=False)

    _save_case_csv("case1_graphene_10ms.csv", sol_c1, sol_c1_lo, sol_c1_hi, sol_c1_unfit)
    _save_case_csv("case2_mose2_10ms.csv", sol_c2, sol_c2_lo, sol_c2_hi, sol_c2_unfit)
    _save_case_csv("case3_mose2_300us.csv", sol_c3, sol_c3_lo, sol_c3_hi, sol_c3_unfit)

    # Compute exact thermal doses and cooling times
    def _case_metrics(sol_nom, sol_rad, sol_unfit, t_pulse: float, key_m: str, key_c: str) -> Dict[str, object]:
        t = sol_nom["t_s"]
        dTm = sol_nom["dT_hole_mean_K"]
        dTc = sol_nom["dT_center_K"]
        eop = sol_nom["end_of_pulse"]
        eop_r = sol_rad["end_of_pulse"]
        eop_u = sol_unfit["end_of_pulse"]

        heat_mask = t <= t_pulse + 1e-15
        cool_mask = t >= t_pulse - 1e-15
        dose_heat_m = float(np.trapz(dTm[heat_mask], t[heat_mask]))
        dose_cool_m = float(np.trapz(dTm[cool_mask], t[cool_mask]))
        dose_heat_c = float(np.trapz(dTc[heat_mask], t[heat_mask]))
        dose_cool_c = float(np.trapz(dTc[cool_mask], t[cool_mask]))

        b_m = _bounds(key_m)
        b_c = _bounds(key_c)
        return {
            "pulse_width_s": t_pulse,
            "P_nom_W": P_nom,
            "eta_deliv_cw_fitted": eta_nom,
            "P_abs_total_cw_calibrated_W": float(sol_nom["P_abs_total_W"]),
            "P_abs_hole_cw_calibrated_W": float(sol_nom["P_abs_hole_W"]),
            "end_of_pulse_nominal_K": {
                "T_center_K": float(T0 + eop["dT_center_K"]),
                "T_hole_mean_K": float(T0 + eop["dT_hole_mean_K"]),
                "T_rim_K": float(T0 + eop["dT_rim_K"]),
                "T_support_rim_K": float(T0 + eop["dT_support_rim_K"]),
                "dT_center_K": float(eop["dT_center_K"]),
                "dT_hole_mean_K": float(eop["dT_hole_mean_K"]),
                "dT_rim_K": float(eop["dT_rim_K"]),
                "dT_center_to_rim_K": float(eop["center_minus_rim_K"]),
            },
            "end_of_pulse_cw_consistent_envelope_K": {
                "T_hole_mean_range_K": [b_m[0], b_m[1]],
                "T_center_range_K": [b_c[0], b_c[1]],
                "coherent_corner_mean_range_K": [
                    float(min(T0 + sol_c1_lo["end_of_pulse"]["dT_hole_mean_K"], T0 + sol_c1_hi["end_of_pulse"]["dT_hole_mean_K"]))
                    if key_m == "T_mean_c1"
                    else (
                        float(min(T0 + sol_c2_lo["end_of_pulse"]["dT_hole_mean_K"], T0 + sol_c2_hi["end_of_pulse"]["dT_hole_mean_K"]))
                        if key_m == "T_mean_c2"
                        else float(min(T0 + sol_c3_lo["end_of_pulse"]["dT_hole_mean_K"], T0 + sol_c3_hi["end_of_pulse"]["dT_hole_mean_K"]))
                    ),
                    float(max(T0 + sol_c1_lo["end_of_pulse"]["dT_hole_mean_K"], T0 + sol_c1_hi["end_of_pulse"]["dT_hole_mean_K"]))
                    if key_m == "T_mean_c1"
                    else (
                        float(max(T0 + sol_c2_lo["end_of_pulse"]["dT_hole_mean_K"], T0 + sol_c2_hi["end_of_pulse"]["dT_hole_mean_K"]))
                        if key_m == "T_mean_c2"
                        else float(max(T0 + sol_c3_lo["end_of_pulse"]["dT_hole_mean_K"], T0 + sol_c3_hi["end_of_pulse"]["dT_hole_mean_K"]))
                    ),
                ],
            },
            "end_of_pulse_with_radiation_K": {
                "T_center_K": float(T0 + eop_r["dT_center_K"]),
                "T_hole_mean_K": float(T0 + eop_r["dT_hole_mean_K"]),
                "E_rad_fraction_of_E_in": float(
                    sol_rad["energy_balance"]["E_rad_J"] / sol_rad["energy_balance"]["E_in_J"]
                ),
            },
            "end_of_pulse_unfitted_eta1_reference_K": {
                "T_center_K": float(T0 + eop_u["dT_center_K"]),
                "T_hole_mean_K": float(T0 + eop_u["dT_hole_mean_K"]),
                "dT_center_to_rim_K": float(eop_u["center_minus_rim_K"]),
            },
            "cooling_times_s": {
                "hole_center_t50_s": _cooling_decay_time(t, dTc, t_pulse, 0.50),
                "hole_center_t90_s": _cooling_decay_time(t, dTc, t_pulse, 0.10),
                "hole_mean_t50_s": _cooling_decay_time(t, dTm, t_pulse, 0.50),
                "hole_mean_t90_s": _cooling_decay_time(t, dTm, t_pulse, 0.10),
                "support_rim_t50_s": _cooling_decay_time(t, sol_nom["dT_support_rim_K"], t_pulse, 0.50),
                "support_rim_t90_s": _cooling_decay_time(t, sol_nom["dT_support_rim_K"], t_pulse, 0.10),
            },
            "thermal_dose_Ks": {
                "hole_mean_during_pulse_Ks": dose_heat_m,
                "hole_mean_cooling_tail_Ks": dose_cool_m,
                "hole_mean_total_Ks": dose_heat_m + dose_cool_m,
                "hole_center_during_pulse_Ks": dose_heat_c,
                "hole_center_cooling_tail_Ks": dose_cool_c,
                "hole_center_total_Ks": dose_heat_c + dose_cool_c,
            },
            "arrhenius_dose_center_s": {
                "Ea_0p5eV": _arrhenius_dose(t, sol_nom["T_center_K"], 0.5),
                "Ea_1p0eV": _arrhenius_dose(t, sol_nom["T_center_K"], 1.0),
                "Ea_1p5eV": _arrhenius_dose(t, sol_nom["T_center_K"], 1.5),
            },
            "energy_balance": sol_nom["energy_balance"],
        }

    m_c1 = _case_metrics(sol_c1, sol_c1_rad, sol_c1_unfit, t_long, "T_mean_c1", "T_ctr_c1")
    m_c2 = _case_metrics(sol_c2, sol_c2_rad, sol_c2_unfit, t_long, "T_mean_c2", "T_ctr_c2")
    m_c3 = _case_metrics(sol_c3, sol_c3_rad, sol_c3_unfit, t_short, "T_mean_c3", "T_ctr_c3")

    R_mean_nom = m_c3["end_of_pulse_nominal_K"]["dT_hole_mean_K"] / m_c2["end_of_pulse_nominal_K"]["dT_hole_mean_K"]
    R_ctr_nom = m_c3["end_of_pulse_nominal_K"]["dT_center_K"] / m_c2["end_of_pulse_nominal_K"]["dT_center_K"]
    R_rim_nom = m_c3["end_of_pulse_nominal_K"]["dT_rim_K"] / m_c2["end_of_pulse_nominal_K"]["dT_rim_K"]
    R_mean_bounds = _bounds("R_mean")
    R_ctr_bounds = _bounds("R_ctr")
    dT_cr_c3_bounds = _bounds("dT_cr_c3")

    # 2D vs 1D stretch-goal summary
    e2d_c3 = sol2d_c3["end_of_pulse"]
    e2d_c2 = sol2d_c2["end_of_pulse"]
    e2d_h_c3 = sol2d_holes_c3["end_of_pulse"]

    summary = {
        "zero_power": {
            "P_nom_W": 0.0,
            "T0_K": T0,
            "max_abs_deviation_from_T0_K": zero_max_dev,
            "passed_exact": zero_max_dev == 0.0,
        },
        "case1_graphene_10ms": m_c1,
        "case2_mose2_10ms": m_c2,
        "case3_mose2_300us": m_c3,
        "pulse_width_comparison_mose2_300us_vs_10ms": {
            "pulse_energy_ratio": t_short / t_long,
            "R_hole_mean_nominal": float(R_mean_nom),
            "R_hole_mean_physical_envelope": [R_mean_bounds[0], R_mean_bounds[1]],
            "R_center_nominal": float(R_ctr_nom),
            "R_center_physical_envelope": [R_ctr_bounds[0], R_ctr_bounds[1]],
            "R_rim_nominal": float(R_rim_nom),
            "R_hole_mean_with_radiation": float(
                (m_c3["end_of_pulse_with_radiation_K"]["T_hole_mean_K"] - T0)
                / (m_c2["end_of_pulse_with_radiation_K"]["T_hole_mean_K"] - T0)
            ),
            "R_hole_mean_unfitted_eta1": float(
                (m_c3["end_of_pulse_unfitted_eta1_reference_K"]["T_hole_mean_K"] - T0)
                / (m_c2["end_of_pulse_unfitted_eta1_reference_K"]["T_hole_mean_K"] - T0)
            ),
            "peak_reduction_pct_hole_mean": float(100.0 * (1.0 - R_mean_nom)),
            "peak_reduction_pct_center": float(100.0 * (1.0 - R_ctr_nom)),
            "thermal_dose_ratio_hole_mean_total": float(
                m_c3["thermal_dose_Ks"]["hole_mean_total_Ks"] / m_c2["thermal_dose_Ks"]["hole_mean_total_Ks"]
            ),
            "thermal_dose_ratio_hole_mean_during_pulse": float(
                m_c3["thermal_dose_Ks"]["hole_mean_during_pulse_Ks"]
                / m_c2["thermal_dose_Ks"]["hole_mean_during_pulse_Ks"]
            ),
            "arrhenius_dose_ratio_center": {
                "Ea_0p5eV": float(
                    m_c3["arrhenius_dose_center_s"]["Ea_0p5eV"] / m_c2["arrhenius_dose_center_s"]["Ea_0p5eV"]
                ),
                "Ea_1p0eV": float(
                    m_c3["arrhenius_dose_center_s"]["Ea_1p0eV"] / m_c2["arrhenius_dose_center_s"]["Ea_1p0eV"]
                ),
                "Ea_1p5eV": float(
                    m_c3["arrhenius_dose_center_s"]["Ea_1p5eV"] / m_c2["arrhenius_dose_center_s"]["Ea_1p5eV"]
                ),
            },
        },
        "stretch_goal_center_to_edge_300us": {
            "1d_radial_pde_nominal_K": float(sol_c3["end_of_pulse"]["center_minus_rim_K"]),
            "1d_radial_pde_10ms_nominal_K": float(sol_c2["end_of_pulse"]["center_minus_rim_K"]),
            "1d_radial_cw_consistent_envelope_K": [dT_cr_c3_bounds[0], dT_cr_c3_bounds[1]],
            "1d_radial_unfitted_eta1_K": float(sol_c3_unfit["end_of_pulse"]["center_minus_rim_K"]),
            "1d_radial_graphene_10ms_K": float(sol_c1["end_of_pulse"]["center_minus_rim_K"]),
            "2d_elliptical_homogenized_300us": {
                "T_center_K": float(T0 + e2d_c3["dT_center_K"]),
                "T_hole_mean_K": float(T0 + e2d_c3["dT_hole_mean_K"]),
                "T_rim_major_K": float(T0 + e2d_c3["dT_rim_major_K"]),
                "T_rim_minor_K": float(T0 + e2d_c3["dT_rim_minor_K"]),
                "center_minus_rim_mean_K": float(e2d_c3["center_minus_rim_mean_K"]),
                "center_minus_rim_major_K": float(e2d_c3["center_minus_rim_major_K"]),
                "center_minus_rim_minor_K": float(e2d_c3["center_minus_rim_minor_K"]),
                "rim_anisotropy_major_minus_minor_K": float(e2d_c3["rim_anisotropy_K"]),
                "R_hole_mean_2d": float(e2d_c3["dT_hole_mean_K"] / e2d_c2["dT_hole_mean_K"]),
                "R_center_2d": float(e2d_c3["dT_center_K"] / e2d_c2["dT_center_K"]),
                "radial_symmetry_error_pct_center_dT": float(
                    100.0
                    * abs(e2d_c3["dT_center_K"] - sol_c3["end_of_pulse"]["dT_center_K"])
                    / sol_c3["end_of_pulse"]["dT_center_K"]
                ),
                "radial_symmetry_error_pct_R_mean": float(
                    100.0 * abs((e2d_c3["dT_hole_mean_K"] / e2d_c2["dT_hole_mean_K"]) - R_mean_nom) / R_mean_nom
                ),
                "energy_balance_rel_err": float(sol2d_c3["energy_balance"]["relative_error"]),
            },
            "2d_elliptical_explicit_hole_array_300us": {
                "T_center_K": float(T0 + e2d_h_c3["dT_center_K"]),
                "T_hole_mean_K": float(T0 + e2d_h_c3["dT_hole_mean_K"]),
                "center_minus_rim_mean_K": float(e2d_h_c3["center_minus_rim_mean_K"]),
                "rim_anisotropy_major_minus_minor_K": float(e2d_h_c3["rim_anisotropy_K"]),
                "energy_balance_rel_err": float(sol2d_holes_c3["energy_balance"]["relative_error"]),
            },
        },
        "optics_and_beam_partition": holey_grid_power_partition(
            _build_beam(params, power_W=P_nom),
            hole_diameter=2.0 * params["r_hole"],
            pitch=params["p_pitch"],
            lattice="square",
        ),
    }

    with open(os.path.join(root, "results", "summary_temperatures.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    return {
        "summary": summary,
        "sol_c1": sol_c1,
        "sol_c2": sol_c2,
        "sol_c3": sol_c3,
        "sol_c1_lo": sol_c1_lo,
        "sol_c1_hi": sol_c1_hi,
        "sol_c2_lo": sol_c2_lo,
        "sol_c2_hi": sol_c2_hi,
        "sol_c3_lo": sol_c3_lo,
        "sol_c3_hi": sol_c3_hi,
        "sol_c1_unfit": sol_c1_unfit,
        "sol_c2_unfit": sol_c2_unfit,
        "sol_c3_unfit": sol_c3_unfit,
        "sol2d_c3": sol2d_c3,
        "sol2d_c2": sol2d_c2,
        "s2d_hom": s2d_hom,
        "sol2d_holes_c3": sol2d_holes_c3,
    }


def compute_regime_map_and_nonuniqueness(
    root: str,
    params: Dict[str, float],
) -> Dict[str, object]:
    """Generate regime_map_data.csv and nonuniqueness_models.csv."""
    t_short = params["t_p_short"]
    t_long = params["t_p_long"]
    period = 1.0 / params["f_rep_staircase"]

    # 1. Single-mode R(tau) curve + dose ratios across 9 decades of tau
    tau_grid = np.geomspace(1e-9, 1.0, 280)
    rows_reg = []
    for tau in tau_grid:
        R_val = float(peak_ratio(tau, t_short=t_short, t_long=t_long))
        d_short = thermal_dose_single_pulse(1.0, C=tau, G=1.0, t_pulse=t_short)
        d_long = thermal_dose_single_pulse(1.0, C=tau, G=1.0, t_pulse=t_long)
        mem_2s_10ms = pulse_train_memory_fraction(tau, t_long, period)
        rows_reg.append(
            {
                "tau_s": float(tau),
                "tau_us": float(tau * 1e6),
                "R_300us_over_10ms": R_val,
                "peak_reduction_pct": 100.0 * (1.0 - R_val),
                "equilibration_300us": float(-math.expm1(-t_short / tau)),
                "equilibration_10ms": float(-math.expm1(-t_long / tau)),
                "pulse_on_dose_ratio": d_short["during_pulse_Ks"] / d_long["during_pulse_Ks"],
                "total_dose_ratio": d_short["total_Ks"] / d_long["total_Ks"],
                "staircase_2s_memory_frac": mem_2s_10ms,
            }
        )
    df_reg = pd.DataFrame(rows_reg)
    df_reg.to_csv(os.path.join(root, "results", "regime_map_data.csv"), index=False)

    thresholds = peak_reduction_threshold_table(
        (0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95), t_short=t_short, t_long=t_long
    )

    # 2. CW-matched non-uniqueness models (including exact physics Table 2 benchmarks + sweep)
    R_cw_ref = params["S_CW_77K_ref"]  # 17,000 K/W (17 K/mW)
    bench_models = [
        ("Model_A_fast_1mode", (R_cw_ref,), (2.0e-6,)),
        ("Model_B2_2node_fast_ms_support", (R_cw_ref * 0.7492, R_cw_ref * 0.2508), (2.249e-6, 1.000e-3)),
        ("Model_B1_2node_equal_split", (R_cw_ref * 0.4990, R_cw_ref * 0.5010), (1.998e-6, 2.002e-3)),
        ("Model_C_slow_1mode", (R_cw_ref,), (2.000e-3,)),
        ("Model_D_ultra_slow_1mode", (R_cw_ref,), (100.0e-3,)),
        ("Model_E_staircase_memory_1s", (R_cw_ref,), (1.0,)),
    ]
    rows_nu = []
    for name, R_m, tau_m in bench_models:
        mm = MultiModeModel(R_modes=R_m, tau_modes=tau_m)
        R_300_10 = mm.peak_ratio(t_short, t_long)
        dT_300 = mm.end_of_pulse_rise(1e-3, t_short)
        dT_10 = mm.end_of_pulse_rise(1e-3, t_long)
        res_2s = mm.residual_before_next_pulse(1e-3, t_long, period)
        p5 = mm.pulse_train_end_of_pulse_rises(1e-3, t_long, period, n_pulses=5)
        rows_nu.append(
            {
                "model_id": name,
                "R_cw_K_per_mW": mm.R_cw * 1e-3,
                "tau_fast_us": tau_m[0] * 1e6,
                "tau_slow_ms": tau_m[-1] * 1e3,
                "f_fast": R_m[0] / mm.R_cw if len(R_m) > 1 else (1.0 if tau_m[0] < 100e-6 else 0.0),
                "f_slow": (R_m[-1] / mm.R_cw) if len(R_m) > 1 else (0.0 if tau_m[0] < 100e-6 else 1.0),
                "dT_300us_K_per_mW": dT_300,
                "dT_10ms_K_per_mW": dT_10,
                "R_300us_to_10ms": R_300_10,
                "peak_reduction_pct": 100.0 * (1.0 - R_300_10),
                "residual_at_2s_frac_of_10ms_peak": res_2s / dT_10 if dT_10 > 0 else 0.0,
                "pulse5_over_pulse1_at_0p5Hz": float(p5[-1] / p5[0]),
            }
        )

    sweep_nu = construct_cw_matched_family(
        R_cw_target=R_cw_ref,
        tau_fast_s=2.0e-6,
        tau_slow_grid_s=(100e-6, 500e-6, 1.0e-3, 3.4e-3, 10.0e-3, 100.0e-3),
        f_fast_grid=(0.0, 0.25, 0.50, 0.75, 0.90, 1.0),
        t_short=t_short,
        t_long=t_long,
        pulse_period=period,
    )
    for idx, r in enumerate(sweep_nu):
        r_copy = dict(r)
        r_copy["model_id"] = f"CW_sweep_{idx:02d}"
        r_copy["pulse5_over_pulse1_at_0p5Hz"] = float("nan")
        rows_nu.append(r_copy)

    df_nu = pd.DataFrame(rows_nu)
    df_nu.to_csv(os.path.join(root, "results", "nonuniqueness_models.csv"), index=False)
    return {"thresholds": thresholds, "df_reg": df_reg, "df_nu": df_nu}


def compute_sensitivity_and_experiment_design(
    root: str,
    params: Dict[str, float],
    by_id: Dict[str, Dict],
) -> Dict[str, object]:
    """Run deterministic OAT tornado sweeps + follow-up experiment design curves."""
    T0 = params["T0_pulsed"]
    t_long = params["t_p_long"]
    t_short = params["t_p_short"]

    oat_ids = [
        "eta_deliv_cw_fitted",
        "eta_deliv_full_envelope",
        "kappa_SiNx_300K",
        "kappa_MoSe2_1L_coated",
        "alpha_stack_MoSe2_WSex",
        "alpha_stack_Gr_WSex",
        "R_sink",
        "rho_cp_SiNx_300K",
        "g_Kapitza",
        "w_major",
        "w_minor",
        "r_hole",
        "kappa_graphene_1L_susp",
        "kappa_graphene_1L_sup",
        "C_areal_aWSex",
        "C_areal_MoSe2_1L",
        "R_domain_MoSe2",
    ]
    specs = [
        ParameterSpec(
            name=pid,
            symbol=by_id[pid]["symbol"],
            nominal=float(by_id[pid]["nominal_value"]),
            low=float(by_id[pid]["lower_bound"]),
            high=float(by_id[pid]["upper_bound"]),
            unit=by_id[pid]["si_units"],
            category=by_id[pid]["category"],
            description=by_id[pid]["description"],
            source=by_id[pid]["primary_source"],
        )
        for pid in oat_ids
    ]

    def eval_oat(pt: Dict[str, float]) -> Dict[str, float]:
        p = dict(params)
        p.update(pt)
        # If eta_deliv_full_envelope was moved away from nominal, use it; else use eta_deliv_cw_fitted
        if abs(pt["eta_deliv_full_envelope"] - params["eta_deliv_full_envelope"]) > 1e-12:
            eta_use = pt["eta_deliv_full_envelope"]
        else:
            eta_use = pt["eta_deliv_cw_fitted"]
        P_eff = p["P_nom"] * eta_use

        sg = build_pulsed_solver(p, "graphene", n_hole=24, n_rim=20, n_outer=44)
        sm = build_pulsed_solver(p, "mose2", n_hole=24, n_rim=20, n_outer=44)

        rg = sg.solve_single_pulse(P_eff, t_long, t_long, t_eval_heat=np.array([0.0, t_long]), method="spectral")
        rm = sm.solve_single_pulse(P_eff, t_long, t_long, t_eval_heat=np.array([0.0, t_short, t_long]), method="spectral")

        dT_c1 = float(rg["dT_hole_mean_K"][-1])
        dT_c2_m = float(rm["dT_hole_mean_K"][2])
        dT_c3_m = float(rm["dT_hole_mean_K"][1])
        dT_c2_c = float(rm["dT_center_K"][2])
        dT_c3_c = float(rm["dT_center_K"][1])
        dT_c3_cr = float(rm["dT_center_K"][1] - rm["dT_rim_K"][1])
        return {
            "T_mean_case1_K": T0 + dT_c1,
            "T_mean_case2_K": T0 + dT_c2_m,
            "T_mean_case3_K": T0 + dT_c3_m,
            "T_center_case3_K": T0 + dT_c3_c,
            "dT_center_to_rim_case3_K": dT_c3_cr,
            "R_mean_300us_10ms": dT_c3_m / dT_c2_m,
            "R_center_300us_10ms": dT_c3_c / dT_c2_c,
        }

    out_keys = [
        "T_mean_case1_K",
        "T_mean_case2_K",
        "T_mean_case3_K",
        "T_center_case3_K",
        "dT_center_to_rim_case3_K",
        "R_mean_300us_10ms",
        "R_center_300us_10ms",
    ]
    oat_rows = one_at_a_time_tornado(specs, eval_oat, out_keys)
    df_oat = pd.DataFrame(oat_rows)
    df_oat.to_csv(os.path.join(root, "results", "sensitivity_sweep.csv"), index=False)

    # Experiment design curves (pulse width sweep from 10 ns to 20 ms!)
    sm_nom = build_pulsed_solver(params, "mose2", n_hole=40, n_rim=32, n_outer=70)
    tp_grid = np.geomspace(1e-8, 20e-3, 70)
    eta_nom = params["eta_deliv_cw_fitted"]

    # Single linear PDE run up to 20 ms evaluated at all tp_grid points gives EXACT linear response!
    sol_unit = sm_nom.solve_single_pulse(
        P=eta_nom * 1.0,  # per 1 W nominal power
        t_pulse=20e-3,
        t_cool_end=20e-3,
        t_eval_heat=np.unique(np.concatenate([[0.0], tp_grid, [300e-6, 10e-3, 20e-3]])),
        method="spectral",
    )
    t_u = sol_unit["t_s"]
    dT_ctr_per_W = np.interp(tp_grid, t_u, sol_unit["dT_center_K"])
    dT_mean_per_W = np.interp(tp_grid, t_u, sol_unit["dT_hole_mean_K"])
    dT_rim_per_W = np.interp(tp_grid, t_u, sol_unit["dT_rim_K"])

    P_9p2 = 9.2e-3
    P_13p5 = 13.5e-3
    E_ref_300us = P_9p2 * 300e-6  # 2.76 uJ fixed energy reference (Arm B)
    P_fixed_E = E_ref_300us / tp_grid

    df_exp = pd.DataFrame(
        {
            "pulse_width_s": tp_grid,
            "pulse_width_us": tp_grid * 1e6,
            "T_center_fixed_9p2mW_K": T0 + P_9p2 * dT_ctr_per_W,
            "T_mean_fixed_9p2mW_K": T0 + P_9p2 * dT_mean_per_W,
            "T_rim_fixed_9p2mW_K": T0 + P_9p2 * dT_rim_per_W,
            "T_center_fixed_13p5mW_K": T0 + P_13p5 * dT_ctr_per_W,
            "R_center_rel_10ms": dT_ctr_per_W / float(np.interp(10e-3, t_u, sol_unit["dT_center_K"])),
            "R_mean_rel_10ms": dT_mean_per_W / float(np.interp(10e-3, t_u, sol_unit["dT_hole_mean_K"])),
            "P_fixed_energy_2p76uJ_mW": P_fixed_E * 1e3,
            "T_center_fixed_energy_2p76uJ_K": T0 + P_fixed_E * dT_ctr_per_W,
            "dT_center_to_rim_fixed_energy_K": P_fixed_E * (dT_ctr_per_W - dT_rim_per_W),
        }
    )
    df_exp.to_csv(os.path.join(root, "results", "experiment_design_sweep.csv"), index=False)

    return {"df_oat": df_oat, "df_exp": df_exp}


def compute_validation_report(
    root: str,
    params: Dict[str, float],
    pulsed_bundle: Dict[str, object],
) -> Dict[str, object]:
    """Execute spatial/temporal convergence, analytical PDE checks, and compile validation_report.json."""
    P_eff = params["P_nom"] * params["eta_deliv_cw_fitted"]

    # 1. Spatial mesh convergence on Case 3 (MoSe2 300 us)
    mesh_rows = []
    for mult in (1, 2, 4):
        s = build_pulsed_solver(params, "mose2", n_hole=16 * mult, n_rim=14 * mult, n_outer=28 * mult)
        sol = s.solve_single_pulse(P_eff, 300e-6, 300e-6, method="spectral")
        mesh_rows.append(
            {
                "refinement_factor": mult,
                "n_dof": int(s.n_f + s.n_s),
                "dT_center_K": float(sol["end_of_pulse"]["dT_center_K"]),
                "dT_hole_mean_K": float(sol["end_of_pulse"]["dT_hole_mean_K"]),
                "energy_rel_err": float(sol["energy_balance"]["relative_error"]),
            }
        )
    diff_c = abs(mesh_rows[1]["dT_center_K"] - mesh_rows[0]["dT_center_K"])
    diff_f = abs(mesh_rows[2]["dT_center_K"] - mesh_rows[1]["dT_center_K"])
    obs_order = math.log(diff_c / diff_f, 2.0) if diff_f > 0 else float("inf")

    # 2. Temporal tolerance convergence
    s_t = build_pulsed_solver(params, "mose2", n_hole=32, n_rim=28, n_outer=56)
    tol_rows = []
    for rtol, atol in ((1e-4, 1e-6), (1e-6, 1e-8), (1e-9, 1e-11)):
        sol = s_t.solve_single_pulse(P_eff, 300e-6, 300e-6, rtol=rtol, atol=atol)
        tol_rows.append(
            {
                "rtol": rtol,
                "atol": atol,
                "dT_center_K": float(sol["end_of_pulse"]["dT_center_K"]),
                "energy_rel_err": float(sol["energy_balance"]["relative_error"]),
            }
        )

    # 3. Short-time adiabatic energy balance dT/dt|_{0+} = P_abs_hole / C_hole
    s_ad = build_pulsed_solver(params, "mose2", n_hole=48, n_rim=40, n_outer=90)
    dt_tiny = 1e-11  # 10 ps << tau_hole (43 ns)
    sol_ad = s_ad.solve_single_pulse(P_eff, dt_tiny, dt_tiny, t_eval_heat=np.array([0.0, dt_tiny]), method="spectral")
    dT_mean_tiny = float(sol_ad["dT_hole_mean_K"][-1])
    slope_num = dT_mean_tiny / dt_tiny
    C_hole = (params["C_areal_MoSe2_1L"] + params["C_areal_aWSex"]) * math.pi * (params["r_hole"] ** 2)
    slope_exact = float(sol_ad["P_abs_hole_W"]) / C_hole
    short_time_rel_err = abs(slope_num - slope_exact) / slope_exact

    # 4. Coherent TMM optical check at 785 nm, 40 deg tilt (verifying absentee-layer SiNx resonance!)
    # Match optical constants giving 2.3% Gr, 6.0% MoSe2, 5.0% a-WSex at normal incidence
    sinx_bare = transfer_matrix_optics(
        [OpticalLayer("SiNx", 200e-9, 2.0 + 6.4e-5j)], wavelength_m=785e-9, angle_deg=40.0
    )

    summ = pulsed_bundle["summary"]
    report = {
        "zero_power_check": summ["zero_power"],
        "short_time_energy_balance_check": {
            "dt_s": dt_tiny,
            "numerical_dT_dt_hole_mean_K_per_s": slope_num,
            "analytical_P_abs_hole_over_C_hole_K_per_s": slope_exact,
            "relative_error": short_time_rel_err,
            "passed": short_time_rel_err < 5e-3,
        },
        "global_pde_energy_conservation": {
            "case1_graphene_10ms_rel_err": summ["case1_graphene_10ms"]["energy_balance"]["relative_error"],
            "case2_mose2_10ms_rel_err": summ["case2_mose2_10ms"]["energy_balance"]["relative_error"],
            "case3_mose2_300us_rel_err": summ["case3_mose2_300us"]["energy_balance"]["relative_error"],
            "2d_elliptical_case3_rel_err": summ["stretch_goal_center_to_edge_300us"]["2d_elliptical_homogenized_300us"]["energy_balance_rel_err"],
            "2d_explicit_hole_array_rel_err": summ["stretch_goal_center_to_edge_300us"]["2d_elliptical_explicit_hole_array_300us"]["energy_balance_rel_err"],
            "all_passed_under_1e_4": all(
                x < 1e-4
                for x in (
                    summ["case1_graphene_10ms"]["energy_balance"]["relative_error"],
                    summ["case2_mose2_10ms"]["energy_balance"]["relative_error"],
                    summ["case3_mose2_300us"]["energy_balance"]["relative_error"],
                    summ["stretch_goal_center_to_edge_300us"]["2d_elliptical_homogenized_300us"]["energy_balance_rel_err"],
                    summ["stretch_goal_center_to_edge_300us"]["2d_elliptical_explicit_hole_array_300us"]["energy_balance_rel_err"],
                )
            ),
        },
        "spatial_mesh_convergence": {
            "levels": mesh_rows,
            "observed_convergence_order": obs_order,
            "fine_rel_diff": diff_f / mesh_rows[2]["dT_center_K"],
            "passed": (diff_f / mesh_rows[2]["dT_center_K"]) < 1e-3,
        },
        "temporal_tolerance_convergence": {
            "levels": tol_rows,
            "loose_vs_tight_rel_diff": abs(tol_rows[0]["dT_center_K"] - tol_rows[2]["dT_center_K"])
            / tol_rows[2]["dT_center_K"],
            "passed": abs(tol_rows[0]["dT_center_K"] - tol_rows[2]["dT_center_K"]) / tol_rows[2]["dT_center_K"] < 1e-3,
        },
        "2d_vs_1d_radial_symmetry_verification": {
            "center_dT_rel_diff_pct": summ["stretch_goal_center_to_edge_300us"]["2d_elliptical_homogenized_300us"]["radial_symmetry_error_pct_center_dT"],
            "R_mean_rel_diff_pct": summ["stretch_goal_center_to_edge_300us"]["2d_elliptical_homogenized_300us"]["radial_symmetry_error_pct_R_mean"],
            "rim_anisotropy_K": summ["stretch_goal_center_to_edge_300us"]["2d_elliptical_homogenized_300us"]["rim_anisotropy_major_minus_minor_K"],
        },
        "optical_tmm_bare_sinx_40deg": sinx_bare,
    }
    with open(os.path.join(root, "results", "validation_report.json"), "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    return report


# ---------------------------------------------------------------------------
# Publication-Quality Figure Generators (PDF + 300 dpi PNG)
# ---------------------------------------------------------------------------


def make_fig1_heating_cooling(
    root: str,
    pulsed: Dict[str, object],
) -> Tuple[str, str]:
    """Fig 1: Heating & cooling trajectories, multi-scale log-time zoom, and physical envelopes."""
    apply_publication_style()
    fig = plt.figure(figsize=(12.2, 4.25))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.15, 1.0], wspace=0.30)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])

    c1, c2, c3 = pulsed["sol_c1"], pulsed["sol_c2"], pulsed["sol_c3"]
    c1_lo, c1_hi = pulsed["sol_c1_lo"], pulsed["sol_c1_hi"]
    c2_lo, c2_hi = pulsed["sol_c2_lo"], pulsed["sol_c2_hi"]
    c3_lo, c3_hi = pulsed["sol_c3_lo"], pulsed["sol_c3_hi"]
    summ = pulsed["summary"]

    # Panel a: Linear time heating & cooling (0 -> 20 ms)
    t_lim = 20.0
    for sol, slo, shi, col, lbl in [
        (c2, c2_lo, c2_hi, PALETTE["mose2_10ms"], "Case 2: MoSe$_2$, 10 ms"),
        (c3, c3_lo, c3_hi, PALETTE["mose2_300us"], "Case 3: MoSe$_2$, 300 $\\mu$s"),
        (c1, c1_lo, c1_hi, PALETTE["graphene"], "Case 1: Graphene, 10 ms"),
    ]:
        t_ms = sol["t_s"] * 1e3
        m = t_ms <= t_lim
        ax1.fill_between(
            t_ms[m],
            np.minimum.reduce([slo["T_hole_mean_K"][m], sol["T_hole_mean_K"][m], shi["T_hole_mean_K"][m]]),
            np.maximum.reduce([slo["T_hole_mean_K"][m], sol["T_hole_mean_K"][m], shi["T_hole_mean_K"][m]]),
            color=col,
            alpha=0.14,
            linewidth=0,
        )
        ax1.plot(t_ms[m], sol["T_center_K"][m], color=col, lw=1.9, label=lbl)
        ax1.plot(t_ms[m], sol["T_hole_mean_K"][m], color=col, lw=1.2, ls="--", alpha=0.85)

    ax1.axhline(298.0, color="#666666", lw=1.0, ls=":", label="Zero-power (298 K)")
    ax1.axhline(433.0, color="#8C6D1F", lw=0.9, ls="-.", alpha=0.75)
    ax1.text(19.6, 441, "Regime I (433 K)", fontsize=7.3, color="#7A5C12", ha="right", va="bottom")
    ax1.axhline(573.0, color="#7A2E3A", lw=0.9, ls="-.", alpha=0.75)
    ax1.text(19.6, 581, "Regime II (573 K)", fontsize=7.3, color="#7A2E3A", ha="right", va="bottom")

    ax1.set_xlim(0.0, t_lim)
    ax1.set_ylim(275, 960)
    ax1.set_xlabel("Elapsed time from laser turn-on (ms)")
    ax1.set_ylabel("Temperature (K)")
    ax1.set_title("Heating & Cooling (9.2 mW)")
    ax1.grid(True)
    ax1.legend(loc="upper right", fontsize=7.3, handlelength=1.6, borderpad=0.35)
    ax1.text(
        0.03, 0.96, "Solid: hole center\nDashed: hole mean\nBand: CW-cal. range",
        transform=ax1.transAxes, fontsize=7.0, va="top", color="#333333",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.92),
    )
    add_panel_label(ax1, "a", x=-0.14, y=1.04)

    # Panel b: Log-time heating transient (10 ns -> 10 ms) showing two-stage hole + SiNx kinetics
    t2 = c2["t_s"]
    m2 = (t2 >= 1e-8) & (t2 <= 10e-3)
    t1 = c1["t_s"]
    m1 = (t1 >= 1e-8) & (t1 <= 10e-3)
    ax2.semilogx(t2[m2] * 1e6, c2["T_center_K"][m2], color=PALETTE["mose2_10ms"], lw=2.0, label="MoSe$_2$ center")
    ax2.semilogx(t2[m2] * 1e6, c2["T_hole_mean_K"][m2], color=PALETTE["mose2_10ms"], lw=1.4, ls="--", label="MoSe$_2$ hole mean")
    ax2.semilogx(t2[m2] * 1e6, c2["T_support_rim_K"][m2], color=PALETTE["support"], lw=1.5, ls="-.", label="SiN$_x$ rim support")
    ax2.semilogx(t1[m1] * 1e6, c1["T_center_K"][m1], color=PALETTE["graphene"], lw=1.8, label="Graphene center")

    ax2.axvline(300.0, color=PALETTE["mose2_300us"], lw=1.2, ls=":")
    ax2.axvline(10000.0, color=PALETTE["mose2_10ms"], lw=1.2, ls=":")
    ax2.text(250, 642, "300 $\\mu$s", fontsize=7.6, color=PALETTE["mose2_300us"], ha="right", fontweight="bold")
    ax2.text(8500, 642, "10 ms", fontsize=7.6, color=PALETTE["mose2_10ms"], ha="right", fontweight="bold")

    ax2.annotate(
        "Hole saturates\n($\\tau_{\\mathrm{hole}}\\approx 43$ ns)",
        xy=(0.08, 455), xytext=(0.18, 535),
        fontsize=7.2, color="#222222",
        arrowprops=dict(arrowstyle="->", color="#444444", lw=0.8),
    )
    ax2.annotate(
        "SiN$_x$ log spreading\n($\\tau_{\\mathrm{win}}\\approx 3.4$ ms)",
        xy=(1500, 425), xytext=(220, 312),
        fontsize=7.1, color=PALETTE["support"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85),
        arrowprops=dict(arrowstyle="->", color=PALETTE["support"], lw=0.85),
    )

    ax2.set_xlim(1e-2, 1.3e4)
    ax2.set_ylim(285, 670)
    ax2.set_xlabel("Pulse-on elapsed time ($\\mu$s, log scale)")
    ax2.set_ylabel("Nominal temperature (K)")
    ax2.set_title("Multi-Scale Transient Separation")
    ax2.grid(True, which="major")
    ax2.legend(loc="upper left", fontsize=7.2, borderpad=0.35)
    add_panel_label(ax2, "b", x=-0.14, y=1.04)

    # Panel c: End-of-pulse temperature envelopes (CW-consistent vs unfitted eta=1)
    cases_meta = [
        ("Case 1\nGr (10 ms)", summ["case1_graphene_10ms"], PALETTE["graphene"]),
        ("Case 2\nMoSe$_2$\n(10 ms)", summ["case2_mose2_10ms"], PALETTE["mose2_10ms"]),
        ("Case 3\nMoSe$_2$\n(300 $\\mu$s)", summ["case3_mose2_300us"], PALETTE["mose2_300us"]),
    ]
    xs = np.arange(len(cases_meta))
    for i, (lbl, m, col) in enumerate(cases_meta):
        lo_m, hi_m = m["end_of_pulse_cw_consistent_envelope_K"]["T_hole_mean_range_K"]
        lo_c, hi_c = m["end_of_pulse_cw_consistent_envelope_K"]["T_center_range_K"]
        nom_m = m["end_of_pulse_nominal_K"]["T_hole_mean_K"]
        nom_c = m["end_of_pulse_nominal_K"]["T_center_K"]
        unf_m = m["end_of_pulse_unfitted_eta1_reference_K"]["T_hole_mean_K"]

        ax3.plot([i - 0.14, i - 0.14], [lo_m, hi_m], color=col, lw=5.5, alpha=0.38, solid_capstyle="round")
        ax3.scatter([i - 0.14], [nom_m], color=col, s=36, zorder=5, marker="o",
                    label="Hole mean (CW-cal)" if i == 1 else None)
        ax3.plot([i + 0.14, i + 0.14], [lo_c, hi_c], color=col, lw=2.2, alpha=0.85, solid_capstyle="round")
        ax3.scatter([i + 0.14], [nom_c], color="white", edgecolor=col, lw=1.6, s=38, zorder=6, marker="s",
                    label="Hole center (CW-cal)" if i == 1 else None)
        ax3.scatter([i - 0.14], [unf_m], color=col, marker="^", s=36, zorder=6, alpha=0.88,
                    label="Unfitted $\\eta=1$ mean" if i == 1 else None)

    R_m = summ["pulse_width_comparison_mose2_300us_vs_10ms"]["R_hole_mean_nominal"]
    R_lo, R_hi = summ["pulse_width_comparison_mose2_300us_vs_10ms"]["R_hole_mean_physical_envelope"]
    ax3.text(
        0.96, 0.96,
        f"Paired ratio\n$R_{{\\mathrm{{mean}}}}={R_m:.2f}$\n$[{R_lo:.2f}, {R_hi:.2f}]$",
        transform=ax3.transAxes, ha="right", va="top", fontsize=7.1, fontweight="bold", color="#1B365D",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EEF4FA", ec="#1B365D", lw=0.8),
    )
    ax3.axhline(298.0, color="#666666", lw=0.9, ls=":")
    ax3.set_xticks(xs)
    ax3.set_xticklabels([c[0] for c in cases_meta], fontsize=7.7)
    ax3.set_xlim(-0.55, 2.55)
    ax3.set_ylim(260, 1580)
    ax3.set_ylabel("End-of-pulse temperature (K)")
    ax3.set_title("End-of-Pulse Envelopes")
    ax3.grid(True, axis="y")
    ax3.legend(loc="upper left", fontsize=6.7, borderpad=0.28, handletextpad=0.4)
    add_panel_label(ax3, "c", x=-0.18, y=1.04)

    paths = save_figure(fig, os.path.join(root, "figures", "model"), "fig1_heating_cooling_cases")
    plt.close(fig)
    return paths


def make_fig2_regime_map(
    root: str,
    reg_bundle: Dict[str, object],
    pulsed: Dict[str, object],
) -> Tuple[str, str]:
    """Fig 2: 2D pulse-width vs thermal-timescale regime map + exact R(tau) thresholds."""
    apply_publication_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.4), gridspec_kw={"wspace": 0.28})

    tp = np.geomspace(1e-8, 1e-1, 200)
    tau = np.geomspace(1e-9, 1e-1, 200)
    TP, TAU = np.meshgrid(tp, tau)
    EQ = -np.expm1(-TP / TAU)

    pcm = ax1.pcolormesh(
        TP * 1e6, TAU * 1e6, EQ, shading="auto", cmap="YlGnBu", vmin=0.0, vmax=1.0
    )
    cbar = fig.colorbar(pcm, ax=ax1, pad=0.02, fraction=0.048)
    cbar.set_label("Equilibration fraction $\\Delta T(t_p)/\\Delta T_{\\mathrm{ss}} = 1 - e^{-t_p/\\tau}$", fontsize=8.3)

    cs = ax1.contour(
        TP * 1e6, TAU * 1e6, EQ, levels=[0.1, 0.5, 0.9, 0.99],
        colors=["#333333", "white", "#111111", "#111111"],
        linewidths=1.0, linestyles=["--", "-", "--", ":"],
    )
    ax1.clabel(
        cs, fmt={0.1: "10%", 0.5: "50%", 0.9: "90%", 0.99: "99%"},
        fontsize=7.3, inline=True,
        manual=[(1.5, 14.0), (15.0, 22.0), (120.0, 52.0), (1100.0, 240.0)],
    )

    ax1.axvline(300.0, color=PALETTE["mose2_300us"], lw=1.8, ls="-")
    ax1.axvline(10000.0, color=PALETTE["mose2_10ms"], lw=1.8, ls="-")
    ax1.text(
        215, 3.0e4, "300 $\\mu$s", color=PALETTE["mose2_300us"], fontsize=7.6, fontweight="bold",
        ha="right", va="center", rotation=90,
        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=PALETTE["mose2_300us"], alpha=0.92, lw=0.7),
    )
    ax1.text(
        7200, 3.0e4, "10 ms", color=PALETTE["mose2_10ms"], fontsize=7.6, fontweight="bold",
        ha="right", va="center", rotation=90,
        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=PALETTE["mose2_10ms"], alpha=0.92, lw=0.7),
    )

    mode_bands = [
        (0.0009, 0.0048, 0.00186, "Graphene hole (1.9 ns)", "#00B4D8"),
        (0.024, 0.115, 0.0431, "MoSe$_2$ hole (43 ns)", "#FF9F1C"),
        (0.4, 1.8, 0.757, "SiN$_x$ spot (0.76 $\\mu$s)", "#E76F51"),
        (800.0, 9500.0, 3403.0, "SiN$_x$ window (3.4 ms)", "#9B5DE5"),
    ]
    for lo_u, hi_u, nom_u, lbl, col in mode_bands:
        ax1.axhspan(lo_u, hi_u, color=col, alpha=0.22, lw=0)
        ax1.axhline(nom_u, color=col, lw=1.4, ls="-")
        ax1.text(
            0.018, nom_u * 1.30, lbl, fontsize=7.2, fontweight="bold", color="#111111",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=col, alpha=0.90, lw=0.7),
        )

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(1e-2, 1e5)
    ax1.set_ylim(1e-3, 1e5)
    ax1.set_xlabel("Laser pulse width $t_p$ ($\\mu$s)")
    ax1.set_ylabel("Thermal relaxation timescale $\\tau$ ($\\mu$s)")
    ax1.set_title("Pulse-Width vs. Thermal-Timescale Regime Map")
    add_panel_label(ax1, "a", x=-0.14, y=1.04)

    # Panel b: R(tau) slice at 300 us / 10 ms + cleanly staggered right-hand threshold labels
    df_reg = reg_bundle["df_reg"]
    ax2.semilogx(df_reg["tau_us"], df_reg["R_300us_over_10ms"], color=PALETTE["navy"], lw=2.2, label="Peak ratio $R(\\tau) = \\Delta T(300\\,\\mu\\mathrm{s})/\\Delta T(10\\,\\mathrm{ms})$")
    ax2.semilogx(df_reg["tau_us"], df_reg["pulse_on_dose_ratio"], color=PALETTE["slate"], lw=1.5, ls="--", label="Pulse-on thermal dose $I_{\\mathrm{on}}(300\\,\\mu\\mathrm{s})/I_{\\mathrm{on}}(10\\,\\mathrm{ms})$")
    ax2.axhline(0.03, color="#888888", lw=1.0, ls=":", label="Energy ratio $t_1/t_2 = 0.030$ (33.3$\\times$ drop)")

    ax2.axvspan(0.024, 0.115, color="#FF9F1C", alpha=0.20, label="Suspended MoSe$_2$ hole ($24$–$115$ ns)")
    ax2.axvspan(800.0, 9500.0, color="#9B5DE5", alpha=0.18, label="Porous SiN$_x$ window ($0.8$–$9.5$ ms)")

    thresh_by_pct = {int(round(r["reduction_fraction"] * 100)): r for r in reg_bundle["thresholds"]}
    thresh_layout = [
        (5, 550.0, 0.99),
        (10, 850.0, 0.89),
        (25, 1100.0, 0.74),
        (50, 1600.0, 0.51),
    ]
    for pct, tx, ty in thresh_layout:
        r = thresh_by_pct[pct]
        ax2.scatter([r["tau_us"]], [r["target_R"]], color=PALETTE["vermilion"], s=36, zorder=6)
        ax2.annotate(
            f"$-{pct}\\%$: {r['tau_us']:.0f} $\\mu$s",
            xy=(r["tau_us"], r["target_R"]),
            xytext=(tx, ty),
            fontsize=7.3, color="#8F1D2C", fontweight="bold", va="center",
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82),
            arrowprops=dict(arrowstyle="->", color="#8F1D2C", lw=0.8),
        )

    R_m = pulsed["summary"]["pulse_width_comparison_mose2_300us_vs_10ms"]["R_hole_mean_nominal"]
    R_lo, R_hi = pulsed["summary"]["pulse_width_comparison_mose2_300us_vs_10ms"]["R_hole_mean_physical_envelope"]
    ax2.axhspan(R_lo, R_hi, color=PALETTE["teal"], alpha=0.15)
    ax2.axhline(R_m, color=PALETTE["teal"], lw=1.6, ls="-.")
    ax2.text(
        0.0085, 0.695,
        f"Coupled 2-field PDE:\n$R_{{\\mathrm{{mean}}}} = {R_m:.3f}$ ([{R_lo:.2f}, {R_hi:.2f}])",
        fontsize=7.3, fontweight="bold", color=PALETTE["teal"], va="center",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=PALETTE["teal"], alpha=0.93, lw=0.8),
    )

    ax2.set_xlim(5e-3, 1e5)
    ax2.set_ylim(-0.02, 1.07)
    ax2.set_xlabel("Single-mode thermal relaxation time $\\tau$ ($\\mu$s)")
    ax2.set_ylabel("Ratio (300 $\\mu$s relative to 10 ms)")
    ax2.set_title("Peak Ratio $R(\\tau)$ vs. Thermal Dose Ratio")
    ax2.grid(True, which="major")
    ax2.legend(loc="lower left", fontsize=6.9, borderpad=0.35, framealpha=0.94)
    add_panel_label(ax2, "b", x=-0.13, y=1.04)

    paths = save_figure(fig, os.path.join(root, "figures", "model"), "fig2_regime_map")
    plt.close(fig)
    return paths


def make_fig3_spatial_and_cw(
    root: str,
    params: Dict[str, float],
    pulsed: Dict[str, object],
    cw_summary: Dict[str, object],
) -> Tuple[str, str]:
    """Fig 3: 2D elliptical temperature map, radial profiles, CW 77 K EELS, and CW non-uniqueness."""
    apply_publication_style()
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(11.4, 8.3), gridspec_kw={"wspace": 0.40, "hspace": 0.34})

    # Panel a: 2D elliptical Gaussian temperature field T(x, y) at t = 300 us (Case 3 MoSe2)
    s2d = pulsed["s2d_hom"]
    T_quad = pulsed["sol2d_c3"]["end_of_pulse"]["T_film_2d_K"]
    x_um = s2d.xc * 1e6
    y_um = s2d.yc * 1e6
    # Mirror quadrant across x=0 and y=0 to display full [-4.5, 4.5] um region
    mask_x = x_um <= 4.6
    mask_y = y_um <= 4.6
    xq = x_um[mask_x]
    yq = y_um[mask_y]
    Tq = T_quad[np.ix_(mask_x, mask_y)]

    x_full = np.concatenate([-xq[::-1], xq])
    y_full = np.concatenate([-yq[::-1], yq])
    T_top = np.concatenate([Tq[::-1, :], Tq], axis=0)
    T_full = np.concatenate([T_top[:, ::-1], T_top], axis=1)

    X_f, Y_f = np.meshgrid(x_full, y_full, indexing="ij")
    cf = ax1.contourf(X_f, Y_f, T_full, levels=28, cmap="inferno")
    cbar = fig.colorbar(cf, ax=ax1, pad=0.02, fraction=0.048)
    cbar.set_label("Film temperature $T(x, y)$ at 300 $\\mu$s (K)", fontsize=8.3)

    # Overlay suspended hole circle (r = 1.25 um) and 1/e^2 beam ellipse (w_x = 5.2, w_y = 3.7 um)
    hole_circ = Circle((0, 0), 1.25, fill=False, edgecolor="#00E5FF", lw=1.7, ls="--", label="Suspended hole ($r = 1.25\\,\\mu$m)")
    beam_ell = Ellipse((0, 0), width=2 * 5.2, height=2 * 3.7, fill=False, edgecolor="white", lw=1.2, ls=":", label="Beam $1/e^2$ ($5.2 \\times 3.7\\,\\mu$m)")
    ax1.add_patch(hole_circ)
    ax1.add_patch(beam_ell)

    e2d = pulsed["sol2d_c3"]["end_of_pulse"]
    ax1.text(
        -4.1, -4.1,
        f"$T(0,0) = {298 + e2d['dT_center_K']:.0f}$ K\n"
        f"$\\Delta T_{{\\mathrm{{ctr-rim}}}} = {e2d['center_minus_rim_mean_K']:.0f}$ K\n"
        f"Rim aniso.: {e2d['rim_anisotropy_K']:.1f} K",
        fontsize=7.6, color="white", fontweight="bold", va="bottom",
        bbox=dict(boxstyle="round,pad=0.25", fc="#111111", ec="white", alpha=0.68, lw=0.7),
    )
    ax1.set_xlim(-4.3, 4.3)
    ax1.set_ylim(-4.3, 4.3)
    ax1.set_aspect("equal")
    ax1.set_xlabel("$x$ along tilted major axis ($\\mu$m)")
    ax1.set_ylabel("$y$ along minor axis ($\\mu$m)")
    ax1.set_title("2D Elliptical PDE: MoSe$_2$ at $t = 300\\,\\mu$s")
    ax1.legend(loc="upper right", fontsize=7.2, framealpha=0.85)
    add_panel_label(ax1, "a", x=-0.14, y=1.04)

    # Panel b: Radial profiles T(r) from hole center out to 250 um Si sink (log-r scale!)
    c1e = pulsed["sol_c1"]["end_of_pulse"]
    c2e = pulsed["sol_c2"]["end_of_pulse"]
    c3e = pulsed["sol_c3"]["end_of_pulse"]
    r_um = c2e["r_m"] * 1e6
    rs_um = c2e["r_support_m"] * 1e6

    ax2.semilogx(r_um, c2e["Tf_K"], color=PALETTE["mose2_10ms"], lw=2.0, label="Case 2: MoSe$_2$, 10 ms (1D PDE)")
    ax2.semilogx(r_um, c3e["Tf_K"], color=PALETTE["mose2_300us"], lw=2.0, label="Case 3: MoSe$_2$, 300 $\\mu$s (1D PDE)")
    ax2.semilogx(r_um, c1e["Tf_K"], color=PALETTE["graphene"], lw=1.9, label="Case 1: Graphene, 10 ms (1D PDE)")
    ax2.semilogx(rs_um, c3e["Ts_K"], color=PALETTE["support"], lw=1.2, ls=":", label="SiN$_x$ support (300 $\\mu$s)")

    # Overlay 2D major & minor axis slices at 300 us (proving < 1% radial symmetry accuracy!)
    ax2.scatter(s2d.xc[::3] * 1e6, T_quad[::3, 0], color=PALETTE["mose2_300us"], s=14, marker="o", alpha=0.75, label="2D PDE major axis (300 $\\mu$s)")
    ax2.scatter(s2d.yc[::3] * 1e6, T_quad[0, ::3], color="#E07A5F", s=14, marker="x", alpha=0.85, label="2D PDE minor axis (300 $\\mu$s)")

    ax2.axvline(1.25, color="#333333", lw=1.1, ls="--")
    ax2.text(1.12, 625, "Hole rim\n1.25 $\\mu$m", fontsize=7.3, ha="right", color="#222222")
    ax2.axvline(61.7, color=PALETTE["mose2_300us"], lw=1.0, ls=":")
    ax2.annotate(
        "$L_{\\mathrm{diff}}(300\\,\\mu\\mathrm{s}) = 62\\,\\mu\\mathrm{m}$",
        xy=(61.7, 365), xytext=(17.0, 448),
        fontsize=7.1, ha="center", color=PALETTE["mose2_300us"], fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=PALETTE["mose2_300us"], alpha=0.92, lw=0.7),
        arrowprops=dict(arrowstyle="->", color=PALETTE["mose2_300us"], lw=0.85),
    )

    ax2.set_xlim(0.03, 270)
    ax2.set_ylim(290, 650)
    ax2.set_xlabel("Radial distance $r$ from hole center ($\\mu$m, log scale)")
    ax2.set_ylabel("End-of-pulse temperature (K)")
    ax2.set_title("Spatial Profiles & 2D Radial-Symmetry Verification")
    ax2.grid(True, which="major")
    ax2.legend(loc="upper right", fontsize=6.7, borderpad=0.3)
    add_panel_label(ax2, "b", x=-0.14, y=1.04)

    # Panel c: CW 77 K bare MoSe2 EELS reference check (explicitly labeling fitted eta_deliv!)
    pts = pd.DataFrame(cw_summary["data_points"])
    P_line = np.linspace(0.0, 29.0, 100)
    s_unfit = cw_summary["pde_comparison"]["unfitted_eta1_hole_mean_slope_K_per_mW"]
    s_cal_m = cw_summary["pde_comparison"]["pde_cw_calibrated_hole_mean_slope_K_per_mW"]
    s_cal_c = cw_summary["pde_comparison"]["pde_cw_calibrated_hole_center_slope_K_per_mW"]
    eta_cal = cw_summary["pde_comparison"]["eta_deliv_theory_table"]

    ax3.plot(P_line, s_unfit * P_line, color="#999999", lw=1.6, ls="--", label=f"Unfitted PDE ($\\eta_{{\\mathrm{{deliv}}}}=1.0$): {s_unfit:.1f} K/mW")
    ax3.plot(P_line, 17.0 * P_line, color=PALETTE["cw_ref"], lw=1.6, ls=":", label="Published slope (Note S1): 17.0 K/mW")
    ax3.plot(P_line, s_cal_m * P_line, color=PALETTE["navy"], lw=2.1, label=f"CW-calibrated PDE mean ($\\eta={eta_cal:.3f}$): {s_cal_m:.1f} K/mW")
    ax3.plot(P_line, s_cal_c * P_line, color=PALETTE["teal"], lw=1.3, ls="-.", label=f"CW-calibrated PDE center: {s_cal_c:.1f} K/mW")
    ax3.scatter(
        pts["reported_laser_power_mW"], pts["dT_exp_vibronic_K"],
        color=PALETTE["vermilion"], edgecolor="white", lw=0.8, s=52, zorder=6,
        label=f"Fig. S10 EELS (Tongay OLS: {cw_summary['vibronic_inversion']['dT_dP_ols_K_per_mW']:.1f} K/mW)",
    )
    ax3.text(
        0.96, 0.06,
        "Calibration Anchor (NOT validation):\n$\\eta_{\\mathrm{deliv}}$ fitted solely to 17 K/mW\nCW bare-MoSe$_2$ (77 K mount)",
        transform=ax3.transAxes, fontsize=7.2, color="#222222", ha="right", va="bottom",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFF8E7", ec="#D9A02B", lw=0.8),
    )
    ax3.set_xlim(-0.5, 29.0)
    ax3.set_ylim(-15, 720)
    ax3.set_xlabel("Reported CW laser power (mW)")
    ax3.set_ylabel("Steady-state $\\Delta T$ above 77 K mount (K)")
    ax3.set_title("CW 77 K Bare MoSe$_2$ EELS Calibration Audit")
    ax3.grid(True)
    ax3.legend(loc="upper left", fontsize=6.9, borderpad=0.32)
    add_panel_label(ax3, "c", x=-0.14, y=1.04)

    # Panel d: CW Non-Uniqueness (identical CW steady state -> wildly different 300 us transients!)
    t_nu = np.geomspace(1e-6, 20e-3, 300)
    models_plot = [
        ("Model A: Fast 1-mode ($\\tau=2\\,\\mu$s, $R=1.00$)", (1.0,), (2e-6,), "#2E8B57", ":"),
        ("Model B2: 2-node ($f_f=0.75,\\,\\tau_s=1$ ms, $R=0.81$)", (0.7492, 0.2508), (2.249e-6, 1.0e-3), PALETTE["amber"], "--"),
        ("Model B1: 2-node ($f_f=0.50,\\,\\tau_s=2$ ms, $R=0.57$)", (0.4990, 0.5010), (1.998e-6, 2.002e-3), PALETTE["purple"], "-."),
        ("Model C: Slow 1-mode ($\\tau=2$ ms, $R=0.14$)", (1.0,), (2.0e-3,), PALETTE["vermilion"], "-"),
    ]
    for lbl, rm, tm, col, ls in models_plot:
        mm = MultiModeModel(R_modes=rm, tau_modes=tm)
        y_norm = mm.temperature_rise_single_pulse(t_nu, P=1.0, t_pulse=20e-3)
        ax4.semilogx(t_nu * 1e3, y_norm, color=col, lw=1.8, ls=ls, label=lbl)

    s_m2 = build_pulsed_solver(params, "mose2", n_hole=40, n_rim=32, n_outer=70)
    ss_m2 = s_m2.solve_steady_state(P=1.0)
    sol_m2_step = s_m2.solve_single_pulse(P=1.0, t_pulse=20e-3, t_cool_end=20e-3, t_eval_heat=np.concatenate([[0.0], t_nu]), method="spectral")
    y_pde_norm = sol_m2_step["dT_hole_mean_K"][1:] / float(ss_m2["dT_hole_mean_K"])
    R_pde_val = pulsed["summary"]["pulse_width_comparison_mose2_300us_vs_10ms"]["R_hole_mean_nominal"]
    ax4.semilogx(t_nu * 1e3, y_pde_norm, color=PALETTE["navy"], lw=2.4, label=f"Physical 2-field PDE (MoSe$_2$, $R={R_pde_val:.2f}$)")

    ax4.axvline(0.3, color=PALETTE["mose2_300us"], lw=1.2, ls=":")
    ax4.axvline(10.0, color=PALETTE["mose2_10ms"], lw=1.2, ls=":")
    ax4.text(0.25, 0.34, "300 $\\mu$s", fontsize=7.5, color=PALETTE["mose2_300us"], ha="right", fontweight="bold")
    ax4.text(8.5, 0.65, "10 ms", fontsize=7.5, color=PALETTE["mose2_10ms"], ha="right", fontweight="bold")
    ax4.axhline(1.0, color="#666666", lw=0.8, ls=":")

    ax4.set_xlim(1e-3, 20.0)
    ax4.set_ylim(0.0, 1.08)
    ax4.set_xlabel("Pulse-on elapsed time (ms, log scale)")
    ax4.set_ylabel("Normalized rise $\\Delta T(t) / \\Delta T_{\\mathrm{CW}}$")
    ax4.set_title("CW Non-Uniqueness: Identical CW, Distinct Transients")
    ax4.grid(True, which="major")
    ax4.legend(loc="lower right", fontsize=6.7, borderpad=0.3)
    add_panel_label(ax4, "d", x=-0.16, y=1.04)

    paths = save_figure(fig, os.path.join(root, "figures", "model"), "fig3_spatial_and_cw_nonuniqueness")
    plt.close(fig)
    return paths


def make_fig4_sensitivity_and_design(
    root: str,
    sens_bundle: Dict[str, object],
    pulsed: Dict[str, object],
) -> Tuple[str, str]:
    """Fig 4: Category-tagged OAT tornado sensitivity plots + follow-up experiment design."""
    apply_publication_style()
    fig = plt.figure(figsize=(11.0, 7.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], wspace=0.38, hspace=0.36)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[1, :])

    df_oat = sens_bundle["df_oat"]
    cat_colors = {
        "fitted": "#D1495B",
        "assumed_sensitivity_range": "#EDAE49",
        "literature_estimate": "#00798C",
        "measured": "#1B365D",
    }
    pretty_names = {
        "eta_deliv_full_envelope": "$\\eta_{\\mathrm{deliv}}$ (full env. to 1.0)",
        "eta_deliv_cw_fitted": "$\\eta_{\\mathrm{deliv}}$ (CW-fitted)",
        "kappa_SiNx_300K": "$\\kappa_{\\mathrm{SiNx}}$ (300 K)",
        "kappa_MoSe2_1L_coated": "$\\kappa_{\\mathrm{MoSe2}}$ (coated)",
        "alpha_stack_MoSe2_WSex": "$\\alpha_{\\mathrm{MoSe2+WSex}}$",
        "alpha_stack_Gr_WSex": "$\\alpha_{\\mathrm{Gr+WSex}}$",
        "R_sink": "Window sink $R_{\\mathrm{sink}}$",
        "rho_cp_SiNx_300K": "$(\\rho c_p)_{\\mathrm{SiNx}}$",
        "g_Kapitza": "Kapitza $g_K$",
        "w_major": "Beam $w_y$ (major)",
        "w_minor": "Beam $w_x$ (minor)",
        "r_hole": "Hole radius $r_{\\mathrm{hole}}$",
        "kappa_graphene_1L_susp": "$\\kappa_{\\mathrm{Gr,susp}}$",
        "kappa_graphene_1L_sup": "$\\kappa_{\\mathrm{Gr,sup}}$",
        "C_areal_aWSex": "$C''_{\\mathrm{WSex}}$",
        "C_areal_MoSe2_1L": "$C''_{\\mathrm{MoSe2}}$",
        "R_domain_MoSe2": "MoSe$_2$ flake $R$",
    }

    def _draw_tornado(ax, col_key: str, title: str, xlabel: str, top_n: int = 8):
        sub = df_oat.sort_values(f"{col_key}_span", ascending=False).head(top_n).iloc[::-1]
        y_pos = np.arange(len(sub))
        nom = float(sub[f"{col_key}_nominal"].iloc[0])
        ax.axvline(nom, color="#222222", lw=1.2, ls="--", zorder=2)

        for yi, (_, row) in enumerate(sub.iterrows()):
            lo_v = float(row[f"{col_key}_min"])
            hi_v = float(row[f"{col_key}_max"])
            col = cat_colors.get(row["category"], "#666666")
            ax.barh(yi, hi_v - lo_v, left=lo_v, height=0.62, color=col, alpha=0.84, edgecolor="#222222", lw=0.6, zorder=3)
            # Mark nominal dot
            ax.scatter([nom], [yi], color="white", edgecolor="#111111", s=16, zorder=4)

        ax.set_yticks(y_pos)
        ax.set_yticklabels([pretty_names.get(p, p) for p in sub["parameter"]], fontsize=8.0)
        ax.set_xlabel(xlabel)
        ax.set_title(title)
        ax.grid(True, axis="x")

    _draw_tornado(
        ax1, "T_mean_case3_K",
        "Sensitivity of Absolute $T_{\\mathrm{mean}}$ (Case 3, 300 $\\mu$s)",
        "End-of-pulse hole-mean temperature (K)",
        top_n=8,
    )
    add_panel_label(ax1, "a", x=-0.30, y=1.05)

    _draw_tornado(
        ax2, "R_mean_300us_10ms",
        "Sensitivity of Paired Ratio $R_{\\mathrm{mean}} = \\Delta T_{300\\mu\\mathrm{s}}/\\Delta T_{10\\mathrm{ms}}$",
        "End-of-pulse temperature-rise ratio $R_{\\mathrm{mean}}$",
        top_n=8,
    )
    ax2.text(
        0.04, 0.14,
        "Scale factors ($\\eta_{\\mathrm{deliv}},\\,\\alpha_{\\mathrm{stack}}$)\ncancel identically ($\\Delta R = 0$)",
        transform=ax2.transAxes, fontsize=7.3, fontweight="bold", color="#1B365D",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EEF4FA", ec="#1B365D", lw=0.8),
    )
    # Shared category legend on panel a
    from matplotlib.patches import Patch
    cat_handles = [
        Patch(facecolor=cat_colors["fitted"], edgecolor="#222", lw=0.6, label="fitted"),
        Patch(facecolor=cat_colors["assumed_sensitivity_range"], edgecolor="#222", lw=0.6, label="assumed range"),
        Patch(facecolor=cat_colors["literature_estimate"], edgecolor="#222", lw=0.6, label="literature est."),
        Patch(facecolor=cat_colors["measured"], edgecolor="#222", lw=0.6, label="measured"),
    ]
    ax1.legend(handles=cat_handles, loc="lower right", fontsize=7.0, title="Parameter category", title_fontsize=7.2)
    add_panel_label(ax2, "b", x=-0.28, y=1.05)

    # Panel c: Follow-up experiment design (Arm A fixed power vs Arm B fixed energy + overturning threshold!)
    df_exp = sens_bundle["df_exp"]
    tp_us = df_exp["pulse_width_us"].to_numpy()
    T_9p2 = df_exp["T_center_fixed_9p2mW_K"].to_numpy()
    T_13p5 = df_exp["T_center_fixed_13p5mW_K"].to_numpy()
    T_fixE = df_exp["T_center_fixed_energy_2p76uJ_K"].to_numpy()

    ax3.semilogx(tp_us, T_9p2, color=PALETTE["navy"], lw=2.3, label="Arm A: Fixed power $P=9.2$ mW (matched $N\\cdot t_p = 50$ ms)")
    ax3.semilogx(tp_us, T_13p5, color=PALETTE["teal"], lw=2.0, ls="--", label="Arm A (high): Fixed power $P=13.5$ mW (epitaxial Regime II)")

    # Clip Arm B visual curve cleanly at 1650 K and shade ablation hazard zone!
    safe_mask = T_fixE <= 1650.0
    ax3.semilogx(tp_us[safe_mask], T_fixE[safe_mask], color=PALETTE["vermilion"], lw=2.2, ls="-.", label="Arm B: Fixed pulse energy $E_p = 2.76\\,\\mu$J ($P = E_p/t_p$)")

    # Hazard shading & physical thresholds (cleanly separated from legend!)
    ax3.axhspan(1100.0, 1650.0, color=PALETTE["vermilion"], alpha=0.10)
    ax3.text(
        1.55e4, 1490,
        "High-peak-power Se loss / ablation hazard ($T > 1100$ K)",
        fontsize=7.8, color="#8F1D2C", ha="right", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.2", fc="#FFF3F4", ec="none", alpha=0.8),
    )
    ax3.axhline(573.0, color="#555555", lw=0.9, ls=":")
    ax3.text(0.22, 588, "Regime II layered WSe$_2$ (~573 K)", fontsize=7.4, color="#333333", ha="left")
    ax3.axhline(433.0, color="#7A5C12", lw=0.9, ls=":")
    ax3.text(1.55e4, 446, "Regime I onset (~433 K)", fontsize=7.4, color="#7A5C12", ha="right")

    ax3.axvspan(0.01, 0.12, color="#FF9F1C", alpha=0.16)
    ax3.text(0.032, 920, "Hole quench\n($t_p \\lesssim \\tau_{\\mathrm{hole}}$)", fontsize=7.5, ha="center", color="#9A5B00", fontweight="bold")
    ax3.axvline(300.0, color=PALETTE["mose2_300us"], lw=1.2, ls=":")
    ax3.axvline(10000.0, color=PALETTE["mose2_10ms"], lw=1.2, ls=":")
    ax3.text(350.0, 1140, "300 $\\mu$s", fontsize=7.4, color=PALETTE["mose2_300us"], fontweight="bold")
    ax3.text(11200.0, 1140, "10 ms", fontsize=7.4, color=PALETTE["mose2_10ms"], fontweight="bold")
    ax3.scatter([300.0, 10000.0], [float(np.interp(300.0, tp_us, T_9p2)), float(np.interp(10000.0, tp_us, T_9p2))], color=PALETTE["navy"], s=48, zorder=6)

    T_overturn = 298.0 + 0.5 * (float(np.interp(10000.0, tp_us, T_9p2)) - 298.0)
    ax3.scatter([300.0], [T_overturn], color=PALETTE["vermilion"], marker="X", s=68, zorder=7)
    ax3.annotate(
        f"Overturning threshold:\n$R < 0.50$ ($T < {T_overturn:.0f}$ K)\nor no SAED {{100}} at $167\\times 300\\,\\mu$s",
        xy=(300.0, T_overturn), xytext=(2.8, 820),
        fontsize=7.6, color="#8F1D2C", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFF3F4", ec=PALETTE["vermilion"], lw=0.8),
        arrowprops=dict(arrowstyle="->", color=PALETTE["vermilion"], lw=1.0),
    )

    ax3.set_xlim(1e-2, 2.0e4)
    ax3.set_ylim(280, 1650)
    ax3.set_xlabel("Laser pulse width $t_p$ ($\\mu$s, log scale)")
    ax3.set_ylabel("MoSe$_2$ hole-center peak temperature (K)")
    ax3.set_title("Recommended Follow-Up Pulse-Width Experiment: Fixed Power (Arm A) vs. Fixed Energy (Arm B)")
    ax3.grid(True, which="major")
    ax3.legend(loc="upper left", fontsize=7.5, ncol=1, borderpad=0.35, framealpha=0.95)
    add_panel_label(ax3, "c", x=-0.06, y=1.05)

    paths = save_figure(fig, os.path.join(root, "figures", "model"), "fig4_sensitivity_and_experiment_design")
    plt.close(fig)
    return paths


def run_all(root: Optional[str] = None) -> Dict[str, object]:
    """Execute the entire Stage 2 pipeline and save all results and figures."""
    t_start = time.perf_counter()
    root = _project_root() if root is None else root
    os.makedirs(os.path.join(root, "results"), exist_ok=True)
    os.makedirs(os.path.join(root, "figures", "model"), exist_ok=True)

    by_id, params = load_parameters(root)

    print("[1/5] Running CW 77 K bare MoSe2 EELS comparison...")
    cw_summary = compute_cw_77k_analysis(root, params, by_id)

    print("[2/5] Running Cases 1-3, zero-power, 2D elliptical PDE, and physical envelopes...")
    pulsed = compute_pulsed_cases_and_envelopes(root, params, by_id)

    print("[3/5] Generating regime map & CW non-uniqueness datasets...")
    reg_bundle = compute_regime_map_and_nonuniqueness(root, params)

    print("[4/5] Running deterministic OAT sensitivity & experiment-design sweeps...")
    sens_bundle = compute_sensitivity_and_experiment_design(root, params, by_id)

    print("[5/5] Compiling validation report & generating 4 publication figures...")
    val_report = compute_validation_report(root, params, pulsed)
    f1 = make_fig1_heating_cooling(root, pulsed)
    f2 = make_fig2_regime_map(root, reg_bundle, pulsed)
    f3 = make_fig3_spatial_and_cw(root, params, pulsed, cw_summary)
    f4 = make_fig4_sensitivity_and_design(root, sens_bundle, pulsed)

    elapsed = time.perf_counter() - t_start
    print(f"Pipeline complete in {elapsed:.2f} s.")
    return {
        "elapsed_s": elapsed,
        "cw_summary": cw_summary,
        "summary_temperatures": pulsed["summary"],
        "validation_report": val_report,
        "figures": [f1, f2, f3, f4],
    }


if __name__ == "__main__":
    run_all()
