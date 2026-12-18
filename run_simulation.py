#!/usr/bin/env python3
"""Command-line entry point for Challenge 2.9: Pulsed Laser Heating in a TEM.

Author: Ayush Kumar Pandey, Department of Physics, Indian Institute of Technology Roorkee, India.

Two execution modes:
  1. Full reproducible pipeline (--all):
         python3 run_simulation.py --all
     Regenerates every CSV/JSON table in results/ and all 4 publication figures in figures/model/.

  2. Interactive single-pulse simulator (easily change substrate, power, pulse width, or model params):
         python3 run_simulation.py --substrate MoSe2 --power-mw 9.2 --pulse-us 300
         python3 run_simulation.py --substrate graphene --power-mw 9.2 --pulse-ms 10 --out-csv /tmp/gr.csv --out-plot /tmp/gr.png
         python3 run_simulation.py --substrate MoSe2 --power-mw 0.0 --pulse-ms 10   # Zero-power check
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

# Configure single-threaded BLAS and writable matplotlib cache before numerical imports
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_laser_tem")

_REPO_ROOT = os.path.dirname(os.path.abspath(__file__))
_SRC_DIR = os.path.join(_REPO_ROOT, "src")
if _SRC_DIR not in sys.path:
    sys.path.insert(0, _SRC_DIR)

import numpy as np
import pandas as pd

from laser_tem.pipeline import (
    _cooling_decay_time,
    build_pulsed_solver,
    load_parameters,
    run_all,
)
from laser_tem.plotting import PALETTE, apply_publication_style


def _parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Transient & steady-state TEM pulsed laser heating solver (Challenge 2.9).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="Run the complete Challenge 2.9 pipeline, regenerating results/ and figures/model/.",
    )
    parser.add_argument(
        "--substrate",
        type=str,
        default="MoSe2",
        choices=["MoSe2", "mose2", "graphene", "Graphene"],
        help="2D monolayer substrate under the amorphous WSex precursor.",
    )
    parser.add_argument(
        "--power-mw",
        type=float,
        default=9.2,
        help="Nominal reported pulse-on laser power [mW] (set 0.0 for zero-power check).",
    )
    pulse_grp = parser.add_mutually_exclusive_group()
    pulse_grp.add_argument(
        "--pulse-us",
        type=float,
        default=None,
        help="Rectangular pulse duration [us] (default: 300.0 us when neither --pulse-us nor --pulse-ms is given).",
    )
    pulse_grp.add_argument(
        "--pulse-ms",
        type=float,
        default=None,
        help="Rectangular pulse duration [ms] (alternative to --pulse-us).",
    )
    parser.add_argument(
        "--t0-k",
        type=float,
        default=298.0,
        help="Initial specimen and TEM grid mount temperature [K].",
    )
    parser.add_argument(
        "--eta-deliv",
        type=float,
        default=None,
        help="Effective CW-fitted calibration factor (default: 0.2623; set 1.0 for uncalibrated; may absorb delivery, alignment, absorptance, and conductance uncertainties).",
    )
    parser.add_argument(
        "--kappa-2d",
        type=float,
        default=None,
        help="Override suspended 2D monolayer in-plane thermal conductivity [W/(m K)].",
    )
    parser.add_argument(
        "--kappa-sinx",
        type=float,
        default=None,
        help="Override 200 nm SiNx membrane thermal conductivity [W/(m K)].",
    )
    parser.add_argument(
        "--alpha-stack",
        type=float,
        default=None,
        help="Override optical absorptance of the a-WSex/2D stack at 785 nm (fraction in [0, 1]).",
    )
    parser.add_argument(
        "--r-sink-um",
        type=float,
        default=None,
        help="Override effective radial distance to TEM grid silicon heat sink [um].",
    )
    parser.add_argument(
        "--g-kapitza",
        type=float,
        default=None,
        help="Override interfacial vdW Kapitza boundary conductance [W/(m^2 K)].",
    )
    parser.add_argument(
        "--include-radiation",
        action="store_true",
        help="Include nonlinear Stefan-Boltzmann radiative heat loss (uses stiff BDF solver).",
    )
    parser.add_argument(
        "--cool-factor",
        type=float,
        default=5.0,
        help="Cooling window duration as a multiple of pulse width (minimum 5 ms).",
    )
    parser.add_argument(
        "--out-csv",
        type=str,
        default=None,
        help="Optional output CSV path for full heating + cooling time series.",
    )
    parser.add_argument(
        "--out-plot",
        type=str,
        default=None,
        help="Optional output figure path (.png or .pdf) showing heating/cooling & radial profile.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print structured JSON summary to stdout instead of formatted text table.",
    )
    return parser.parse_args(argv)


def _save_quick_plot(sol: dict, t_pulse: float, title: str, out_path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    apply_publication_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8))

    t_ms = sol["t_s"] * 1e3
    ax1.plot(t_ms, sol["T_center_K"], color=PALETTE["mose2_10ms"], lw=2.0, label="Hole center ($r=0$)")
    ax1.plot(t_ms, sol["T_hole_mean_K"], color=PALETTE["navy"], lw=1.6, ls="--", label="Hole mean ($r \\leq 1.25\\,\\mu$m)")
    ax1.plot(t_ms, sol["T_support_rim_K"], color=PALETTE["support"], lw=1.4, ls="-.", label="SiN$_x$ rim support")
    ax1.axvline(t_pulse * 1e3, color="#555555", lw=1.0, ls=":", label=f"Pulse off ({t_pulse*1e6:.0f} $\\mu$s)")
    ax1.set_xlim(0.0, min(float(t_ms[-1]), max(t_pulse * 1e3 * 3.0, 2.0)))
    ax1.set_xlabel("Elapsed time from laser turn-on (ms)")
    ax1.set_ylabel("Temperature (K)")
    ax1.set_title(title)
    ax1.grid(True)
    ax1.legend(fontsize=7.6)

    eop = sol["end_of_pulse"]
    ax2.semilogx(eop["r_m"] * 1e6, eop["Tf_K"], color=PALETTE["navy"], lw=2.0, label="a-WSe$_x$ / 2D film")
    ax2.semilogx(eop["r_support_m"] * 1e6, eop["Ts_K"], color=PALETTE["support"], lw=1.5, ls="--", label="200 nm SiN$_x$ web")
    ax2.axvline(1.25, color="#333333", lw=1.0, ls=":", label="Hole rim (1.25 $\\mu$m)")
    ax2.set_xlabel("Radial distance $r$ ($\\mu$m, log scale)")
    ax2.set_ylabel("End-of-pulse temperature (K)")
    ax2.set_title("Spatial Profile at $t = t_p$")
    ax2.grid(True, which="major")
    ax2.legend(fontsize=7.6)

    plt.tight_layout()
    out_dir = os.path.dirname(os.path.abspath(out_path))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def run_interactive(args: argparse.Namespace) -> int:
    _, params = load_parameters(_REPO_ROOT)
    sub = args.substrate.strip().lower()
    if args.pulse_ms is not None:
        t_pulse = float(args.pulse_ms) * 1e-3
    elif args.pulse_us is not None:
        t_pulse = float(args.pulse_us) * 1e-6
    else:
        t_pulse = 300e-6

    if args.power_mw < 0.0:
        raise ValueError("--power-mw must be non-negative.")
    if t_pulse < 0.0:
        raise ValueError("Pulse duration must be non-negative.")

    params["T0_pulsed"] = float(args.t0_k)
    eta_deliv = float(params["eta_deliv_cw_fitted"]) if args.eta_deliv is None else float(args.eta_deliv)
    if args.kappa_2d is not None:
        if sub == "graphene":
            params["kappa_graphene_1L_susp"] = float(args.kappa_2d)
        else:
            params["kappa_MoSe2_1L_coated"] = float(args.kappa_2d)
    if args.kappa_sinx is not None:
        params["kappa_SiNx_300K"] = float(args.kappa_sinx)
    if args.alpha_stack is not None:
        if not (0.0 <= args.alpha_stack <= 1.0):
            raise ValueError("--alpha-stack must lie in [0, 1].")
        if sub == "graphene":
            params["alpha_stack_Gr_WSex"] = float(args.alpha_stack)
        else:
            params["alpha_stack_MoSe2_WSex"] = float(args.alpha_stack)
    if args.r_sink_um is not None:
        params["R_sink"] = float(args.r_sink_um) * 1e-6
    if args.g_kapitza is not None:
        params["g_Kapitza"] = float(args.g_kapitza)

    solver = build_pulsed_solver(
        params,
        substrate=sub,
        n_hole=48,
        n_rim=40,
        n_outer=90,
        include_radiation=bool(args.include_radiation),
    )

    P_nom_W = float(args.power_mw) * 1e-3
    P_eff_W = P_nom_W * eta_deliv
    cool_dur = max(t_pulse * float(args.cool_factor), 5e-3)
    t_cool_end = t_pulse + cool_dur

    if t_pulse > 0.0:
        t_h = np.unique(np.concatenate([[0.0], np.geomspace(min(1e-9, t_pulse * 1e-5), t_pulse, 200), [t_pulse]]))
    else:
        t_h = np.array([0.0])
    t_c = np.unique(np.concatenate([[t_pulse], t_pulse + np.geomspace(1e-9, cool_dur, 180), [t_cool_end]]))

    method = "BDF" if args.include_radiation else "spectral"
    sol = solver.solve_single_pulse(
        P=P_eff_W,
        t_pulse=t_pulse,
        t_cool_end=t_cool_end,
        t_eval_heat=t_h,
        t_eval_cool=t_c,
        method=method,
    )

    eop = sol["end_of_pulse"]
    T0 = float(args.t0_k)
    t_s = sol["t_s"]
    dTc = sol["dT_center_K"]
    dTm = sol["dT_hole_mean_K"]
    dTs = sol["dT_support_rim_K"]

    heat_mask = t_s <= t_pulse + 1e-15
    dose_on_mean = float(np.trapz(dTm[heat_mask], t_s[heat_mask]))
    dose_tot_mean = float(np.trapz(dTm, t_s))

    result = {
        "inputs": {
            "substrate": "graphene" if sub == "graphene" else "MoSe2",
            "P_nom_mW": float(args.power_mw),
            "pulse_width_us": t_pulse * 1e6,
            "pulse_width_ms": t_pulse * 1e3,
            "T0_K": T0,
            "eta_deliv": eta_deliv,
            "include_radiation": bool(args.include_radiation),
            "kappa_SiNx_W_mK": float(params["kappa_SiNx_300K"]),
            "kappa_2D_W_mK": float(
                params["kappa_graphene_1L_susp"] if sub == "graphene" else params["kappa_MoSe2_1L_coated"]
            ),
            "alpha_stack": float(
                params["alpha_stack_Gr_WSex"] if sub == "graphene" else params["alpha_stack_MoSe2_WSex"]
            ),
            "R_sink_um": float(params["R_sink"] * 1e6),
            "g_Kapitza_W_m2K": float(params["g_Kapitza"]),
        },
        "absorbed_power_uW": {
            "total_window": float(sol["P_abs_total_W"] * 1e6),
            "central_2p5um_hole": float(sol["P_abs_hole_W"] * 1e6),
        },
        "end_of_pulse_K": {
            "T_center_K": float(T0 + eop["dT_center_K"]),
            "T_hole_mean_K": float(T0 + eop["dT_hole_mean_K"]),
            "T_rim_K": float(T0 + eop["dT_rim_K"]),
            "T_support_rim_K": float(T0 + eop["dT_support_rim_K"]),
            "dT_center_K": float(eop["dT_center_K"]),
            "dT_hole_mean_K": float(eop["dT_hole_mean_K"]),
            "dT_center_to_rim_K": float(eop["center_minus_rim_K"]),
        },
        "cooling_times_us": {
            "hole_center_t50_us": _cooling_decay_time(t_s, dTc, t_pulse, 0.50) * 1e6,
            "hole_center_t90_us": _cooling_decay_time(t_s, dTc, t_pulse, 0.10) * 1e6,
            "hole_mean_t50_us": _cooling_decay_time(t_s, dTm, t_pulse, 0.50) * 1e6,
            "hole_mean_t90_us": _cooling_decay_time(t_s, dTm, t_pulse, 0.10) * 1e6,
            "support_rim_t50_us": _cooling_decay_time(t_s, dTs, t_pulse, 0.50) * 1e6,
            "support_rim_t90_us": _cooling_decay_time(t_s, dTs, t_pulse, 0.10) * 1e6,
        },
        "thermal_dose_hole_mean_Ks": {
            "during_pulse_Ks": dose_on_mean,
            "total_simulated_Ks": dose_tot_mean,
        },
        "energy_balance_rel_err": float(sol["energy_balance"]["relative_error"]),
    }

    if args.out_csv:
        out_dir = os.path.dirname(os.path.abspath(args.out_csv))
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        df_out = pd.DataFrame(
            {
                "t_s": sol["t_s"],
                "t_ms": sol["t_s"] * 1e3,
                "T_center_K": sol["T_center_K"],
                "T_hole_mean_K": sol["T_hole_mean_K"],
                "T_rim_K": sol["T_rim_K"],
                "T_support_rim_K": sol["T_support_rim_K"],
            }
        )
        df_out.to_csv(args.out_csv, index=False)
        result["saved_csv"] = os.path.abspath(args.out_csv)

    if args.out_plot:
        lbl_sub = "Graphene" if sub == "graphene" else "MoSe$_2$"
        title = f"a-WSe$_x$/{lbl_sub}: {args.power_mw:.2f} mW, {t_pulse*1e6:.0f} $\\mu$s ($\\eta={eta_deliv:.3f}$)"
        _save_quick_plot(sol, t_pulse, title, args.out_plot)
        result["saved_plot"] = os.path.abspath(args.out_plot)

    if args.json:
        print(json.dumps(result, indent=2))
    else:
        inp = result["inputs"]
        e = result["end_of_pulse_K"]
        c = result["cooling_times_us"]
        p_abs = result["absorbed_power_uW"]
        print("=" * 72)
        print("Challenge 2.9 — TEM Pulsed Laser Heating Simulator (2-Field Radial PDE)")
        print("=" * 72)
        print(
            f"Condition : a-WSex / 1L {inp['substrate']} | P_nom = {inp['P_nom_mW']:.2f} mW | "
            f"t_p = {inp['pulse_width_us']:.1f} us ({inp['pulse_width_ms']:.4f} ms) | T0 = {inp['T0_K']:.1f} K"
        )
        print(
            f"Parameters: eta_deliv = {inp['eta_deliv']:.4f} | alpha = {inp['alpha_stack']:.4f} | "
            f"kappa_2D = {inp['kappa_2D_W_mK']:.1f} W/(m K) | kappa_SiNx = {inp['kappa_SiNx_W_mK']:.2f} W/(m K)"
        )
        print(
            f"Absorbed  : {p_abs['total_window']:.2f} uW total window | "
            f"{p_abs['central_2p5um_hole']:.2f} uW inside 2.5 um suspended hole"
        )
        print("-" * 72)
        print(f"  Hole center  T(t_p) = {e['T_center_K']:7.2f} K  ({e['T_center_K']-273.15:6.1f} C)  [dT = +{e['dT_center_K']:6.2f} K]")
        print(f"  Hole mean    T(t_p) = {e['T_hole_mean_K']:7.2f} K  ({e['T_hole_mean_K']-273.15:6.1f} C)  [dT = +{e['dT_hole_mean_K']:6.2f} K]")
        print(f"  Hole rim     T(t_p) = {e['T_rim_K']:7.2f} K  ({e['T_rim_K']-273.15:6.1f} C)  [center-to-rim = {e['dT_center_to_rim_K']:6.2f} K]")
        print(f"  SiNx rim     T(t_p) = {e['T_support_rim_K']:7.2f} K  ({e['T_support_rim_K']-273.15:6.1f} C)")
        print("-" * 72)
        print(
            f"  Cooling t_50% : center = {c['hole_center_t50_us']:.3f} us | "
            f"mean = {c['hole_mean_t50_us']:.3f} us | SiNx rim = {c['support_rim_t50_us']:.2f} us"
        )
        print(
            f"  Cooling t_90% : center = {c['hole_center_t90_us']:.2f} us | "
            f"mean = {c['hole_mean_t90_us']:.2f} us | SiNx rim = {c['support_rim_t90_us']:.2f} us"
        )
        print(
            f"  Thermal dose  : pulse-on = {dose_on_mean:.4e} K*s | total = {dose_tot_mean:.4e} K*s"
        )
        print(f"  Energy bal.   : relative error = {result['energy_balance_rel_err']:.2e}")
        if args.out_csv:
            print(f"  Saved CSV     : {result['saved_csv']}")
        if args.out_plot:
            print(f"  Saved plot    : {result['saved_plot']}")
        print("=" * 72)
    return 0


def main(argv=None) -> int:
    args = _parse_args(argv)
    if args.all:
        out = run_all(_REPO_ROOT)
        summ = out["summary_temperatures"]
        pw = summ["pulse_width_comparison_mose2_300us_vs_10ms"]
        print("\n=== Full Challenge 2.9 Reproduction Summary ===")
        for cid, label in [
            ("case1_graphene_10ms", "Case 1 (Graphene, 10 ms)"),
            ("case2_mose2_10ms", "Case 2 (MoSe2, 10 ms)   "),
            ("case3_mose2_300us", "Case 3 (MoSe2, 300 us)  "),
        ]:
            m = summ[cid]
            nom = m["end_of_pulse_nominal_K"]
            env = m["end_of_pulse_cw_consistent_envelope_K"]["T_hole_mean_range_K"]
            print(
                f"  {label}: T_mean = {nom['T_hole_mean_K']:6.2f} K [{env[0]:.1f}, {env[1]:.1f}] K | "
                f"T_ctr = {nom['T_center_K']:6.2f} K | ctr-rim = {nom['dT_center_to_rim_K']:6.2f} K"
            )
        print(
            f"  MoSe2 300us/10ms ratio : R_mean = {pw['R_hole_mean_nominal']:.4f} "
            f"[{pw['R_hole_mean_physical_envelope'][0]:.3f}, {pw['R_hole_mean_physical_envelope'][1]:.3f}] | "
            f"R_center = {pw['R_center_nominal']:.4f}"
        )
        print(f"  Zero-power max dev     : {summ['zero_power']['max_abs_deviation_from_T0_K']:.1e} K")
        return 0
    return run_interactive(args)


if __name__ == "__main__":
    sys.exit(main())
