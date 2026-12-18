"""Exact analytical single-mode lumped thermal model for pulsed laser heating.

Governing ODE:
    C * d(Delta T)/dt = P_abs(t) - G * Delta T,    Delta T(0) = 0
with thermal relaxation time tau = C / G [s] and steady-state resistance R_th = 1 / G [K / W].

All quantities use SI units internally (s, W, J, K).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Tuple
import math
import numpy as np
from scipy import optimize


@dataclass(frozen=True)
class SingleModeParams:
    """Parameters for a single-mode linear lumped thermal model."""

    C: float  # Heat capacity [J / K]
    G: float  # Thermal conductance to sink [W / K]
    T0: float = 298.0  # Initial / bath temperature [K]

    def __post_init__(self) -> None:
        if self.C <= 0.0:
            raise ValueError(f"Heat capacity C must be positive, got {self.C}.")
        if self.G <= 0.0:
            raise ValueError(f"Thermal conductance G must be positive, got {self.G}.")

    @property
    def tau(self) -> float:
        """Thermal relaxation timescale tau = C / G [s]."""
        return self.C / self.G

    @property
    def R_th(self) -> float:
        """Steady-state thermal resistance R_th = 1 / G [K / W]."""
        return 1.0 / self.G


def temperature_rise_single_pulse(
    t: np.ndarray,
    P_abs: float,
    C: float,
    G: float,
    t_pulse: float,
) -> np.ndarray:
    """Exact analytical temperature rise Delta T(t) [K] for a rectangular pulse [0, t_pulse].

    - For t <= 0: Delta T = 0
    - For 0 <= t <= t_pulse: Delta T(t) = (P_abs / G) * (1 - exp(-t / tau))
    - For t > t_pulse:       Delta T(t) = Delta T(t_pulse) * exp(-(t - t_pulse) / tau)
    """
    if C <= 0.0 or G <= 0.0:
        raise ValueError("C and G must be positive.")
    if t_pulse < 0.0:
        raise ValueError("t_pulse must be non-negative.")

    t_arr = np.asarray(t, dtype=float)
    if P_abs == 0.0 or t_pulse == 0.0:
        return np.zeros_like(t_arr, dtype=float)

    tau = C / G
    dT_ss = P_abs / G
    dT_peak = dT_ss * (-math.expm1(-t_pulse / tau))

    out = np.zeros_like(t_arr, dtype=float)
    heating = (t_arr > 0.0) & (t_arr <= t_pulse)
    cooling = t_arr > t_pulse
    out[heating] = dT_ss * (-np.expm1(-t_arr[heating] / tau))
    out[cooling] = dT_peak * np.exp(-(t_arr[cooling] - t_pulse) / tau)
    return out


def temperature_single_pulse(
    t: np.ndarray,
    P_abs: float,
    C: float,
    G: float,
    t_pulse: float,
    T0: float = 298.0,
) -> np.ndarray:
    """Absolute temperature T(t) = T0 + Delta T(t) [K] for a single rectangular pulse."""
    return T0 + temperature_rise_single_pulse(t, P_abs=P_abs, C=C, G=G, t_pulse=t_pulse)


def peak_ratio(
    tau: np.ndarray,
    t_short: float = 300e-6,
    t_long: float = 10e-3,
) -> np.ndarray:
    """End-of-pulse peak temperature-rise ratio R(tau) = Delta T(t_short) / Delta T(t_long).

    Exact formula:
        R(tau) = (1 - exp(-t_short / tau)) / (1 - exp(-t_long / tau))
    Evaluated with expm1 for full precision in both tau -> 0 (R -> 1) and tau -> inf (R -> t_short/t_long).
    """
    if t_short <= 0.0 or t_long <= 0.0:
        raise ValueError("t_short and t_long must be positive.")
    tau_arr = np.asarray(tau, dtype=float)
    scalar = tau_arr.ndim == 0
    tau_1d = np.atleast_1d(tau_arr)
    if np.any(tau_1d <= 0.0):
        raise ValueError("All tau values must be positive.")

    x_s = t_short / tau_1d
    x_l = t_long / tau_1d
    # For very small x (< 1e-12), use Taylor expansion: (1 - e^-x) ~ x(1 - x/2 + x^2/6)
    num = -np.expm1(-x_s)
    den = -np.expm1(-x_l)
    ratio = np.where(
        x_l < 1e-12,
        (t_short / t_long) * (1.0 - 0.5 * x_s) / (1.0 - 0.5 * x_l),
        num / den,
    )
    return float(ratio[0]) if scalar else ratio


def tau_for_peak_reduction(
    reduction_fraction: float,
    t_short: float = 300e-6,
    t_long: float = 10e-3,
) -> float:
    """Solve for the exact single-mode timescale tau [s] yielding a given peak reduction.

    Peak reduction fraction rho = 1 - R(tau), so R(tau) = 1 - rho.
    Valid domain for t_short < t_long: 0 < rho < 1 - t_short / t_long.
    """
    if not (0.0 < t_short < t_long):
        raise ValueError("Require 0 < t_short < t_long.")
    max_red = 1.0 - t_short / t_long
    if not (0.0 < reduction_fraction < max_red):
        raise ValueError(
            f"reduction_fraction must be in (0, {max_red:.6f}), got {reduction_fraction}."
        )
    target_R = 1.0 - reduction_fraction

    def f(log_tau: float) -> float:
        return float(peak_ratio(math.exp(log_tau), t_short=t_short, t_long=t_long)) - target_R

    # Bracket in log(tau): R(tau) is strictly decreasing in tau
    lo = math.log(t_short * 1e-3)
    hi = math.log(t_long * 1e6)
    while f(lo) < 0.0:
        lo -= 5.0
    while f(hi) > 0.0:
        hi += 5.0
    root_log = optimize.brentq(f, lo, hi, xtol=1e-14, rtol=1e-14)
    return math.exp(root_log)


def peak_reduction_threshold_table(
    reduction_fractions: Iterable[float] = (0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90),
    t_short: float = 300e-6,
    t_long: float = 10e-3,
) -> List[Dict[str, float]]:
    """Compute exact single-mode tau thresholds for a list of peak-reduction fractions."""
    rows: List[Dict[str, float]] = []
    for rho in reduction_fractions:
        tau_val = tau_for_peak_reduction(rho, t_short=t_short, t_long=t_long)
        R_check = float(peak_ratio(tau_val, t_short=t_short, t_long=t_long))
        rows.append(
            {
                "reduction_fraction": float(rho),
                "target_R": 1.0 - float(rho),
                "R_verified": R_check,
                "tau_s": tau_val,
                "tau_us": tau_val * 1e6,
                "tau_ms": tau_val * 1e3,
            }
        )
    return rows


def thermal_dose_single_pulse(
    P_abs: float,
    C: float,
    G: float,
    t_pulse: float,
) -> Dict[str, float]:
    """Exact integrated thermal dose int Delta T(t) dt [K*s] for a single pulse.

    Returns during-pulse, cooling-tail, and total [0, inf) integrals.
    Note the exact energy-conservation identity:
        total_dose = int_0^inf Delta T(t) dt = (P_abs * t_pulse) / G = E_abs / G,
    which is completely independent of C and tau!
    """
    if C <= 0.0 or G <= 0.0:
        raise ValueError("C and G must be positive.")
    if t_pulse < 0.0:
        raise ValueError("t_pulse must be non-negative.")
    tau = C / G
    if P_abs == 0.0 or t_pulse == 0.0:
        return {
            "during_pulse_Ks": 0.0,
            "cooling_tail_Ks": 0.0,
            "total_Ks": 0.0,
            "effective_time_at_peak_s": 0.0,
        }
    dT_ss = P_abs / G
    one_minus_exp = -math.expm1(-t_pulse / tau)
    dT_peak = dT_ss * one_minus_exp
    cooling_tail = dT_peak * tau
    total = dT_ss * t_pulse
    during_pulse = total - cooling_tail
    eff_time_at_peak = total / dT_peak if dT_peak > 0.0 else 0.0
    return {
        "during_pulse_Ks": during_pulse,
        "cooling_tail_Ks": cooling_tail,
        "total_Ks": total,
        "effective_time_at_peak_s": eff_time_at_peak,
    }


def pulse_train_temperature(
    t: np.ndarray,
    P_abs: float,
    C: float,
    G: float,
    t_pulse: float,
    period: float,
    n_pulses: int,
    T0: float = 298.0,
) -> np.ndarray:
    """Exact temperature T(t) [K] for a finite train of identical rectangular pulses.

    Pulse k (k = 0, 1, ..., n_pulses - 1) is ON during [k*period, k*period + t_pulse].
    Uses exact closed-form geometric series for inter-pulse carryover.
    """
    if C <= 0.0 or G <= 0.0:
        raise ValueError("C and G must be positive.")
    if not (0.0 < t_pulse <= period):
        raise ValueError("Require 0 < t_pulse <= period.")
    if n_pulses < 1:
        raise ValueError("n_pulses must be >= 1.")

    t_arr = np.asarray(t, dtype=float)
    if P_abs == 0.0:
        return np.full_like(t_arr, T0, dtype=float)

    tau = C / G
    dT_ss = P_abs / G
    dT_one = dT_ss * (-math.expm1(-t_pulse / tau))
    decay_period = math.exp(-period / tau)
    decay_off = math.exp(-(period - t_pulse) / tau)

    out = np.zeros_like(t_arr, dtype=float)
    for idx, ti in np.ndenumerate(t_arr):
        if ti <= 0.0:
            out[idx] = 0.0
            continue
        k = int(math.floor(ti / period))
        if k >= n_pulses:
            # Pure cooling after final pulse (k_last = n_pulses - 1)
            k_last = n_pulses - 1
            if decay_period < 1.0 - 1e-15:
                geom = (1.0 - decay_period ** n_pulses) / (1.0 - decay_period)
            else:
                geom = float(n_pulses)
            dT_end_last = dT_one * geom
            t_after = ti - (k_last * period + t_pulse)
            out[idx] = dT_end_last * math.exp(-t_after / tau)
        else:
            # Residual temperature right at start of pulse k (from pulses 0..k-1)
            if k == 0:
                dT_start = 0.0
            else:
                if decay_period < 1.0 - 1e-15:
                    geom_prev = (1.0 - decay_period ** k) / (1.0 - decay_period)
                else:
                    geom_prev = float(k)
                dT_start = dT_one * decay_off * geom_prev

            dt_local = ti - k * period
            if dt_local <= t_pulse:
                out[idx] = dT_start * math.exp(-dt_local / tau) + dT_ss * (
                    -math.expm1(-dt_local / tau)
                )
            else:
                dT_end_k = dT_start * math.exp(-t_pulse / tau) + dT_one
                out[idx] = dT_end_k * math.exp(-(dt_local - t_pulse) / tau)
    return T0 + out


def pulse_train_memory_fraction(tau: float, t_pulse: float, period: float) -> float:
    """Residual fraction Delta T(period) / Delta T(t_pulse) right before the next pulse."""
    if tau <= 0.0 or period < t_pulse:
        raise ValueError("Require tau > 0 and period >= t_pulse.")
    return math.exp(-(period - t_pulse) / tau)
