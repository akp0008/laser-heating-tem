"""Multi-mode linear passive relaxation and coupled 2-node thermal network solvers.

Models:
  1. General N-mode passive linear relaxation:
         Delta T(t) = P * sum_i R_i * (1 - exp(-t / tau_i))   (0 <= t <= t_pulse)
         Delta T(t) = P * sum_i R_i * (1 - exp(-t_pulse / tau_i)) * exp(-(t - t_pulse) / tau_i)
  2. Coupled 2-node thermal network (fast suspended film+2D membrane node + slower
     holey SiNx support node coupled by interfacial/rim conductance G12 and anchored
     to the grid heat sink by G20), solved by exact Cholesky-whitened eigendecomposition.
  3. CW non-uniqueness family constructor generating distinct transient models that
     share the exact same steady-state CW slope Delta T_ss / P.

All quantities use SI units internally (s, W, J, K).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple
import math
import numpy as np

from .lumped import peak_ratio


@dataclass(frozen=True)
class MultiModeModel:
    """General N-mode linear thermal impulse/step response model.

    Attributes
    ----------
    R_modes : tuple of float
        Modal thermal resistances R_i [K / W] (referenced to nominal incident power P).
        For collocated passive self-adjoint heating/observation, all R_i >= 0.
        Non-collocated observation (e.g., sensor displaced from heated zone) can yield
        signed R_i with sum_i R_i > 0.
    tau_modes : tuple of float
        Positive modal relaxation time constants tau_i [s].
    T0 : float
        Initial / sink temperature [K].
    """

    R_modes: Tuple[float, ...]
    tau_modes: Tuple[float, ...]
    T0: float = 298.0

    def __post_init__(self) -> None:
        if len(self.R_modes) == 0 or len(self.R_modes) != len(self.tau_modes):
            raise ValueError("R_modes and tau_modes must be non-empty and same length.")
        if any(tau <= 0.0 for tau in self.tau_modes):
            raise ValueError("All tau_modes must be strictly positive.")

    @property
    def R_cw(self) -> float:
        """Steady-state CW thermal resistance sum_i R_i [K / W]."""
        return float(sum(self.R_modes))

    @property
    def is_nonnegative_modes(self) -> bool:
        """True if all modal resistances satisfy R_i >= 0 (guaranteed convex hull)."""
        return all(r >= -1e-15 * max(1.0, abs(self.R_cw)) for r in self.R_modes)

    @property
    def initial_slope_per_W(self) -> float:
        """Initial heating rate per unit nominal power (dT/dt)|_{0+} / P = sum_i R_i / tau_i [K/(W*s)]."""
        return float(sum(r / tau for r, tau in zip(self.R_modes, self.tau_modes)))

    def temperature_rise_single_pulse(
        self,
        t: np.ndarray,
        P: float,
        t_pulse: float,
    ) -> np.ndarray:
        """Exact temperature rise Delta T(t) [K] for rectangular pulse [0, t_pulse]."""
        t_arr = np.asarray(t, dtype=float)
        if P == 0.0 or t_pulse == 0.0:
            return np.zeros_like(t_arr, dtype=float)

        out = np.zeros_like(t_arr, dtype=float)
        heating = (t_arr > 0.0) & (t_arr <= t_pulse)
        cooling = t_arr > t_pulse

        for R_i, tau_i in zip(self.R_modes, self.tau_modes):
            if R_i == 0.0:
                continue
            if np.any(heating):
                out[heating] += P * R_i * (-np.expm1(-t_arr[heating] / tau_i))
            if np.any(cooling):
                amp = P * R_i * (-math.expm1(-t_pulse / tau_i))
                out[cooling] += amp * np.exp(-(t_arr[cooling] - t_pulse) / tau_i)
        return out

    def temperature_single_pulse(
        self,
        t: np.ndarray,
        P: float,
        t_pulse: float,
    ) -> np.ndarray:
        """Absolute temperature T(t) = T0 + Delta T(t) [K]."""
        return self.T0 + self.temperature_rise_single_pulse(t, P=P, t_pulse=t_pulse)

    def end_of_pulse_rise(self, P: float, t_pulse: float) -> float:
        """Exact end-of-pulse temperature rise Delta T(t_pulse) [K]."""
        if P == 0.0 or t_pulse <= 0.0:
            return 0.0
        return float(
            sum(P * R_i * (-math.expm1(-t_pulse / tau_i)) for R_i, tau_i in zip(self.R_modes, self.tau_modes))
        )

    def mode_weights(self, t_long: float = 10e-3) -> np.ndarray:
        """Exact convex-combination weights w_i at reference pulse width t_long."""
        terms = np.array(
            [R_i * (-math.expm1(-t_long / tau_i)) for R_i, tau_i in zip(self.R_modes, self.tau_modes)],
            dtype=float,
        )
        total = float(np.sum(terms))
        if abs(total) <= 0.0:
            raise ValueError("Zero end-of-pulse response at t_long; weights undefined.")
        return terms / total

    def peak_ratio(self, t_short: float = 300e-6, t_long: float = 10e-3) -> float:
        """Exact multi-mode peak ratio R_multi = Delta T(t_short) / Delta T(t_long)."""
        dT_short = self.end_of_pulse_rise(1.0, t_short)
        dT_long = self.end_of_pulse_rise(1.0, t_long)
        if abs(dT_long) <= 0.0:
            raise ValueError("Zero response at t_long.")
        return dT_short / dT_long

    def convex_hull_bounds(
        self, t_short: float = 300e-6, t_long: float = 10e-3
    ) -> Tuple[float, float]:
        """Exact single-mode range [min_i R(tau_i), max_i R(tau_i)] bounding R_multi if R_i >= 0."""
        singles = [float(peak_ratio(tau, t_short=t_short, t_long=t_long)) for tau in self.tau_modes]
        return (min(singles), max(singles))

    def thermal_dose_single_pulse(self, P: float, t_pulse: float) -> Dict[str, float]:
        """Exact integrated thermal dose int Delta T(t) dt [K*s]."""
        if P == 0.0 or t_pulse <= 0.0:
            return {
                "during_pulse_Ks": 0.0,
                "cooling_tail_Ks": 0.0,
                "total_Ks": 0.0,
                "effective_time_at_peak_s": 0.0,
            }
        cooling_tail = sum(
            P * R_i * tau_i * (-math.expm1(-t_pulse / tau_i))
            for R_i, tau_i in zip(self.R_modes, self.tau_modes)
        )
        total = P * t_pulse * self.R_cw
        during = total - cooling_tail
        dT_pk = self.end_of_pulse_rise(P, t_pulse)
        return {
            "during_pulse_Ks": float(during),
            "cooling_tail_Ks": float(cooling_tail),
            "total_Ks": float(total),
            "effective_time_at_peak_s": float(total / dT_pk) if dT_pk != 0.0 else 0.0,
        }

    def pulse_train_end_of_pulse_rises(
        self,
        P: float,
        t_pulse: float,
        period: float,
        n_pulses: int,
    ) -> np.ndarray:
        """Exact end-of-pulse Delta T after pulse 1, 2, ..., n_pulses in a periodic train."""
        if not (0.0 < t_pulse <= period):
            raise ValueError("Require 0 < t_pulse <= period.")
        if n_pulses < 1:
            raise ValueError("n_pulses must be >= 1.")
        out = np.zeros(n_pulses, dtype=float)
        if P == 0.0:
            return out
        ks = np.arange(1, n_pulses + 1, dtype=float)
        for R_i, tau_i in zip(self.R_modes, self.tau_modes):
            dT_one = P * R_i * (-math.expm1(-t_pulse / tau_i))
            decay = math.exp(-period / tau_i)
            if decay < 1.0 - 1e-14:
                geom = (1.0 - np.power(decay, ks)) / (1.0 - decay)
            else:
                geom = ks
            out += dT_one * geom
        return out

    def residual_before_next_pulse(self, P: float, t_pulse: float, period: float) -> float:
        """Residual Delta T(period) right before pulse #2 arrives after a single pulse."""
        if period < t_pulse:
            raise ValueError("period must be >= t_pulse.")
        t_off = period - t_pulse
        return float(
            sum(
                P * R_i * (-math.expm1(-t_pulse / tau_i)) * math.exp(-t_off / tau_i)
                for R_i, tau_i in zip(self.R_modes, self.tau_modes)
            )
        )


@dataclass(frozen=True)
class TwoNodeModel:
    """Coupled 2-node thermal network (suspended membrane node 1 + SiNx support node 2).

    Governing ODEs:
        C1 * d(theta1)/dt = f1 * P(t) - G12 * (theta1 - theta2) - G10 * theta1
        C2 * d(theta2)/dt = f2 * P(t) + G12 * (theta1 - theta2) - G20 * theta2

    where:
      - C1, C2 [J/K] are node heat capacities
      - G12 [W/K] is conductance between suspended hole and SiNx support (film lateral + Kapitza)
      - G20 [W/K] is conductance from SiNx support to grid heat sink
      - G10 [W/K] is optional direct loss from node 1 to ambient/sink (e.g., linearized radiation)
      - f1, f2 [dimensionless] are fractions of nominal laser power P absorbed in nodes 1 and 2
        (f_k = power_fraction_k * absorptance_k).
    """

    C1: float
    C2: float
    G12: float
    G20: float
    f1: float
    f2: float = 0.0
    G10: float = 0.0
    T0: float = 298.0

    def __post_init__(self) -> None:
        if self.C1 <= 0.0 or self.C2 <= 0.0:
            raise ValueError("C1 and C2 must be strictly positive.")
        if self.G12 < 0.0 or self.G20 < 0.0 or self.G10 < 0.0:
            raise ValueError("Conductances must be non-negative.")
        if (self.G12 + self.G10) * (self.G12 + self.G20) - self.G12 ** 2 <= 0.0:
            raise ValueError("Conductance matrix K must be strictly positive definite.")

    def matrices(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (M, K, f_vec) of the 2-node ODE M dtheta/dt + K theta = f_vec * P."""
        M = np.array([[self.C1, 0.0], [0.0, self.C2]], dtype=float)
        K = np.array(
            [
                [self.G12 + self.G10, -self.G12],
                [-self.G12, self.G12 + self.G20],
            ],
            dtype=float,
        )
        f_vec = np.array([self.f1, self.f2], dtype=float)
        return M, K, f_vec

    def eigen_decomposition(self) -> Dict[str, object]:
        """Exact symmetric generalized eigendecomposition into 2 exponential modes.

        Modes are ordered fast-to-slow: tau_1 <= tau_2.
        """
        M, K, f_vec = self.matrices()
        inv_sqrt_M = np.diag([1.0 / math.sqrt(self.C1), 1.0 / math.sqrt(self.C2)])
        A = inv_sqrt_M @ K @ inv_sqrt_M
        eigvals, Q = np.linalg.eigh(A)
        # Order from largest eigenvalue (fastest tau) to smallest eigenvalue (slowest tau)
        order = np.argsort(eigvals)[::-1]
        eigvals = eigvals[order]
        Q = Q[:, order]
        Phi = inv_sqrt_M @ Q  # Phi^T M Phi = I, Phi^T K Phi = diag(eigvals)

        taus = tuple(float(1.0 / lam) for lam in eigvals)
        modal_drive = Phi.T @ f_vec
        R_node1 = tuple(float(Phi[0, k] * modal_drive[k] / eigvals[k]) for k in range(2))
        R_node2 = tuple(float(Phi[1, k] * modal_drive[k] / eigvals[k]) for k in range(2))

        model_node1 = MultiModeModel(R_modes=R_node1, tau_modes=taus, T0=self.T0)
        model_node2 = MultiModeModel(R_modes=R_node2, tau_modes=taus, T0=self.T0)

        # Steady-state exact check via K^{-1} f
        ss_per_W = np.linalg.solve(K, f_vec)
        return {
            "tau_modes_s": taus,
            "R_node1_K_per_W": R_node1,
            "R_node2_K_per_W": R_node2,
            "R_cw_node1_K_per_W": float(ss_per_W[0]),
            "R_cw_node2_K_per_W": float(ss_per_W[1]),
            "node1_model": model_node1,
            "node2_model": model_node2,
            "Phi": Phi,
            "eigenvalues_s_inv": eigvals,
        }

    def solve_single_pulse(
        self,
        t: np.ndarray,
        P: float,
        t_pulse: float,
    ) -> Dict[str, np.ndarray]:
        """Return exact temperature trajectories T1(t), T2(t) and rises dT1(t), dT2(t)."""
        dec = self.eigen_decomposition()
        m1: MultiModeModel = dec["node1_model"]  # type: ignore[assignment]
        m2: MultiModeModel = dec["node2_model"]  # type: ignore[assignment]
        dT1 = m1.temperature_rise_single_pulse(t, P=P, t_pulse=t_pulse)
        dT2 = m2.temperature_rise_single_pulse(t, P=P, t_pulse=t_pulse)
        return {
            "t_s": np.asarray(t, dtype=float),
            "dT1_K": dT1,
            "dT2_K": dT2,
            "T1_K": self.T0 + dT1,
            "T2_K": self.T0 + dT2,
        }

    def energy_balance_check(
        self,
        P: float,
        t_pulse: float,
        t_end: float,
        n_points: int = 4001,
    ) -> Dict[str, float]:
        """Verify global energy conservation E_in(t_end) = E_stored + E_sink over [0, t_end]."""
        t_heat = np.linspace(0.0, t_pulse, max(501, n_points // 2))
        t_cool = np.linspace(t_pulse, max(t_end, t_pulse), max(501, n_points // 2))
        if t_end <= t_pulse:
            t_grid = np.linspace(0.0, t_end, n_points)
            E_in = (self.f1 + self.f2) * P * t_end
        else:
            t_grid = np.concatenate([t_heat, t_cool[1:]])
            E_in = (self.f1 + self.f2) * P * t_pulse

        sol = self.solve_single_pulse(t_grid, P=P, t_pulse=t_pulse)
        dT1 = sol["dT1_K"]
        dT2 = sol["dT2_K"]
        E_stored = self.C1 * float(dT1[-1]) + self.C2 * float(dT2[-1])
        P_sink = self.G10 * dT1 + self.G20 * dT2
        E_sink = float(np.trapz(P_sink, t_grid))
        residual = E_in - (E_stored + E_sink)
        rel_err = abs(residual) / E_in if E_in > 0.0 else abs(residual)
        return {
            "E_in_J": float(E_in),
            "E_stored_J": float(E_stored),
            "E_sink_J": float(E_sink),
            "residual_J": float(residual),
            "relative_error": float(rel_err),
        }


def construct_cw_matched_family(
    R_cw_target: float,
    tau_fast_s: float = 2e-6,
    tau_slow_grid_s: Sequence[float] = (50e-6, 300e-6, 1e-3, 5e-3, 20e-3, 100e-3),
    f_fast_grid: Sequence[float] = (0.0, 0.25, 0.50, 0.75, 0.90, 1.0),
    t_short: float = 300e-6,
    t_long: float = 10e-3,
    pulse_period: float = 2.0,
) -> List[Dict[str, float]]:
    """Construct CW-identical 1-mode and 2-mode models with contrasting transient behavior.

    Every returned model has IDENTICAL steady-state CW thermal slope R_cw = R_cw_target [K/W],
    yet yields different 300 us / 10 ms peak ratios R and different 2 s pulse-train carryover.
    """
    if R_cw_target <= 0.0:
        raise ValueError("R_cw_target must be positive.")
    rows: List[Dict[str, float]] = []
    for tau_slow in tau_slow_grid_s:
        for f_fast in f_fast_grid:
            f_slow = 1.0 - float(f_fast)
            model = MultiModeModel(
                R_modes=(R_cw_target * float(f_fast), R_cw_target * f_slow),
                tau_modes=(float(tau_fast_s), float(tau_slow)),
            )
            R_300_10 = model.peak_ratio(t_short=t_short, t_long=t_long)
            dT_300_per_mW = model.end_of_pulse_rise(1e-3, t_short)
            dT_10_per_mW = model.end_of_pulse_rise(1e-3, t_long)
            res_2s_10ms = model.residual_before_next_pulse(1e-3, t_long, pulse_period)
            res_frac_2s = res_2s_10ms / dT_10_per_mW if dT_10_per_mW > 0.0 else 0.0
            rows.append(
                {
                    "R_cw_K_per_mW": R_cw_target * 1e-3,
                    "tau_fast_us": tau_fast_s * 1e6,
                    "tau_slow_ms": tau_slow * 1e3,
                    "f_fast": float(f_fast),
                    "f_slow": f_slow,
                    "dT_300us_K_per_mW": dT_300_per_mW,
                    "dT_10ms_K_per_mW": dT_10_per_mW,
                    "R_300us_to_10ms": R_300_10,
                    "peak_reduction_pct": 100.0 * (1.0 - R_300_10),
                    "residual_at_2s_frac_of_10ms_peak": res_frac_2s,
                }
            )
    return rows
