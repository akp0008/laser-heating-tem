"""Deterministic sensitivity analysis, physical vs assumed envelopes, and experiment design.

Strictly distinguishes parameter uncertainty categories:
  - ``measured``
  - ``literature_estimate``
  - ``fitted``
  - ``assumed_sensitivity_range``

Never invents probabilistic confidence intervals when prior distributions are unsupported.
Instead computes deterministic one-at-a-time (OAT) sweeps, full corner/envelope bounds
within physically constrained ranges vs broader sensitivity ranges, and Morris-style
normalized sensitivity indices + decision-boundary curves for follow-up experiments.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple
import math
import numpy as np


@dataclass(frozen=True)
class ParameterSpec:
    """Structured parameter definition matching theory/parameters_table.json conventions."""

    name: str
    symbol: str
    nominal: float
    low: float
    high: float
    unit: str
    category: str  # "measured", "literature_estimate", "fitted", "assumed_sensitivity_range"
    description: str = ""
    source: str = ""

    def __post_init__(self) -> None:
        if not (self.low <= self.nominal <= self.high):
            raise ValueError(
                f"Parameter {self.name!r}: require low <= nominal <= high, "
                f"got ({self.low}, {self.nominal}, {self.high})."
            )
        valid_cats = {
            "measured",
            "literature_estimate",
            "fitted",
            "assumed_sensitivity_range",
        }
        if self.category not in valid_cats:
            raise ValueError(
                f"Parameter {self.name!r} has invalid category {self.category!r}; "
                f"must be one of {sorted(valid_cats)}."
            )


def one_at_a_time_tornado(
    params: Sequence[ParameterSpec],
    evaluate_fn: Callable[[Dict[str, float]], Dict[str, float]],
    output_keys: Sequence[str],
) -> List[Dict[str, object]]:
    """Deterministic one-at-a-time (OAT) parameter sensitivity sweep across [low, high].

    For each parameter p with low < high, evaluates the model at nominal, at p=low,
    and at p=high (all other parameters held at nominal), recording signed swings and
    normalized log-sensitivity elasticity (d ln y / d ln p) when applicable.
    """
    base = {p.name: p.nominal for p in params}
    base_out = evaluate_fn(base)

    rows: List[Dict[str, object]] = []
    for p in params:
        if p.low == p.high:
            continue
        d_low = dict(base)
        d_low[p.name] = p.low
        out_low = evaluate_fn(d_low)

        d_high = dict(base)
        d_high[p.name] = p.high
        out_high = evaluate_fn(d_high)

        row: Dict[str, object] = {
            "parameter": p.name,
            "symbol": p.symbol,
            "category": p.category,
            "unit": p.unit,
            "nominal": p.nominal,
            "low": p.low,
            "high": p.high,
        }
        for key in output_keys:
            y0 = float(base_out[key])
            yl = float(out_low[key])
            yh = float(out_high[key])
            span = abs(yh - yl)
            row[f"{key}_nominal"] = y0
            row[f"{key}_at_low"] = yl
            row[f"{key}_at_high"] = yh
            row[f"{key}_min"] = min(yl, yh, y0)
            row[f"{key}_max"] = max(yl, yh, y0)
            row[f"{key}_span"] = span
            row[f"{key}_rel_span"] = span / abs(y0) if y0 != 0.0 else float("nan")
            # Local central-difference logarithmic elasticity if positive
            if p.low > 0.0 and p.high > 0.0 and yl > 0.0 and yh > 0.0:
                row[f"{key}_log_elasticity"] = math.log(yh / yl) / math.log(p.high / p.low)
            else:
                row[f"{key}_log_elasticity"] = float("nan")
        rows.append(row)
    return rows


def deterministic_envelope_lhs(
    params: Sequence[ParameterSpec],
    evaluate_fn: Callable[[Dict[str, float]], Dict[str, float]],
    output_keys: Sequence[str],
    n_samples: int = 256,
    seed: int = 20260209,
    include_categories: Optional[Iterable[str]] = None,
    log_scale_params: Optional[Iterable[str]] = None,
    include_extremes: bool = True,
) -> Dict[str, object]:
    """Deterministic Latin-Hypercube + extreme-corner envelope exploration.

    IMPORTANT: This computes deterministic min/max reachable ENVELOPES over the
    parameter box (not probabilistic confidence intervals!). Restricting
    ``include_categories`` separates physically constrained envelopes
    (e.g., ``{"measured", "literature_estimate"}``) from broader assumed sensitivity
    envelopes (adding ``"assumed_sensitivity_range"`` or ``"fitted"``).
    """
    allowed = set(include_categories) if include_categories is not None else None
    log_set = set(log_scale_params) if log_scale_params is not None else set()

    rng = np.random.default_rng(seed)
    varying = [
        p for p in params if (p.low < p.high) and (allowed is None or p.category in allowed)
    ]
    fixed = {p.name: p.nominal for p in params}

    # Build Latin-Hypercube design in [0, 1]^d
    d = len(varying)
    U = np.empty((n_samples, d), dtype=float)
    for j in range(d):
        perm = rng.permutation(n_samples)
        U[:, j] = (perm + rng.random(n_samples)) / n_samples

    samples: List[Dict[str, float]] = [dict(fixed)]  # Always include nominal
    for i in range(n_samples):
        pt = dict(fixed)
        for j, p in enumerate(varying):
            u = float(U[i, j])
            if p.name in log_set and p.low > 0.0:
                pt[p.name] = math.exp(math.log(p.low) + u * math.log(p.high / p.low))
            else:
                pt[p.name] = p.low + u * (p.high - p.low)
        samples.append(pt)

    if include_extremes and d > 0:
        # Include all-low and all-high corners plus 2*d OAT endpoints
        all_lo = dict(fixed)
        all_hi = dict(fixed)
        for p in varying:
            all_lo[p.name] = p.low
            all_hi[p.name] = p.high
            p_lo = dict(fixed)
            p_lo[p.name] = p.low
            p_hi = dict(fixed)
            p_hi[p.name] = p.high
            samples.extend([p_lo, p_hi])
        samples.extend([all_lo, all_hi])

    records: List[Dict[str, float]] = []
    for pt in samples:
        out = evaluate_fn(pt)
        rec = dict(pt)
        for key in output_keys:
            rec[key] = float(out[key])
        records.append(rec)

    summary: Dict[str, Dict[str, float]] = {}
    for key in output_keys:
        vals = np.array([r[key] for r in records], dtype=float)
        summary[key] = {
            "nominal": float(records[0][key]),
            "envelope_min": float(np.min(vals)),
            "envelope_max": float(np.max(vals)),
            "median_of_box": float(np.median(vals)),
            "p10_of_box": float(np.percentile(vals, 10.0)),
            "p90_of_box": float(np.percentile(vals, 90.0)),
        }

    return {
        "n_evaluations": len(records),
        "varying_parameters": [p.name for p in varying],
        "categories_included": sorted(allowed) if allowed is not None else "all",
        "summary": summary,
        "records": records,
    }


def pulse_width_experiment_design_curves(
    evaluate_peak_fn: Callable[[float, float], float],
    pulse_widths_s: np.ndarray,
    P_ref_W: float = 9.2e-3,
    t_ref_s: float = 10e-3,
    P_max_safe_W: Optional[float] = None,
) -> Dict[str, np.ndarray]:
    """Compare fixed-power vs fixed-energy pulse-width sweep signatures for experiment design.

    - Fixed-power protocol: P(t_p) = P_ref_W -> directly measures the step response
      Delta T(t_p) / Delta T(t_ref), cleanly separating tau_fast from tau_slow!
    - Fixed-energy protocol: P(t_p) = P_ref_W * (t_ref_s / t_p) (optionally clipped at
      P_max_safe_W) -> shows how maintaining constant pulse energy drives peak temperature
      and intensity upward as 1/t_p whenever t_p >> tau!
    """
    tp = np.asarray(pulse_widths_s, dtype=float)
    dT_fixed_P = np.array([evaluate_peak_fn(P_ref_W, float(t)) for t in tp], dtype=float)

    P_fixed_E = P_ref_W * (t_ref_s / tp)
    if P_max_safe_W is not None:
        P_fixed_E_clipped = np.minimum(P_fixed_E, P_max_safe_W)
    else:
        P_fixed_E_clipped = P_fixed_E
    dT_fixed_E = np.array(
        [evaluate_peak_fn(float(p), float(t)) for p, t in zip(P_fixed_E_clipped, tp)],
        dtype=float,
    )

    dT_ref = float(evaluate_peak_fn(P_ref_W, t_ref_s))
    return {
        "pulse_widths_s": tp,
        "P_fixed_power_W": np.full_like(tp, P_ref_W),
        "dT_fixed_power_K": dT_fixed_P,
        "ratio_fixed_power": dT_fixed_P / dT_ref if dT_ref > 0.0 else np.zeros_like(tp),
        "P_fixed_energy_W": P_fixed_E,
        "P_fixed_energy_clipped_W": P_fixed_E_clipped,
        "dT_fixed_energy_K": dT_fixed_E,
        "ratio_fixed_energy": dT_fixed_E / dT_ref if dT_ref > 0.0 else np.zeros_like(tp),
    }
