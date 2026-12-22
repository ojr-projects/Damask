"""Shared low-level mathematical and validation helpers for Damask."""

from __future__ import annotations

import math

import numpy as np
from scipy import special


def _validate_alpha(alpha: float) -> float:
    """Validate significance level alpha in (0, 1]."""
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float, np.number)):
        raise ValueError(f"alpha must be a real number in (0, 1], got {alpha!r}")
    a = float(alpha)
    if not math.isfinite(a) or not (0.0 < a <= 1.0):
        raise ValueError(f"alpha must lie in (0, 1], got {alpha!r}")
    return a


def _norm_two_sided_p(z: np.ndarray) -> np.ndarray:
    """Accurate two-sided standard normal p-value preserving NaN entries."""
    z_arr = np.asarray(z, dtype=np.float64)
    return special.erfc(np.abs(z_arr) / math.sqrt(2.0))


def _cell_deviance(obs: np.ndarray, exp: np.ndarray) -> np.ndarray:
    """Elementwise Poisson deviance contribution ``2 * (n log(n/m) - (n - m))``."""
    o = np.asarray(obs, dtype=np.float64)
    e = np.asarray(exp, dtype=np.float64)
    out = np.zeros_like(o, dtype=np.float64)
    pos_o = o > 0.0
    pos_e = e > 0.0

    both = pos_o & pos_e
    if np.any(both):
        out[both] = 2.0 * (o[both] * np.log(o[both] / e[both]) - (o[both] - e[both]))

    only_o = pos_o & (~pos_e)
    if np.any(only_o):
        out[only_o] = np.inf

    only_e = (~pos_o) & pos_e
    if np.any(only_e):
        out[only_e] = 2.0 * e[only_e]

    return out


def _g2_masked(
    obs: np.ndarray,
    exp: np.ndarray,
    active_mask: np.ndarray | None = None,
) -> float:
    """Exact Poisson deviance ``G^2`` summed over active cells."""
    obs_arr = np.asarray(obs, dtype=np.float64)
    exp_arr = np.asarray(exp, dtype=np.float64)
    if active_mask is None:
        o = obs_arr.ravel()
        e = exp_arr.ravel()
    else:
        act = np.asarray(active_mask, dtype=bool).ravel()
        if not np.any(act):
            return 0.0
        o = obs_arr.ravel()[act]
        e = exp_arr.ravel()[act]
    vals = _cell_deviance(o, e)
    return float(np.sum(vals))
