"""Multiplicity control and exploration-threshold summaries for Damask.

Implements the full suite of multiple-testing procedures specified in
``source_data/sparse_kmer_lattice_tests_proposal.md`` §6 and
``docs/IMPLEMENTATION_PLAN.md`` v1.2:

- :func:`holm_adjust`: global Holm (1979) step-down FWER control under arbitrary
  dependence.
- :func:`order_budget_holm`: order-weighted Holm splitting
  ``alpha = sum_r alpha_r`` across distinct mask orders so high orders do not
  dominate the testing budget.
- :func:`bh_adjust`: Benjamini–Hochberg (1995) step-up FDR control.
- :func:`tarone_fwer`: Tarone (1990) discrete FWER pruning (single-step
  Bonferroni–Tarone and step-down Tarone–Holm), enforcing ``mid_p_used=False``
  and ``p_min <= p_values + 1e-12`` in strict ``"exact"`` mode and emitting a
  ``UserWarning`` in ``"asymptotic"`` mode.
- :func:`meinshausen_mask_then_word`: fixed-share hierarchical mask-then-word
  FWER control (Meinshausen 2008) — **never** gate order ``r`` on order
  ``r - 1``, because pure higher-order interactions have flat lower-order
  margins.
- :func:`westfall_young_max_t`: Westfall–Young (1993) max-T permutation FWER
  control consuming :class:`damask.types.MaxTAccumulator`.
- :func:`exploration_summary`: computes raw and Tarone family sizes plus
  Bonferroni, Holm, BH, and optional order-budget cutoffs for plotting raw
  p-value exploration landscapes without filtering rows.
"""

from __future__ import annotations

import math
import warnings
from typing import Literal

import numpy as np

from damask.types import MaxTAccumulator, MultiplicitySummary

TaroneMode = Literal["exact", "asymptotic"]

_TARONE_PMIN_TOL: float = 1e-12


# ---------------------------------------------------------------------------
# Internal validation & core helpers
# ---------------------------------------------------------------------------
def _validate_alpha(alpha: float) -> float:
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float, np.number)):
        raise ValueError(f"alpha must be a real number in (0, 1], got {alpha!r}")
    a = float(alpha)
    if not math.isfinite(a) or not (0.0 < a <= 1.0):
        raise ValueError(f"alpha must lie in (0, 1], got {alpha!r}")
    return a


def _validate_p_array(arr: np.ndarray, name: str = "p_values") -> np.ndarray:
    raw = np.asarray(arr)
    if raw.dtype == np.bool_:
        raise TypeError(f"{name} must contain floating-point probabilities, not bool")
    p = np.asarray(raw, dtype=np.float64)
    if p.ndim != 1:
        raise ValueError(f"{name} must be a 1D array, got shape={p.shape}")
    if p.size > 0:
        if np.any(np.isinf(p)):
            raise ValueError(f"{name} must not contain +/-inf")
        finite = p[~np.isnan(p)]
        if finite.size > 0 and (np.any(finite < 0.0) or np.any(finite > 1.0)):
            raise ValueError(f"Finite entries of {name} must lie in [0, 1]")
    return p


def _validate_int_1d(arr: np.ndarray, expected_len: int, name: str) -> np.ndarray:
    out = np.asarray(arr)
    if out.ndim != 1:
        raise ValueError(f"{name} must be a 1D array, got shape={out.shape}")
    if len(out) != expected_len:
        raise ValueError(
            f"{name} length ({len(out)}) must match expected length ({expected_len})"
        )
    if out.size > 0:
        if out.dtype == np.bool_ or not np.issubdtype(out.dtype, np.integer):
            raise TypeError(f"{name} must have an integer dtype, got {out.dtype}")
    return out.astype(np.int64, copy=False)


def _holm_sorted(p_sorted: np.ndarray, alpha: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Run Holm step-down on a 1D ascending finite array of p-values.

    Returns ``(adj_sorted, rej_sorted, holm_cutoff_p)``.
    """
    m = len(p_sorted)
    if m == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=bool), alpha
    mult = np.arange(m, 0, -1, dtype=np.float64)
    cummax = np.maximum.accumulate(p_sorted * mult)
    adj_sorted = np.minimum(1.0, cummax)
    # Using cummax <= alpha (rather than adj_sorted <= alpha) stays exact even
    # at alpha == 1.0 where raw adjusted values > 1.0 were clipped to 1.0.
    rej_sorted = cummax <= alpha
    k_star = int(rej_sorted.sum())
    holm_cutoff_p = alpha / max(m - k_star, 1)
    return adj_sorted, rej_sorted, holm_cutoff_p


def _bh_sorted(p_sorted: np.ndarray, alpha: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Run Benjamini-Hochberg step-up on a 1D ascending finite array of p-values.

    Returns ``(adj_sorted, rej_sorted, bh_cutoff_p)``.
    """
    m = len(p_sorted)
    if m == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=bool), alpha
    ranks = np.arange(1, m + 1, dtype=np.float64)
    raw_adj = p_sorted * (m / ranks)
    cummin = np.minimum.accumulate(raw_adj[::-1])[::-1]
    adj_sorted = np.minimum(1.0, cummin)
    rej_sorted = cummin <= alpha
    k_star = int(rej_sorted.sum())
    bh_cutoff_p = alpha * max(k_star, 1) / m
    return adj_sorted, rej_sorted, bh_cutoff_p


def _compute_tarone_threshold(
    p_min_valid: np.ndarray,
    alpha: float,
) -> tuple[int, np.ndarray]:
    """Compute exact Tarone denominator R and boolean testable mask on finite p_min.

    ``R = min { k >= 1 : |{i : p_min[i] < alpha / k}| <= k }``; if the resulting
    testable set ``T = {i : p_min[i] < alpha / R}`` is empty (including when
    ``len(p_min_valid) == 0``), returns ``(0, all-False)``.

    Runs in O(m log m) via sorting: for sorted ``s``, ``|{i : s[i] < alpha/k}| <= k``
    holds iff ``k == m`` or ``s[k] >= alpha / k``.
    """
    m = len(p_min_valid)
    if m == 0:
        return 0, np.empty(0, dtype=bool)
    s = np.sort(p_min_valid)
    if m == 1:
        k_hat = 1
    else:
        k_vals = np.arange(1, m, dtype=np.float64)
        hits = np.flatnonzero(s[1:] >= (alpha / k_vals))
        k_hat = int(hits[0]) + 1 if hits.size > 0 else m
    testable = p_min_valid < (alpha / k_hat)
    if not np.any(testable):
        return 0, testable
    return k_hat, testable


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def holm_adjust(
    p_values: np.ndarray,
    alpha: float = 0.05,
) -> tuple[np.ndarray, np.ndarray, MultiplicitySummary]:
    """Holm (1979) step-down FWER adjustment valid under arbitrary dependence.

    Parameters
    ----------
    p_values:
        1D array of raw p-values in ``[0, 1]`` (``NaN`` entries are preserved as
        ``NaN``, marked ``rejected=False``, and excluded from the denominator).
    alpha:
        Target family-wise error rate in ``(0, 1]``.

    Returns
    -------
    p_adj, rejected, summary:
        Adjusted p-values, boolean rejection indicators, and
        :class:`MultiplicitySummary`.
    """
    a = _validate_alpha(alpha)
    p = _validate_p_array(p_values, "p_values")

    valid_mask = ~np.isnan(p)
    m = int(valid_mask.sum())
    p_adj = np.full(p.shape, np.nan, dtype=np.float64)
    rejected = np.zeros(p.shape, dtype=bool)

    if m == 0:
        summary = MultiplicitySummary(
            family_size_raw=0,
            family_size_tarone=None,
            bonferroni_p=a,
            holm_cutoff_p=a,
            bh_cutoff_p=None,
            order_budgets=None,
        )
        return p_adj, rejected, summary

    valid_idx = np.flatnonzero(valid_mask)
    p_valid = p[valid_idx]
    order = np.argsort(p_valid, kind="mergesort")
    adj_sorted, rej_sorted, holm_cutoff_p = _holm_sorted(p_valid[order], a)

    target_idx = valid_idx[order]
    p_adj[target_idx] = adj_sorted
    rejected[target_idx] = rej_sorted

    summary = MultiplicitySummary(
        family_size_raw=m,
        family_size_tarone=None,
        bonferroni_p=a / m,
        holm_cutoff_p=holm_cutoff_p,
        bh_cutoff_p=None,
        order_budgets=None,
    )
    return p_adj, rejected, summary


def order_budget_holm(
    p_values: np.ndarray,
    orders: np.ndarray,
    alpha: float = 0.05,
    weights: dict[int, float] | None = None,
) -> tuple[np.ndarray, np.ndarray, MultiplicitySummary]:
    """Order-budgeted Holm FWER control splitting ``alpha = sum_r alpha_r``.

    Splits the global FWER budget ``alpha`` across distinct mask orders (equal
    split ``alpha / n_orders`` by default, or custom non-negative weights
    normalised to sum to 1), applies Holm within each order ``r`` at level
    ``alpha_r = w_r * alpha``, and maps within-order adjusted p-values to the
    global scale via ``p_adj_global = min(1.0, p_adj_order / w_r)``.

    Because every order ``r`` is tested unconditionally at ``alpha_r`` with
    ``sum_r alpha_r = alpha``, FWER ``<= alpha`` holds under arbitrary
    dependence both within and across orders without gating order ``r`` on
    order ``r - 1``.
    """
    a = _validate_alpha(alpha)
    p = _validate_p_array(p_values, "p_values")
    ord_arr = _validate_int_1d(orders, len(p), "orders")

    valid_mask = ~np.isnan(p)
    m = int(valid_mask.sum())
    p_adj = np.full(p.shape, np.nan, dtype=np.float64)
    rejected = np.zeros(p.shape, dtype=bool)

    present_orders = sorted({int(r) for r in ord_arr[valid_mask]})

    # Validate & normalise weights
    norm_weights: dict[int, float]
    if weights is not None:
        if len(weights) == 0:
            raise ValueError("weights must be a non-empty mapping when provided")
        clean_w: dict[int, float] = {}
        for k, v in weights.items():
            if isinstance(k, bool) or not isinstance(k, (int, np.integer)):
                raise TypeError(f"Order key in weights must be an int, got {k!r}")
            if isinstance(v, bool) or not isinstance(v, (int, float, np.number)):
                raise ValueError(f"Weight for order {k} must be a real number, got {v!r}")
            fv = float(v)
            if not math.isfinite(fv) or fv < 0.0:
                raise ValueError(f"Weight for order {k} must be finite and >= 0, got {v!r}")
            clean_w[int(k)] = fv
        total_w = sum(clean_w.values())
        if total_w <= 0.0:
            raise ValueError("weights must have strictly positive sum")
        missing = [r for r in present_orders if r not in clean_w]
        if missing:
            raise ValueError(f"weights missing present order(s): {missing}")
        norm_weights = {r: w / total_w for r, w in sorted(clean_w.items())}
    else:
        if len(present_orders) == 0:
            norm_weights = {}
        else:
            eq_w = 1.0 / len(present_orders)
            norm_weights = {r: eq_w for r in present_orders}

    order_budgets = {r: a * w for r, w in norm_weights.items()}

    if m == 0:
        summary = MultiplicitySummary(
            family_size_raw=0,
            family_size_tarone=None,
            bonferroni_p=a,
            holm_cutoff_p=a,
            bh_cutoff_p=None,
            order_budgets=order_budgets,
        )
        return p_adj, rejected, summary

    order_cutoffs: list[float] = []
    for r in present_orders:
        w_r = norm_weights[r]
        alpha_r = order_budgets[r]
        idx_r = np.flatnonzero(valid_mask & (ord_arr == r))
        if w_r == 0.0:
            p_adj[idx_r] = 1.0
            rejected[idx_r] = False
            continue
        p_r = p[idx_r]
        sort_r = np.argsort(p_r, kind="mergesort")
        adj_r, rej_r, cutoff_r = _holm_sorted(p_r[sort_r], alpha_r)
        target_r = idx_r[sort_r]
        p_adj[target_r] = np.minimum(1.0, adj_r / w_r)
        rejected[target_r] = rej_r
        order_cutoffs.append(cutoff_r)

    holm_cutoff_p = min(order_cutoffs) if order_cutoffs else a / m
    summary = MultiplicitySummary(
        family_size_raw=m,
        family_size_tarone=None,
        bonferroni_p=a / m,
        holm_cutoff_p=holm_cutoff_p,
        bh_cutoff_p=None,
        order_budgets=order_budgets,
    )
    return p_adj, rejected, summary


def bh_adjust(
    p_values: np.ndarray,
    alpha: float = 0.05,
) -> tuple[np.ndarray, np.ndarray, MultiplicitySummary]:
    """Benjamini–Hochberg (1995) step-up FDR adjustment.

    Preserves ``NaN`` entries as ``NaN`` (``rejected=False``), guarantees
    adjusted p-values are monotone non-decreasing in sorted raw p-values, and
    populates ``summary.bh_cutoff_p``.
    """
    a = _validate_alpha(alpha)
    p = _validate_p_array(p_values, "p_values")

    valid_mask = ~np.isnan(p)
    m = int(valid_mask.sum())
    p_adj = np.full(p.shape, np.nan, dtype=np.float64)
    rejected = np.zeros(p.shape, dtype=bool)

    if m == 0:
        summary = MultiplicitySummary(
            family_size_raw=0,
            family_size_tarone=None,
            bonferroni_p=a,
            holm_cutoff_p=a,
            bh_cutoff_p=a,
            order_budgets=None,
        )
        return p_adj, rejected, summary

    valid_idx = np.flatnonzero(valid_mask)
    p_valid = p[valid_idx]
    order = np.argsort(p_valid, kind="mergesort")
    p_sorted = p_valid[order]

    adj_sorted, rej_sorted, bh_cutoff_p = _bh_sorted(p_sorted, a)
    _, _, holm_cutoff_p = _holm_sorted(p_sorted, a)

    target_idx = valid_idx[order]
    p_adj[target_idx] = adj_sorted
    rejected[target_idx] = rej_sorted

    summary = MultiplicitySummary(
        family_size_raw=m,
        family_size_tarone=None,
        bonferroni_p=a / m,
        holm_cutoff_p=holm_cutoff_p,
        bh_cutoff_p=bh_cutoff_p,
        order_budgets=None,
    )
    return p_adj, rejected, summary


def tarone_fwer(
    p_values: np.ndarray,
    p_min: np.ndarray,
    alpha: float = 0.05,
    *,
    mode: TaroneMode = "exact",
    mid_p_used: bool = False,
    step_down: bool = True,
) -> tuple[np.ndarray, np.ndarray, MultiplicitySummary]:
    """Tarone (1990) discrete FWER pruning (single-step or step-down Tarone–Holm).

    Computes the exact Tarone threshold:

    .. math::

        R = \\min \\{ k \\ge 1 : |\\{i : p_{\\min, i} < \\alpha / k\\}| \\le k \\},
        \\qquad
        T = \\{i : p_{\\min, i} < \\alpha / R\\}.

    Hypotheses outside ``T`` cannot reach significance and are assigned
    ``p_adj = 1.0`` and ``rejected = False`` (while ``NaN`` entries in
    ``p_values`` remain ``NaN``). Because ``T`` depends only on deterministic
    margin-conditioned minimum p-values ``p_min`` (and never on observed
    ``p_values``) with ``|T| <= R``:

    - Single-step (``step_down=False``): ``p_adj[i] = min(1.0, R * p[i])`` for
      ``i in T`` controls FWER ``<= alpha`` under arbitrary dependence.
    - Step-down Tarone–Holm (``step_down=True``): applies Holm step-down over
      the pre-screened testable family ``T`` (multipliers ``|T|, |T|-1, ..., 1``),
      which is identical to recomputing Tarone's threshold on remaining subsets
      of ``T`` (since every ``i in T`` satisfies ``p_min[i] < alpha / R <= alpha / |T|``)
      and strictly controls FWER ``<= alpha`` under arbitrary dependence.

    Parameters
    ----------
    p_values:
        1D array of observed p-values in ``[0, 1]`` (may contain ``NaN``).
    p_min:
        1D array of minimum attainable p-values in ``[0, 1]`` matching
        ``p_values`` in shape. If an entry has finite ``p_values[i]`` and
        ``NaN`` ``p_min[i]``, it is conservatively treated as unprunable
        (``p_min_eff = 0.0``).
    alpha:
        Target FWER in ``(0, 1]``.
    mode:
        ``"exact"`` (strictly valid conditional exact tests; forbids
        ``mid_p_used=True`` and checks ``p_min <= p_values + 1e-12``) or
        ``"asymptotic"`` (emits ``UserWarning`` noting approximate validity).
    mid_p_used:
        Must be ``False`` when ``mode == "exact"`` (raises ``ValueError``).
    step_down:
        If ``True`` (default), use step-down Tarone–Holm on ``T``; otherwise
        use single-step Bonferroni–Tarone ``min(1.0, R * p)``.
    """
    a = _validate_alpha(alpha)
    if mode not in ("exact", "asymptotic"):
        raise ValueError(f"Invalid Tarone mode: {mode!r}; expected 'exact' or 'asymptotic'")
    if mode == "exact" and mid_p_used:
        raise ValueError(
            "Tarone pruning in mode='exact' is invalid when mid_p_used=True; "
            "mid-p values violate the strict FWER bound required by Tarone's theorem."
        )
    if mode == "asymptotic":
        warnings.warn(
            "Tarone pruning in mode='asymptotic' is an approximation; "
            "Tarone FWER control is only strictly valid for conditional exact tests.",
            UserWarning,
            stacklevel=2,
        )

    p = _validate_p_array(p_values, "p_values")
    pm = _validate_p_array(p_min, "p_min")
    if pm.shape != p.shape:
        raise ValueError(
            f"p_min shape {pm.shape} must match p_values shape {p.shape}"
        )

    if mode == "exact":
        both_finite = (~np.isnan(p)) & (~np.isnan(pm))
        if np.any(both_finite) and np.any(pm[both_finite] > p[both_finite] + _TARONE_PMIN_TOL):
            raise ValueError(
                "In mode='exact', all finite (p_min, p_values) pairs must satisfy "
                "p_min <= p_values + 1e-12"
            )

    valid_mask = ~np.isnan(p)
    m = int(valid_mask.sum())
    p_adj = np.full(p.shape, np.nan, dtype=np.float64)
    rejected = np.zeros(p.shape, dtype=bool)

    if m == 0:
        summary = MultiplicitySummary(
            family_size_raw=0,
            family_size_tarone=0,
            bonferroni_p=a,
            holm_cutoff_p=a,
            bh_cutoff_p=None,
            order_budgets=None,
        )
        return p_adj, rejected, summary

    valid_idx = np.flatnonzero(valid_mask)
    p_valid = p[valid_idx]
    pm_valid = pm[valid_idx]
    # Conservatively treat missing p_min on finite p_values as 0.0 (never pruned).
    pm_eff = np.where(np.isnan(pm_valid), 0.0, pm_valid)

    R, testable = _compute_tarone_threshold(pm_eff, a)
    n_testable = int(testable.sum())

    # Default all valid entries to untestable (p_adj = 1.0, rejected = False).
    p_adj[valid_idx] = 1.0

    if R == 0 or n_testable == 0:
        summary = MultiplicitySummary(
            family_size_raw=m,
            family_size_tarone=0,
            bonferroni_p=a / max(R, 1),
            holm_cutoff_p=a / max(R, 1),
            bh_cutoff_p=None,
            order_budgets=None,
        )
        return p_adj, rejected, summary

    test_idx = valid_idx[testable]
    p_test = p[test_idx]

    if step_down:
        order = np.argsort(p_test, kind="mergesort")
        adj_sorted, rej_sorted, holm_cutoff_p = _holm_sorted(p_test[order], a)
        target_idx = test_idx[order]
        p_adj[target_idx] = adj_sorted
        rejected[target_idx] = rej_sorted
    else:
        scaled = p_test * float(R)
        p_adj[test_idx] = np.minimum(1.0, scaled)
        rejected[test_idx] = scaled <= a
        holm_cutoff_p = a / R

    summary = MultiplicitySummary(
        family_size_raw=m,
        family_size_tarone=n_testable,
        bonferroni_p=a / max(R, 1),
        holm_cutoff_p=holm_cutoff_p,
        bh_cutoff_p=None,
        order_budgets=None,
    )
    return p_adj, rejected, summary


def meinshausen_mask_then_word(
    mask_p_values: np.ndarray,
    word_p_values: np.ndarray,
    word_mask_idx: np.ndarray,
    alpha: float = 0.05,
    *,
    mask_weights: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, MultiplicitySummary]:
    """Fixed-share hierarchical mask-then-word FWER control (Meinshausen 2008).

    **Important architectural rule (Proposal §6):**
    Gating a mask's words on that mask's T1 goodness-of-fit test is valid.
    Gating order ``r`` on rejections at order ``r - 1`` is **FORBIDDEN** because
    pure higher-order signals have flat lower-order margins and would be
    systematically missed.

    Mathematical FWER guarantee (global AND partial nulls, arbitrary dependence)
    ---------------------------------------------------------------------------
    Each mask ``m`` receives a fixed weight ``w_m >= 0`` (``sum_m w_m = 1``)
    and budget ``alpha_m = w_m * alpha``:

    1. **Mask gate:** Mask ``m`` is rejected iff ``mask_p_values[m] <= alpha_m``.
       Notice that mask budgets are **NOT** recycled sideways to sibling masks
       upon mask rejection, because rejecting a non-null mask does not exclude
       null words inside that mask; recycling ``w_m`` sideways while also
       spending ``w_m * alpha`` on words inside mask ``m`` would double-spend
       ``alpha`` and violate FWER under partial nulls.
    2. **Within-mask word Holm:** Within each rejected mask ``m``, Holm
       step-down is applied to all valid words belonging to mask ``m`` at level
       ``alpha_m = w_m * alpha``. Because leaf words have no children beneath
       them, recycling within mask ``m`` is strictly valid.

    Therefore, for any partition into completely null masks ``M_0`` and
    non-null masks ``M_1``:

    - Each ``m in M_0`` contributes at most ``Pr(p_mask[m] <= w_m * alpha) <= w_m * alpha``.
    - Each ``m in M_1`` contributes at most ``Pr(Holm_m at w_m * alpha falsely rejects a word) <= w_m * alpha``.
    - Total ``FWER <= sum_{m in M_0} w_m * alpha + sum_{m in M_1} w_m * alpha = alpha``
      under arbitrary dependence.

    Word-level adjusted p-values are mapped onto the global ``[0, 1]`` scale as
    ``word_p_adj[j] = min(1.0, max(mask_p_values[m], word_holm_within[j]) / w_m)``
    (or ``1.0`` if ``w_m == 0``), preserving ``NaN`` entries.

    Returns
    -------
    mask_rejected, word_p_adj, word_rejected, summary
    """
    a = _validate_alpha(alpha)
    mp = _validate_p_array(mask_p_values, "mask_p_values")
    wp = _validate_p_array(word_p_values, "word_p_values")
    w_midx = _validate_int_1d(word_mask_idx, len(wp), "word_mask_idx")

    n_masks = len(mp)
    if w_midx.size > 0 and (np.any(w_midx < 0) or np.any(w_midx >= n_masks)):
        raise ValueError(
            f"word_mask_idx entries must lie in [0, {n_masks}), "
            f"got range [{int(w_midx.min())}, {int(w_midx.max())}]"
        )

    mask_valid = ~np.isnan(mp)
    n_valid_masks = int(mask_valid.sum())
    word_valid = ~np.isnan(wp)
    m_words = int(word_valid.sum())

    # Validate & normalise mask weights
    if mask_weights is not None:
        raw_mw = np.asarray(mask_weights)
        if raw_mw.dtype == np.bool_:
            raise TypeError("mask_weights must be numeric, not bool")
        mw = np.asarray(raw_mw, dtype=np.float64)
        if mw.ndim != 1 or len(mw) != n_masks:
            raise ValueError(
                f"mask_weights must be 1D with length {n_masks}, got shape={mw.shape}"
            )
        if mw.size > 0:
            if not np.all(np.isfinite(mw)) or np.any(mw < 0.0):
                raise ValueError("mask_weights must be finite and non-negative")
            total_mw = float(mw.sum())
            if total_mw <= 0.0:
                raise ValueError("mask_weights must have strictly positive sum")
            norm_mw = mw / total_mw
        else:
            norm_mw = np.empty(0, dtype=np.float64)
    else:
        norm_mw = np.zeros(n_masks, dtype=np.float64)
        if n_valid_masks > 0:
            norm_mw[mask_valid] = 1.0 / n_valid_masks

    mask_rejected = np.zeros(n_masks, dtype=bool)
    word_p_adj = np.full(wp.shape, np.nan, dtype=np.float64)
    word_rejected = np.zeros(wp.shape, dtype=bool)

    if n_masks > 0:
        pos_w = mask_valid & (norm_mw > 0.0)
        mask_rejected[pos_w] = mp[pos_w] <= (norm_mw[pos_w] * a)

    # Group valid words by mask index in O(N_words log N_words)
    valid_word_idx = np.flatnonzero(word_valid)
    if valid_word_idx.size > 0:
        w_m = w_midx[valid_word_idx]
        group_order = np.argsort(w_m, kind="mergesort")
        sorted_w_idx = valid_word_idx[group_order]
        sorted_m = w_m[group_order]
        split_pts = np.flatnonzero(np.diff(sorted_m)) + 1
        starts = np.concatenate(([0], split_pts))
        ends = np.concatenate((split_pts, [len(sorted_m)]))

        for start, end in zip(starts, ends):
            m_id = int(sorted_m[start])
            idx_m = sorted_w_idx[start:end]
            if not mask_valid[m_id]:
                # Mask p-value is NaN: cannot pass gate; keep word_p_adj as NaN.
                continue
            w_val = float(norm_mw[m_id])
            if w_val == 0.0:
                word_p_adj[idx_m] = 1.0
                word_rejected[idx_m] = False
                continue

            alpha_m = w_val * a
            p_m_words = wp[idx_m]
            sort_m = np.argsort(p_m_words, kind="mergesort")
            p_sorted_m = p_m_words[sort_m]
            # Unclipped cumulative max for exact global scaling before clamping to 1.0
            k_m = len(p_sorted_m)
            mult_m = np.arange(k_m, 0, -1, dtype=np.float64)
            cummax_m = np.maximum.accumulate(p_sorted_m * mult_m)

            gate_scaled = mp[m_id] / w_val
            word_scaled = cummax_m / w_val
            global_adj = np.minimum(1.0, np.maximum(gate_scaled, word_scaled))

            target_m = idx_m[sort_m]
            word_p_adj[target_m] = global_adj
            if mask_rejected[m_id]:
                word_rejected[target_m] = cummax_m <= alpha_m

    if m_words == 0:
        holm_cutoff_p = a
    else:
        _, _, holm_cutoff_p = _holm_sorted(np.sort(wp[valid_word_idx]), a)

    summary = MultiplicitySummary(
        family_size_raw=m_words,
        family_size_tarone=None,
        bonferroni_p=a / max(m_words, 1),
        holm_cutoff_p=holm_cutoff_p,
        bh_cutoff_p=None,
        order_budgets=None,
    )
    return mask_rejected, word_p_adj, word_rejected, summary


def westfall_young_max_t(
    obs_stats: np.ndarray,
    acc: MaxTAccumulator,
    alpha: float = 0.05,
) -> tuple[np.ndarray, np.ndarray, MultiplicitySummary]:
    """Westfall–Young (1993) max-T permutation FWER control.

    Consumes a populated :class:`damask.types.MaxTAccumulator` (streaming max
    statistic across permutations) using Phipson–Smyth (2010) finite-sample
    valid empirical p-values ``(count(max_T >= obs) + 1) / (n_perm + 1)``.
    ``NaN`` entries in ``obs_stats`` are preserved as ``NaN`` with
    ``rejected=False``.
    """
    a = _validate_alpha(alpha)
    if not isinstance(acc, MaxTAccumulator):
        raise TypeError(f"acc must be a MaxTAccumulator, got {type(acc).__name__}")
    obs = np.asarray(obs_stats, dtype=np.float64)
    if obs.ndim != 1:
        raise ValueError(f"obs_stats must be a 1D array, got shape={obs.shape}")

    p_adj = acc.empirical_p(obs)
    valid_mask = ~np.isnan(p_adj)
    m = int(valid_mask.sum())

    rejected = np.zeros(p_adj.shape, dtype=bool)
    rejected[valid_mask] = p_adj[valid_mask] <= a

    summary = MultiplicitySummary(
        family_size_raw=m,
        family_size_tarone=None,
        bonferroni_p=a / max(m, 1),
        holm_cutoff_p=a,
        bh_cutoff_p=None,
        order_budgets=None,
    )
    return p_adj, rejected, summary


def exploration_summary(
    p_values: np.ndarray,
    alpha: float = 0.05,
    *,
    p_min: np.ndarray | None = None,
    orders: np.ndarray | None = None,
) -> MultiplicitySummary:
    """Compute exploration-mode multiplicity cutoffs without filtering rows.

    Returns exact raw and optional Tarone family sizes together with Bonferroni,
    Holm, BH, and optional equal order-budget cutoffs for overlaying on raw
    p-value exploration landscapes (Proposal §6).
    """
    a = _validate_alpha(alpha)
    p = _validate_p_array(p_values, "p_values")

    pm: np.ndarray | None = None
    if p_min is not None:
        pm = _validate_p_array(p_min, "p_min")
        if pm.shape != p.shape:
            raise ValueError(
                f"p_min shape {pm.shape} must match p_values shape {p.shape}"
            )

    ord_arr: np.ndarray | None = None
    if orders is not None:
        ord_arr = _validate_int_1d(orders, len(p), "orders")

    valid_mask = ~np.isnan(p)
    m = int(valid_mask.sum())

    if m == 0:
        family_size_tarone = 0 if pm is not None else None
        order_budgets = {} if ord_arr is not None else None
        return MultiplicitySummary(
            family_size_raw=0,
            family_size_tarone=family_size_tarone,
            bonferroni_p=a,
            holm_cutoff_p=a,
            bh_cutoff_p=a,
            order_budgets=order_budgets,
        )

    p_sorted = np.sort(p[valid_mask])
    _, _, holm_cutoff_p = _holm_sorted(p_sorted, a)
    _, _, bh_cutoff_p = _bh_sorted(p_sorted, a)

    family_size_tarone: int | None = None
    if pm is not None:
        pm_valid = pm[valid_mask]
        pm_eff = np.where(np.isnan(pm_valid), 0.0, pm_valid)
        _, testable = _compute_tarone_threshold(pm_eff, a)
        family_size_tarone = int(testable.sum())

    order_budgets: dict[int, float] | None = None
    if ord_arr is not None:
        present_orders = sorted({int(r) for r in ord_arr[valid_mask]})
        eq_budget = a / len(present_orders)
        order_budgets = {r: eq_budget for r in present_orders}

    return MultiplicitySummary(
        family_size_raw=m,
        family_size_tarone=family_size_tarone,
        bonferroni_p=a / m,
        holm_cutoff_p=holm_cutoff_p,
        bh_cutoff_p=bh_cutoff_p,
        order_budgets=order_budgets,
    )


__all__ = [
    "TaroneMode",
    "bh_adjust",
    "exploration_summary",
    "holm_adjust",
    "meinshausen_mask_then_word",
    "order_budget_holm",
    "tarone_fwer",
    "westfall_young_max_t",
]
