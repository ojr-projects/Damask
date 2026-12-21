"""Collapsed 2^r / 2^r x 2 match-mismatch tests and exact 1D fibre inference (E1 / C1).

This module implements the own-sub-word (E1) and binary-contrast (C1) collapsed
match/mismatch contingency table tests (Proposal §§4.4, 6, 7.1):

- :func:`collapse_2r`: fast O(4^r) axis-collapse of a ``(4,)*r`` background table
  or ``(4,)*r + (2,)`` binary contrast table against an MSB-first ``word_code``.
- :func:`wald_2r`: closed-form top-order log-odds-ratio Wald test on a ``(2,)*d``
  table with exact alternating sign ``(-1)^(d - sum(idx))``.
- :func:`exact_fibre_1d`: exact 1D conditional fibre test (generalised Fisher's
  exact test) using strict log-concavity binary mode search, mode-centered outward
  expansion with ``< 1e-16`` geometric remainder bounds, minlike tie tolerance
  ``+1e-12``, and identical-tail-rule Tarone minimum attainable p-value ``p_min``.
- :func:`exact_fibre_batch`: batched collapse + exact 1D fibre evaluation with
  automatic dispatch to OpenMP-accelerated ``damask._core`` when available.

Important statistical validity notice (double-strand palindromic tables)
------------------------------------------------------------------------
Raw-count 1D fibre inference and Tarone FWER pruning are **strictly exact** on:

- ``strand_mode == "single"`` tables, and
- asymmetric canonical masks (``S != mirror(S)``) under ``strand_mode == "both"``.

They are **NOT strictly exact** on raw double-strand palindromic tables
(``mask.is_palindromic and strand_mode == "both"``), where the reverse-complement
involution deterministically forces ``n(rc(x)) == n(x)``: self-conjugate words
(``a == rc(a)``) double-count every locus (even integers ``2 * n_fwd``) and
``d_H(a, rc(a)) < r`` conjugate pairs co-occur at the same locus, violating the
independent-locus factorial hypergeometric PMF. On palindromic double-strand
tables, either collapse unique forward-strand locus indicators for ``{a or rc(a)}``
or use the strand-corrected asymptotic tests in :mod:`damask.stats`.

Likewise, ``mid_p=True`` is **NOT valid** for strict Tarone FWER pruning and is
rejected when ``compute_tarone_pmin=True``; pass ``compute_tarone_pmin=False``
when requesting mid-p values (which returns ``p_min_tarone = float("nan")``).
"""

from __future__ import annotations

import math
from typing import Literal

import numpy as np

from damask.types import ALPHABET_SIZE

try:
    from damask import _core as _core  # type: ignore[attr-defined]
except ImportError:  # pragma: no cover - pure-Python fallback before build.sh
    _core = None

Alternative = Literal["two-sided", "greater", "less"]
TwoSidedMethod = Literal["minlike", "doubled"]

_MINLIKE_TIE_TOL: float = 1e-12
_TAIL_REMAINDER_TOL: float = 1e-16
_MAX_CPP_FIBRE_DIM: int = 8
_INV_SQRT2: float = 1.0 / math.sqrt(2.0)

# Cache alternating sign arrays (-1)^(d - sum(idx)) per dimension d.
_SIGN_CACHE: dict[int, np.ndarray] = {}


def _alternating_signs(d: int) -> np.ndarray:
    """Return C-order float64 array of shape (2,)*d with (-1)^(d - sum(idx))."""
    signs = _SIGN_CACHE.get(d)
    if signs is None:
        n_cells = 1 << d
        d_parity = d & 1
        arr = np.empty(n_cells, dtype=np.float64)
        for idx in range(n_cells):
            arr[idx] = 1.0 if ((idx.bit_count() & 1) == d_parity) else -1.0
        signs = arr.reshape((2,) * d)
        signs.setflags(write=False)
        _SIGN_CACHE[d] = signs
    return signs


def _parse_counts_shape(counts: np.ndarray) -> tuple[int, bool]:
    """Validate (4,)*r or (4,)*r + (2,) count tensor shape and return (r, is_contrast)."""
    shape = counts.shape
    ndim = counts.ndim
    if ndim >= 1 and all(s == ALPHABET_SIZE for s in shape):
        return ndim, False
    if ndim >= 2 and shape[-1] == 2 and all(s == ALPHABET_SIZE for s in shape[:-1]):
        return ndim - 1, True
    raise ValueError(
        f"Expected counts shape (4,)*r or (4,)*r + (2,), got shape={shape}"
    )


def _validate_word_code(word_code: int, order: int) -> int:
    if isinstance(word_code, bool) or not isinstance(word_code, (int, np.integer)):
        raise TypeError(f"word_code must be an integer, got {type(word_code).__name__}")
    code = int(word_code)
    n_words = ALPHABET_SIZE ** order
    if not (0 <= code < n_words):
        raise ValueError(f"word_code={code} out of range [0, {n_words}) for order={order}")
    return code


def _validate_integer_counts(arr: np.ndarray, name: str) -> np.ndarray:
    """Validate non-negative integer (or integer-valued float) array and return C-contiguous int64."""
    if arr.dtype == np.bool_:
        raise TypeError(f"{name} must contain integer counts, not bool")
    if np.issubdtype(arr.dtype, np.integer):
        if np.any(arr < 0):
            raise ValueError(f"{name} must contain non-negative integer counts")
        if arr.dtype == np.uint64 and np.any(arr > np.iinfo(np.int64).max):
            raise OverflowError(f"{name} contains uint64 values exceeding int64 max")
        return np.ascontiguousarray(arr, dtype=np.int64)
    if np.issubdtype(arr.dtype, np.floating):
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"{name} must contain finite non-negative integer counts")
        if np.any(arr < 0.0):
            raise ValueError(f"{name} must contain non-negative integer counts")
        if not np.all(arr == np.floor(arr)):
            raise ValueError(f"{name} must contain integer-valued counts (got fractional values)")
        if np.any(arr > float(np.iinfo(np.int64).max)):
            raise OverflowError(f"{name} exceeds int64 representable range")
        return np.ascontiguousarray(arr, dtype=np.int64)
    raise TypeError(f"{name} must have an integer or float dtype, got {arr.dtype}")


def _validate_fibre_options(
    alternative: str,
    two_sided_method: str,
    mid_p: bool,
    compute_tarone_pmin: bool,
) -> None:
    if alternative not in ("two-sided", "greater", "less"):
        raise ValueError(
            f"Invalid alternative={alternative!r}; expected 'two-sided', 'greater', or 'less'"
        )
    if two_sided_method not in ("minlike", "doubled"):
        raise ValueError(
            f"Invalid two_sided_method={two_sided_method!r}; expected 'minlike' or 'doubled'"
        )
    if mid_p and compute_tarone_pmin:
        raise ValueError(
            "mid_p=True cannot be combined with compute_tarone_pmin=True because mid-p values "
            "are NOT valid for strict Tarone FWER pruning; pass compute_tarone_pmin=False."
        )


def collapse_2r(counts: np.ndarray, word_code: int) -> np.ndarray:
    """Collapse a ``(4,)*r`` or ``(4,)*r + (2,)`` table into a ``2^r`` or ``2^r x 2`` table.

    Each nucleotide axis ``j in 0..r-1`` is collapsed to index ``1`` (match
    ``x_j == word[j]``) vs index ``0`` (mismatch ``x_j != word[j]``) against the
    MSB-first C-order ``word_code``. For binary contrast tables of shape
    ``(4,)*r + (2,)``, the trailing label axis of length 2 is preserved.

    Uses sequential axis collapse in ``O(4^r)`` operations (strictly ``< 2 * 4^r``
    additions) with direct 3-term mismatch summation (zero subtraction cancellation).

    Parameters
    ----------
    counts:
        Non-negative count or probability tensor of shape ``(4,)*r`` or
        ``(4,)*r + (2,)``.
    word_code:
        MSB-first C-order word code in ``[0, 4**r)``.

    Returns
    -------
    np.ndarray
        Collapsed array of shape ``(2,)*r`` (background) or ``(2,)*r + (2,)``
        (binary contrast), dtype ``int64`` for integer inputs or ``float64`` for
        floating inputs.
    """
    arr = np.asarray(counts)
    r, is_contrast = _parse_counts_shape(arr)
    code = _validate_word_code(word_code, r)

    if arr.dtype == np.bool_:
        raise TypeError("counts must be numeric, not bool")
    if np.issubdtype(arr.dtype, np.integer):
        if np.any(arr < 0):
            raise ValueError("counts must be non-negative")
        if arr.dtype == np.uint64 and np.any(arr > np.iinfo(np.int64).max):
            raise OverflowError("counts contains uint64 values exceeding int64 max")
        cur = np.ascontiguousarray(arr, dtype=np.int64)
        out_dtype = np.int64
    elif np.issubdtype(arr.dtype, np.floating):
        if not np.all(np.isfinite(arr)) or np.any(arr < 0.0):
            raise ValueError("counts must be finite and non-negative")
        cur = np.ascontiguousarray(arr, dtype=np.float64)
        out_dtype = np.float64
    else:
        raise TypeError(f"counts must have an integer or float dtype, got {arr.dtype}")

    trailing = 2 if is_contrast else 1
    right = (ALPHABET_SIZE ** r) * trailing
    left = 1

    # Collapse one nucleotide axis at a time: total elements touched < 2 * 4^r * trailing.
    for j in range(r):
        b = (code >> (2 * (r - 1 - j))) & 0b11
        right //= ALPHABET_SIZE
        view = cur.reshape((left, ALPHABET_SIZE, right))
        nxt = np.empty((left, 2, right), dtype=out_dtype)
        # Direct 3-way mismatch sum prevents floating-point subtraction cancellation.
        o0, o1, o2 = (c for c in range(ALPHABET_SIZE) if c != b)
        nxt[:, 0, :] = view[:, o0, :] + view[:, o1, :] + view[:, o2, :]
        nxt[:, 1, :] = view[:, b, :]
        cur = nxt
        left *= 2

    out_shape = (2,) * r + ((2,) if is_contrast else ())
    return cur.reshape(out_shape)


def wald_2r(
    table_2r: np.ndarray,
    pseudocount: float = 0.0,
) -> tuple[float, float, float, float]:
    """Closed-form top-order log-odds-ratio Wald test on a ``(2,)*d`` table.

    Computes:
        ``u_hat = sum_T (-1)^(d - sum(T)) * log(n_T + pseudocount)``
        ``se    = sqrt(sum_T 1 / (n_T + pseudocount))``
        ``z     = u_hat / se``
        ``p     = erfc(|z| / sqrt(2))``  (two-sided standard normal p-value)

    If any cell ``n_T + pseudocount == 0``, returns ``(u_hat, inf, nan, nan)``
    where ``u_hat`` is ``-inf`` (zero only in ``+1`` cells), ``+inf`` (zero only
    in ``-1`` cells), or ``nan`` (zeros in both signs), without emitting NumPy
    divide-by-zero warnings.

    Parameters
    ----------
    table_2r:
        Non-negative array of shape ``(2,)*d`` with ``d >= 2``.
    pseudocount:
        Non-negative finite additive smoothing constant (e.g. ``0.5`` for
        Haldane-Anscombe regularisation).

    Returns
    -------
    tuple[float, float, float, float]
        ``(u_hat, se, z_score, p_value)``.
    """
    arr = np.asarray(table_2r, dtype=np.float64)
    if arr.ndim < 2 or any(s != 2 for s in arr.shape):
        raise ValueError(f"Expected table_2r shape (2,)*d with d >= 2, got {arr.shape}")
    if not np.all(np.isfinite(arr)) or np.any(arr < 0.0):
        raise ValueError("table_2r must contain finite non-negative values")
    if not math.isfinite(pseudocount) or pseudocount < 0.0:
        raise ValueError(f"pseudocount must be finite and >= 0, got {pseudocount}")

    signs = _alternating_signs(arr.ndim)
    x = arr + float(pseudocount)

    if np.any(x <= 0.0):
        pos_zero = bool(np.any(x[signs > 0.0] == 0.0))
        neg_zero = bool(np.any(x[signs < 0.0] == 0.0))
        if pos_zero and neg_zero:
            u_hat = float("nan")
        elif pos_zero:
            u_hat = float("-inf")
        else:
            u_hat = float("inf")
        return (u_hat, float("inf"), float("nan"), float("nan"))

    u_hat = float(np.sum(signs * np.log(x)))
    se = float(math.sqrt(float(np.sum(1.0 / x))))
    z_score = u_hat / se
    p_value = float(math.erfc(abs(z_score) * _INV_SQRT2))
    return (u_hat, se, z_score, p_value)


# ---------------------------------------------------------------------------
# Pure-Python/NumPy exact 1D fibre reference oracle
# ---------------------------------------------------------------------------
def _log1p_minus_x(u: float) -> float:
    if abs(u) < 1e-3:
        u2 = u * u
        return u2 * (
            -0.5
            + u
            * (
                (1.0 / 3.0)
                + u * (-0.25 + u * (0.2 + u * ((-1.0 / 6.0) + u / 7.0)))
            )
        )
    return math.log1p(u) - u


def _stirling_rem(x: float) -> float:
    inv = 1.0 / x
    inv2 = inv * inv
    return inv * (
        (1.0 / 12.0)
        + inv2 * ((-1.0 / 360.0) + inv2 * ((1.0 / 1260.0) - inv2 / 1680.0))
    )


def _lgamma_neg_diff_stirling(b: float, d: float) -> float:
    """Cancellation-free lgamma(b) - lgamma(b + d) for min(b, b + d) >= 30."""
    a = b + d
    u = d / b
    return -(
        d * math.log(b)
        + b * _log1p_minus_x(u)
        + (d - 0.5) * math.log1p(u)
        + (_stirling_rem(a) - _stirling_rem(b))
    )


def _clamp01(x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    return x


def _exact_fibre_1d_py(
    table_i64: np.ndarray,
    *,
    alternative: Alternative,
    two_sided_method: TwoSidedMethod,
    mid_p: bool,
    compute_tarone_pmin: bool,
) -> dict[str, float | int]:
    """Pure-Python reference oracle for the exact 1D fibre test on a (2,)*d int64 table."""
    d = table_i64.ndim
    flat = table_i64.ravel()
    n_cells = int(flat.size)
    d_parity = d & 1

    pos: list[int] = []
    neg: list[int] = []
    for idx in range(n_cells):
        val = int(flat[idx])
        if (idx.bit_count() & 1) == d_parity:
            pos.append(val)
        else:
            neg.append(val)

    pos.sort()
    neg.sort()
    half = len(pos)
    t_min = -pos[0]
    t_max = neg[0]

    # Degenerate 1-point fibre.
    if t_min == t_max:
        if mid_p:
            p_val = 1.0 if (alternative == "two-sided" and two_sided_method == "doubled") else 0.5
        else:
            p_val = 1.0
        p_min = 1.0 if compute_tarone_pmin else float("nan")
        return {
            "p_value": p_val,
            "p_min_tarone": p_min,
            "t_min": int(t_min),
            "t_max": int(t_max),
            "t_mode": int(t_min),
            "log_p_obs": 0.0,
        }

    def log_r(t: int) -> float:
        s = 0.0
        for k in range(half):
            s += math.log((neg[k] - t) / (pos[k] + t + 1))
        return s

    # Exact O(2^{d-1} * log(t_max - t_min + 1)) binary mode search.
    if log_r(t_min) <= 0.0:
        t_mode = t_min
    elif log_r(t_max - 1) >= 0.0:
        t_mode = t_max
    else:
        lo = t_min
        hi = t_max - 1
        while lo < hi:
            mid = lo + (hi - lo) // 2
            if log_r(mid) >= 0.0:
                lo = mid + 1
            else:
                hi = mid
        t_mode = lo

    # Mode-centered outward expansion rightwards from t_mode.
    right_rel: list[float] = [1.0]
    right_dlw: list[float] = [0.0]
    sum_right = 1.0
    delta = 0.0
    comp = 0.0
    rem_right_end = 0.0
    t = t_mode
    while t < t_max:
        lr = log_r(t)
        rel_cur = right_rel[-1]
        if lr < 0.0:
            r_cur = math.exp(lr)
            rem = rel_cur * r_cur / (-math.expm1(lr))
            if rem < _TAIL_REMAINDER_TOL * sum_right:
                rem_right_end = rem
                break
        # Kahan summation for drift-free log-weight accumulation.
        y = lr - comp
        nxt_d = delta + y
        comp = (nxt_d - delta) - y
        delta = nxt_d
        d_clamped = 0.0 if delta > 0.0 else delta
        rel_next = math.exp(d_clamped)
        right_dlw.append(d_clamped)
        right_rel.append(rel_next)
        sum_right += rel_next
        t += 1
    t_plus = t

    # Mode-centered outward expansion leftwards from t_mode.
    left_rel: list[float] = [1.0]
    left_dlw: list[float] = [0.0]
    sum_left = 0.0
    delta = 0.0
    comp = 0.0
    rem_left_end = 0.0
    t = t_mode
    while t > t_min:
        lq = -log_r(t - 1)
        rel_cur = left_rel[-1]
        if lq < 0.0:
            q_cur = math.exp(lq)
            rem = rel_cur * q_cur / (-math.expm1(lq))
            if rem < _TAIL_REMAINDER_TOL * (sum_right + sum_left):
                rem_left_end = rem
                break
        y = lq - comp
        nxt_d = delta + y
        comp = (nxt_d - delta) - y
        delta = nxt_d
        d_clamped = 0.0 if delta > 0.0 else delta
        rel_next = math.exp(d_clamped)
        left_dlw.append(d_clamped)
        left_rel.append(rel_next)
        sum_left += rel_next
        t -= 1
    t_minus = t

    # Tail-to-mode suffix sums (smallest-to-largest order).
    r_len = len(right_rel)
    right_suf = [0.0] * r_len
    right_suf[-1] = right_rel[-1]
    for j in range(r_len - 2, -1, -1):
        right_suf[j] = right_suf[j + 1] + right_rel[j]

    l_len = len(left_rel)
    left_suf = [0.0] * l_len
    left_suf[-1] = left_rel[-1]
    for j in range(l_len - 2, -1, -1):
        left_suf[j] = left_suf[j + 1] + left_rel[j]

    sum_kept = right_suf[0] + (left_suf[1] if l_len > 1 else 0.0)
    log_z_rel = math.log(sum_kept)

    def delta_lw_direct(t_val: int, t_ref: int) -> float:
        dt_i = t_val - t_ref
        if dt_i == 0:
            return 0.0
        max_arg = max(
            max(pos[k] + t_ref + 1, pos[k] + t_val + 1, neg[k] - t_ref + 1, neg[k] - t_val + 1)
            for k in range(half)
        )
        if max_arg <= 500:
            s = 0.0
            for k in range(half):
                s += (
                    math.lgamma(pos[k] + t_ref + 1.0)
                    - math.lgamma(pos[k] + t_val + 1.0)
                ) + (
                    math.lgamma(neg[k] - t_ref + 1.0)
                    - math.lgamma(neg[k] - t_val + 1.0)
                )
            return s
        dt = float(dt_i)
        s = 0.0
        for k in range(half):
            bp_i = pos[k] + t_ref + 1
            ap_i = pos[k] + t_val + 1
            bn_i = neg[k] - t_ref + 1
            an_i = neg[k] - t_val + 1
            pos_stirling = min(bp_i, ap_i) >= 30
            neg_stirling = min(bn_i, an_i) >= 30
            if pos_stirling and neg_stirling:
                bp = float(bp_i)
                bn = float(bn_i)
                ap = float(ap_i)
                an = float(an_i)
                up = dt / bp
                un = -dt / bn
                s += dt * math.log(bn / bp)
                s -= (
                    bp * _log1p_minus_x(up)
                    + (dt - 0.5) * math.log1p(up)
                    + (_stirling_rem(ap) - _stirling_rem(bp))
                )
                s -= (
                    bn * _log1p_minus_x(un)
                    + (-dt - 0.5) * math.log1p(un)
                    + (_stirling_rem(an) - _stirling_rem(bn))
                )
            else:
                if pos_stirling:
                    s += _lgamma_neg_diff_stirling(float(bp_i), dt)
                else:
                    s += math.lgamma(float(bp_i)) - math.lgamma(float(ap_i))
                if neg_stirling:
                    s += _lgamma_neg_diff_stirling(float(bn_i), -dt)
                else:
                    s += math.lgamma(float(bn_i)) - math.lgamma(float(an_i))
        return s

    def delta_lw(t_val: int) -> float:
        if t_val == t_mode:
            return 0.0
        if t_mode < t_val <= t_plus:
            return right_dlw[t_val - t_mode]
        if t_minus <= t_val < t_mode:
            return left_dlw[t_mode - t_val]
        return delta_lw_direct(t_val, t_mode)

    def right_tail(t_q: int) -> float:
        if t_q > t_max:
            return 0.0
        if t_q <= t_min:
            return 1.0
        if t_q == t_max:
            return _clamp01(math.exp(delta_lw(t_max) - log_z_rel))
        if t_q < t_mode:
            if t_q - 1 >= t_minus:
                return _clamp01(1.0 - left_suf[t_mode - (t_q - 1)] / sum_kept)
            return _clamp01(1.0 - left_tail(t_q - 1))
        if t_q <= t_plus:
            suf = right_suf[t_q - t_mode]
            if t_plus == t_max or rem_right_end <= 1e-15 * suf:
                return _clamp01(suf / sum_kept)
        dlw_q = delta_lw(t_q)
        s = 1.0
        d_acc = 0.0
        c_acc = 0.0
        cur = t_q
        while cur < t_max:
            lr = log_r(cur)
            if lr < 0.0:
                r_cur = math.exp(lr)
                rem = math.exp(d_acc) * r_cur / (-math.expm1(lr))
                if rem < _TAIL_REMAINDER_TOL * s:
                    break
            y = lr - c_acc
            nxt_d = d_acc + y
            c_acc = (nxt_d - d_acc) - y
            d_acc = nxt_d
            s += math.exp(d_acc)
            cur += 1
        return _clamp01(math.exp(dlw_q + math.log(s) - log_z_rel))

    def left_tail(t_q: int) -> float:
        if t_q < t_min:
            return 0.0
        if t_q >= t_max:
            return 1.0
        if t_q == t_min:
            return _clamp01(math.exp(delta_lw(t_min) - log_z_rel))
        if t_q > t_mode:
            if t_q + 1 <= t_plus:
                return _clamp01(1.0 - right_suf[(t_q + 1) - t_mode] / sum_kept)
            return _clamp01(1.0 - right_tail(t_q + 1))
        if t_q >= t_minus:
            suf = left_suf[t_mode - t_q]
            if t_minus == t_min or rem_left_end <= 1e-15 * suf:
                return _clamp01(suf / sum_kept)
        dlw_q = delta_lw(t_q)
        s = 1.0
        d_acc = 0.0
        c_acc = 0.0
        cur = t_q
        while cur > t_min:
            lq = -log_r(cur - 1)
            if lq < 0.0:
                q_cur = math.exp(lq)
                rem = math.exp(d_acc) * q_cur / (-math.expm1(lq))
                if rem < _TAIL_REMAINDER_TOL * s:
                    break
            y = lq - c_acc
            nxt_d = d_acc + y
            c_acc = (nxt_d - d_acc) - y
            d_acc = nxt_d
            s += math.exp(d_acc)
            cur -= 1
        return _clamp01(math.exp(dlw_q + math.log(s) - log_z_rel))

    def minlike_le(thresh: float) -> float:
        if thresh >= 0.0:
            return 1.0
        p_left = 0.0
        if t_min < t_mode and delta_lw(t_min) <= thresh:
            lo = t_min
            hi = t_mode - 1
            while lo < hi:
                mid = lo + (hi - lo + 1) // 2
                if delta_lw(mid) <= thresh:
                    lo = mid
                else:
                    hi = mid - 1
            p_left = left_tail(lo)

        p_right = 0.0
        if t_max > t_mode and delta_lw(t_max) <= thresh:
            lo = t_mode + 1
            hi = t_max
            while lo < hi:
                mid = lo + (hi - lo) // 2
                if delta_lw(mid) <= thresh:
                    hi = mid
                else:
                    lo = mid + 1
            p_right = right_tail(lo)

        return _clamp01(p_left + p_right)

    dlw_obs = delta_lw(0)
    log_p_obs = min(0.0, dlw_obs - log_z_rel)
    p_obs = math.exp(log_p_obs)

    p_min_tarone = float("nan")
    if alternative == "greater":
        if mid_p:
            p_value = _clamp01(right_tail(1) + 0.5 * p_obs)
        else:
            p_value = right_tail(0)
        if compute_tarone_pmin:
            p_min_tarone = right_tail(t_max)
    elif alternative == "less":
        if mid_p:
            p_value = _clamp01(left_tail(-1) + 0.5 * p_obs)
        else:
            p_value = left_tail(0)
        if compute_tarone_pmin:
            p_min_tarone = left_tail(t_min)
    else:
        if two_sided_method == "doubled":
            if mid_p:
                p_g = _clamp01(right_tail(1) + 0.5 * p_obs)
                p_l = _clamp01(left_tail(-1) + 0.5 * p_obs)
                p_value = min(1.0, 2.0 * min(p_g, p_l))
            else:
                p_value = min(1.0, 2.0 * min(right_tail(0), left_tail(0)))
            if compute_tarone_pmin:
                p_min_tarone = min(1.0, 2.0 * min(left_tail(t_min), right_tail(t_max)))
        else:
            if mid_p:
                p_le = minlike_le(dlw_obs + _MINLIKE_TIE_TOL)
                p_lt = minlike_le(dlw_obs - _MINLIKE_TIE_TOL)
                p_value = _clamp01(0.5 * (p_le + p_lt))
            else:
                p_value = minlike_le(dlw_obs + _MINLIKE_TIE_TOL)
            if compute_tarone_pmin:
                p_at_min = minlike_le(delta_lw(t_min) + _MINLIKE_TIE_TOL)
                p_at_max = minlike_le(delta_lw(t_max) + _MINLIKE_TIE_TOL)
                p_min_tarone = min(p_at_min, p_at_max)

    return {
        "p_value": float(p_value),
        "p_min_tarone": float(p_min_tarone),
        "t_min": int(t_min),
        "t_max": int(t_max),
        "t_mode": int(t_mode),
        "log_p_obs": float(log_p_obs),
    }


def exact_fibre_1d(
    table_2r: np.ndarray,
    *,
    alternative: Alternative = "two-sided",
    two_sided_method: TwoSidedMethod = "minlike",
    mid_p: bool = False,
    compute_tarone_pmin: bool = True,
    use_cpp: bool = True,
) -> dict[str, float | int]:
    """Exact 1D conditional fibre test on a ``(2,)*d`` contingency table.

    Conditioning on all ``(d - 1)``-margins of a ``(2,)*d`` integer table leaves
    a single free integer move ``n_T(t) = n_T(0) + (-1)^(d - sum(T)) * t`` for
    ``t in [t_min, t_max]``, with strictly log-concave null distribution
    ``P(t) proportional to prod_T 1 / n_T(t)!``.

    For ``d = 2`` this reduces identically to Fisher's exact test; for ``d = r``
    it is the exact own-sub-word test (E1), and for ``d = r + 1`` (``2^r x 2``)
    it is the exact binary-contrast differential interaction test (C1).

    Strict validity notice
    ----------------------
    Raw-count 1D fibre + Tarone pruning is **strictly exact** on
    ``strand_mode="single"`` and asymmetric masks (``S != mirror(S)``), NOT on
    raw double-strand palindromic tables where self-conjugate words double-count
    and ``d_H < r`` pairs co-occur.

    ``mid_p=True`` is NOT valid for strict Tarone FWER pruning and raises
    ``ValueError`` when combined with ``compute_tarone_pmin=True``; pass
    ``compute_tarone_pmin=False`` to compute mid-p values (yielding
    ``p_min_tarone = float("nan")``).

    Parameters
    ----------
    table_2r:
        Non-negative integer (or integer-valued float) array of shape ``(2,)*d``
        with ``d >= 2``.
    alternative:
        ``"two-sided"``, ``"greater"`` (tests ``t >= 0`` / enrichment of cell
        ``(1, ..., 1)``), or ``"less"`` (tests ``t <= 0``).
    two_sided_method:
        ``"minlike"`` (probability-ordered sum with ``+1e-12`` tie tolerance) or
        ``"doubled"`` (``min(1, 2 * min(p_less, p_greater))``).
    mid_p:
        If ``True``, compute Lancaster mid-p value (requires
        ``compute_tarone_pmin=False``).
    compute_tarone_pmin:
        If ``True``, compute exact Tarone minimum attainable p-value using the
        identical tail rule over ``{t_min, t_max}``, guaranteeing
        ``p_min_tarone <= p_value + 1e-15``.
    use_cpp:
        Dispatch to ``damask._core.exact_fibre_1d`` when compiled and ``d <= 8``.

    Returns
    -------
    dict[str, float | int]
        Dictionary with keys ``"p_value"``, ``"p_min_tarone"``, ``"t_min"``,
        ``"t_max"``, ``"t_mode"``, and ``"log_p_obs"``.
    """
    _validate_fibre_options(alternative, two_sided_method, mid_p, compute_tarone_pmin)
    arr = np.asarray(table_2r)
    if arr.ndim < 2 or any(s != 2 for s in arr.shape):
        raise ValueError(f"Expected table_2r shape (2,)*d with d >= 2, got {arr.shape}")
    table_i64 = _validate_integer_counts(arr, "table_2r")
    d = table_i64.ndim

    if (
        use_cpp
        and _core is not None
        and hasattr(_core, "exact_fibre_1d")
        and d <= _MAX_CPP_FIBRE_DIM
    ):
        flat = np.ascontiguousarray(table_i64.ravel(), dtype=np.int64)
        res = _core.exact_fibre_1d(
            flat,
            d,
            alternative,
            two_sided_method,
            bool(mid_p),
            bool(compute_tarone_pmin),
        )
        return {
            "p_value": float(res["p_value"]),
            "p_min_tarone": float(res["p_min_tarone"]),
            "t_min": int(res["t_min"]),
            "t_max": int(res["t_max"]),
            "t_mode": int(res["t_mode"]),
            "log_p_obs": float(res["log_p_obs"]),
        }

    return _exact_fibre_1d_py(
        table_i64,
        alternative=alternative,
        two_sided_method=two_sided_method,
        mid_p=mid_p,
        compute_tarone_pmin=compute_tarone_pmin,
    )


def exact_fibre_batch(
    counts: np.ndarray,
    word_codes: np.ndarray | None = None,
    *,
    alternative: Alternative = "two-sided",
    two_sided_method: TwoSidedMethod = "minlike",
    mid_p: bool = False,
    compute_tarone_pmin: bool = True,
    use_cpp: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Batch collapse + exact 1D fibre test over words in a ``(4,)*r`` or ``(4,)*r + (2,)`` table.

    Strict validity notice
    ----------------------
    Raw-count 1D fibre + Tarone pruning is **strictly exact** on
    ``strand_mode="single"`` and asymmetric masks (``S != mirror(S)``), NOT on
    raw double-strand palindromic tables where self-conjugate words double-count
    and ``d_H < r`` pairs co-occur.

    ``mid_p=True`` is NOT valid for strict Tarone FWER pruning and raises
    ``ValueError`` when combined with ``compute_tarone_pmin=True``; pass
    ``compute_tarone_pmin=False`` to obtain mid-p values with ``p_min_tarone``
    filled with ``NaN``.

    Parameters
    ----------
    counts:
        Non-negative integer (or integer-valued float) array of shape ``(4,)*r``
        (background, ``r >= 2``) or ``(4,)*r + (2,)`` (binary contrast, ``r >= 1``).
    word_codes:
        Optional 1D integer array of MSB-first word codes in ``[0, 4**r)``. If
        ``None``, evaluates all ``4**r`` words ``0 .. 4**r - 1``.
    alternative, two_sided_method, mid_p, compute_tarone_pmin, use_cpp:
        Passed through to :func:`exact_fibre_1d` (and OpenMP C++ batch kernel
        ``damask._core.exact_fibre_batch`` when available).

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        ``(p_values, p_min_tarone)``, each a contiguous ``float64`` 1D array of
        length ``len(word_codes)`` (or ``4**r`` when ``word_codes is None``).
    """
    _validate_fibre_options(alternative, two_sided_method, mid_p, compute_tarone_pmin)
    arr = np.asarray(counts)
    order, is_contrast = _parse_counts_shape(arr)
    d = order + (1 if is_contrast else 0)
    if d < 2:
        raise ValueError(
            f"Resulting collapsed table dimension d={d} must be >= 2 (got shape={arr.shape})"
        )
    counts_i64 = _validate_integer_counts(arr, "counts")

    total_words = ALPHABET_SIZE ** order
    if word_codes is None:
        codes_i32 = np.arange(total_words, dtype=np.int32)
    else:
        wc_arr = np.asarray(word_codes)
        if wc_arr.ndim != 1:
            raise ValueError(f"word_codes must be 1D, got shape={wc_arr.shape}")
        if wc_arr.dtype == np.bool_ or not np.issubdtype(wc_arr.dtype, np.integer):
            raise TypeError(f"word_codes must have an integer dtype, got {wc_arr.dtype}")
        if wc_arr.size > 0 and (int(wc_arr.min()) < 0 or int(wc_arr.max()) >= total_words):
            raise ValueError(f"word_codes entries must lie in [0, {total_words})")
        codes_i32 = np.ascontiguousarray(wc_arr, dtype=np.int32)

    n_words = int(codes_i32.size)
    p_values = np.empty(n_words, dtype=np.float64)
    p_min_tarone = np.empty(n_words, dtype=np.float64)
    if n_words == 0:
        return p_values, p_min_tarone

    if (
        use_cpp
        and _core is not None
        and hasattr(_core, "exact_fibre_batch")
        and d <= _MAX_CPP_FIBRE_DIM
    ):
        counts_flat = np.ascontiguousarray(counts_i64.ravel(), dtype=np.int64)
        _core.exact_fibre_batch(
            counts_flat,
            order,
            is_contrast,
            codes_i32,
            alternative,
            two_sided_method,
            bool(mid_p),
            bool(compute_tarone_pmin),
            p_values,
            p_min_tarone,
        )
        return p_values, p_min_tarone

    for i in range(n_words):
        tbl = collapse_2r(counts_i64, int(codes_i32[i]))
        res = _exact_fibre_1d_py(
            tbl,
            alternative=alternative,
            two_sided_method=two_sided_method,
            mid_p=mid_p,
            compute_tarone_pmin=compute_tarone_pmin,
        )
        p_values[i] = float(res["p_value"])
        p_min_tarone[i] = float(res["p_min_tarone"])

    return p_values, p_min_tarone


__all__ = [
    "collapse_2r",
    "wald_2r",
    "exact_fibre_1d",
    "exact_fibre_batch",
]
