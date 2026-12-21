"""Prior-initialised Iterative Proportional Fitting (IPF) with dual log-potentials.

Unifies all Damask log-linear I-projections:
- Uniform prior ``q`` (``E2``): classical no-top-order-interaction model.
- Markov-marginalised prior ``q`` (``E3``): removes contiguous gap shadows.
- Reference-corpus prior ``q`` (``C2``): one-sample contrast against background.
- Extra-coordinate contrasts (``C1``/``C3`` Rungs 1–3) via arbitrary ``margins``
  and full-fibre blanking (``mask[a, :] = False``).

Both a pure-NumPy reference oracle (``use_cpp=False``) and automatic dispatch to
the compiled C++20/OpenMP kernel in ``damask._core`` (when built) are provided.
"""

from __future__ import annotations

import functools
import math
from typing import Sequence

import numpy as np

from damask.types import IPFResult

try:
    from damask import _core as _core  # type: ignore[attr-defined]
except ImportError:  # pragma: no cover - pure-Python fallback before build.sh
    _core = None


def _has_cpp_ipf() -> bool:
    return (
        _core is not None
        and hasattr(_core, "ipf_single")
        and hasattr(_core, "ipf_batch")
    )


def top_interaction(log_p: np.ndarray) -> np.ndarray:
    """Compute sum-to-zero top-order log-linear interaction ``u_S``.

    Applies the tensor product of per-axis centring operators
    ``(I - (1/s_i) 1 1^T)`` to ``log_p``.
    """
    u = np.asarray(log_p, dtype=np.float64).copy()
    if u.ndim == 0:
        return np.zeros_like(u)
    for axis in range(u.ndim):
        u -= u.mean(axis=axis, keepdims=True)
    return u


def g2_statistic(obs: np.ndarray, exp: np.ndarray) -> float:
    """Compute exact likelihood-ratio deviance ``G^2 = 2 sum(n log(n/m) - (n - m))``.

    - Uses ``0 * log(0 / m) = 0`` (including ``0 * log(0 / 0) = 0``).
    - Returns ``+inf`` if any cell has ``obs > 0`` and ``exp <= 0``.
    - Identical to ``2 * sum_{n > 0} n * log(n / m)`` whenever ``sum(obs) == sum(exp)``,
      while remaining strictly non-negative and second-order accurate under tiny
      floating-point margin residuals.
    """
    n = np.asarray(obs, dtype=np.float64)
    m = np.asarray(exp, dtype=np.float64)
    if n.shape != m.shape:
        raise ValueError(f"obs shape {n.shape} does not match exp shape {m.shape}")
    if np.any(n < 0.0) or np.any(m < 0.0):
        raise ValueError("g2_statistic requires non-negative obs and exp")
    if np.any((n > 0.0) & (m <= 0.0)):
        return float("inf")
    pos = n > 0.0
    total = 0.0
    if np.any(pos):
        np_pos = n[pos]
        mp_pos = m[pos]
        total += float(np.sum(np_pos * np.log(np_pos / mp_pos) - (np_pos - mp_pos)))
    zero_n = ~pos
    if np.any(zero_n):
        # 0 * log(0 / m) - (0 - m) = +m
        total += float(np.sum(m[zero_n]))
    val = 2.0 * total
    return 0.0 if val < 0.0 and val > -1e-12 else float(val)


def _normalize_margins(
    ndim: int,
    margins: Sequence[tuple[int, ...]] | None,
) -> tuple[tuple[int, ...], ...]:
    """Validate and canonicalise kept-axis tuples for each fitted margin."""
    if ndim < 1:
        raise ValueError(f"Table must have ndim >= 1, got ndim={ndim}")
    if margins is None:
        return tuple(
            tuple(ax for ax in range(ndim) if ax != drop) for drop in range(ndim)
        )
    if len(margins) == 0:
        raise ValueError("margins must be non-empty when explicitly provided")
    out: list[tuple[int, ...]] = []
    for g in margins:
        axes: list[int] = []
        seen: set[int] = set()
        for ax in g:
            if isinstance(ax, bool) or not isinstance(ax, (int, np.integer)):
                raise TypeError(f"Margin axes must be integers, got {g!r}")
            iax = int(ax)
            if iax < 0:
                iax += ndim
            if not (0 <= iax < ndim):
                raise ValueError(f"Margin axis {ax} out of range for ndim={ndim}")
            if iax in seen:
                raise ValueError(f"Duplicate axis {iax} in margin {g!r}")
            seen.add(iax)
            axes.append(iax)
        out.append(tuple(sorted(axes)))
    return tuple(out)


def _sum_axes_for_margin(ndim: int, kept_axes: tuple[int, ...]) -> tuple[int, ...]:
    kept_set = set(kept_axes)
    return tuple(ax for ax in range(ndim) if ax not in kept_set)


def _margin_shape_keepdims(
    shape: tuple[int, ...],
    kept_axes: tuple[int, ...],
) -> tuple[int, ...]:
    kept_set = set(kept_axes)
    return tuple(shape[ax] if ax in kept_set else 1 for ax in range(len(shape)))


@functools.lru_cache(maxsize=64)
def _helmert_contrast(size: int) -> np.ndarray:
    """Orthonormal zero-sum Helmert contrast matrix of shape ``(size, size - 1)``."""
    if size <= 1:
        return np.empty((size, 0), dtype=np.float64)
    c = np.zeros((size, size - 1), dtype=np.float64)
    for k in range(1, size):
        denom = math.sqrt(k * (k + 1.0))
        c[:k, k - 1] = 1.0 / denom
        c[k, k - 1] = -k / denom
    return c


def _is_disconnected(
    positive_mask: np.ndarray,
    margins: tuple[tuple[int, ...], ...],
) -> bool:
    """Detect whether positive cells split into >= 2 margin-disconnected components."""
    shape = positive_mask.shape
    ndim = positive_mask.ndim
    n_cells = positive_mask.size
    n_pos = int(np.count_nonzero(positive_mask))
    if n_pos <= 1:
        return False

    # Fast exact check when full support is positive:
    # Full grid is connected iff every axis with size > 1 is omitted by >= 1 margin.
    if n_pos == n_cells:
        for ax in range(ndim):
            if shape[ax] > 1 and all(ax in g for g in margins):
                return True
        return False

    pos_flat = np.flatnonzero(positive_mask.ravel())
    coords = np.unravel_index(pos_flat, shape)

    parent = list(range(n_pos))
    rank = [0] * n_pos
    n_components = n_pos

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        nonlocal n_components
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if rank[ra] < rank[rb]:
            ra, rb = rb, ra
        parent[rb] = ra
        if rank[ra] == rank[rb]:
            rank[ra] += 1
        n_components -= 1

    for kept_axes in margins:
        if len(kept_axes) == 0:
            # Grand-total margin connects all positive cells directly.
            return False
        keys = np.zeros(n_pos, dtype=np.int64)
        for ax in kept_axes:
            keys = keys * shape[ax] + coords[ax]
        first_seen: dict[int, int] = {}
        for idx, k in enumerate(keys.tolist()):
            prev = first_seen.get(k)
            if prev is None:
                first_seen[k] = idx
            else:
                union(prev, idx)
                if n_components == 1:
                    return False

    return n_components > 1


def _row_subset_basis(
    shape: tuple[int, ...],
    row_flat_indices: np.ndarray,
    subsets: list[int],
) -> np.ndarray:
    """Build orthonormal basis rows for selected flat cell indices and interaction subsets."""
    ndim = len(shape)
    n_rows = len(row_flat_indices)
    coords = np.unravel_index(row_flat_indices, shape)
    c_mats = [_helmert_contrast(s) for s in shape]
    u_vecs = [np.full((s, 1), 1.0 / math.sqrt(s), dtype=np.float64) for s in shape]

    blocks: list[np.ndarray] = []
    for h in subsets:
        block = np.ones((n_rows, 1), dtype=np.float64)
        for ax in range(ndim):
            if (h >> ax) & 1:
                fac = c_mats[ax][coords[ax]]
            else:
                fac = u_vecs[ax][coords[ax]]
            block = (block[:, :, None] * fac[:, None, :]).reshape(n_rows, -1)
        blocks.append(block)
    if not blocks:
        return np.empty((n_rows, 0), dtype=np.float64)
    return np.concatenate(blocks, axis=1)


def _compute_effective_df(
    shape: tuple[int, ...],
    margins: tuple[tuple[int, ...], ...],
    positive_mask: np.ndarray,
) -> int:
    """Exact log-linear degrees of freedom on positive support ``S_+``."""
    ndim = len(shape)
    n_cells = int(np.prod(shape))
    n_pos = int(np.count_nonzero(positive_mask))
    if n_pos == 0:
        return 0

    margin_masks = [sum(1 << ax for ax in g) for g in margins]
    covered_subsets: list[int] = []
    uncovered_subsets: list[int] = []
    df_full = 0
    p_full = 0
    for h in range(1 << ndim):
        dim_h = 1
        for ax in range(ndim):
            if (h >> ax) & 1:
                dim_h *= shape[ax] - 1
        if dim_h == 0:
            continue
        if any((h & gm) == h for gm in margin_masks):
            covered_subsets.append(h)
            p_full += dim_h
        else:
            uncovered_subsets.append(h)
            df_full += dim_h

    if n_pos == n_cells:
        return df_full
    if df_full == 0:
        return 0

    n_zero = n_cells - n_pos
    # Choose smaller matrix between B_uncov[S_0, :] (n_zero x df_full)
    # and X_cov[S_+, :] (n_pos x p_full).
    cost_null = min(n_zero, df_full) ** 2 * max(n_zero, df_full)
    cost_primal = min(n_pos, p_full) ** 2 * max(n_pos, p_full)

    if cost_null <= cost_primal:
        zero_flat = np.flatnonzero(~positive_mask.ravel())
        b_zero = _row_subset_basis(shape, zero_flat, uncovered_subsets)
        if n_zero == 1:
            rank_zero = 1 if float(np.linalg.norm(b_zero)) > 1e-10 else 0
        elif n_zero == 2:
            n0_sq = float(np.dot(b_zero[0], b_zero[0]))
            n1_sq = float(np.dot(b_zero[1], b_zero[1]))
            if n0_sq <= 1e-20 and n1_sq <= 1e-20:
                rank_zero = 0
            elif n0_sq <= 1e-20 or n1_sq <= 1e-20:
                rank_zero = 1
            else:
                dot01 = float(np.dot(b_zero[0], b_zero[1]))
                det = n0_sq * n1_sq - dot01 * dot01
                rank_zero = 2 if det > 1e-20 * n0_sq * n1_sq else 1
        else:
            rank_zero = int(np.linalg.matrix_rank(b_zero, tol=1e-10))
        return max(0, df_full - rank_zero)

    pos_flat = np.flatnonzero(positive_mask.ravel())
    x_pos = _row_subset_basis(shape, pos_flat, covered_subsets)
    rank_pos = int(np.linalg.matrix_rank(x_pos, tol=1e-10))
    return max(0, n_pos - rank_pos)


def _ipf_numpy_core(
    counts: np.ndarray,
    q_ref: np.ndarray,
    mask: np.ndarray,
    margins: tuple[tuple[int, ...], ...],
    tol: float,
    max_iter: int,
) -> tuple[np.ndarray, np.ndarray, tuple[np.ndarray, ...], bool, int, float, float]:
    """Pure-NumPy reference IPF solver with cumulative dual log-potentials."""
    shape = counts.shape
    ndim = counts.ndim
    n_cells = counts.size
    n_margins = len(margins)

    sum_axes_list = [_sum_axes_for_margin(ndim, g) for g in margins]
    margin_shapes = [_margin_shape_keepdims(shape, g) for g in margins]
    alphas = [np.zeros(ms, dtype=np.float64) for ms in margin_shapes]

    nn = np.where(mask, counts, 0.0)
    m = np.where(mask, q_ref, 0.0)
    total_n = float(nn.sum())

    if total_n == 0.0:
        # All active target margins are zero; zero any slice with active positive q_ref.
        for i in range(n_margins):
            den = m.sum(axis=sum_axes_list[i], keepdims=True)
            alphas[i] = np.where(den > 0.0, -np.inf, 0.0)
            m = np.where(den > 0.0, 0.0, m)
        expected = np.zeros(shape, dtype=np.float64)
        sum_alpha = np.zeros(shape, dtype=np.float64)
        for a in alphas:
            sum_alpha = sum_alpha + a
        extrap = np.where(q_ref > 0.0, q_ref * np.exp(sum_alpha), 0.0)
        return expected, extrap, tuple(alphas), True, 0, 0.0, 0.0

    targets = [nn.sum(axis=sa, keepdims=True) for sa in sum_axes_list]
    mean_margin_size = float(np.mean([t.size for t in targets]))
    margin_tol = tol * max(1.0, total_n / mean_margin_size)
    cell_floor = max(tol * total_n / n_cells, 1e-300)

    converged = False
    n_iter = 0
    max_margin_err = float("inf")
    max_rel_change = float("inf")

    for it in range(1, max_iter + 1):
        n_iter = it
        m_prev = m.copy()

        for i in range(n_margins):
            sa = sum_axes_list[i]
            num = targets[i]
            den = m.sum(axis=sa, keepdims=True)

            both_pos = (num > 0.0) & (den > 0.0)
            zero_num_pos_den = (num == 0.0) & (den > 0.0)

            if np.any(both_pos):
                safe_num = np.where(both_pos, num, 1.0)
                safe_den = np.where(both_pos, den, 1.0)
                delta_alpha = np.where(
                    both_pos, np.log(safe_num) - np.log(safe_den), 0.0
                )
                alphas[i] = alphas[i] + delta_alpha

                with np.errstate(over="ignore", invalid="ignore"):
                    ratio = safe_num / safe_den
                finite_ratio = np.isfinite(ratio) & both_pos
                if np.all(finite_ratio | (~both_pos)):
                    factor = np.where(both_pos, ratio, np.where(zero_num_pos_den, 0.0, 1.0))
                    m = m * factor
                else:
                    # Subnormal denominator safeguard: avoid m * inf -> NaN
                    scale_normal = np.where(finite_ratio, ratio, 1.0)
                    m = np.where(zero_num_pos_den, 0.0, m * scale_normal)
                    sub_mask = both_pos & (~finite_ratio)
                    if np.any(sub_mask):
                        sub_den = np.where(sub_mask, den, 1.0)
                        sub_num = np.where(sub_mask, num, 1.0)
                        m = np.where(sub_mask, (m / sub_den) * sub_num, m)
            elif np.any(zero_num_pos_den):
                m = np.where(zero_num_pos_den, 0.0, m)

            if np.any(zero_num_pos_den):
                alphas[i] = np.where(zero_num_pos_den, -np.inf, alphas[i])

        # Compute full margin error across all margins & scale-floored relative change
        max_margin_err = 0.0
        for i in range(n_margins):
            err_i = float(np.max(np.abs(m.sum(axis=sum_axes_list[i], keepdims=True) - targets[i])))
            if err_i > max_margin_err:
                max_margin_err = err_i

        denom_floor = np.maximum(m_prev, cell_floor)
        max_rel_change = float(np.max(np.abs(m - m_prev) / denom_floor))

        if max_margin_err <= margin_tol and max_rel_change <= tol:
            converged = True
            break

    sum_alpha = np.zeros(shape, dtype=np.float64)
    for a in alphas:
        sum_alpha = sum_alpha + a
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        extrap = np.where(q_ref > 0.0, q_ref * np.exp(sum_alpha), 0.0)

    return m, extrap, tuple(alphas), converged, n_iter, max_margin_err, max_rel_change


def ipf(
    counts: np.ndarray,
    prior: np.ndarray | None = None,
    mask: np.ndarray | None = None,
    margins: Sequence[tuple[int, ...]] | None = None,
    init: np.ndarray | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
    zero_tol_factor: float = 1e-11,
    return_log_potentials: bool = True,
    use_cpp: bool = True,
    compute_diagnostics: bool = True,
) -> IPFResult:
    """Fit a prior-initialised hierarchical log-linear model by IPF.

    Parameters
    ----------
    counts:
        Non-negative contingency table of shape ``(s_0, ..., s_{d-1})``.
    prior:
        Optional prior distribution ``q`` of the same shape (default uniform).
    mask:
        Optional boolean array of the same shape; ``False`` marks structurally
        blanked cells (excluded from margin totals and set to 0 in ``expected``,
        while predicted in ``extrapolated_expected``).
    margins:
        Optional sequence of tuples listing the **kept** axes for each fitted
        margin. Defaults to all ``(d - 1)``-subsets of ``0 .. d-1``.
    init:
        Optional warm-start array of the same shape (e.g., ``init=m0`` from an
        unblanked fit on the same ``prior`` and ``margins``). Must lie in the
        same exponential-family fiber as ``prior`` so ``extrapolated_expected =
        init * exp(sum_i alpha_i)`` matches a cold start from ``prior``.
    tol:
        Convergence tolerance applied to both relative margin error
        ``max_margin_err <= tol * max(1, N / mean_margin_size)`` and
        scale-floored iterate change
        ``max_x |m_new - m| / max(m, tol * N / n_cells) <= tol``.
    max_iter:
        Maximum number of full margin sweeps.
    zero_tol_factor:
        Active cells with ``expected <= zero_tol_factor * N / n_cells`` are
        flagged as boundary/face zeros (``has_boundary_zeros=True``).
    return_log_potentials:
        If True, populate ``IPFResult.log_potentials`` with one array per fitted
        margin (broadcast-ready ``keepdims=True`` shapes).
    use_cpp:
        If True and ``damask._core`` exposes the compiled IPF kernel, use the
        C++20/OpenMP implementation; otherwise use the pure-NumPy oracle.
    compute_diagnostics:
        If True (default), run disconnected-table union-find detection and
        ``top_u_diff`` verification. Set to False on hot candidate refits
        (e.g., warm-started ``T2a`` screening) to skip those checks (returning
        ``disconnected=False, top_u_diff=None``).
    """
    if tol <= 0.0 or not math.isfinite(tol):
        raise ValueError(f"tol must be positive and finite, got {tol}")
    if max_iter < 1:
        raise ValueError(f"max_iter must be >= 1, got {max_iter}")
    if zero_tol_factor < 0.0 or not math.isfinite(zero_tol_factor):
        raise ValueError(f"zero_tol_factor must be >= 0 and finite, got {zero_tol_factor}")

    counts_arr = np.ascontiguousarray(counts, dtype=np.float64)
    shape = counts_arr.shape
    ndim = counts_arr.ndim
    if ndim < 1:
        raise ValueError(f"counts must have ndim >= 1, got shape {shape}")
    if not np.all(np.isfinite(counts_arr)) or np.any(counts_arr < 0.0):
        raise ValueError("counts must be finite and non-negative")

    prior_arr: np.ndarray | None = None
    if prior is not None:
        prior_arr = np.ascontiguousarray(prior, dtype=np.float64)
        if prior_arr.shape != shape:
            raise ValueError(f"prior shape {prior_arr.shape} != counts shape {shape}")
        if not np.all(np.isfinite(prior_arr)) or np.any(prior_arr < 0.0):
            raise ValueError("prior must be finite and non-negative")

    init_arr: np.ndarray | None = None
    if init is not None:
        init_arr = np.ascontiguousarray(init, dtype=np.float64)
        if init_arr.shape != shape:
            raise ValueError(f"init shape {init_arr.shape} != counts shape {shape}")
        if not np.all(np.isfinite(init_arr)) or np.any(init_arr < 0.0):
            raise ValueError("init must be finite and non-negative")

    if mask is None:
        mask_arr = np.ones(shape, dtype=bool)
    else:
        mask_arr = np.ascontiguousarray(mask, dtype=bool)
        if mask_arr.shape != shape:
            raise ValueError(f"mask shape {mask_arr.shape} != counts shape {shape}")

    norm_margins = _normalize_margins(ndim, margins)

    if init_arr is not None:
        q_ref = init_arr
    elif prior_arr is not None:
        q_ref = prior_arr
    else:
        q_ref = np.ones(shape, dtype=np.float64)

    if use_cpp and _has_cpp_ipf():
        expected_flat = np.empty(counts_arr.size, dtype=np.float64)
        extrap_flat = np.empty(counts_arr.size, dtype=np.float64)
        margin_shapes = [_margin_shape_keepdims(shape, g) for g in norm_margins]
        margin_sizes = [int(np.prod(ms)) for ms in margin_shapes]
        alphas_flat = (
            np.empty(sum(margin_sizes), dtype=np.float64)
            if return_log_potentials
            else np.empty(0, dtype=np.float64)
        )
        converged, n_iter, max_margin_err, max_rel_change = _core.ipf_single(
            counts_arr.ravel(),
            q_ref.ravel(),
            np.ascontiguousarray(mask_arr.ravel(), dtype=np.uint8),
            list(shape),
            [list(g) for g in norm_margins],
            float(tol),
            int(max_iter),
            expected_flat,
            extrap_flat,
            alphas_flat,
        )
        expected = expected_flat.reshape(shape)
        extrap = extrap_flat.reshape(shape)
        if return_log_potentials:
            potentials_list: list[np.ndarray] = []
            offset = 0
            for ms, sz in zip(margin_shapes, margin_sizes):
                potentials_list.append(alphas_flat[offset : offset + sz].copy().reshape(ms))
                offset += sz
            log_potentials: tuple[np.ndarray, ...] | None = tuple(potentials_list)
        else:
            log_potentials = None
    else:
        (
            expected,
            extrap,
            alphas_tup,
            converged,
            n_iter,
            max_margin_err,
            max_rel_change,
        ) = _ipf_numpy_core(counts_arr, q_ref, mask_arr, norm_margins, tol, max_iter)
        log_potentials = alphas_tup if return_log_potentials else None

    total_n = float(np.where(mask_arr, counts_arr, 0.0).sum())
    zero_tol = zero_tol_factor * total_n / counts_arr.size if total_n > 0.0 else 0.0
    active_init = mask_arr & (q_ref > 0.0)
    has_boundary_zeros = bool(np.any(active_init & (expected <= zero_tol)))
    positive_mask = mask_arr & (expected > zero_tol)
    effective_df = _compute_effective_df(shape, norm_margins, positive_mask)

    if compute_diagnostics:
        disconnected = _is_disconnected(positive_mask, norm_margins)
        top_u_diff: float | None = None
        if (
            prior_arr is not None
            and np.all(expected > 0.0)
            and np.all(prior_arr > 0.0)
        ):
            top_u_diff = float(
                np.max(
                    np.abs(top_interaction(np.log(expected)) - top_interaction(np.log(prior_arr)))
                )
            )
    else:
        disconnected = False
        top_u_diff = None

    return IPFResult(
        expected=expected,
        extrapolated_expected=extrap,
        log_potentials=log_potentials,
        converged=bool(converged),
        n_iter=int(n_iter),
        max_margin_err=float(max_margin_err),
        max_rel_change=float(max_rel_change),
        has_boundary_zeros=has_boundary_zeros,
        disconnected=disconnected,
        effective_df=int(effective_df),
        top_u_diff=top_u_diff,
    )


def _prepare_batch_optional(
    arr: np.ndarray | None,
    batch_size: int,
    table_shape: tuple[int, ...],
    name: str,
    dtype: np.dtype | type,
) -> np.ndarray | None:
    """Normalise an optional batch array to shape ``(B, *table_shape)`` or ``(1, *table_shape)``."""
    if arr is None:
        return None
    out = np.ascontiguousarray(arr, dtype=dtype)
    if out.shape == table_shape:
        return out[None, ...]
    if out.shape == (1,) + table_shape or out.shape == (batch_size,) + table_shape:
        return out
    raise ValueError(
        f"{name} must have shape {table_shape}, {(1,) + table_shape}, or "
        f"{(batch_size,) + table_shape}; got {out.shape}"
    )


def ipf_batch(
    counts_batch: np.ndarray,
    priors_batch: np.ndarray | None = None,
    masks_batch: np.ndarray | None = None,
    margins: Sequence[tuple[int, ...]] | None = None,
    inits_batch: np.ndarray | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
    zero_tol_factor: float = 1e-11,
    use_cpp: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Batched IPF solver over ``B`` tables of identical shape.

    Returns ``(expected, extrapolated_expected, converged, n_iter)`` with shapes:
    - ``expected``: ``float64``, ``(B, *table_shape)``
    - ``extrapolated_expected``: ``float64``, ``(B, *table_shape)``
    - ``converged``: ``bool``, ``(B,)``
    - ``n_iter``: ``int32``, ``(B,)``

    ``priors_batch``, ``masks_batch``, and ``inits_batch`` each accept ``None``,
    a single broadcastable table ``(*table_shape)`` or ``(1, *table_shape)``, or
    a full batch ``(B, *table_shape)``.
    """
    if tol <= 0.0 or not math.isfinite(tol):
        raise ValueError(f"tol must be positive and finite, got {tol}")
    if max_iter < 1:
        raise ValueError(f"max_iter must be >= 1, got {max_iter}")
    if zero_tol_factor < 0.0 or not math.isfinite(zero_tol_factor):
        raise ValueError(f"zero_tol_factor must be >= 0 and finite, got {zero_tol_factor}")

    counts_arr = np.ascontiguousarray(counts_batch, dtype=np.float64)
    if counts_arr.ndim < 2:
        raise ValueError(
            f"counts_batch must have ndim >= 2 (B, *table_shape), got {counts_arr.shape}"
        )
    batch_size = counts_arr.shape[0]
    table_shape = counts_arr.shape[1:]
    ndim = len(table_shape)
    n_cells = int(np.prod(table_shape))

    if not np.all(np.isfinite(counts_arr)) or np.any(counts_arr < 0.0):
        raise ValueError("counts_batch must be finite and non-negative")

    norm_margins = _normalize_margins(ndim, margins)

    if batch_size == 0:
        return (
            np.empty((0,) + table_shape, dtype=np.float64),
            np.empty((0,) + table_shape, dtype=np.float64),
            np.empty((0,), dtype=bool),
            np.empty((0,), dtype=np.int32),
        )

    priors_norm = _prepare_batch_optional(
        priors_batch, batch_size, table_shape, "priors_batch", np.float64
    )
    inits_norm = _prepare_batch_optional(
        inits_batch, batch_size, table_shape, "inits_batch", np.float64
    )
    masks_norm = _prepare_batch_optional(
        masks_batch, batch_size, table_shape, "masks_batch", bool
    )

    if priors_norm is not None and (
        not np.all(np.isfinite(priors_norm)) or np.any(priors_norm < 0.0)
    ):
        raise ValueError("priors_batch must be finite and non-negative")
    if inits_norm is not None and (
        not np.all(np.isfinite(inits_norm)) or np.any(inits_norm < 0.0)
    ):
        raise ValueError("inits_batch must be finite and non-negative")

    if inits_norm is not None:
        q_refs = inits_norm
    elif priors_norm is not None:
        q_refs = priors_norm
    else:
        q_refs = np.ones((1,) + table_shape, dtype=np.float64)

    if masks_norm is None:
        masks_u8 = np.ones((1, n_cells), dtype=np.uint8)
    else:
        masks_u8 = np.ascontiguousarray(masks_norm.reshape(-1, n_cells), dtype=np.uint8)

    if use_cpp and _has_cpp_ipf():
        expected_2d = np.empty((batch_size, n_cells), dtype=np.float64)
        extrap_2d = np.empty((batch_size, n_cells), dtype=np.float64)
        conv_u8 = np.empty((batch_size,), dtype=np.uint8)
        n_iter_out = np.empty((batch_size,), dtype=np.int32)

        _core.ipf_batch(
            counts_arr.reshape(batch_size, n_cells),
            np.ascontiguousarray(q_refs.reshape(-1, n_cells), dtype=np.float64),
            masks_u8,
            list(table_shape),
            [list(g) for g in norm_margins],
            float(tol),
            int(max_iter),
            expected_2d,
            extrap_2d,
            conv_u8,
            n_iter_out,
        )
        return (
            expected_2d.reshape((batch_size,) + table_shape),
            extrap_2d.reshape((batch_size,) + table_shape),
            conv_u8.astype(bool),
            n_iter_out,
        )

    expected_out = np.empty((batch_size,) + table_shape, dtype=np.float64)
    extrap_out = np.empty((batch_size,) + table_shape, dtype=np.float64)
    converged_out = np.empty((batch_size,), dtype=bool)
    n_iter_out = np.empty((batch_size,), dtype=np.int32)

    q_broadcast = q_refs.shape[0] == 1
    m_broadcast = masks_norm is None or masks_norm.shape[0] == 1
    default_mask = np.ones(table_shape, dtype=bool) if masks_norm is None else masks_norm[0]

    for b in range(batch_size):
        q_b = q_refs[0] if q_broadcast else q_refs[b]
        mask_b = default_mask if m_broadcast else masks_norm[b]
        exp_b, extrap_b, _, conv_b, it_b, _, _ = _ipf_numpy_core(
            counts_arr[b], q_b, mask_b, norm_margins, tol, max_iter
        )
        expected_out[b] = exp_b
        extrap_out[b] = extrap_b
        converged_out[b] = conv_b
        n_iter_out[b] = it_b

    return expected_out, extrap_out, converged_out, n_iter_out
