"""Contrast tests (C1, C3), nested Rungs 1–3, and streaming max-T permutations.

Every contrast test in Damask follows the unified extra-coordinate I-projection
principle (Proposal §7.1):

- ``C1`` / ``C3`` (:func:`build_contrast_table`, :func:`test_contrast_c1_mask`):
  Stack ``K >= 2`` corpora into a ``(4,)*r + (K,)`` table over ``X_S x L`` and
  fit the nested 3-rung hierarchical contrast ladder using ``damask.ipf`` with
  full label-fibre blanking ``mask[x, :] = False`` for every ``x in O(a)``
  (with exact ``0.5 * G^2`` scaling and ``d_+(r) * (K - 1)`` degrees of freedom
  on palindromic double-strand tables).
- ``C1`` exact 1D fibre (:func:`test_contrast_c1_exact_fibre`): collapsed
  ``2^r x 2`` exact conditional fibre test and Tarone ``p_min`` via
  :func:`damask.fibre.exact_fibre_batch`.
- Streaming Westfall–Young max-T (:func:`permutation_max_t_c1`): pre-draws
  permuted group labels once from ``seed`` (optionally stratified within
  ``corpus.strata``) and streams one mask at a time via
  :func:`damask.counting.extract_sparse_seq_windows` into a bounded-RAM
  :class:`damask.types.MaxTAccumulator`.
"""

from __future__ import annotations

import functools
import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy import linalg as la
from scipy import sparse, special, stats as sp_stats

from damask import counting, fibre, ipf as ipf_mod, priors, stats as stats_mod
from damask._utils import _g2_masked
from damask.masks import build_rc_word_perm, palindromic_sym_df, word_code_to_tuple
from damask.types import (
    ALPHABET_SIZE,
    ContrastScanTable,
    Corpus,
    IPFResult,
    Mask,
    MaskCountTable,
    MaskTestResult,
    MaxTAccumulator,
    NullSpaceFisher,
    PostPeelState,
    WordScanTable,
)

_LEVERAGE_GUARD: float = 1e-10
_EXTRAP_ZERO_TOL: float = 1e-15
_EIG_RANK_TOL: float = 1e-10
_PERM_CHUNK_SIZE: int = 256
_DENSE_BLOCK_MAX_ELEMS: int = 1_048_576  # 8 MB float64 chunk cap for H_blk


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------
def _chi2_sf(stat: float, df: int) -> float:
    """Accurate upper-tail chi-square p-value, using erfc for df == 1."""
    if df <= 0:
        return 0.0 if stat == math.inf else 1.0
    if not math.isfinite(stat):
        return 0.0 if stat == math.inf else float(np.nan)
    if stat <= 0.0:
        return 1.0
    if df == 1:
        return float(special.erfc(math.sqrt(0.5 * stat)))
    return float(sp_stats.chi2.sf(stat, df))


def _p_to_equiv_abs_z(p_val: float) -> float:
    """Convert two-sided p-value in [0, 1] to equivalent standard normal |z|."""
    if not math.isfinite(p_val) or p_val >= 1.0:
        return 0.0
    if p_val <= 0.0:
        return float(np.inf)
    # erfc(|z| / sqrt(2)) = p  =>  |z| = sqrt(2) * erfcinv(p)
    val = float(special.erfcinv(p_val))
    return math.sqrt(2.0) * val if math.isfinite(val) else float(np.inf)


def _subset_corpus(corpus: Corpus, seq_indices: np.ndarray) -> Corpus:
    """Extract a contiguous CSR sub-Corpus for ``seq_indices`` (without strata)."""
    return corpus.take(seq_indices, keep_strata=False)


def _validate_nonneg_int_labels(labels: np.ndarray | None) -> np.ndarray:
    if labels is None:
        raise ValueError("corpus.labels must not be None for contrast operations")
    arr = np.asarray(labels)
    if arr.dtype == np.bool_ or not np.issubdtype(arr.dtype, np.integer):
        raise TypeError(f"corpus.labels must have an integer dtype, got {arr.dtype}")
    if arr.ndim != 1:
        raise ValueError(f"corpus.labels must be 1D, got shape {arr.shape}")
    if arr.size == 0 or int(arr.min()) < 0:
        raise ValueError("corpus.labels must be non-empty and contain non-negative integers")
    return arr


@functools.lru_cache(maxsize=16)
def _rung2_additive_design(order: int) -> np.ndarray:
    """Additive position-wise base design matrix Z of shape (4**r, 1 + 3*r)."""
    n_words = ALPHABET_SIZE ** order
    coords = np.array(np.unravel_index(np.arange(n_words), (ALPHABET_SIZE,) * order)).T
    cols = [np.ones((n_words, 1), dtype=np.float64)]
    for j in range(order):
        for b in range(1, ALPHABET_SIZE):
            cols.append((coords[:, j] == b).astype(np.float64)[:, None])
    z_mat = np.ascontiguousarray(np.hstack(cols), dtype=np.float64)
    z_mat.setflags(write=False)
    return z_mat


def _has_zero_contrast_submargin_after_blanking(
    obs: np.ndarray,
    m1_mask: np.ndarray,
    word_code: int,
    order: int,
    label_idx: int,
) -> bool:
    """Return True iff blanking O(a) x L empties any nucleotide r-margin through (a, label_idx).

    Only checks the ``r`` nucleotide-dropped margins (axes ``0 .. r-1`` at fixed
    label ``label_idx``). The pooled word margin (axis ``r``) is intentionally
    excluded because blanking ``O(a) x L`` always zeros that fibre by definition.
    """
    coords = word_code_to_tuple(word_code, order)
    active_obs = np.where(m1_mask, obs, 0.0)
    for axis in range(order):
        idx: list[int | slice] = list(coords) + [label_idx]
        idx[axis] = slice(None)
        if float(np.sum(active_obs[tuple(idx)])) <= 0.0:
            return True
    return False


def _canonical_orbit(code: int, is_pal_both: bool, rc_perm: np.ndarray) -> tuple[int, ...]:
    if is_pal_both:
        rc_a = int(rc_perm[code])
        return (code,) if rc_a == code else (code, rc_a)
    return (code,)


def _compute_rung1_window_p(
    obs_2d: np.ndarray,
    sel: np.ndarray,
    is_pal_both: bool,
    rc_perm: np.ndarray,
) -> np.ndarray:
    """Exact window-level Rung 1 p-values for margins ``{(r,), (0,...,r-1)}``.

    Under the independence model with margins ``{(r,), (0,...,r-1)}``, blanking
    the full label fibre ``O(a) x L`` reduces identically (to machine precision)
    to the ``2 x K`` likelihood-ratio G-test comparing orbit ``O(a)`` counts
    against the remaining words (scaled by ``0.5`` on palindromic double-strand
    tables).
    """
    n_rows = int(sel.size)
    k_levels = obs_2d.shape[1]
    col_totals = obs_2d.sum(axis=0)  # (K,)
    pos_cols = col_totals > 0.0
    k_pos = int(np.count_nonzero(pos_cols))
    total_n = float(col_totals.sum())

    if k_pos < 2 or total_n <= 0.0:
        return np.ones(n_rows, dtype=np.float64)

    obs_pos = obs_2d[:, pos_cols]  # (4^r, k_pos)
    col_pos = col_totals[pos_cols]  # (k_pos,)
    df_r1 = k_pos - 1

    # Orbit count vector n_O(a, l) and total n_O(a, .)
    if is_pal_both:
        rc_sel = rc_perm[sel]
        is_self = sel == rc_sel
        n_orb = np.where(
            is_self[:, None],
            obs_pos[sel],
            obs_pos[sel] + obs_pos[rc_sel],
        )
    else:
        n_orb = obs_pos[sel]

    n_orb_tot = n_orb.sum(axis=1)  # (n_rows,)
    n_rest = col_pos[None, :] - n_orb  # (n_rows, k_pos)
    n_rest_tot = total_n - n_orb_tot  # (n_rows,)

    valid = (n_orb_tot > 0.0) & (n_rest_tot > 0.0)
    p_out = np.ones(n_rows, dtype=np.float64)
    if not np.any(valid):
        return p_out

    v_orb = n_orb[valid]
    v_orb_tot = n_orb_tot[valid, None]
    v_rest = np.maximum(n_rest[valid], 0.0)
    v_rest_tot = n_rest_tot[valid, None]
    col_frac = col_pos[None, :] / total_n

    exp_orb = v_orb_tot * col_frac
    exp_rest = v_rest_tot * col_frac

    with np.errstate(divide="ignore", invalid="ignore"):
        t_orb = np.where(v_orb > 0.0, v_orb * np.log(v_orb / exp_orb), 0.0)
        t_rest = np.where(v_rest > 0.0, v_rest * np.log(v_rest / exp_rest), 0.0)
    g2_raw = np.maximum(0.0, 2.0 * (t_orb.sum(axis=1) + t_rest.sum(axis=1)))
    if is_pal_both:
        g2_raw = 0.5 * g2_raw

    if df_r1 == 1:
        p_valid = special.erfc(np.sqrt(0.5 * g2_raw))
    else:
        p_valid = sp_stats.chi2.sf(g2_raw, df_r1)
    p_out[valid] = np.asarray(p_valid, dtype=np.float64)
    return p_out


def _compute_rung2_p(
    obs: np.ndarray,
    sel: np.ndarray,
    is_pal_both: bool,
    rc_perm: np.ndarray,
    *,
    t2a_screen_z: float,
    tol: float,
    max_iter: int,
    use_cpp: bool,
) -> np.ndarray:
    """Compute Rung 2 p-values (margins ``{(0,r), ..., (r-1,r), (0,...,r-1)}``).

    Fits ``M_0^(2)`` via IPF, computes exact multinomial-logistic Haberman/Rao
    score p-values for all words in O(4^r * (3r+1)^2 * (K-1)^2), and upgrades
    every candidate with equivalent ``|z| >= t2a_screen_z`` (all active
    identifiable words when ``t2a_screen_z == 0.0``) to exact warm-started
    blanked-fibre IPF likelihood-ratio p-values via ``ipf_batch``.
    """
    r = obs.ndim - 1
    k_levels = obs.shape[-1]
    n_words = ALPHABET_SIZE ** r
    n_rows = int(sel.size)

    obs_2d = obs.reshape(n_words, k_levels)
    col_totals = obs_2d.sum(axis=0)
    pos_cols = np.flatnonzero(col_totals > 0.0)
    k_pos = int(pos_cols.size)
    if k_pos < 2 or float(col_totals.sum()) <= 0.0:
        return np.ones(n_rows, dtype=np.float64)

    margins_r2 = tuple((j, r) for j in range(r)) + (tuple(range(r)),)
    m0_r2 = ipf_mod.ipf(
        obs,
        prior=None,
        mask=None,
        margins=margins_r2,
        tol=tol,
        max_iter=max_iter,
        return_log_potentials=False,
        use_cpp=use_cpp,
        compute_diagnostics=False,
    )
    m0_exp = np.asarray(m0_r2.expected, dtype=np.float64)
    m0_2d = m0_exp.reshape(n_words, k_levels)
    g2_m0 = _g2_masked(obs, m0_exp, None)

    # Exact multinomial-logistic score on positive-total label levels (ref = pos_cols[0]).
    sub_cols = pos_cols[1:]  # length km1 = k_pos - 1
    km1 = int(sub_cols.size)
    z_design = _rung2_additive_design(r)  # (4^r, p_z)
    p_z = z_design.shape[1]

    m0_pos_cols = m0_2d[:, pos_cols]
    n_word_tot = m0_pos_cols.sum(axis=1)  # (4^r,)
    probs_sub = np.zeros((n_words, km1), dtype=np.float64)
    has_word = n_word_tot > 0.0
    if np.any(has_word):
        probs_sub[has_word] = m0_2d[has_word][:, sub_cols] / n_word_tot[has_word, None]

    # Per-word multinomial covariance V[x] = n_x * (diag(p_x) - p_x p_x^T), shape (4^r, km1, km1).
    eye_km1 = np.eye(km1, dtype=np.float64)[None, :, :]
    v_mat = n_word_tot[:, None, None] * (
        probs_sub[:, :, None] * eye_km1 - probs_sub[:, :, None] * probs_sub[:, None, :]
    )

    # Primal Fisher information H of shape (km1 * p_z, km1 * p_z).
    h_mat = np.zeros((km1 * p_z, km1 * p_z), dtype=np.float64)
    for a in range(km1):
        for b in range(a, km1):
            blk = (z_design.T * v_mat[:, a, b]) @ z_design
            h_mat[a * p_z : (a + 1) * p_z, b * p_z : (b + 1) * p_z] = blk
            if b != a:
                h_mat[b * p_z : (b + 1) * p_z, a * p_z : (a + 1) * p_z] = blk.T
    h_inv = np.linalg.pinv(h_mat, rcond=1e-12)

    res_sub = obs_2d[:, sub_cols] - m0_2d[:, sub_cols]  # (4^r, km1)

    p_out = np.ones(n_rows, dtype=np.float64)
    df_row = np.zeros(n_rows, dtype=np.int16)
    z_equiv = np.zeros(n_rows, dtype=np.float64)

    if km1 == 1:
        # Fast vectorised K == 2 path: V_x is scalar v_x, H_inv is (p_z, p_z).
        v_1d = v_mat[:, 0, 0]
        zh = z_design @ h_inv  # (4^r, p_z)
        h_quad_self = np.einsum("ij,ij->i", zh, z_design)
        if is_pal_both:
            h_quad_rc = np.einsum("ij,ij->i", zh, z_design[rc_perm])
            is_self_all = np.arange(n_words, dtype=np.intp) == rc_perm
            var_all = np.where(
                is_self_all,
                2.0 * (v_1d - (v_1d ** 2) * h_quad_self),
                v_1d - (v_1d ** 2) * (h_quad_self + h_quad_rc),
            )
        else:
            var_all = v_1d - (v_1d ** 2) * h_quad_self

        v_sel = v_1d[sel]
        var_sel = var_all[sel]
        ident = (v_sel > 0.0) & (var_sel > _LEVERAGE_GUARD * np.maximum(v_sel, 1e-30))
        df_row[ident] = 1
        z_sel = np.zeros(n_rows, dtype=np.float64)
        z_sel[ident] = np.abs(res_sub[sel[ident], 0]) / np.sqrt(var_sel[ident])
        z_equiv = z_sel
        p_out[ident] = np.asarray(special.erfc(z_sel[ident] / math.sqrt(2.0)), dtype=np.float64)
    else:
        for i in range(n_rows):
            a = int(sel[i])
            if n_word_tot[a] <= 0.0:
                continue
            v_a = v_mat[a]
            if float(np.max(np.diag(v_a))) <= 0.0:
                continue
            aa = (v_a[:, :, None] * z_design[a][None, None, :]).reshape(km1, km1 * p_z)
            s_aa = v_a - aa @ h_inv @ aa.T
            if is_pal_both:
                rc_a = int(rc_perm[a])
                if rc_a == a:
                    s_cov = 2.0 * s_aa
                else:
                    v_rc = v_mat[rc_a]
                    arc = (v_rc[:, :, None] * z_design[rc_a][None, None, :]).reshape(km1, km1 * p_z)
                    s_cov = s_aa - aa @ h_inv @ arc.T
            else:
                s_cov = s_aa
            s_cov = 0.5 * (s_cov + s_cov.T)
            evals, evecs = la.eigh(s_cov)
            max_ev = float(evals[-1]) if evals.size > 0 else 0.0
            v_scale = float(np.max(np.diag(v_a)))
            if max_ev <= _LEVERAGE_GUARD * max(v_scale, 1e-30):
                continue
            keep = evals > _EIG_RANK_TOL * max_ev
            d_a = int(np.count_nonzero(keep))
            if d_a == 0:
                continue
            proj = evecs[:, keep].T @ res_sub[a]
            q_stat = float(np.sum((proj * proj) / evals[keep]))
            p_val = _chi2_sf(q_stat, d_a)
            df_row[i] = d_a
            p_out[i] = p_val
            z_equiv[i] = _p_to_equiv_abs_z(p_val)

    # Upgrade screened candidates (or all identifiable words when t2a_screen_z == 0.0)
    # to exact blanked-fibre IPF likelihood-ratio p-values on margins_r2.
    cand_rows = np.flatnonzero((df_row > 0) & (z_equiv >= t2a_screen_z))
    n_cand = int(cand_rows.size)
    if n_cand > 0:
        masks_batch = np.ones((n_cand,) + obs.shape, dtype=bool)
        for idx in range(n_cand):
            code = int(sel[int(cand_rows[idx])])
            orbit = _canonical_orbit(code, is_pal_both, rc_perm)
            m_2d = masks_batch[idx].reshape(n_words, k_levels)
            for x in orbit:
                m_2d[x, :] = False

        exp_b, _, _, _ = ipf_mod.ipf_batch(
            np.broadcast_to(obs, (n_cand,) + obs.shape),
            masks_batch=masks_batch,
            margins=margins_r2,
            inits_batch=m0_exp,
            tol=tol,
            max_iter=max_iter,
            use_cpp=use_cpp,
        )
        for idx in range(n_cand):
            row_i = int(cand_rows[idx])
            g2_m1 = _g2_masked(obs, exp_b[idx], masks_batch[idx])
            if math.isinf(g2_m0) and math.isfinite(g2_m1):
                raw_diff = float(np.inf)
            else:
                raw_diff = max(0.0, g2_m0 - g2_m1)
            g2_c = 0.5 * raw_diff if is_pal_both else raw_diff
            p_out[row_i] = _chi2_sf(g2_c, int(df_row[row_i]))

    return p_out


def _compute_single_corpus_deltas(
    table: MaskCountTable,
    sel: np.ndarray,
    upgrade_rows: np.ndarray,
    is_pal_both: bool,
    rc_perm: np.ndarray,
    *,
    tol: float,
    max_iter: int,
    use_cpp: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute per-word single-corpus ``(delta_bg, delta_fg)`` for binary ``K == 2`` tables.

    Uses fast exact 1-step ``T2b`` Fisher-scoring estimates for all words and
    upgrades ``upgrade_rows`` to exact warm-started orbit-blanked ``T2a`` MLE
    estimates (with Haldane-Anscombe ``+0.5`` boundary fallback).
    """
    r = table.mask.order
    n_words = ALPHABET_SIZE ** r
    n_rows = int(sel.size)
    deltas_out: list[np.ndarray] = []

    for lbl_idx in (0, 1):
        sub_obs = np.ascontiguousarray(table.counts[..., lbl_idx], dtype=np.float64)
        sub_total = float(sub_obs.sum())
        sub_tbl = MaskCountTable(
            mask=table.mask,
            counts=sub_obs,
            n_windows=int(round(sub_total)),
            n_loci=int(round(sub_total / 2.0)) if table.strand_mode == "both" else int(round(sub_total)),
            strand_mode=table.strand_mode,
            label_levels=None,
        )

        if sub_total <= 0.0:
            deltas_out.append(np.zeros(n_rows, dtype=np.float64))
            continue

        m0_sub = ipf_mod.ipf(
            sub_obs,
            prior=None,
            mask=None,
            margins=None,
            tol=tol,
            max_iter=max_iter,
            return_log_potentials=False,
            use_cpp=use_cpp,
            compute_diagnostics=False,
        )
        zero_tol = 1e-11 * sub_total / n_words if m0_sub.has_boundary_zeros else 0.0
        fisher_sub = stats_mod.build_null_space_fisher(
            m0_sub.expected,
            active_mask=None,
            is_palindromic_both_strand=is_pal_both,
            rc_word_perm=rc_perm,
            zero_tol=zero_tol,
        )
        scan_sub = stats_mod.score_words_t2b(
            sub_tbl,
            m0_sub,
            fisher_sub,
            rc_word_perm=rc_perm,
            _kirkwood_sel=np.zeros(n_rows, dtype=np.float64),
        )
        delta_vec = scan_sub.delta_hat.copy()

        # Upgrade active identifiable candidate rows to exact blanked T2a delta_hat.
        if upgrade_rows.size > 0 and fisher_sub.effective_df > 0:
            m0_flat = m0_sub.expected.ravel()
            valid_upg = np.array(
                [
                    int(row)
                    for row in upgrade_rows
                    if fisher_sub.active_mask[int(sel[int(row)])]
                    and m0_flat[int(sel[int(row)])] > 0.0
                    and scan_sub.leverage_1_minus_h[int(row)] > _LEVERAGE_GUARD
                ],
                dtype=np.intp,
            )
            n_u = int(valid_upg.size)
            if n_u > 0:
                masks_b = np.ones((n_u,) + sub_obs.shape, dtype=bool)
                for idx in range(n_u):
                    code = int(sel[int(valid_upg[idx])])
                    orbit = _canonical_orbit(code, is_pal_both, rc_perm)
                    m_flat = masks_b[idx].ravel()
                    for x in orbit:
                        m_flat[x] = False
                _, extrap_b, _, _ = ipf_mod.ipf_batch(
                    np.broadcast_to(sub_obs, (n_u,) + sub_obs.shape),
                    masks_batch=masks_b,
                    inits_batch=m0_sub.expected,
                    tol=tol,
                    max_iter=max_iter,
                    use_cpp=use_cpp,
                )
                obs_flat = sub_obs.ravel()
                for idx in range(n_u):
                    row_i = int(valid_upg[idx])
                    code = int(sel[row_i])
                    n_a = float(obs_flat[code])
                    e_a = float(extrap_b[idx].ravel()[code])
                    coords = word_code_to_tuple(code, r)
                    active_o = np.where(masks_b[idx], sub_obs, 0.0)
                    zero_sm = False
                    for axis in range(r):
                        sl: list[int | slice] = list(coords)
                        sl[axis] = slice(None)
                        if float(np.sum(active_o[tuple(sl)])) <= 0.0:
                            zero_sm = True
                            break
                    if zero_sm:
                        e_a = 0.0
                    if n_a > 0.0 and math.isfinite(e_a) and e_a > _EXTRAP_ZERO_TOL:
                        delta_vec[row_i] = math.log(n_a / e_a)
                    elif math.isfinite(e_a) and e_a >= 0.0:
                        delta_vec[row_i] = math.log((max(n_a, 0.0) + 0.5) / (e_a + 0.5))
                    else:
                        delta_vec[row_i] = 0.0

        deltas_out.append(delta_vec)

    return deltas_out[0], deltas_out[1]


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------
def build_contrast_table(
    corpus: Corpus,
    mask: Mask,
    *,
    label_levels: tuple[str, ...] | None = None,
    use_cpp: bool = True,
) -> MaskCountTable:
    """Build a ``(4,)*r + (K,)`` contrast count table stacked by ``corpus.labels``.

    Parameters
    ----------
    corpus:
        Input CSR :class:`Corpus` with non-``None`` non-negative integer
        ``corpus.labels`` containing at least ``2`` distinct label values.
        Sorted unique integer labels are mapped to trailing axis indices
        ``0 .. K - 1``.
    mask:
        Sparse position :class:`Mask` of order ``r``.
    label_levels:
        Optional tuple of ``K`` level names matching sorted unique labels.
        Defaults to stringified sorted label integers (e.g. ``("0", "1")``).
    use_cpp:
        Dispatch per-label counting to compiled C++20 kernels when available.

    Returns
    -------
    MaskCountTable
        Contrast count table with shape ``(4,)*r + (K,)``, ``label_levels``,
        and summed ``n_windows`` / ``n_loci``.
    """
    if not isinstance(mask, Mask):
        raise TypeError(f"mask must be a Mask instance, got {type(mask).__name__}")
    labels = _validate_nonneg_int_labels(corpus.labels)
    unique_labels = np.unique(labels)
    k_levels = int(unique_labels.size)
    if k_levels < 2:
        raise ValueError(
            f"build_contrast_table requires >= 2 distinct labels in corpus.labels, got {unique_labels.tolist()}"
        )

    if label_levels is not None:
        resolved_levels = tuple(str(lv) for lv in label_levels)
        if len(resolved_levels) != k_levels:
            raise ValueError(
                f"len(label_levels)={len(resolved_levels)} does not match "
                f"number of distinct labels K={k_levels}"
            )
    else:
        resolved_levels = tuple(str(int(lv)) for lv in unique_labels.tolist())

    r = mask.order
    counts = np.empty((ALPHABET_SIZE,) * r + (k_levels,), dtype=np.int64)
    total_windows = 0
    total_loci = 0

    for k, lbl in enumerate(unique_labels.tolist()):
        seq_idx = np.flatnonzero(labels == lbl)
        sub_corpus = _subset_corpus(corpus, seq_idx)
        sub_tbl = counting.count_mask(sub_corpus, mask, use_cpp=use_cpp)
        counts[..., k] = sub_tbl.counts
        total_windows += sub_tbl.n_windows
        total_loci += sub_tbl.n_loci

    return MaskCountTable(
        mask=mask,
        counts=counts,
        n_windows=total_windows,
        n_loci=total_loci,
        strand_mode=corpus.strand_mode,
        label_levels=resolved_levels,
    )


def test_contrast_c1_mask(
    table: MaskCountTable,
    *,
    mask_idx: int = 0,
    t2a_screen_z: float = 2.5,
    alpha_rung: float = 0.05,
    compute_rungs: bool = True,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    return_fisher: bool = False,
) -> tuple[MaskTestResult, ContrastScanTable] | tuple[MaskTestResult, ContrastScanTable, NullSpaceFisher]:
    """Run ``C1`` (``K = 2``) or ``C3`` (``K >= 2``) extra-coordinate contrast tests on one mask.

    Fits the nested 3-rung hierarchical contrast ladder on the ``(4,)*r + (K,)``
    table via ``damask.ipf`` with full label-fibre blanking ``mask[x, :] = False``
    for every ``x in O(a)`` (and exact ``0.5 * G^2`` scaling with
    ``d_+(r) * (K - 1)`` mask degrees of freedom on palindromic double-strand
    tables):

    - **Rung 1:** margins ``{(r,), (0,...,r-1)}`` (window-level word frequency
      homogeneity).
    - **Rung 2:** margins ``{(0,r), ..., (r-1,r), (0,...,r-1)}`` (differential
      beyond differential position-wise single-base composition).
    - **Rung 3:** all ``r``-way margins of the ``(r+1)``-way table (full
      ``C1``/``C3`` differential top-order interaction lattice).

    Effect-size conventions
    -----------------------
    - For binary contrasts (``K == 2``, label ``0 = bg``, label ``1 = fg``):
      ``joint_delta_diff`` is the exact gauge-invariant ``M_1`` log-odds
      contrast ``log(n[a,1]/n[a,0]) - log(extrap[a,1]/extrap[a,0])`` on
      screened words (with gauge-normalized Haldane-Anscombe ``+0.5`` fallback
      on zero/boundary cells) and the exact 1-step Fisher-scoring contrast on
      unscreened words; ``se_diff`` is its exact Fisher standard error;
      ``delta_fg``, ``delta_bg``, and ``quick_delta_diff = delta_fg - delta_bg``
      report the separate single-corpus effects.
    - For multi-class homogeneity contrasts (``K > 2``, ``C3``): there is no
      unique signed two-group contrast direction, so ``delta_fg``, ``delta_bg``,
      ``joint_delta_diff``, ``quick_delta_diff``, and ``se_diff`` are set to
      ``NaN``, while ``g2_contrast``, ``df`` (``<= K - 1``), and ``rung1_p`` /
      ``rung2_p`` / ``rung3_p`` report the exact multi-df homogeneity tests.
    - ``irreducible_rung`` is ``3`` if ``rung3_p < alpha_rung``, else ``2`` if
      ``rung2_p < alpha_rung``, else ``1`` if ``rung1_p < alpha_rung``, else
      ``0`` (when ``compute_rungs=False``, ``rung1_p`` and ``rung2_p`` are
      ``NaN`` and ``irreducible_rung`` is ``3`` if ``rung3_p < alpha_rung``
      else ``0``).
    """
    if table.label_levels is None:
        raise ValueError(
            "test_contrast_c1_mask requires a contrast MaskCountTable with label_levels != None"
        )
    if not math.isfinite(t2a_screen_z) or t2a_screen_z < 0.0:
        raise ValueError(f"t2a_screen_z must be finite and >= 0, got {t2a_screen_z}")
    if not math.isfinite(alpha_rung) or not (0.0 < alpha_rung < 1.0):
        raise ValueError(f"alpha_rung must lie in (0, 1), got {alpha_rung}")
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError(f"tol must be finite and > 0, got {tol}")
    if max_iter < 1:
        raise ValueError(f"max_iter must be >= 1, got {max_iter}")

    r = table.mask.order
    k_levels = len(table.label_levels)
    n_words = ALPHABET_SIZE ** r
    n_cells = n_words * k_levels
    obs = np.ascontiguousarray(table.counts, dtype=np.float64)
    obs_2d = obs.reshape(n_words, k_levels)
    total_count = float(obs.sum())

    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")
    rc_w = build_rc_word_perm(r).astype(np.intp)
    codes_all = np.arange(n_words, dtype=np.intp)
    sel = np.flatnonzero(codes_all <= rc_w) if is_pal_both else codes_all
    n_rows = int(sel.size)
    word_dtype = np.uint16 if r <= 8 else np.uint32

    # 1. Rung 3 M_0 IPF, NullSpaceFisher, and mask-level T1 test.
    m0_res = ipf_mod.ipf(
        obs,
        prior=None,
        mask=None,
        margins=None,
        tol=tol,
        max_iter=max_iter,
        return_log_potentials=False,
        use_cpp=use_cpp,
        compute_diagnostics=True,
    )
    m0_exp = np.asarray(m0_res.expected, dtype=np.float64)
    m0_2d = m0_exp.reshape(n_words, k_levels)
    zero_tol_0 = (
        1e-11 * total_count / n_cells
        if (m0_res.has_boundary_zeros and total_count > 0.0)
        else 0.0
    )
    fisher_m0 = stats_mod.build_null_space_fisher(
        m0_exp,
        active_mask=None,
        is_palindromic_both_strand=is_pal_both,
        rc_word_perm=rc_w,
        zero_tol=zero_tol_0,
    )
    mask_res = stats_mod.test_mask_t1(table, m0_res, fisher=fisher_m0)
    g2_m0 = _g2_masked(obs, m0_exp, None)

    # 2. Rung 3 per-word T2b score statistics and exact per-word degrees of freedom.
    rung3_p = np.ones(n_rows, dtype=np.float64)
    g2_contrast = np.zeros(n_rows, dtype=np.float64)
    df_arr = np.zeros(n_rows, dtype=np.int16)
    z_equiv = np.zeros(n_rows, dtype=np.float64)

    joint_delta_diff = np.full(n_rows, np.nan, dtype=np.float64)
    se_diff = np.full(n_rows, np.nan, dtype=np.float64)

    if fisher_m0.effective_df > 0:
        if k_levels == 2:
            active_2d = fisher_m0.active_mask.reshape(n_words, 2)
            var_1 = fisher_m0.diag_var.reshape(n_words, 2)[:, 1]
            m0_0 = m0_2d[sel, 0]
            m0_1 = m0_2d[sel, 1]
            v_harm = np.where(
                (m0_0 > 0.0) & (m0_1 > 0.0),
                (m0_0 * m0_1) / np.maximum(m0_0 + m0_1, 1e-30),
                0.0,
            )
            var_sel = var_1[sel]
            ident = (
                active_2d[sel, 0]
                & active_2d[sel, 1]
                & (v_harm > 0.0)
                & (var_sel > _LEVERAGE_GUARD * v_harm)
            )
            df_arr[ident] = 1
            res_1 = obs_2d[sel, 1] - m0_1
            z_signed = np.zeros(n_rows, dtype=np.float64)
            z_signed[ident] = res_1[ident] / np.sqrt(var_sel[ident])
            z_equiv = np.abs(z_signed)
            g2_contrast[ident] = z_signed[ident] ** 2
            rung3_p[ident] = np.asarray(
                special.erfc(z_equiv[ident] / math.sqrt(2.0)), dtype=np.float64
            )

            # Exact 1-step Fisher-scoring joint_delta_diff and se_diff on M_0.
            is_self_sel = is_pal_both & (sel == rc_w[sel])
            se_scale_sel = np.where(is_self_sel, 2.0, 1.0)
            joint_delta_diff[:] = 0.0
            joint_delta_diff[ident] = se_scale_sel[ident] * res_1[ident] / var_sel[ident]
            se_diff[ident] = se_scale_sel[ident] / np.sqrt(var_sel[ident])
        else:
            # General K >= 3 exact multi-df score from NullSpaceFisher.
            z_all = la.solve_triangular(
                fisher_m0.chol_inv_fisher,
                fisher_m0.eff_basis.T,
                lower=True,
                check_finite=False,
            )  # (effective_df, |S_+|)
            active_flat = fisher_m0.active_mask
            pos_lookup = np.full(n_cells, -1, dtype=np.intp)
            pos_lookup[active_flat] = np.arange(int(np.count_nonzero(active_flat)), dtype=np.intp)
            pos_2d = pos_lookup.reshape(n_words, k_levels)
            c_pal = 2.0 if is_pal_both else 1.0

            for i in range(n_rows):
                a = int(sel[i])
                cols_a = pos_2d[a]
                act_l = cols_a >= 0
                n_act_l = int(np.count_nonzero(act_l))
                if n_act_l < 2:
                    continue
                z_a = z_all[:, cols_a[act_l]]  # (d_eff, n_act_l)
                sigma_a = c_pal * (z_a.T @ z_a)
                sigma_a = 0.5 * (sigma_a + sigma_a.T)
                evals, evecs = la.eigh(sigma_a)
                max_ev = float(evals[-1]) if evals.size > 0 else 0.0
                m_scale = float(np.mean(m0_2d[a, act_l]))
                if max_ev <= _LEVERAGE_GUARD * max(m_scale, 1e-30):
                    continue
                keep = evals > _EIG_RANK_TOL * max_ev
                d_a = int(np.count_nonzero(keep))
                if d_a <= 0:
                    continue
                r_a = obs_2d[a, act_l] - m0_2d[a, act_l]
                proj = evecs[:, keep].T @ r_a
                q_stat = float(np.sum((proj * proj) / evals[keep]))
                p_val = _chi2_sf(q_stat, d_a)
                df_arr[i] = d_a
                g2_contrast[i] = q_stat
                rung3_p[i] = p_val
                z_equiv[i] = _p_to_equiv_abs_z(p_val)

    # 3. Exact warm-started full-fibre-blanked T2a upgrade on screened Rung 3 candidates.
    upgrade_rows = np.flatnonzero((df_arr > 0) & (z_equiv >= t2a_screen_z))
    n_upg = int(upgrade_rows.size)
    if n_upg > 0:
        masks_batch = np.ones((n_upg,) + obs.shape, dtype=bool)
        orbits: list[tuple[int, ...]] = []
        for idx in range(n_upg):
            code = int(sel[int(upgrade_rows[idx])])
            orbit = _canonical_orbit(code, is_pal_both, rc_w)
            orbits.append(orbit)
            m_2d = masks_batch[idx].reshape(n_words, k_levels)
            for x in orbit:
                m_2d[x, :] = False

        exp_b, extrap_b, _, _ = ipf_mod.ipf_batch(
            np.broadcast_to(obs, (n_upg,) + obs.shape),
            masks_batch=masks_batch,
            margins=None,
            inits_batch=m0_exp,
            tol=tol,
            max_iter=max_iter,
            use_cpp=use_cpp,
        )

        base_mask_all = np.ones(obs.shape, dtype=bool)
        for idx in range(n_upg):
            row_i = int(upgrade_rows[idx])
            code = int(sel[row_i])
            orbit = orbits[idx]
            m1_mask = masks_batch[idx]
            m1_exp = exp_b[idx]
            m1_extrap = extrap_b[idx]

            g2_m1 = _g2_masked(obs, m1_exp, m1_mask)
            if math.isinf(g2_m0) and math.isfinite(g2_m1):
                raw_diff = float(np.inf)
            else:
                raw_diff = max(0.0, g2_m0 - g2_m1)
            g2_c = 0.5 * raw_diff if is_pal_both else raw_diff
            g2_contrast[row_i] = g2_c
            rung3_p[row_i] = _chi2_sf(g2_c, int(df_arr[row_i]))

            if k_levels == 2:
                n0 = float(obs_2d[code, 0])
                n1 = float(obs_2d[code, 1])
                extrap_2d = m1_extrap.reshape(n_words, 2)
                e0 = float(extrap_2d[code, 0])
                e1 = float(extrap_2d[code, 1])

                zero_sm0 = _has_zero_contrast_submargin_after_blanking(obs, m1_mask, code, r, 0)
                zero_sm1 = _has_zero_contrast_submargin_after_blanking(obs, m1_mask, code, r, 1)
                if zero_sm0:
                    e0 = 0.0
                if zero_sm1:
                    e1 = 0.0

                is_boundary = (
                    (n0 <= 0.0)
                    or (n1 <= 0.0)
                    or zero_sm0
                    or zero_sm1
                    or (not math.isfinite(e0))
                    or (not math.isfinite(e1))
                    or (e0 <= _EXTRAP_ZERO_TOL)
                    or (e1 <= _EXTRAP_ZERO_TOL)
                )

                # Gauge-normalise (e0, e1) to n0 + n1 so +0.5 fallback is 100% gauge-invariant.
                n_sum = max(n0, 0.0) + max(n1, 0.0)
                if not is_boundary:
                    joint_delta_diff[row_i] = math.log(n1 / n0) - math.log(e1 / e0)
                    e0_norm, e1_norm = e0, e1
                else:
                    s_e0 = max(e0, 0.0) if math.isfinite(e0) else 0.0
                    s_e1 = max(e1, 0.0) if math.isfinite(e1) else 0.0
                    e_tot = s_e0 + s_e1
                    if e_tot > 0.0 and n_sum > 0.0:
                        e0_norm = n_sum * (s_e0 / e_tot)
                        e1_norm = n_sum * (s_e1 / e_tot)
                    else:
                        e0_norm = 0.5 * n_sum
                        e1_norm = 0.5 * n_sum
                    joint_delta_diff[row_i] = math.log((max(n1, 0.0) + 0.5) / (max(n0, 0.0) + 0.5)) - math.log(
                        (e1_norm + 0.5) / (e0_norm + 0.5)
                    )

                # Exact M_1 Fisher SE for joint_delta_diff.
                m_full = m1_exp.copy()
                m_full_2d = m_full.reshape(n_words, 2)
                for x in orbit:
                    if is_boundary:
                        m_full_2d[x, 0] = max(float(obs_2d[x, 0]), 0.0) + 0.5
                        m_full_2d[x, 1] = max(float(obs_2d[x, 1]), 0.0) + 0.5
                    else:
                        m_full_2d[x, 0] = float(obs_2d[x, 0])
                        m_full_2d[x, 1] = float(obs_2d[x, 1])

                var_m1 = stats_mod._compute_m1_word_var(
                    m_full,
                    code * 2 + 1,
                    base_mask_all,
                    is_pal_both,
                    rc_w if is_pal_both else None,
                    fisher_m0=fisher_m0,
                )
                m_f0 = float(m_full_2d[code, 0])
                m_f1 = float(m_full_2d[code, 1])
                v_h_m1 = (m_f0 * m_f1) / (m_f0 + m_f1) if (m_f0 > 0.0 and m_f1 > 0.0) else 0.0
                is_self_conj_pal = is_pal_both and (len(orbit) == 1)
                se_scale = 2.0 if is_self_conj_pal else 1.0

                if var_m1 > 0.0 and v_h_m1 > 0.0 and (var_m1 / v_h_m1) > _LEVERAGE_GUARD:
                    se_diff[row_i] = se_scale / math.sqrt(var_m1)
                else:
                    var_factor = 2.0 if is_self_conj_pal else 1.0
                    se_diff[row_i] = math.sqrt(
                        var_factor
                        * (
                            1.0 / (max(n1, 0.0) + 0.5)
                            + 1.0 / (max(n0, 0.0) + 0.5)
                            + 1.0 / (e1_norm + 0.5)
                            + 1.0 / (e0_norm + 0.5)
                        )
                    )

    # 4. Single-corpus delta_bg, delta_fg, quick_delta_diff (K == 2 only).
    if k_levels == 2:
        delta_bg, delta_fg = _compute_single_corpus_deltas(
            table,
            sel,
            upgrade_rows,
            is_pal_both,
            rc_w,
            tol=tol,
            max_iter=max_iter,
            use_cpp=use_cpp,
        )
        quick_delta_diff = delta_fg - delta_bg
    else:
        delta_bg = np.full(n_rows, np.nan, dtype=np.float64)
        delta_fg = np.full(n_rows, np.nan, dtype=np.float64)
        quick_delta_diff = np.full(n_rows, np.nan, dtype=np.float64)

    # 5. Nested Rung 1 (window-level) and Rung 2 p-values (optional, Audit C #9).
    if compute_rungs:
        rung1_p = _compute_rung1_window_p(obs_2d, sel, is_pal_both, rc_w)

        if r == 2:
            # For r == 2, Rung 2 margins {(0,2),(1,2),(0,1)} coincide identically with Rung 3.
            rung2_p = rung3_p.copy()
        else:
            rung2_p = _compute_rung2_p(
                obs,
                sel,
                is_pal_both,
                rc_w,
                t2a_screen_z=t2a_screen_z,
                tol=tol,
                max_iter=max_iter,
                use_cpp=use_cpp,
            )
    else:
        rung1_p = np.full(n_rows, np.nan, dtype=np.float64)
        rung2_p = np.full(n_rows, np.nan, dtype=np.float64)

    # 6. Irreducible rung assignment: Bonferroni-adjusted within mask (P4-W7).
    irreducible_rung = np.zeros(n_rows, dtype=np.int8)
    n_test = max(1, int(np.count_nonzero(np.isfinite(rung3_p))))
    a_adj = alpha_rung / n_test
    r3_rej = np.isfinite(rung3_p) & (rung3_p <= a_adj)
    r2_rej = np.isfinite(rung2_p) & (rung2_p <= a_adj)
    r1_rej = np.isfinite(rung1_p) & (rung1_p <= a_adj)
    irreducible_rung[r1_rej] = 1
    irreducible_rung[r2_rej] = 2
    irreducible_rung[r3_rej] = 3

    scan_table = ContrastScanTable(
        mask_idx=np.full(n_rows, int(mask_idx), dtype=np.int32),
        order=np.full(n_rows, r, dtype=np.uint8),
        word_code=sel.astype(word_dtype),
        rung1_p=rung1_p,
        rung2_p=rung2_p,
        rung3_p=rung3_p,
        delta_fg=delta_fg,
        delta_bg=delta_bg,
        joint_delta_diff=joint_delta_diff,
        quick_delta_diff=quick_delta_diff,
        se_diff=se_diff,
        g2_contrast=g2_contrast,
        df=df_arr,
        irreducible_rung=irreducible_rung,
    )
    if return_fisher:
        return mask_res, scan_table, fisher_m0
    return mask_res, scan_table


test_contrast_c1_mask.__test__ = False  # type: ignore[attr-defined]


def test_contrast_c1_exact_fibre(
    table: MaskCountTable,
    word_codes: np.ndarray | None = None,
    *,
    alternative: fibre.Alternative = "two-sided",
    two_sided_method: fibre.TwoSidedMethod = "minlike",
    mid_p: bool = False,
    compute_tarone_pmin: bool = True,
    use_cpp: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact 1D conditional fibre test on a binary ``C1`` ``(4,)*r + (2,)`` contrast table.

    Validates that ``table`` is a binary contrast table and delegates to
    :func:`damask.fibre.exact_fibre_batch`.

    Strict validity notice: raw-count 1D fibre inference and Tarone pruning are
    strictly exact on ``strand_mode == "single"`` and asymmetric masks
    (``S != mirror(S)``), not on raw double-strand palindromic tables where
    reverse-complement pairs co-occur at the same locus.
    """
    if table.label_levels is None or len(table.label_levels) != 2:
        raise ValueError(
            "test_contrast_c1_exact_fibre requires a binary contrast MaskCountTable "
            f"(len(label_levels) == 2), got label_levels={table.label_levels!r}"
        )
    if table.counts.ndim != table.mask.order + 1 or table.counts.shape[-1] != 2:
        raise ValueError(
            f"Expected counts shape (4,)*{table.mask.order} + (2,), got {table.counts.shape}"
        )
    return fibre.exact_fibre_batch(
        table.counts,
        word_codes=word_codes,
        alternative=alternative,
        two_sided_method=two_sided_method,
        mid_p=mid_p,
        compute_tarone_pmin=compute_tarone_pmin,
        use_cpp=use_cpp,
    )


test_contrast_c1_exact_fibre.__test__ = False  # type: ignore[attr-defined]


@dataclass(frozen=True)
class PermutationContrastResult:
    """Result of the unified one-pass ``K >= 2`` contrast permutation engine (P4-X3)."""

    n_perm: int
    n_levels: int
    word_obs_stat: tuple[np.ndarray, ...]   # |T2b|/sqrt(c_BF) per mask (col 0)
    word_p_adj: tuple[np.ndarray, ...]      # max-T Phipson-Smyth p_adj per mask
    word_max_null: np.ndarray               # (n_perm,) max word stat across masks
    mask_g2_obs: np.ndarray                 # (n_masks,) observed G^2 (halved if pal both)
    mask_df: np.ndarray                     # (n_masks,) df
    mask_c_bf: np.ndarray                   # (n_masks,) observed Behrens-Fisher c_BF
    mask_bf_flag: np.ndarray                # (n_masks,) bool unequal class dispersion
    mask_z_obs: np.ndarray                  # (n_masks,) (U - mean)/sd with U = G^2/c_BF
    mask_p_marginal: np.ndarray             # (n_masks,) marginal perm p on U
    mask_p_adj: np.ndarray                  # (n_masks,) max-T perm p_adj on mask_z
    mask_max_null: np.ndarray               # (n_perm,) max mask_z across masks
    mask_excluded_sparse: np.ndarray        # (n_masks,) bool excluded before max-T


def _assign_gc_bins(corpus: Corpus, n_gc_bins: int = 8) -> np.ndarray:
    """Assign per-sequence equal-width GC bins for stratified label permutation."""
    n_seqs = corpus.n_seqs
    if n_seqs == 0:
        return np.empty(0, dtype=np.int32)
    gc_means = np.empty(n_seqs, dtype=np.float64)
    bases = corpus.concat_bases
    offs = corpus.offsets
    for i in range(n_seqs):
        seg = bases[int(offs[i]) : int(offs[i + 1])]
        valid = seg < 4
        n_val = int(np.count_nonzero(valid))
        gc_means[i] = (
            float(np.count_nonzero((seg[valid] == 1) | (seg[valid] == 2))) / float(n_val)
            if n_val > 0
            else 0.5
        )
    gc_min = float(np.min(gc_means))
    gc_max = float(np.max(gc_means))
    if gc_max - gc_min < 1e-12 or int(n_gc_bins) <= 1:
        return np.zeros(n_seqs, dtype=np.int32)
    edges = np.linspace(gc_min, gc_max, int(n_gc_bins) + 1)
    return np.clip(
        np.searchsorted(edges, gc_means, side="right") - 1, 0, int(n_gc_bins) - 1
    ).astype(np.int32)


def _draw_k_label_permutations(
    labels_compact: np.ndarray,
    n_perm: int,
    seed: int,
    strata: np.ndarray | None,
    stratified: bool,
) -> np.ndarray:
    """Pre-draw ``(n_seqs, 1 + n_perm)`` uint8 label matrix with observed labels in column 0."""
    n_seqs = int(labels_compact.size)
    labels_u8 = labels_compact.astype(np.uint8, copy=False)
    out = np.empty((n_seqs, 1 + n_perm), dtype=np.uint8)
    out[:, 0] = labels_u8
    if n_perm == 0:
        return out
    rng = np.random.default_rng(seed)

    if stratified and strata is None:
        raise ValueError(
            "stratified=True was requested in permutation_max_t_c1, but corpus.strata is None; "
            "pass corpus.strata explicitly or set auto_gc_strata=True."
        )

    if stratified and strata is not None:
        for s_val in np.unique(strata):
            s_idx = np.flatnonzero(strata == s_val)
            s_lbl = labels_u8[s_idx]
            if np.unique(s_lbl).size >= 2:
                out[s_idx, 1:] = rng.permuted(
                    np.broadcast_to(s_lbl[:, None], (int(s_idx.size), n_perm)),
                    axis=0,
                )
            else:
                out[s_idx, 1:] = s_lbl[:, None]
        return out

    out[:, 1:] = rng.permuted(
        np.broadcast_to(labels_u8[:, None], (n_seqs, n_perm)), axis=0
    )
    return out


def _aggregate_perm_counts_k(
    seq_offsets: np.ndarray,
    word_codes: np.ndarray,
    perm_labels_u8: np.ndarray,
    n_words: int,
    k_levels: int,
) -> np.ndarray:
    """Aggregate per-label counts ``(k_levels, n_words, n_cols)`` with bounded RAM."""
    n_seqs, n_cols = perm_labels_u8.shape
    out = np.zeros((k_levels, n_words, n_cols), dtype=np.float64)
    if word_codes.size == 0 or n_seqs == 0:
        return out

    if n_words <= 2048:
        seq_chunk = max(1, min(n_seqs, _DENSE_BLOCK_MAX_ELEMS // max(n_words, 1)))
        for s0 in range(0, n_seqs, seq_chunk):
            s1 = min(n_seqs, s0 + seq_chunk)
            o0 = int(seq_offsets[s0])
            o1 = int(seq_offsets[s1])
            if o1 <= o0:
                continue
            m = s1 - s0
            sub_lens = np.diff(seq_offsets[s0 : s1 + 1])
            sub_seq = np.repeat(np.arange(m, dtype=np.int64), sub_lens)
            sub_w = word_codes[o0:o1].astype(np.int64, copy=False)
            h_blk = np.bincount(sub_seq * n_words + sub_w, minlength=m * n_words).reshape(
                m, n_words
            ).astype(np.float64)
            lbl_blk = perm_labels_u8[s0:s1, :]
            for p0 in range(0, n_cols, _PERM_CHUNK_SIZE):
                p1 = min(n_cols, p0 + _PERM_CHUNK_SIZE)
                l_sub = lbl_blk[:, p0:p1]
                for lv in range(k_levels):
                    ind = (l_sub == lv).astype(np.float64)
                    out[lv, :, p0:p1] += h_blk.T @ ind
        return out

    seq_lens = np.diff(seq_offsets)
    col_idx = np.repeat(np.arange(n_seqs, dtype=np.int32), seq_lens)
    row_idx = word_codes.astype(np.int32, copy=False)
    h_csr = sparse.csr_matrix(
        (np.ones(row_idx.size, dtype=np.float64), (row_idx, col_idx)),
        shape=(n_words, n_seqs),
    )
    h_csr.sum_duplicates()
    for p0 in range(0, n_cols, _PERM_CHUNK_SIZE):
        p1 = min(n_cols, p0 + _PERM_CHUNK_SIZE)
        l_sub = perm_labels_u8[:, p0:p1]
        for lv in range(k_levels):
            out[lv, :, p0:p1] = h_csr @ (l_sub == lv).astype(np.float64)
    return out


def _compute_cbf_k_all(
    z_seq: np.ndarray,
    q_scaled: np.ndarray,
    seq_lens_f: np.ndarray,
    total_windows: float,
    d_eff_bf: float,
    perm_labels_u8: np.ndarray,
    k_levels: int,
) -> tuple[np.ndarray, bool]:
    """Compute generalised ``K >= 2`` Behrens-Fisher dispersion factor across all columns.

    Reduces identically to ``f_0 * d_1 + f_1 * d_0`` for ``K = 2`` and uses
    ``sum_l (1 - f_l) * d_l / (K - 1)`` for general ``K >= 2``. Returns
    ``(c_bf_all, obs_bf_flag)``.
    """
    n_cols = perm_labels_u8.shape[1]
    c_bf = np.zeros(n_cols, dtype=np.float64)
    d_obs_list: list[float] = []
    for lv in range(k_levels):
        y = (perm_labels_u8 == lv).astype(np.float64)
        k_l = y.sum(axis=0)
        n_l = seq_lens_f @ y
        f_l = n_l / max(total_windows, 1e-12)
        s_l = z_seq @ y
        safe_n = np.maximum(n_l, 1e-12)
        ss_l = (q_scaled @ y) - (total_windows / safe_n) * np.einsum("ij,ij->j", s_l, s_l)
        d_l = np.where(k_l >= 2.0, np.maximum(ss_l / (d_eff_bf * np.maximum(k_l - 1.0, 1.0)), 0.1), 1.0)
        c_bf += (1.0 - f_l) * d_l
        d_obs_list.append(float(d_l[0]))
    c_bf = np.maximum(c_bf / float(max(k_levels - 1, 1)), 1e-6)
    min_d = max(min(d_obs_list), 1e-12)
    max_d = max(d_obs_list)
    obs_flag = bool((max_d / min_d) > 2.0)
    return c_bf, obs_flag


def permutation_max_t_c1(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    n_perm: int = 200,
    seed: int = 0,
    stratified: bool = True,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    auto_gc_strata: bool = False,
    n_gc_strata: int = 8,
    min_expected_cell: float = 5.0,
    allow_r2_inference: bool = False,
    alpha: float = 0.05,
) -> PermutationContrastResult:
    """Unified one-pass Westfall-Young max-T permutation engine for ``K >= 2`` ``C1`` (P4-X3).

    Observed labels occupy **column 0** so observed and permuted statistics share
    the exact same IPF fit, ``zero_tol``, sparse-cell guard, and Behrens-Fisher
    studentisation (clears ``P4-B2``, ``P4-B3``, ``P4-B11`` by construction):

    - Word max-T statistic: ``|T2b| / sqrt(c_BF)`` (``(K-1)``-df Wald ``sqrt(Q_a)`` for ``K>=3``).
    - Mask max-T statistic: ``U = G^2 / c_BF``, standardised across all ``1 + n_perm``
      columns as ``(U - mean(U)) / sd(U)``.
    - Sparse masks (mean expected cell ``< min_expected_cell`` or ``df == 0``) are
      excluded from the max-T family up front.
    """
    if isinstance(n_perm, bool) or not isinstance(n_perm, (int, np.integer)) or n_perm < 1:
        raise ValueError(f"n_perm must be an integer >= 1, got {n_perm!r}")
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError(f"tol must be finite and > 0, got {tol}")
    if max_iter < 1:
        raise ValueError(f"max_iter must be >= 1, got {max_iter}")
    if not math.isfinite(min_expected_cell) or min_expected_cell < 0.0:
        raise ValueError(f"min_expected_cell must be finite and >= 0, got {min_expected_cell}")

    labels = _validate_nonneg_int_labels(corpus.labels)
    uniq, labels_compact = np.unique(labels, return_inverse=True)
    k_levels = int(uniq.size)
    if k_levels < 2:
        raise ValueError(
            f"permutation_max_t_c1 requires >= 2 distinct labels, got {uniq.tolist()}"
        )
    if k_levels > 255:
        raise ValueError(f"permutation_max_t_c1 supports up to 255 label levels, got {k_levels}")

    n_perm_i = int(n_perm)
    n_cols = 1 + n_perm_i
    mask_list = list(masks)
    n_masks = len(mask_list)
    if n_masks == 0:
        return PermutationContrastResult(
            n_perm=n_perm_i,
            n_levels=k_levels,
            word_obs_stat=(),
            word_p_adj=(),
            word_max_null=np.zeros(n_perm_i, dtype=np.float64),
            mask_g2_obs=np.empty(0, dtype=np.float64),
            mask_df=np.empty(0, dtype=np.int32),
            mask_c_bf=np.empty(0, dtype=np.float64),
            mask_bf_flag=np.empty(0, dtype=bool),
            mask_z_obs=np.empty(0, dtype=np.float64),
            mask_p_marginal=np.empty(0, dtype=np.float64),
            mask_p_adj=np.empty(0, dtype=np.float64),
            mask_max_null=np.zeros(n_perm_i, dtype=np.float64),
            mask_excluded_sparse=np.empty(0, dtype=bool),
        )

    if k_levels >= 3:
        # P4R-2 (reopens P4-B11): pooled c_BF across K>=3 fails under single-class
        # overdispersion. Test all K*(K-1)/2 unordered pairs via binary C1 max-T
        # and apply Bonferroni correction (faster AND higher power under repeats).
        pairs = [(i, j) for i in range(k_levels) for j in range(i + 1, k_levels)]
        n_pairs = len(pairs)
        if float(n_pairs) / float(n_perm_i + 1) > float(alpha):
            import warnings
            warnings.warn(
                f"K={k_levels} pairwise C3 contrast has n_pairs={n_pairs} and n_perm={n_perm_i}: "
                f"minimum possible Bonferroni-adjusted p-value is {n_pairs / (n_perm_i + 1):.4g} > alpha={alpha}. "
                f"Increase n_perm >= {int(math.ceil(n_pairs / max(alpha, 1e-6)))} (DMK-S15).",
                UserWarning,
                stacklevel=2,
            )
        pair_results: list[PermutationContrastResult] = []
        for p_idx, (lv_i, lv_j) in enumerate(pairs):
            q_idx = np.flatnonzero((labels_compact == lv_i) | (labels_compact == lv_j))
            sub_c = corpus.take(q_idx, keep_strata=True)
            sub_labels = (labels_compact[q_idx] == lv_j).astype(np.int32)
            sub_c = Corpus(
                concat_bases=sub_c.concat_bases,
                offsets=sub_c.offsets,
                seq_ids=sub_c.seq_ids,
                strand_mode=sub_c.strand_mode,
                labels=sub_labels,
                covariates=sub_c.covariates,
                strata=sub_c.strata,
            )
            pair_results.append(
                permutation_max_t_c1(
                    sub_c,
                    mask_list,
                    n_perm=n_perm_i,
                    seed=seed + 1009 * p_idx,
                    stratified=stratified,
                    tol=tol,
                    max_iter=max_iter,
                    use_cpp=use_cpp,
                    auto_gc_strata=auto_gc_strata,
                    n_gc_strata=n_gc_strata,
                    min_expected_cell=min_expected_cell,
                    allow_r2_inference=allow_r2_inference,
                    alpha=alpha,
                )
            )

        agg_word_obs: list[np.ndarray] = []
        agg_word_p: list[np.ndarray] = []
        agg_g2 = np.zeros(n_masks, dtype=np.float64)
        agg_df = np.zeros(n_masks, dtype=np.int32)
        agg_cbf = np.ones(n_masks, dtype=np.float64)
        agg_bf_flag = np.zeros(n_masks, dtype=bool)
        agg_z = np.full(n_masks, np.nan, dtype=np.float64)
        agg_pm = np.full(n_masks, np.nan, dtype=np.float64)
        agg_pa = np.full(n_masks, np.nan, dtype=np.float64)
        agg_excl = np.ones(n_masks, dtype=bool)
        agg_w_null = np.zeros(n_perm_i, dtype=np.float64)
        agg_m_null = np.full(n_perm_i, -np.inf, dtype=np.float64)

        for pr in pair_results:
            np.maximum(agg_w_null, pr.word_max_null, out=agg_w_null)
            np.maximum(agg_m_null, pr.mask_max_null, out=agg_m_null)

        for m_i, mask in enumerate(mask_list):
            r = mask.order
            is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
            agg_df[m_i] = (
                int(palindromic_sym_df(r)) * (k_levels - 1)
                if is_pal_both
                else (3 ** r) * (k_levels - 1)
            )
            w_obs_stack = np.vstack([pr.word_obs_stat[m_i] for pr in pair_results])
            w_p_stack = np.vstack([pr.word_p_adj[m_i] for pr in pair_results])
            all_nan_w = np.all(np.isnan(w_obs_stack), axis=0)
            w_obs_agg = np.where(all_nan_w, np.nan, np.nanmax(np.where(all_nan_w, 0.0, w_obs_stack), axis=0))
            all_nan_p = np.all(np.isnan(w_p_stack), axis=0)
            w_p_agg = np.where(
                all_nan_p,
                np.nan,
                np.minimum(1.0, float(n_pairs) * np.nanmin(np.where(all_nan_p, 1.0, w_p_stack), axis=0)),
            )
            agg_word_obs.append(w_obs_agg)
            agg_word_p.append(w_p_agg)

            excl_vals = np.array([bool(pr.mask_excluded_sparse[m_i]) for pr in pair_results], dtype=bool)
            agg_excl[m_i] = bool(np.all(excl_vals))
            agg_bf_flag[m_i] = bool(np.any([bool(pr.mask_bf_flag[m_i]) for pr in pair_results]))
            g2_vals = np.array([float(pr.mask_g2_obs[m_i]) for pr in pair_results], dtype=np.float64)
            cbf_vals = np.array([float(pr.mask_c_bf[m_i]) for pr in pair_results], dtype=np.float64)
            z_vals = np.array([float(pr.mask_z_obs[m_i]) for pr in pair_results], dtype=np.float64)
            pm_vals = np.array([float(pr.mask_p_marginal[m_i]) for pr in pair_results], dtype=np.float64)
            pa_vals = np.array([float(pr.mask_p_adj[m_i]) for pr in pair_results], dtype=np.float64)
            agg_g2[m_i] = float(np.nanmax(g2_vals)) if np.any(np.isfinite(g2_vals)) else 0.0
            agg_cbf[m_i] = float(np.nanmax(cbf_vals)) if np.any(np.isfinite(cbf_vals)) else 1.0
            if np.any(np.isfinite(z_vals)):
                agg_z[m_i] = float(np.nanmax(z_vals))
            if np.any(np.isfinite(pm_vals)):
                agg_pm[m_i] = min(1.0, float(n_pairs) * float(np.nanmin(pm_vals)))
            if np.any(np.isfinite(pa_vals)):
                agg_pa[m_i] = min(1.0, float(n_pairs) * float(np.nanmin(pa_vals)))

        return PermutationContrastResult(
            n_perm=n_perm_i,
            n_levels=k_levels,
            word_obs_stat=tuple(agg_word_obs),
            word_p_adj=tuple(agg_word_p),
            word_max_null=agg_w_null,
            mask_g2_obs=agg_g2,
            mask_df=agg_df,
            mask_c_bf=agg_cbf,
            mask_bf_flag=agg_bf_flag,
            mask_z_obs=agg_z,
            mask_p_marginal=agg_pm,
            mask_p_adj=agg_pa,
            mask_max_null=agg_m_null,
            mask_excluded_sparse=agg_excl,
        )

    eff_strata = corpus.strata
    if stratified and eff_strata is None and auto_gc_strata:
        eff_strata = _assign_gc_bins(
            corpus, n_gc_bins=max(1, min(int(n_gc_strata), max(1, corpus.n_seqs // 20)))
        )

    perm_labels_u8 = _draw_k_label_permutations(
        labels_compact, n_perm_i, seed=seed, strata=eff_strata, stratified=stratified
    )

    word_obs_list: list[np.ndarray] = []
    word_max_null = np.zeros(n_perm_i, dtype=np.float64)
    mask_g2_obs = np.zeros(n_masks, dtype=np.float64)
    mask_df = np.zeros(n_masks, dtype=np.int32)
    mask_c_bf = np.ones(n_masks, dtype=np.float64)
    mask_bf_flag = np.zeros(n_masks, dtype=bool)
    mask_z_obs = np.full(n_masks, np.nan, dtype=np.float64)
    mask_p_marg = np.full(n_masks, np.nan, dtype=np.float64)
    mask_max_null = np.full(n_perm_i, -np.inf, dtype=np.float64)
    mask_excluded_sparse = np.zeros(n_masks, dtype=bool)
    n_seqs_c = perm_labels_u8.shape[0]
    min_exp = float(min_expected_cell)
    r2_warned = False

    for m_i, mask in enumerate(mask_list):
        r = mask.order
        n_words = ALPHABET_SIZE ** r
        table_shape = (ALPHABET_SIZE,) * r + (k_levels,)
        is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
        rc_w = build_rc_word_perm(r).astype(np.intp)
        codes_all = np.arange(n_words, dtype=np.intp)
        sel = np.flatnonzero(codes_all <= rc_w) if is_pal_both else codes_all
        n_rows = int(sel.size)
        df_s = (
            int(palindromic_sym_df(r)) * (k_levels - 1)
            if is_pal_both
            else (3 ** r) * (k_levels - 1)
        )
        mask_df[m_i] = df_s

        # DMK-S5: r=2 contrasts are descriptive unless allow_r2_inference=True.
        if r == 2 and not allow_r2_inference:
            if not r2_warned:
                import warnings
                warnings.warn(
                    "r=2 contrast masks are excluded from calibrated FWER inference (p=NaN, descriptive only) "
                    "because between-sequence base-composition variance causes Simpson's-paradox inflation "
                    "even after GC stratification (DMK-S5). Pass allow_r2_inference=True only when paired "
                    "with a within-sequence base-shuffled control.",
                    UserWarning,
                    stacklevel=2,
                )
                r2_warned = True
            mask_excluded_sparse[m_i] = True
            word_obs_list.append(np.full(n_rows, np.nan, dtype=np.float64))
            continue

        seq_offsets, word_codes = counting.extract_sparse_seq_windows(
            corpus, mask, use_cpp=use_cpp
        )
        counts_all_k = _aggregate_perm_counts_k(
            seq_offsets, word_codes, perm_labels_u8, n_words, k_levels
        )  # (K, n_words, n_cols)
        n_total = counts_all_k[:, :, 0].sum(axis=0)  # identical across all columns
        total_windows = float(n_total.sum())

        mean_cell = total_windows / float(max(n_words * k_levels, 1))
        if total_windows <= 0.0 or df_s <= 0 or (min_exp > 0.0 and mean_cell < min_exp):
            mask_excluded_sparse[m_i] = True
            word_obs_list.append(np.full(n_rows, np.nan, dtype=np.float64))
            continue

        # Behrens-Fisher dispersion factor c_BF across all 1 + n_perm columns.
        c_bf_all = np.ones(n_cols, dtype=np.float64)
        seq_lens_f = np.diff(seq_offsets).astype(np.float64)
        pos_seqs = seq_lens_f > 0.0
        min_cls_cnt = int(min(np.count_nonzero(labels_compact == lv) for lv in range(k_levels)))
        if int(np.count_nonzero(pos_seqs)) >= 2 * k_levels and min_cls_cnt >= 2:
            m_pool_res = ipf_mod.ipf(
                n_total.reshape((ALPHABET_SIZE,) * r),
                tol=tol,
                max_iter=max_iter,
                use_cpp=use_cpp,
                compute_diagnostics=True,
            )
            zero_tol_bf = 1e-11 * total_windows / n_words
            f_pool = stats_mod.build_null_space_fisher(
                m_pool_res.expected,
                active_mask=None,
                is_palindromic_both_strand=is_pal_both,
                rc_word_perm=rc_w if is_pal_both else None,
                zero_tol=zero_tol_bf,
            )
            if f_pool.effective_df > 0 and np.any(f_pool.active_mask):
                act_p = f_pool.active_mask
                exp_p = np.asarray(m_pool_res.expected, dtype=np.float64).ravel()[act_p]
                inv_exp_p = 1.0 / np.maximum(exp_p, 1e-300)
                kappa_bf = 2.0 if is_pal_both else 1.0
                op_w = la.solve_triangular(
                    f_pool.chol_inv_fisher,
                    (f_pool.eff_basis * inv_exp_p[:, None]).T,
                    lower=True,
                    check_finite=False,
                ) / math.sqrt(kappa_bf)
                mu_unit = op_w @ (exp_p / total_windows)
                z_seq = np.zeros((f_pool.effective_df, n_seqs_c), dtype=np.float64)
                chunk_s = max(1, min(n_seqs_c, 256))
                for s0 in range(0, n_seqs_c, chunk_s):
                    s1 = min(n_seqs_c, s0 + chunk_s)
                    c_blk = np.zeros((n_words, s1 - s0), dtype=np.float64)
                    for jj, si in enumerate(range(s0, s1)):
                        o0 = int(seq_offsets[si])
                        o1 = int(seq_offsets[si + 1])
                        if o1 > o0:
                            c_blk[:, jj] = np.bincount(word_codes[o0:o1], minlength=n_words)
                    z_seq[:, s0:s1] = op_w @ c_blk[act_p, :] - np.outer(mu_unit, seq_lens_f[s0:s1])
                q_seq = np.einsum("ij,ij->j", z_seq, z_seq)
                q_scaled = np.where(pos_seqs, q_seq * (total_windows / np.maximum(seq_lens_f, 1.0)), 0.0)
                c_bf_all, bf_flag = _compute_cbf_k_all(
                    z_seq, q_scaled, seq_lens_f, total_windows, float(f_pool.effective_df),
                    perm_labels_u8, k_levels,
                )
                mask_bf_flag[m_i] = bf_flag

        mask_c_bf[m_i] = float(c_bf_all[0])

        if k_levels == 2:
            if is_pal_both:
                b_mat = stats_mod._cached_default_symmetric_basis((ALPHABET_SIZE,) * r)
                pal_factor = 2.0
            else:
                b_mat = stats_mod.contrast_basis(r)
                pal_factor = 1.0
            b_mat_t = np.ascontiguousarray(b_mat.T, dtype=np.float64)

        g2_all = np.zeros(n_cols, dtype=np.float64)
        word_max_all = np.zeros(n_cols, dtype=np.float64)
        word_obs_m = np.full(n_rows, np.nan, dtype=np.float64)
        zero_tol = 1e-11 * total_windows / (k_levels * n_words)
        n_pos = np.where(n_total > 0.0, n_total, 1.0)

        for p0 in range(0, n_cols, _PERM_CHUNK_SIZE):
            p1 = min(n_cols, p0 + _PERM_CHUNK_SIZE)
            m_chunk = p1 - p0
            # (m_chunk, n_words, K)
            counts_3d = np.transpose(counts_all_k[:, :, p0:p1], (2, 1, 0))
            counts_batch = np.ascontiguousarray(counts_3d.reshape((m_chunk,) + table_shape))
            lbl_fracs = np.clip(
                counts_3d.sum(axis=1) / total_windows, 1e-6, 1.0
            )
            lbl_fracs /= lbl_fracs.sum(axis=1, keepdims=True)
            init_3d = n_pos[None, :, None] * lbl_fracs[:, None, :]
            inits_batch = np.ascontiguousarray(init_3d.reshape((m_chunk,) + table_shape))

            exp_b, _, _, _ = ipf_mod.ipf_batch(
                counts_batch,
                inits_batch=inits_batch,
                tol=tol,
                max_iter=max_iter,
                use_cpp=use_cpp,
            )
            # DMK-S7: per-cell min_expected_cell floor on observed mask omnibus test.
            if p0 == 0 and min_exp > 0.0 and float(np.min(exp_b[0])) < min_exp:
                mask_excluded_sparse[m_i] = True

            # Mask-level G^2 for all columns in chunk
            pos = counts_batch > 0.0
            bad = np.any((pos & (exp_b <= 0.0)).reshape(m_chunk, -1), axis=1)
            safe_c = np.where(pos, counts_batch, 1.0)
            safe_e = np.where(pos & (exp_b > 0.0), exp_b, 1.0)
            terms = np.where(pos, safe_c * np.log(safe_c / safe_e), 0.0) - (counts_batch - exp_b)
            g2_chunk = np.maximum(0.0, 2.0 * terms.reshape(m_chunk, -1).sum(axis=1))
            g2_chunk = np.where(bad, np.inf, g2_chunk)
            if is_pal_both:
                g2_chunk = 0.5 * g2_chunk
            g2_all[p0:p1] = g2_chunk

            # Word-level |T2b| / sqrt(c_BF) for all binary columns in chunk
            for j in range(m_chunk):
                col = p0 + j
                sqrt_cbf = math.sqrt(float(c_bf_all[col]))
                mp = exp_b[j].reshape(n_words, 2)
                obs_2d = counts_3d[j]
                obs_1 = obs_2d[:, 1]
                m_0, m_1 = mp[:, 0], mp[:, 1]
                if np.all(mp > zero_tol):
                    v_harm = (m_0 * m_1) / (m_0 + m_1)
                    inv_sqrt_v = 1.0 / np.sqrt(v_harm)
                    wb = np.ascontiguousarray(b_mat * inv_sqrt_v[:, None], dtype=np.float64)
                    f_mat = la.blas.dsyrk(1.0, wb.T, trans=0, lower=1)
                    chol_l = stats_mod._chol_lower_psd_safe(f_mat)
                    z_sol = la.solve_triangular(chol_l, b_mat_t, lower=True, check_finite=False)
                    dv = pal_factor * np.einsum("ij,ij->j", z_sol, z_sol)
                    ident = (v_harm > 0.0) & (dv > _LEVERAGE_GUARD * v_harm)
                else:
                    f_p = stats_mod.build_null_space_fisher(
                        exp_b[j],
                        active_mask=None,
                        is_palindromic_both_strand=is_pal_both,
                        rc_word_perm=rc_w if is_pal_both else None,
                        zero_tol=zero_tol,
                    )
                    if f_p.effective_df == 0:
                        continue
                    dv = f_p.diag_var.reshape(n_words, 2)[:, 1]
                    act_2d = f_p.active_mask.reshape(n_words, 2)
                    v_harm = np.where(
                        (m_0 > 0.0) & (m_1 > 0.0),
                        (m_0 * m_1) / np.maximum(m_0 + m_1, 1e-30),
                        0.0,
                    )
                    ident = act_2d[:, 0] & act_2d[:, 1] & (v_harm > 0.0) & (dv > _LEVERAGE_GUARD * v_harm)

                if min_exp > 0.0:
                    ident &= (m_0 >= min_exp) & (m_1 >= min_exp)
                if np.any(ident):
                    z_full = np.full(n_words, np.nan, dtype=np.float64)
                    z_full[ident] = (np.abs(obs_1[ident] - m_1[ident]) / np.sqrt(dv[ident])) / sqrt_cbf
                    if col == 0:
                        word_obs_m = z_full[sel].copy()
                    word_max_all[col] = float(np.nanmax(z_full[sel])) if np.any(np.isfinite(z_full[sel])) else 0.0

        word_obs_list.append(word_obs_m)
        word_max_null = np.maximum(word_max_null, word_max_all[1:])

        mask_g2_obs[m_i] = float(g2_all[0])
        u_all = g2_all / c_bf_all
        # Phipson-Smyth marginal permutation p on U = G^2 / c_BF
        mask_p_marg[m_i] = (1.0 + float(np.count_nonzero(u_all[1:] >= u_all[0]))) / float(n_cols)
        # Standardise U across ALL columns (incl. col 0) -> P4-X3!
        finite_u = np.isfinite(u_all)
        if int(np.count_nonzero(finite_u)) >= 2:
            mu_u = float(np.mean(u_all[finite_u]))
            sd_u = max(float(np.std(u_all[finite_u])), 1e-12)
            z_all_m = np.where(finite_u, (u_all - mu_u) / sd_u, np.inf)
        else:
            z_all_m = np.zeros(n_cols, dtype=np.float64)
        mask_z_obs[m_i] = float(z_all_m[0])
        if not mask_excluded_sparse[m_i]:
            mask_max_null = np.maximum(mask_max_null, z_all_m[1:])

    # Phipson-Smyth max-T adjusted p-values for words and masks
    sorted_w = np.sort(word_max_null)
    word_p_adj_list: list[np.ndarray] = []
    for w_obs in word_obs_list:
        is_nan = np.isnan(w_obs)
        safe_o = np.where(is_nan, 0.0, w_obs)
        ge = n_perm_i - np.searchsorted(sorted_w, safe_o, side="left")
        p_w = (ge + 1.0) / float(n_perm_i + 1)
        word_p_adj_list.append(np.where(is_nan, np.nan, p_w))

    mask_p_adj = np.full(n_masks, np.nan, dtype=np.float64)
    valid_m = ~mask_excluded_sparse & np.isfinite(mask_z_obs)
    if np.any(valid_m):
        sorted_m = np.sort(mask_max_null)
        ge_m = n_perm_i - np.searchsorted(sorted_m, mask_z_obs[valid_m], side="left")
        mask_p_adj[valid_m] = (ge_m + 1.0) / float(n_perm_i + 1)

    return PermutationContrastResult(
        n_perm=n_perm_i,
        n_levels=k_levels,
        word_obs_stat=tuple(word_obs_list),
        word_p_adj=tuple(word_p_adj_list),
        word_max_null=word_max_null,
        mask_g2_obs=mask_g2_obs,
        mask_df=mask_df,
        mask_c_bf=mask_c_bf,
        mask_bf_flag=mask_bf_flag,
        mask_z_obs=mask_z_obs,
        mask_p_marginal=mask_p_marg,
        mask_p_adj=mask_p_adj,
        mask_max_null=mask_max_null,
        mask_excluded_sparse=mask_excluded_sparse,
    )


def peel_contrast_mask_curve(
    table: MaskCountTable,
    *,
    max_peel: int | None = None,
    peel_alpha: float = 1e-4,
    cal_scale: float = 1.0,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    top_k: int = 3,
) -> PostPeelState:
    """Fast bounded full-fibre orbit peeling curve for ``C1``/``C3`` (``K >= 2``, P4-X7).

    Ranks active orbits by current score ``z^2``, refits only ``top_k`` (default 3)
    candidates, accepts the best ``dG^2`` if ``chi2.sf(dG^2 / cal_scale, df_step) < gate``,
    and rebuilds Fisher once per accepted step.
    """
    if table.label_levels is None:
        raise ValueError("peel_contrast_mask_curve requires a contrast table (label_levels != None)")
    r = table.mask.order
    k_levels = len(table.label_levels)
    n_words = ALPHABET_SIZE ** r
    n_cells = n_words * k_levels
    obs = np.ascontiguousarray(table.counts, dtype=np.float64)
    total_count = float(obs.sum())
    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")
    rc_w = build_rc_word_perm(r).astype(np.intp)
    codes_all = np.arange(n_words, dtype=np.intp)
    sel = np.flatnonzero(codes_all <= rc_w) if is_pal_both else codes_all
    pal_scale = 0.5 if is_pal_both else 1.0
    cal_f = max(float(cal_scale), 1e-12)

    m0_cur = ipf_mod.ipf(obs, tol=tol, max_iter=max_iter, use_cpp=use_cpp, compute_diagnostics=True)
    zero_tol_0 = 1e-11 * total_count / n_cells if (m0_cur.has_boundary_zeros and total_count > 0.0) else 0.0
    fisher_cur = stats_mod.build_null_space_fisher(
        m0_cur.expected, active_mask=None, is_palindromic_both_strand=is_pal_both,
        rc_word_perm=rc_w, zero_tol=zero_tol_0,
    )
    df_init = int(fisher_cur.effective_df)
    d_base = max(1, df_init // max(1, k_levels - 1))
    k_max = min(8, max(2, d_base // 3)) if max_peel is None else max(0, int(max_peel))
    gate_alpha = min(float(peel_alpha), 0.05 / max(1, int(sel.size)))

    g2_init = max(0.0, pal_scale * _g2_masked(obs, m0_cur.expected, None))
    g2_prev = g2_init
    blank_mask = np.ones(obs.shape, dtype=bool)
    g2_res_trace: list[float] = []
    peel_g2_trace: list[float] = []
    n_aliased_peels = 0
    obs_2d = obs.reshape(n_words, k_levels)
    rc_cell_perm = (
        (rc_w[:, None] * k_levels + np.arange(k_levels, dtype=np.intp)[None, :]).ravel()
        if is_pal_both else None
    )

    for _ in range(k_max):
        if fisher_cur.effective_df <= df_init // 2 or fisher_cur.effective_df <= 0:
            break
        diff_flat = (obs - m0_cur.expected).ravel()
        exp_flat = m0_cur.expected.ravel()
        rel_lev = np.where(exp_flat > 0.0, fisher_cur.diag_var / np.maximum(exp_flat, 1e-300), 0.0)
        z2_cells = np.zeros_like(diff_flat)
        np.divide(diff_flat ** 2, fisher_cur.diag_var, out=z2_cells, where=rel_lev > _LEVERAGE_GUARD)
        z2_orb = z2_cells.reshape(n_words, k_levels).max(axis=1)[sel]
        act_orb = fisher_cur.active_mask.reshape(n_words, k_levels).all(axis=1)[sel]
        z2_orb = np.where(act_orb, z2_orb, 0.0)
        cands = np.flatnonzero(z2_orb > 0.0)
        if cands.size == 0:
            break
        top_rows = cands[np.argsort(z2_orb[cands])[::-1][: max(1, int(top_k))]]

        best_g2_after = np.inf
        best_row = -1
        best_m1: IPFResult | None = None
        best_mask: np.ndarray | None = None
        for row_i in top_rows.tolist():
            code = int(sel[row_i])
            orb = (code,) if (not is_pal_both or rc_w[code] == code) else (code, int(rc_w[code]))
            m_try = blank_mask.copy()
            m_try.reshape(n_words, k_levels)[list(orb), :] = False
            m1_res = ipf_mod.ipf(obs, mask=m_try, init=m0_cur.expected, tol=tol, max_iter=max_iter, use_cpp=use_cpp, compute_diagnostics=True)
            ga = max(0.0, pal_scale * _g2_masked(obs, m1_res.expected, m_try))
            if ga < best_g2_after:
                best_g2_after, best_row, best_m1, best_mask = ga, row_i, m1_res, m_try

        if best_row < 0 or best_m1 is None or best_mask is None:
            break
        dg2 = max(0.0, g2_prev - best_g2_after)
        f_next = stats_mod.build_null_space_fisher(
            best_m1.expected, active_mask=best_mask, is_palindromic_both_strand=is_pal_both,
            rc_word_perm=rc_w, zero_tol=zero_tol_0,
        )
        df_step = max(1, fisher_cur.effective_df - f_next.effective_df)
        if float(sp_stats.chi2.sf(dg2 / cal_f, df=df_step)) >= gate_alpha:
            break

        if k_levels == 2 and fisher_cur.effective_df > 0:
            alias_map = stats_mod._find_collinear_alias_groups(
                fisher_cur, sel * 2 + 1, cos_tol=1e-6, rc_cell_perm=rc_cell_perm,
            )
            if best_row in alias_map and len(alias_map[best_row]) >= 2:
                n_aliased_peels += 1

        blank_mask, m0_cur, fisher_cur = best_mask, best_m1, f_next
        peel_g2_trace.append(dg2)
        g2_res_trace.append(best_g2_after)
        g2_prev = best_g2_after

    return PostPeelState(
        cur_m0=m0_cur,
        cur_fisher=fisher_cur,
        blank_mask=blank_mask,
        g2_init=g2_init,
        g2_res_trace=np.asarray(g2_res_trace, dtype=np.float64),
        peel_g2_trace=np.asarray(peel_g2_trace, dtype=np.float64),
        n_aliased_peels=int(n_aliased_peels),
        df_init=df_init,
    )


def e4_gap_stratified_contrast_c1(
    corpus: Corpus,
    mask: Mask,
    *,
    e4_max_span: int = 8,
    min_stratum_count: int = 16,
    gc_strata_n: int | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
) -> MaskTestResult:
    """Gap-stratified omnibus ``Q_CMH`` contrast test for binary ``C1`` (``span <= e4_max_span``)."""
    if mask.span > int(e4_max_span):
        raise ValueError(
            f"mask.span={mask.span} exceeds e4_max_span={int(e4_max_span)} in e4_gap_stratified_contrast_c1"
        )
    labels = _validate_nonneg_int_labels(corpus.labels)
    if not np.array_equal(np.unique(labels), np.array([0, 1], dtype=labels.dtype)):
        raise ValueError("e4_gap_stratified_contrast_c1 requires binary corpus.labels in {0, 1}")

    r = mask.order
    g = mask.gaps
    n_words = ALPHABET_SIZE ** r
    n_cells = n_words * 2
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    rc_w = build_rc_word_perm(r).astype(np.intp)
    # Canonical global contrast basis (on (4^r, d0)) for fg-label residual contrast.
    if is_pal_both:
        b0_w = np.asarray(stats_mod._cached_default_symmetric_basis((ALPHABET_SIZE,) * r), dtype=np.float64)
    else:
        b0_w = np.asarray(stats_mod.contrast_basis(r), dtype=np.float64)
    d0 = int(b0_w.shape[1])
    # Embed into label=1 contrast coordinate: v(x, 1) = b0_w[x], v(x, 0) = 0.
    b0_2d = np.zeros((n_words, 2, d0), dtype=np.float64)
    b0_2d[:, 1, :] = b0_w
    b0 = b0_2d.reshape(n_cells, d0)

    def _subset_by_idx(c: Corpus, idx: np.ndarray) -> Corpus:
        parts = [c.concat_bases[int(c.offsets[i]):int(c.offsets[i + 1])] for i in idx.tolist()]
        lens = [int(p.size) for p in parts]
        offs = np.zeros(len(parts) + 1, dtype=np.int64)
        if lens:
            offs[1:] = np.cumsum(lens, dtype=np.int64)
        concat = np.concatenate(parts) if parts else np.empty(0, dtype=np.uint8)
        return Corpus(
            concat_bases=concat,
            offsets=offs,
            seq_ids=tuple(c.seq_ids[i] for i in idx.tolist()),
            strand_mode=c.strand_mode,
            labels=labels[idx],
        )

    if gc_strata_n is not None and int(gc_strata_n) >= 2:
        strata_ids = (
            corpus.strata
            if corpus.strata is not None
            else _assign_gc_bins(corpus, n_gc_bins=int(gc_strata_n))
        )
        gc_subs = [corpus.take(np.flatnonzero(strata_ids == sv)) for sv in np.unique(strata_ids)]
    else:
        gc_subs = [corpus]

    u_cmh = np.zeros(d0, dtype=np.float64)
    sigma_cmh = np.zeros((d0, d0), dtype=np.float64)
    rc_gap_perm = build_rc_word_perm(g).astype(np.intp) if (is_pal_both and g > 0) else None
    mask_axes = mask.positions
    pos_set = set(mask_axes)
    gap_axes = tuple(ax for ax in range(mask.span) if ax not in pos_set)

    for sub_c in gc_subs:
        sub_lbl = _validate_nonneg_int_labels(sub_c.labels)
        idx0 = np.flatnonzero(sub_lbl == 0)
        idx1 = np.flatnonzero(sub_lbl == 1)
        if idx0.size == 0 or idx1.size == 0:
            continue
        c0 = counting.count_contiguous_kmers(_subset_by_idx(sub_c, idx0), mask.span)
        c1 = counting.count_contiguous_kmers(_subset_by_idx(sub_c, idx1), mask.span)
        if g == 0:
            s0 = c0.reshape((1,) + (ALPHABET_SIZE,) * r)
            s1 = c1.reshape((1,) + (ALPHABET_SIZE,) * r)
        else:
            s0 = np.ascontiguousarray(np.transpose(c0, gap_axes + mask_axes).reshape((ALPHABET_SIZE ** g,) + (ALPHABET_SIZE,) * r))
            s1 = np.ascontiguousarray(np.transpose(c1, gap_axes + mask_axes).reshape((ALPHABET_SIZE ** g,) + (ALPHABET_SIZE,) * r))
        st_counts = np.stack([s0, s1], axis=-1).astype(np.float64)  # (4^g, 4^r, ..., 2)
        n_st = st_counts.shape[0]
        totals = st_counts.reshape(n_st, n_cells).sum(axis=1)
        keep_mask = (totals >= int(min_stratum_count))
        if is_pal_both and g > 0 and rc_gap_perm is not None:
            keep_mask &= np.arange(n_st, dtype=np.intp) <= rc_gap_perm
        kept_idx = np.flatnonzero(keep_mask)
        if kept_idx.size == 0:
            continue
        batch = st_counts[kept_idx]
        exp_b, _, _, _ = ipf_mod.ipf_batch(batch, tol=tol, max_iter=max_iter)
        for li, gamma in enumerate(kept_idx.tolist()):
            obs_i = batch[li].ravel()
            exp_i = exp_b[li].ravel()
            tot_i = float(obs_i.sum())
            zero_tol_i = 1e-11 * tot_i / n_cells if tot_i > 0.0 else 0.0
            is_pair = bool(is_pal_both and g > 0 and rc_gap_perm is not None and int(rc_gap_perm[gamma]) != gamma)
            f_i = stats_mod.build_null_space_fisher(
                exp_b[li],
                is_palindromic_both_strand=False if is_pair else is_pal_both,
                rc_word_perm=None if is_pair else (rc_w if is_pal_both else None),
                zero_tol=zero_tol_i,
            )
            if f_i.effective_df <= 0 or not np.any(f_i.active_mask):
                continue
            act = f_i.active_mask
            r_i = obs_i[act] - exp_i[act]
            if is_pair:
                rc_cell = (rc_w[:, None] * 2 + np.arange(2)[None, :]).ravel()
                b_sym = b0[act] + b0[rc_cell[act]]
                u_cmh += b_sym.T @ r_i
                p_i = la.solve_triangular(f_i.chol_inv_fisher, f_i.eff_basis.T @ b_sym, lower=True, check_finite=False)
                sigma_cmh += p_i.T @ p_i
            else:
                u_cmh += b0[act].T @ r_i
                p_i = la.solve_triangular(f_i.chol_inv_fisher, f_i.eff_basis.T @ b0[act], lower=True, check_finite=False)
                sigma_cmh += (2.0 if is_pal_both else 1.0) * (p_i.T @ p_i)

    evals, evecs = la.eigh(0.5 * (sigma_cmh + sigma_cmh.T))
    max_ev = float(np.max(evals)) if evals.size > 0 else 0.0
    if max_ev <= 0.0:
        return MaskTestResult(mask=mask, g2=0.0, df=0, p_value=1.0, rs_scale=1.0, df_eff=0.0, ipf=None)
    keep = evals > 1e-10 * max(1.0, max_ev)
    ek = evals[keep]
    vk = evecs[:, keep]
    df_cmh = int(ek.size)
    proj = vk.T @ u_cmh
    q_cmh = float(np.sum((proj * proj) / ek))
    p_val = float(sp_stats.chi2.sf(max(0.0, q_cmh), df_cmh))
    return MaskTestResult(mask=mask, g2=q_cmh, df=df_cmh, p_value=p_val, rs_scale=1.0, df_eff=float(df_cmh), ipf=None)


# ---------------------------------------------------------------------------
# C5 / C9: 1-df Studentized Trend Contrast (Covariates & Ordered Rounds)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class TrendContrastResult:
    """Output of :func:`permutation_trend_c5` (``C5`` covariate / ``C9`` rounds)."""

    n_perm: int
    masks: tuple[Mask, ...]
    word_codes: tuple[np.ndarray, ...]
    word_obs_t: tuple[np.ndarray, ...]
    word_p_adj: tuple[np.ndarray, ...]
    mask_obs_stat: np.ndarray
    mask_p_marginal: np.ndarray
    mask_p_adj: np.ndarray
    mask_excluded_sparse: np.ndarray
    word_max_null: np.ndarray
    mask_max_null: np.ndarray


def _seq_hypergeom_shuffle_expectations(
    corpus: Corpus,
    mask: Mask,
    seq_indices: np.ndarray,
    seq_windows: np.ndarray,
) -> np.ndarray:
    """Exact analytic expected word counts per sequence under uniform base permutation (DMK-S5).

    In ``strand_mode='both'``, evaluates forward and reverse-complement strand
    expectations separately (``n_loci * (prob(N_fwd) + prob(N_rc))``) rather than
    pooling base counts across strands.
    """
    r = mask.order
    n_words = ALPHABET_SIZE ** r
    n_s = int(seq_indices.size)
    out = np.zeros((n_words, n_s), dtype=np.float64)
    if n_s == 0:
        return out
    codes = np.arange(n_words, dtype=np.intp)
    digits = np.empty((n_words, r), dtype=np.intp)
    for j in range(r):
        digits[:, j] = (codes >> (2 * (r - 1 - j))) & 3

    def _prob_for_counts(bc: np.ndarray) -> np.ndarray:
        n_tot = float(bc.sum())
        if n_tot < float(r):
            return np.zeros(n_words, dtype=np.float64)
        used = np.zeros((n_words, ALPHABET_SIZE), dtype=np.float64)
        prob = np.ones(n_words, dtype=np.float64)
        for j in range(r):
            d = digits[:, j]
            avail = np.maximum(0.0, bc[d] - used[codes, d])
            prob *= avail / (n_tot - float(j))
            used[codes, d] += 1.0
        return prob

    is_both = corpus.strand_mode == "both"
    for jj, si in enumerate(seq_indices.tolist()):
        nw = float(seq_windows[si])
        if nw <= 0.0:
            continue
        sv = corpus.seq_view(si)
        valid = sv[sv < ALPHABET_SIZE]
        if valid.size < r:
            continue
        bc_fwd = np.bincount(valid, minlength=ALPHABET_SIZE).astype(np.float64)
        if is_both:
            out[:, jj] = (0.5 * nw) * (_prob_for_counts(bc_fwd) + _prob_for_counts(bc_fwd[::-1]))
        else:
            out[:, jj] = nw * _prob_for_counts(bc_fwd)
    return out


def permutation_trend_c5(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    covariates: np.ndarray | Sequence[float] | None = None,
    n_perm: int = 500,
    seed: int = 0,
    stratified: bool = True,
    auto_gc_strata: bool = True,
    n_gc_strata: int = 8,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    min_expected_cell: float = 5.0,
    allow_r2_inference: bool = False,
) -> TrendContrastResult:
    """1-df HC0-studentized trend score permuting ``y`` within strata (``C5`` / ``C9``).

    - Handles continuous per-sequence covariates (``C5``) and ordered rounds
      (``C9``, pass round numbers as ``y``).
    - Projects each sequence's counts (minus exact analytic within-sequence
      base-shuffle expectation; ``DMK-S5``) through each stratum's exact
      null-space Fisher operator ``G_s = h_s^T B_+^T W_+^{-1}`` onto canonical
      basis ``B_0`` and centres once per stratum.
    - Word max-T uses HC0 sandwich studentisation
      ``|r_seq @ y| / sqrt((r_seq**2) @ (y**2))``; mask max-T uses studentised
      ``Q / tr(V) = ||z_seq @ y||^2 / (||z_seq||^2 @ y**2)``.
    """
    if isinstance(n_perm, bool) or not isinstance(n_perm, (int, np.integer)) or int(n_perm) < 1:
        raise ValueError(f"n_perm must be an integer >= 1, got {n_perm!r}")
    y_raw = corpus.covariates if covariates is None else covariates
    if y_raw is None:
        raise ValueError("permutation_trend_c5 requires covariates or corpus.covariates")
    y_arr = np.asarray(y_raw, dtype=np.float64).ravel()
    if y_arr.size != corpus.n_seqs:
        raise ValueError(f"covariates length {y_arr.size} != corpus.n_seqs {corpus.n_seqs}")
    if y_arr.size < 2 or not np.all(np.isfinite(y_arr)):
        raise ValueError("covariates must contain >= 2 finite values")
    min_exp = float(min_expected_cell)
    if not math.isfinite(min_exp) or min_exp < 0.0:
        raise ValueError(f"min_expected_cell must be finite and >= 0, got {min_expected_cell}")

    n_perm_i = int(n_perm)
    n_seqs = corpus.n_seqs
    mask_list = list(masks)
    n_masks = len(mask_list)
    if n_masks == 0:
        return TrendContrastResult(
            n_perm=n_perm_i,
            masks=(),
            word_codes=(),
            word_obs_t=(),
            word_p_adj=(),
            mask_obs_stat=np.empty(0, dtype=np.float64),
            mask_p_marginal=np.empty(0, dtype=np.float64),
            mask_p_adj=np.empty(0, dtype=np.float64),
            mask_excluded_sparse=np.empty(0, dtype=bool),
            word_max_null=np.zeros(n_perm_i, dtype=np.float64),
            mask_max_null=np.zeros(n_perm_i, dtype=np.float64),
        )

    eff_strata = corpus.strata
    if stratified and eff_strata is None:
        if auto_gc_strata:
            eff_strata = _assign_gc_bins(
                corpus, n_gc_bins=max(1, min(int(n_gc_strata), max(1, n_seqs // 20)))
            )
        else:
            raise ValueError(
                "permutation_trend_c5(stratified=True) requires corpus.strata or auto_gc_strata=True; "
                "pass stratified=False for unstratified permutation"
            )
    if stratified and eff_strata is not None:
        _, st_arr = np.unique(np.asarray(eff_strata), return_inverse=True)
    else:
        st_arr = np.zeros(n_seqs, dtype=np.int32)

    # Pre-draw within-stratum permutations of y once so all masks share exact joint dependence.
    rng = np.random.default_rng(seed)
    y_mat = np.zeros((n_seqs, 1 + n_perm_i), dtype=np.float64)
    stratum_indices: list[np.ndarray] = []
    any_nonconst = False
    for sv in np.unique(st_arr).tolist():
        idx = np.flatnonzero(st_arr == sv)
        if idx.size < 2:
            continue
        ys = y_arr[idx]
        if float(np.max(ys) - np.min(ys)) <= 0.0:
            continue
        any_nonconst = True
        stratum_indices.append(idx)
        ym_s = np.empty((idx.size, 1 + n_perm_i), dtype=np.float64)
        ym_s[:, 0] = ys
        for p in range(1, 1 + n_perm_i):
            ym_s[:, p] = rng.permutation(ys)
        ym_s -= ym_s.mean(axis=0, keepdims=True)
        y_mat[idx, :] = ym_s
    if not any_nonconst:
        raise ValueError("covariates are constant within every stratum")

    y2_mat = y_mat * y_mat
    word_codes_l: list[np.ndarray] = []
    word_obs_l: list[np.ndarray] = []
    word_max_null = np.zeros(n_perm_i, dtype=np.float64)
    mask_obs_stat = np.full(n_masks, np.nan, dtype=np.float64)
    mask_z_obs = np.full(n_masks, np.nan, dtype=np.float64)
    mask_p_marg = np.full(n_masks, np.nan, dtype=np.float64)
    mask_excl = np.zeros(n_masks, dtype=bool)
    mask_max_null = np.full(n_perm_i, -np.inf, dtype=np.float64)
    r2_trend_warned = False

    for m_i, mask in enumerate(mask_list):
        r = mask.order
        n_words = ALPHABET_SIZE ** r
        is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
        rc_w = build_rc_word_perm(r).astype(np.intp)
        codes_all = np.arange(n_words, dtype=np.intp)
        sel = np.flatnonzero(codes_all <= rc_w) if is_pal_both else codes_all
        word_codes_l.append(sel.astype(np.int32))
        if r == 2 and not allow_r2_inference:
            if not r2_trend_warned:
                import warnings
                warnings.warn(
                    "r=2 trend contrast masks are excluded from calibrated FWER inference (p=NaN, descriptive only) "
                    "due to between-sequence base-composition variance (DMK-S5). Pass allow_r2_inference=True "
                    "only with a within-sequence base-shuffled control.",
                    UserWarning,
                    stacklevel=2,
                )
                r2_trend_warned = True
            mask_excl[m_i] = True
            word_obs_l.append(np.full(sel.size, np.nan, dtype=np.float64))
            continue
        b0 = np.asarray(
            stats_mod._cached_default_symmetric_basis((ALPHABET_SIZE,) * r)
            if is_pal_both
            else stats_mod.contrast_basis(r),
            dtype=np.float64,
        )
        d0 = int(b0.shape[1])

        so, wc = counting.extract_sparse_seq_windows(corpus, mask, use_cpp=use_cpp)
        sl = np.diff(so).astype(np.float64)
        total_win = float(sl.sum())
        if total_win <= 0.0 or (min_exp > 0.0 and (total_win / float(n_words)) < min_exp):
            mask_excl[m_i] = True
            word_obs_l.append(np.full(sel.size, np.nan, dtype=np.float64))
            continue

        z_seq = np.zeros((d0, n_seqs), dtype=np.float64)
        exp_sum = np.zeros(n_words, dtype=np.float64)
        for idx in stratum_indices:
            ws = sl[idx]
            wsum = float(ws.sum())
            if wsum <= 0.0:
                continue
            c_blk = np.zeros((n_words, idx.size), dtype=np.float64)
            for jj, si in enumerate(idx.tolist()):
                o0 = int(so[si])
                o1 = int(so[si + 1])
                if o1 > o0:
                    c_blk[:, jj] = np.bincount(wc[o0:o1], minlength=n_words)
            e_blk = _seq_hypergeom_shuffle_expectations(corpus, mask, idx, sl)
            n_s = c_blk.sum(axis=1)
            m_s = ipf_mod.ipf(
                n_s.reshape((ALPHABET_SIZE,) * r),
                tol=tol,
                max_iter=max_iter,
                use_cpp=use_cpp,
                compute_diagnostics=False,
            )
            zero_tol_s = 1e-11 * wsum / float(n_words) if m_s.has_boundary_zeros else 0.0
            f_s = stats_mod.build_null_space_fisher(
                m_s.expected,
                is_palindromic_both_strand=is_pal_both,
                rc_word_perm=rc_w if is_pal_both else None,
                zero_tol=zero_tol_s,
            )
            if f_s.effective_df <= 0 or not np.any(f_s.active_mask):
                continue
            act = f_s.active_mask
            exp_f = np.asarray(m_s.expected, dtype=np.float64).ravel()
            exp_sum += exp_f
            exp_a = exp_f[act]
            b_a = b0[act]
            h_s = la.cho_solve((f_s.chol_inv_fisher, True), f_s.eff_basis.T @ b_a, check_finite=False)
            g_act = h_s.T @ (f_s.eff_basis.T * (1.0 / np.maximum(exp_a, 1e-300))[None, :])
            u_s = g_act @ (c_blk[act, :] - e_blk[act, :])
            u_tot = u_s.sum(axis=1)
            z_seq[:, idx] = u_s - np.outer(u_tot, ws / wsum)

        if float(np.sum(z_seq * z_seq)) <= 0.0:
            mask_excl[m_i] = True
            word_obs_l.append(np.full(sel.size, np.nan, dtype=np.float64))
            continue

        # Word-level HC0-studentized trend score.
        r_seq = (b0 @ z_seq)[sel, :]
        num_w = r_seq @ y_mat
        den2_w = (r_seq * r_seq) @ y2_mat
        ok_w = (exp_sum[sel] >= min_exp) & (den2_w[:, 0] > 1e-30)
        t_obs_w = np.full(sel.size, np.nan, dtype=np.float64)
        if np.any(ok_w):
            t_w = np.abs(num_w[ok_w, :]) / np.sqrt(np.maximum(den2_w[ok_w, :], 1e-30))
            t_obs_w[ok_w] = t_w[:, 0]
            np.maximum(word_max_null, t_w[:, 1:].max(axis=0), out=word_max_null)
        word_obs_l.append(t_obs_w)

        # DMK-S7: per-cell floor on mask omnibus test.
        if min_exp > 0.0 and float(np.min(exp_sum)) < min_exp:
            mask_excl[m_i] = True
        # Mask-level studentized quadratic form Q / tr(V).
        u_m = z_seq @ y_mat
        q_m = np.einsum("ij,ij->j", u_m, u_m)
        z2_seq = np.einsum("ij,ij->j", z_seq, z_seq)
        tr_v = z2_seq @ y2_mat
        t_m = q_m / np.maximum(tr_v, 1e-30)
        mask_obs_stat[m_i] = float(t_m[0])
        mask_p_marg[m_i] = (1.0 + float(np.count_nonzero(t_m[1:] >= t_m[0]))) / float(1 + n_perm_i)
        sd_tm = max(float(np.std(t_m)), 1e-12)
        z_m = (t_m - float(np.mean(t_m))) / sd_tm
        mask_z_obs[m_i] = float(z_m[0])
        if not mask_excl[m_i]:
            np.maximum(mask_max_null, z_m[1:], out=mask_max_null)

    sorted_w = np.sort(word_max_null)
    word_p_l: list[np.ndarray] = []
    for w_obs in word_obs_l:
        is_nan = np.isnan(w_obs)
        safe = np.where(is_nan, 0.0, w_obs)
        ge = n_perm_i - np.searchsorted(sorted_w, safe, side="left")
        word_p_l.append(np.where(is_nan, np.nan, (ge + 1.0) / float(n_perm_i + 1)))

    mask_p_adj = np.full(n_masks, np.nan, dtype=np.float64)
    valid_m = ~mask_excl & np.isfinite(mask_z_obs)
    if np.any(valid_m):
        sorted_m = np.sort(mask_max_null)
        ge_m = n_perm_i - np.searchsorted(sorted_m, mask_z_obs[valid_m], side="left")
        mask_p_adj[valid_m] = (ge_m + 1.0) / float(n_perm_i + 1)

    return TrendContrastResult(
        n_perm=n_perm_i,
        masks=tuple(mask_list),
        word_codes=tuple(word_codes_l),
        word_obs_t=tuple(word_obs_l),
        word_p_adj=tuple(word_p_l),
        mask_obs_stat=mask_obs_stat,
        mask_p_marginal=mask_p_marg,
        mask_p_adj=mask_p_adj,
        mask_excluded_sparse=mask_excl,
        word_max_null=word_max_null,
        mask_max_null=mask_max_null,
    )


# ---------------------------------------------------------------------------
# C6 / C7: Unified Within-Sequence Rademacher Influence-Score Contrast
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class WithinSequenceResult:
    """Output of :func:`within_sequence_bins_c6` and :func:`within_sequence_strand_c7`."""

    mode: Literal["C6_bins", "C7_strand"]
    n_boot: int
    masks: tuple[Mask, ...]
    word_codes: tuple[np.ndarray, ...]
    word_obs_t: tuple[np.ndarray, ...]
    word_p_adj: tuple[np.ndarray, ...]
    mask_g2_obs: np.ndarray
    mask_p_marginal: np.ndarray
    mask_p_adj: np.ndarray
    mask_excluded_sparse: np.ndarray
    word_max_null: np.ndarray
    mask_max_null: np.ndarray


def _within_sequence_rademacher_core(
    bin_counts_by_mask: Sequence[np.ndarray],
    bin_scores: np.ndarray,
    masks: Sequence[Mask],
    strand_mode: Literal["single", "both"],
    *,
    mode: Literal["C6_bins", "C7_strand"],
    n_boot: int = 500,
    seed: int = 0,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    min_expected_cell: float = 5.0,
    alpha: float = 0.05,
    allow_r2_inference: bool = False,
) -> WithinSequenceResult:
    """Exact Rung-3 influence-score studentized Rademacher wild bootstrap core."""
    if isinstance(n_boot, bool) or not isinstance(n_boot, (int, np.integer)) or int(n_boot) < 1:
        raise ValueError(f"n_boot must be an integer >= 1, got {n_boot!r}")
    n_boot_i = int(n_boot)
    mask_list = list(masks)
    n_masks = len(mask_list)
    if n_masks == 0:
        return WithinSequenceResult(
            mode=mode,
            n_boot=n_boot_i,
            masks=(),
            word_codes=(),
            word_obs_t=(),
            word_p_adj=(),
            mask_g2_obs=np.empty(0, dtype=np.float64),
            mask_p_marginal=np.empty(0, dtype=np.float64),
            mask_p_adj=np.empty(0, dtype=np.float64),
            mask_excluded_sparse=np.empty(0, dtype=bool),
            word_max_null=np.zeros(n_boot_i, dtype=np.float64),
            mask_max_null=np.zeros(n_boot_i, dtype=np.float64),
        )

    n_units = int(bin_counts_by_mask[0].shape[0])
    if n_units < 2:
        raise ValueError(f"Within-sequence test requires >= 2 sequence/block units, got {n_units}")
    # DMK-S6: n_units units yield at most 2^(n_units - 1) distinct sign-flip magnitudes.
    min_p_discrete = 2.0 ** (-(n_units - 1))
    insufficient_units = min_p_discrete > float(alpha)
    if insufficient_units:
        import warnings
        warnings.warn(
            f"Within-sequence {mode} has only n_units={n_units} sequence/block units "
            f"(minimum honest Rademacher p={min_p_discrete:.4g} > alpha={float(alpha):.4g}); "
            "returning NaN p-values (DMK-S6).",
            UserWarning,
            stacklevel=3,
        )
    rng = np.random.default_rng(seed)
    signs = rng.choice(np.array([-1.0, 1.0], dtype=np.float64), size=(n_units, n_boot_i))
    y_raw = np.asarray(bin_scores, dtype=np.float64).ravel()
    min_exp = float(min_expected_cell)

    word_codes_l: list[np.ndarray] = []
    word_obs_l: list[np.ndarray] = []
    word_max_null = np.zeros(n_boot_i, dtype=np.float64)
    mask_g2_obs = np.full(n_masks, np.nan, dtype=np.float64)
    mask_p_marg = np.full(n_masks, np.nan, dtype=np.float64)
    mask_z_obs = np.full(n_masks, np.nan, dtype=np.float64)
    mask_excl = np.zeros(n_masks, dtype=bool)
    mask_max_null = np.full(n_boot_i, -np.inf, dtype=np.float64)
    r2_warned = False
    dom_warned = False

    for m_i, (mask, bc) in enumerate(zip(mask_list, bin_counts_by_mask)):
        r = mask.order
        n_u, m_bins, n_words = bc.shape
        is_pal_mask = bool(mask.is_palindromic)
        rc_w = build_rc_word_perm(r).astype(np.intp)
        codes_all = np.arange(n_words, dtype=np.intp)
        if mode == "C7_strand" and is_pal_mask:
            sel = np.flatnonzero(codes_all <= rc_w)
            is_self_conj = rc_w[sel] == sel
        else:
            sel = codes_all
            is_self_conj = np.zeros(sel.size, dtype=bool)
        word_codes_l.append(sel.astype(np.int32))

        # DMK-S22: exclude r=2 by default (matches contrasts.py:1438 / DMK-S5).
        if r == 2 and not allow_r2_inference:
            if not r2_warned:
                import warnings
                warnings.warn(
                    f"r=2 {mode} masks are excluded from calibrated FWER inference (p=NaN, descriptive only) "
                    "because between-sequence base-composition variation causes inflation at r=2 "
                    "(DMK-S22). Pass allow_r2_inference=True / --allow-r2 only alongside a "
                    "within-sequence base-shuffled control.",
                    UserWarning,
                    stacklevel=3,
                )
                r2_warned = True
            mask_excl[m_i] = True
            word_obs_l.append(np.full(sel.size, np.nan, dtype=np.float64))
            continue

        # DMK-S25: warn once when 1-2 dominant sequences drive window mass.
        if not dom_warned:
            unit_tot = bc.sum(axis=(1, 2)).astype(np.float64)
            ut_sum = float(unit_tot.sum())
            if ut_sum > 0.0:
                u_shares = unit_tot / ut_sum
                u_eff = 1.0 / float(np.dot(u_shares, u_shares))
                max_share = float(np.max(u_shares))
                if u_eff < 4.0 or max_share > 0.50:
                    import warnings
                    warnings.warn(
                        f"Within-sequence {mode} is dominated by 1-2 sequences "
                        f"(effective_n_units={u_eff:.2f}, max_unit_share={max_share:.2f}); "
                        "power is reduced and a long repeat in a dominant sequence can inflate "
                        "mask calls (124/1000-222/1000; DMK-S25).",
                        UserWarning,
                        stacklevel=3,
                    )
                    dom_warned = True

        n_obs = bc.sum(axis=0).T  # (n_words, M)
        tot_w = float(n_obs.sum())
        if tot_w <= 0.0 or (min_exp > 0.0 and (tot_w / float(n_words * m_bins)) < min_exp):
            mask_excl[m_i] = True
            word_obs_l.append(np.full(sel.size, np.nan, dtype=np.float64))
            continue

        m0 = ipf_mod.ipf(
            n_obs.reshape((ALPHABET_SIZE,) * r + (m_bins,)),
            tol=tol,
            max_iter=max_iter,
            use_cpp=use_cpp,
            compute_diagnostics=False,
        )
        zero_tol_m = 1e-11 * tot_w / float(n_words * m_bins) if m0.has_boundary_zeros else 0.0
        f0 = stats_mod.build_null_space_fisher(m0.expected, zero_tol=zero_tol_m)
        if f0.effective_df <= 0 or not np.any(f0.active_mask):
            mask_excl[m_i] = True
            word_obs_l.append(np.full(sel.size, np.nan, dtype=np.float64))
            continue

        act = f0.active_mask
        exp_2d = np.asarray(m0.expected, dtype=np.float64).reshape(n_words, m_bins)
        exp_a = exp_2d.ravel()[act]
        b0 = np.asarray(stats_mod.contrast_basis(r), dtype=np.float64)
        d0 = int(b0.shape[1])

        w_m = n_obs.sum(axis=0)
        w_m_sum = float(w_m.sum())
        y_t = y_raw - (float(np.dot(y_raw, w_m)) / w_m_sum if w_m_sum > 0.0 else 0.0)
        phi_full = (b0[:, None, :] * y_t[None, :, None]).reshape(n_words * m_bins, d0)
        phi_a = phi_full[act, :]

        h_0 = la.cho_solve((f0.chol_inv_fisher, True), f0.eff_basis.T @ phi_a, check_finite=False)
        g_act = h_0.T @ (f0.eff_basis.T * (1.0 / np.maximum(exp_a, 1e-300))[None, :])
        c_flat = np.transpose(bc, (0, 2, 1)).reshape(n_u, n_words * m_bins)
        u_seq = g_act @ c_flat[:, act].T  # (d0, N_units)
        u_obs = u_seq.sum(axis=1)
        if min_exp > 0.0 and float(np.min(exp_2d)) < min_exp:
            mask_excl[m_i] = True

        # DMK-S6 + signed C7: flip raw uncentered sequence scores without recentring,
        # and store signed word_obs_t so C7 reports strand direction.
        r_obs = (b0 @ u_obs)[sel]
        r_seq = (b0 @ u_seq)[sel, :]
        r2_sum = np.einsum("ij,ij->i", r_seq, r_seq)
        min_bin_exp = exp_2d.min(axis=1)[sel]
        ok_w = (~is_self_conj) & (min_bin_exp >= min_exp) & (r2_sum > 1e-30)
        t_obs_w = np.full(sel.size, np.nan, dtype=np.float64)
        if np.any(ok_w):
            rseq_ok = r_seq[ok_w, :]
            se_ok = np.sqrt(r2_sum[ok_w])
            t_obs_w[ok_w] = r_obs[ok_w] / se_ok
            r_star = rseq_ok @ signs
            t_star_max = (np.abs(r_star) / se_ok[:, None]).max(axis=0)
            np.maximum(word_max_null, t_star_max, out=word_max_null)
        word_obs_l.append(t_obs_w)

        # Mask-level uncentered studentized Rademacher wild bootstrap with shared signs.
        p_s = la.solve_triangular(f0.chol_inv_fisher, f0.eff_basis.T @ phi_a, lower=True, check_finite=False)
        sig_mod = p_s.T @ p_s
        ev, ec = la.eigh(0.5 * (sig_mod + sig_mod.T))
        max_ev = float(np.max(ev)) if ev.size > 0 else 0.0
        kp = ev > _EIG_RANK_TOL * max(1.0, max_ev) if max_ev > 0.0 else np.zeros(ev.size, dtype=bool)
        if not np.any(kp):
            mask_excl[m_i] = True
            continue
        inv_sev = 1.0 / np.sqrt(ev[kp])
        z_obs = (ec[:, kp].T @ u_obs) * inv_sev
        q_obs = float(np.dot(z_obs, z_obs))
        mask_g2_obs[m_i] = q_obs
        z_seq = (ec[:, kp].T @ u_seq) * inv_sev[:, None]
        tr_raw = float(np.sum(z_seq * z_seq))
        if tr_raw <= 0.0:
            mask_excl[m_i] = True
            continue
        t_obs_m = q_obs / tr_raw
        u_star = z_seq @ signs
        t_star_m = np.sum(u_star * u_star, axis=0) / tr_raw
        mask_p_marg[m_i] = (
            float("nan")
            if insufficient_units
            else (1.0 + float(np.count_nonzero(t_star_m >= t_obs_m * (1.0 - 1e-9) - 1e-12))) / float(1 + n_boot_i)
        )
        all_t = np.concatenate([[t_obs_m], t_star_m])
        sd_t = max(float(np.std(all_t)), 1e-12)
        z_all_m = (all_t - float(np.mean(all_t))) / sd_t
        mask_z_obs[m_i] = float(z_all_m[0])
        if not mask_excl[m_i]:
            np.maximum(mask_max_null, z_all_m[1:], out=mask_max_null)

    sorted_w = np.sort(word_max_null)
    word_p_l: list[np.ndarray] = []
    for w_obs in word_obs_l:
        if insufficient_units:
            word_p_l.append(np.full(w_obs.shape, np.nan, dtype=np.float64))
            continue
        is_nan = np.isnan(w_obs)
        safe = np.where(is_nan, 0.0, np.abs(w_obs))
        thresh_w = safe * (1.0 - 1e-9) - 1e-12
        ge = n_boot_i - np.searchsorted(sorted_w, thresh_w, side="left")
        word_p_l.append(np.where(is_nan, np.nan, (ge + 1.0) / float(n_boot_i + 1)))

    mask_p_adj = np.full(n_masks, np.nan, dtype=np.float64)
    valid_m = (not insufficient_units) & (~mask_excl) & np.isfinite(mask_z_obs)
    if np.any(valid_m):
        sorted_m = np.sort(mask_max_null)
        z_v = mask_z_obs[valid_m]
        thresh_m = z_v - 1e-9 * np.maximum(1.0, np.abs(z_v))
        ge_m = n_boot_i - np.searchsorted(sorted_m, thresh_m, side="left")
        mask_p_adj[valid_m] = (ge_m + 1.0) / float(n_boot_i + 1)

    return WithinSequenceResult(
        mode=mode,
        n_boot=n_boot_i,
        masks=tuple(mask_list),
        word_codes=tuple(word_codes_l),
        word_obs_t=tuple(word_obs_l),
        word_p_adj=tuple(word_p_l),
        mask_g2_obs=mask_g2_obs,
        mask_p_marginal=mask_p_marg,
        mask_p_adj=mask_p_adj,
        mask_excluded_sparse=mask_excl,
        word_max_null=word_max_null,
        mask_max_null=mask_max_null,
    )


def within_sequence_strand_c7(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    block_size: int | None = 50_000,
    max_blocks: int = 256,
    n_boot: int = 500,
    seed: int = 0,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    min_expected_cell: float = 5.0,
    alpha: float = 0.05,
    allow_r2_inference: bool = False,
) -> WithinSequenceResult:
    """Within-sequence forward vs reverse-complement strand contrast (``C7``).

    Requires ``corpus.strand_mode == 'single'``. ``r = 2`` masks are excluded
    by default (``NaN`` + warning; ``DMK-S22``) because between-sequence G/C
    variation inflates the ``r = 2`` null; pass ``allow_r2_inference=True``
    only alongside a within-sequence base-shuffled control. At ``r >= 3``,
    sequence/block Rademacher sign flips protect against within-sequence tandem
    repeats and strong single-strand G-skew. Returned ``word_obs_t`` values
    are signed: ``+t`` indicates forward-strand enrichment and ``-t`` indicates
    reverse-complement-strand enrichment.
    """
    if corpus.strand_mode != "single":
        raise ValueError(f"within_sequence_strand_c7 requires strand_mode='single', got {corpus.strand_mode!r}")
    mask_list = list(masks)
    if not mask_list:
        return _within_sequence_rademacher_core((), np.array([1.0, -1.0]), (), "single", mode="C7_strand", n_boot=n_boot, seed=seed, alpha=alpha, allow_r2_inference=allow_r2_inference)

    work_c = corpus
    if block_size is not None and int(block_size) >= 1 and corpus.n_seqs < 10 and int(np.max(corpus.lengths)) > int(block_size):
        b_eff = max(int(block_size), int(corpus.total_bases) // max(1, int(max_blocks)))
        work_c, _ = corpus.chunk(max(b_eff, max(m.span for m in mask_list)))

    rc_concat = np.where(work_c.concat_bases < ALPHABET_SIZE, (ALPHABET_SIZE - 1) - work_c.concat_bases, work_c.concat_bases).astype(np.uint8)
    rc_rev = np.empty_like(rc_concat)
    for i in range(work_c.n_seqs):
        o0 = int(work_c.offsets[i])
        o1 = int(work_c.offsets[i + 1])
        rc_rev[o0:o1] = rc_concat[o0:o1][::-1]
    rc_corpus = Corpus(
        concat_bases=rc_rev,
        offsets=work_c.offsets.copy(),
        seq_ids=work_c.seq_ids,
        strand_mode="single",
    )

    bc_list: list[np.ndarray] = []
    for mask in mask_list:
        nw = ALPHABET_SIZE ** mask.order
        so_f, wc_f = counting.extract_sparse_seq_windows(work_c, mask, use_cpp=use_cpp)
        so_r, wc_r = counting.extract_sparse_seq_windows(rc_corpus, mask, use_cpp=use_cpp)
        bc = np.zeros((work_c.n_seqs, 2, nw), dtype=np.float64)
        for i in range(work_c.n_seqs):
            f0, f1 = int(so_f[i]), int(so_f[i + 1])
            if f1 > f0:
                bc[i, 0, :] = np.bincount(wc_f[f0:f1], minlength=nw)
            r0, r1 = int(so_r[i]), int(so_r[i + 1])
            if r1 > r0:
                bc[i, 1, :] = np.bincount(wc_r[r0:r1], minlength=nw)
        bc_list.append(bc)

    return _within_sequence_rademacher_core(
        bc_list,
        np.array([1.0, -1.0], dtype=np.float64),
        mask_list,
        "single",
        mode="C7_strand",
        n_boot=n_boot,
        seed=seed,
        tol=tol,
        max_iter=max_iter,
        use_cpp=use_cpp,
        min_expected_cell=min_expected_cell,
        alpha=alpha,
        allow_r2_inference=allow_r2_inference,
    )


def within_sequence_bins_c6(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    n_bins: int = 4,
    bin_scores: Sequence[float] | np.ndarray | None = None,
    n_boot: int = 500,
    seed: int = 0,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    min_expected_cell: float = 5.0,
    alpha: float = 0.05,
    allow_r2_inference: bool = False,
) -> WithinSequenceResult:
    """Within-sequence ordered position-bin trend contrast (``C6``).

    Requires ``corpus.strand_mode == 'single'`` because ordered ``5'->3'``
    position bins require oriented sequences. Bins window start positions
    inside each sequence into ``n_bins >= 2`` equal relative bins and applies
    exact Rung-3 influence-score studentized Rademacher wild bootstrap across
    sequence units.

    Note: ``r = 2`` masks are excluded by default (``NaN`` + warning;
    ``DMK-S22``) because heterogeneous *between-sequence* GC variance across
    position bins causes pooled Simpson's-paradox inflation at ``r = 2``. Pass
    ``allow_r2_inference=True`` only alongside a within-sequence base-shuffled
    control. More generally, pooled-bin exchangeability is assumed under the null.
    """
    if corpus.strand_mode != "single":
        raise ValueError(f"within_sequence_bins_c6 requires strand_mode='single', got {corpus.strand_mode!r}")
    if isinstance(n_bins, bool) or not isinstance(n_bins, (int, np.integer)) or int(n_bins) < 2:
        raise ValueError(f"n_bins must be an integer >= 2, got {n_bins!r}")
    m_bins = int(n_bins)
    scores = (
        np.arange(m_bins, dtype=np.float64)
        if bin_scores is None
        else np.asarray(bin_scores, dtype=np.float64).ravel()
    )
    if scores.size != m_bins or not np.all(np.isfinite(scores)):
        raise ValueError(f"bin_scores must have length {m_bins} with finite values")
    if float(np.max(scores) - np.min(scores)) <= 0.0:
        raise ValueError("bin_scores must not be constant")

    mask_list = list(masks)
    if not mask_list:
        return _within_sequence_rademacher_core((), scores, (), corpus.strand_mode, mode="C6_bins", n_boot=n_boot, seed=seed, alpha=alpha, allow_r2_inference=allow_r2_inference)

    bc_list: list[np.ndarray] = []
    for mask in mask_list:
        r = mask.order
        sp = mask.span
        nw = ALPHABET_SIZE ** r
        pos_arr = np.asarray(mask.positions, dtype=np.int64)
        shifts = np.arange(r - 1, -1, -1, dtype=np.int64) * 2
        bc = np.zeros((corpus.n_seqs, m_bins, nw), dtype=np.float64)
        for i in range(corpus.n_seqs):
            seq = corpus.seq_view(i)
            n_w = int(seq.size) - sp + 1
            if n_w <= 0:
                continue
            win_idx = np.arange(n_w, dtype=np.int64)[:, None] + pos_arr[None, :]
            vals = seq[win_idx].astype(np.int64)
            valid = np.all(vals < ALPHABET_SIZE, axis=1)
            if not np.any(valid):
                continue
            codes = np.sum(vals[valid] << shifts[None, :], axis=1)
            starts = np.flatnonzero(valid)
            bins = np.minimum(m_bins - 1, (starts * m_bins) // n_w)
            np.add.at(bc[i], (bins, codes), 1.0)
        bc_list.append(bc)

    return _within_sequence_rademacher_core(
        bc_list,
        scores,
        mask_list,
        corpus.strand_mode,
        mode="C6_bins",
        n_boot=n_boot,
        seed=seed,
        tol=tol,
        max_iter=max_iter,
        use_cpp=use_cpp,
        min_expected_cell=min_expected_cell,
        alpha=alpha,
        allow_r2_inference=allow_r2_inference,
    )


__all__ = [
    "PermutationContrastResult",
    "TrendContrastResult",
    "WithinSequenceResult",
    "build_contrast_table",
    "e4_gap_stratified_contrast_c1",
    "peel_contrast_mask_curve",
    "permutation_max_t_c1",
    "permutation_trend_c5",
    "test_contrast_c1_exact_fibre",
    "test_contrast_c1_mask",
    "within_sequence_bins_c6",
    "within_sequence_strand_c7",
]
