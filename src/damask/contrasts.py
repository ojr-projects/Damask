"""Contrast tests (C1, C2, C3), nested Rungs 1–3, and streaming max-T permutations.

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
- ``C2`` reference-corpus prior (:func:`test_contrast_c2_prior`): one-sample
  background scan of foreground counts against a Jeffreys-smoothed background
  reference prior via :func:`damask.priors.reference_corpus_prior` and
  :func:`damask.stats.scan_mask_with_peeling`.
- Streaming Westfall–Young max-T (:func:`permutation_max_t_c1`): pre-draws
  permuted binary foreground indicators once from ``seed`` (optionally
  stratified within ``corpus.strata``) and streams one mask at a time via
  :func:`damask.counting.extract_sparse_seq_windows` into a bounded-RAM
  :class:`damask.types.MaxTAccumulator`.
"""

from __future__ import annotations

import functools
import math
import warnings
from collections.abc import Sequence
from typing import Literal

import numpy as np
from scipy import linalg as la
from scipy import sparse, special, stats as sp_stats

from damask import counting, fibre, ipf as ipf_mod, priors, stats as stats_mod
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


def _g2_masked(
    obs: np.ndarray,
    exp: np.ndarray,
    active_mask: np.ndarray | None = None,
) -> float:
    """Exact Poisson deviance G^2 summed over active cells."""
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

    pos = o > 0.0
    if np.any(e[pos] <= 0.0):
        return float(np.inf)

    safe_o = np.where(pos, o, 1.0)
    safe_e = np.where(pos, e, 1.0)
    terms = np.where(pos, safe_o * np.log(safe_o / safe_e), 0.0) - (o - e)
    val = float(2.0 * np.sum(terms))
    return max(0.0, val)


def _subset_corpus(corpus: Corpus, seq_indices: np.ndarray) -> Corpus:
    """Extract a contiguous CSR sub-Corpus for ``seq_indices``."""
    idx = np.asarray(seq_indices, dtype=np.int64)
    n_sub = int(idx.size)
    if n_sub == 0:
        return Corpus(
            concat_bases=np.empty(0, dtype=np.uint8),
            offsets=np.zeros(1, dtype=np.int64),
            seq_ids=(),
            strand_mode=corpus.strand_mode,
        )

    # Fast path when indices form a single contiguous range [start, end).
    start = int(idx[0])
    end = int(idx[-1]) + 1
    if end - start == n_sub and np.array_equal(idx, np.arange(start, end, dtype=np.int64)):
        b0 = int(corpus.offsets[start])
        b1 = int(corpus.offsets[end])
        sub_bases = np.ascontiguousarray(corpus.concat_bases[b0:b1], dtype=np.uint8)
        sub_offsets = np.ascontiguousarray(corpus.offsets[start : end + 1] - b0, dtype=np.int64)
        sub_ids = corpus.seq_ids[start:end]
        return Corpus(
            concat_bases=sub_bases,
            offsets=sub_offsets,
            seq_ids=sub_ids,
            strand_mode=corpus.strand_mode,
        )

    lengths = corpus.lengths[idx]
    sub_offsets = np.empty(n_sub + 1, dtype=np.int64)
    sub_offsets[0] = 0
    np.cumsum(lengths, out=sub_offsets[1:])
    total_len = int(sub_offsets[-1])
    sub_bases = np.empty(total_len, dtype=np.uint8)
    for out_i, src_i in enumerate(idx.tolist()):
        dst0 = int(sub_offsets[out_i])
        dst1 = int(sub_offsets[out_i + 1])
        if dst1 > dst0:
            s0 = int(corpus.offsets[src_i])
            s1 = int(corpus.offsets[src_i + 1])
            sub_bases[dst0:dst1] = corpus.concat_bases[s0:s1]
    sub_ids = tuple(corpus.seq_ids[i] for i in idx.tolist())
    return Corpus(
        concat_bases=sub_bases,
        offsets=sub_offsets,
        seq_ids=sub_ids,
        strand_mode=corpus.strand_mode,
    )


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


def _parse_seq_presence_counts(
    seq_presence_counts: tuple,
    n_words: int,
    n_rows: int,
    sel: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, int, int]:
    """Normalise ``seq_presence_counts`` to ``(pres_bg_sel, pres_fg_sel, n_seq_fg, n_seq_bg)``."""
    if len(seq_presence_counts) == 3:
        pres_raw, n_seq_fg_raw, n_seq_bg_raw = seq_presence_counts
        pres_arr = np.asarray(pres_raw)
        if pres_arr.ndim < 2 or pres_arr.shape[-1] != 2:
            raise ValueError(
                "3-tuple seq_presence_counts=(present_counts, n_seq_fg, n_seq_bg) requires "
                "present_counts to have last axis size 2 ([bg_present, fg_present]), "
                f"got shape {pres_arr.shape}"
            )
        pres_2d = pres_arr.reshape(-1, 2)
        if pres_2d.shape[0] == n_words:
            pres_bg = pres_2d[sel, 0]
            pres_fg = pres_2d[sel, 1]
        elif pres_2d.shape[0] == n_rows:
            pres_bg = pres_2d[:, 0]
            pres_fg = pres_2d[:, 1]
        else:
            raise ValueError(
                f"present_counts leading size {pres_2d.shape[0]} does not match "
                f"n_words={n_words} or n_rows={n_rows}"
            )
        n_seq_fg = int(n_seq_fg_raw)
        n_seq_bg = int(n_seq_bg_raw)
    elif len(seq_presence_counts) == 4:
        pres_bg_raw, pres_fg_raw, n_seq_bg_raw, n_seq_fg_raw = seq_presence_counts
        bg_1d = np.asarray(pres_bg_raw).ravel()
        fg_1d = np.asarray(pres_fg_raw).ravel()
        if bg_1d.shape != fg_1d.shape:
            raise ValueError("present_bg and present_fg must have identical shapes")
        if bg_1d.size == n_words:
            pres_bg = bg_1d[sel]
            pres_fg = fg_1d[sel]
        elif bg_1d.size == n_rows:
            pres_bg = bg_1d
            pres_fg = fg_1d
        else:
            raise ValueError(
                f"present_bg/fg size {bg_1d.size} does not match n_words={n_words} or n_rows={n_rows}"
            )
        n_seq_bg = int(n_seq_bg_raw)
        n_seq_fg = int(n_seq_fg_raw)
    else:
        raise ValueError(
            "seq_presence_counts must be a 3-tuple (present_counts_Nx2, n_seq_fg, n_seq_bg) "
            "or 4-tuple (present_bg, present_fg, n_seq_bg, n_seq_fg)"
        )

    if n_seq_fg < 0 or n_seq_bg < 0:
        raise ValueError("n_seq_fg and n_seq_bg must be non-negative")
    pres_bg_i = np.asarray(pres_bg, dtype=np.int64)
    pres_fg_i = np.asarray(pres_fg, dtype=np.int64)
    if np.any(pres_bg_i < 0) or np.any(pres_bg_i > n_seq_bg):
        raise ValueError("present_bg counts must lie in [0, n_seq_bg]")
    if np.any(pres_fg_i < 0) or np.any(pres_fg_i > n_seq_fg):
        raise ValueError("present_fg counts must lie in [0, n_seq_fg]")
    return pres_bg_i, pres_fg_i, n_seq_fg, n_seq_bg


def _compute_rung1_fisher_seq_p(
    pres_bg: np.ndarray,
    pres_fg: np.ndarray,
    n_seq_fg: int,
    n_seq_bg: int,
) -> np.ndarray:
    """Per-sequence presence 2x2 Fisher exact two-sided p-values with pair caching."""
    n_rows = int(pres_fg.size)
    p_out = np.empty(n_rows, dtype=np.float64)
    cache: dict[tuple[int, int], float] = {}
    for i in range(n_rows):
        fg_p = int(pres_fg[i])
        bg_p = int(pres_bg[i])
        key = (fg_p, bg_p)
        cached = cache.get(key)
        if cached is None:
            table_2x2 = ((fg_p, n_seq_fg - fg_p), (bg_p, n_seq_bg - bg_p))
            _, p_val = sp_stats.fisher_exact(table_2x2, alternative="two-sided")
            cached = float(p_val)
            cache[key] = cached
        p_out[i] = cached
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


def count_seq_presence_by_label(
    corpus: Corpus,
    mask: Mask,
    *,
    use_cpp: bool = True,
) -> tuple[np.ndarray, int, int]:
    """Count per-sequence word presence by binary label for Rung 1 Fisher testing.

    Requires binary ``corpus.labels`` in ``{0, 1}`` (``0 = bg``, ``1 = fg``).
    Returns ``(present_counts, n_seq_fg, n_seq_bg)`` where ``present_counts``
    has shape ``(4**r, 2)`` (``int64``), column ``0`` is the number of ``bg``
    sequences containing each word code at least once, and column ``1`` is the
    number of ``fg`` sequences containing each word code at least once.
    """
    if not isinstance(mask, Mask):
        raise TypeError(f"mask must be a Mask instance, got {type(mask).__name__}")
    labels = _validate_nonneg_int_labels(corpus.labels)
    unique_labels = np.unique(labels)
    if not np.all((unique_labels == 0) | (unique_labels == 1)):
        raise ValueError(
            f"count_seq_presence_by_label requires binary labels in {{0, 1}}, got {unique_labels.tolist()}"
        )

    n_words = ALPHABET_SIZE ** mask.order
    seq_offsets, word_codes = counting.extract_sparse_seq_windows(corpus, mask, use_cpp=use_cpp)
    present = np.zeros((n_words, 2), dtype=np.int64)

    n_seqs = corpus.n_seqs
    n_seq_fg = int(np.count_nonzero(labels == 1))
    n_seq_bg = n_seqs - n_seq_fg

    for i in range(n_seqs):
        s0 = int(seq_offsets[i])
        s1 = int(seq_offsets[i + 1])
        if s1 <= s0:
            continue
        uniq_w = np.unique(word_codes[s0:s1])
        present[uniq_w, int(labels[i])] += 1

    return present, n_seq_fg, n_seq_bg


def test_contrast_c1_mask(
    table: MaskCountTable,
    *,
    mask_idx: int = 0,
    t2a_screen_z: float = 2.5,
    alpha_rung: float = 0.05,
    compute_rungs: bool = True,
    seq_presence_counts: tuple[np.ndarray, int, int] | None = None,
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
      homogeneity); when ``K == 2`` and ``seq_presence_counts`` is provided with
      ``min(n_seq_fg, n_seq_bg) >= 20``, uses per-sequence presence 2x2
      :func:`scipy.stats.fisher_exact` instead.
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

    # 5. Nested Rung 1 and Rung 2 p-values.
    if compute_rungs:
        use_seq_fisher = False
        if k_levels == 2 and seq_presence_counts is not None:
            pres_bg, pres_fg, n_seq_fg, n_seq_bg = _parse_seq_presence_counts(
                seq_presence_counts, n_words, n_rows, sel
            )
            if min(n_seq_fg, n_seq_bg) >= 20:
                use_seq_fisher = True
                rung1_p = _compute_rung1_fisher_seq_p(pres_bg, pres_fg, n_seq_fg, n_seq_bg)
        if not use_seq_fisher:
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

    # 6. Irreducible rung assignment: highest rung still rejecting at alpha_rung.
    irreducible_rung = np.zeros(n_rows, dtype=np.int8)
    r3_rej = np.isfinite(rung3_p) & (rung3_p < alpha_rung)
    r2_rej = np.isfinite(rung2_p) & (rung2_p < alpha_rung)
    r1_rej = np.isfinite(rung1_p) & (rung1_p < alpha_rung)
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


def test_contrast_c2_prior(
    fg_table: MaskCountTable,
    bg_table: MaskCountTable,
    *,
    pseudocount: float = 0.5,
    mask_idx: int = 0,
    t2a_screen_z: float = 2.5,
    peel_alpha: float = 1e-4,
    max_peel: int = 8,
    tol: float = 1e-10,
    max_iter: int = 2000,
) -> tuple[MaskTestResult, WordScanTable, NullSpaceFisher]:
    """Run ``C2`` reference-corpus-prior contrast scan of ``fg_table`` against ``bg_table``.

    Builds a Jeffreys/Dirichlet-smoothed background prior via
    :func:`damask.priors.reference_corpus_prior` (symmetrised under reverse
    complement on palindromic double-strand tables) and scans ``fg_table`` via
    :func:`damask.stats.scan_mask_with_peeling`.
    """
    if fg_table.label_levels is not None or bg_table.label_levels is not None:
        raise ValueError(
            "test_contrast_c2_prior expects single-corpus MaskCountTable inputs (label_levels=None)"
        )
    if fg_table.mask != bg_table.mask:
        raise ValueError(
            f"fg_table.mask {fg_table.mask.positions} != bg_table.mask {bg_table.mask.positions}"
        )
    if fg_table.strand_mode != bg_table.strand_mode:
        raise ValueError(
            f"fg_table.strand_mode {fg_table.strand_mode!r} != bg_table.strand_mode {bg_table.strand_mode!r}"
        )

    q_bg = priors.reference_corpus_prior(
        bg_table.counts,
        pseudocount=pseudocount,
        mask=bg_table.mask,
        strand_mode=bg_table.strand_mode,
    )
    return stats_mod.scan_mask_with_peeling(
        fg_table,
        prior=q_bg,
        mask_idx=mask_idx,
        t2a_screen_z=t2a_screen_z,
        peel_alpha=peel_alpha,
        max_peel=max_peel,
        tol=tol,
        max_iter=max_iter,
    )


test_contrast_c2_prior.__test__ = False  # type: ignore[attr-defined]


def wilson_hilferty_g2_z(
    g2_vals: np.ndarray | float,
    c_hat: np.ndarray | float,
    df: float,
) -> np.ndarray:
    """Pivotalized Wilson-Hilferty normal score for scaled ``G^2 / c_hat ~ chi^2_df``."""
    arr = np.asarray(g2_vals, dtype=np.float64)
    c_arr = np.asarray(c_hat, dtype=np.float64)
    df_f = float(df)
    if df_f <= 0.0:
        return np.zeros_like(arr, dtype=np.float64)
    safe_c = np.where(np.isfinite(c_arr) & (c_arr > 0.0), c_arr, 1.0)
    x = np.maximum(arr / safe_c, 0.0)
    a = 2.0 / (9.0 * df_f)
    z = ((x / df_f) ** (1.0 / 3.0) - (1.0 - a)) / math.sqrt(a)
    bad = (~np.isfinite(c_arr)) | (c_arr <= 0.0)
    return np.where(bad, 0.0, z)


def compute_gc_and_var_strata(
    corpus: Corpus,
    *,
    n_gc_bins: int = 8,
    n_var_bins: int = 1,
    window_bp: int = 50,
) -> np.ndarray:
    """Compute per-sequence GC-mean (and optionally within-seq GC-variance) strata IDs."""
    n_seqs = corpus.n_seqs
    if n_seqs == 0:
        return np.empty(0, dtype=np.int32)
    gc_means = np.empty(n_seqs, dtype=np.float64)
    gc_vars = np.zeros(n_seqs, dtype=np.float64)
    bases = corpus.concat_bases
    offs = corpus.offsets
    win = max(4, int(window_bp))
    for i in range(n_seqs):
        seg = bases[int(offs[i]):int(offs[i + 1])]
        valid = seg < 4
        n_val = int(np.count_nonzero(valid))
        if n_val == 0:
            gc_means[i] = 0.5
            gc_vars[i] = 0.0
            continue
        is_gc = ((seg == 1) | (seg == 2)).astype(np.float64)
        gc_means[i] = float(np.sum(is_gc[valid])) / float(n_val)
        if int(n_var_bins) >= 2 and seg.size >= 2 * win:
            n_w = seg.size // win
            sub_vars: list[float] = []
            for w in range(n_w):
                sw = seg[w * win:(w + 1) * win]
                wv = sw < 4
                wc = int(np.count_nonzero(wv))
                if wc >= max(2, win // 4):
                    sub_vars.append(float(np.count_nonzero((sw == 1) | (sw == 2))) / float(wc))
            gc_vars[i] = float(np.var(sub_vars)) if len(sub_vars) >= 2 else 0.0

    # Equal-width mean-GC bins
    gc_min = float(np.min(gc_means))
    gc_max = float(np.max(gc_means))
    if gc_max - gc_min < 1e-12 or int(n_gc_bins) <= 1:
        gc_bin = np.zeros(n_seqs, dtype=np.int32)
    else:
        edges = np.linspace(gc_min, gc_max, int(n_gc_bins) + 1)
        gc_bin = np.clip(np.searchsorted(edges, gc_means, side="right") - 1, 0, int(n_gc_bins) - 1).astype(np.int32)

    if int(n_var_bins) < 2:
        return gc_bin

    # Quantile bins on within-sequence GC variance (DC-F6)
    v_qs = np.quantile(gc_vars, np.linspace(0.0, 1.0, int(n_var_bins) + 1))
    v_edges = np.unique(v_qs[1:-1])
    var_bin = np.searchsorted(v_edges, gc_vars, side="right").astype(np.int32) if v_edges.size > 0 else np.zeros(n_seqs, dtype=np.int32)
    combined = gc_bin * int(n_var_bins) + var_bin
    _, inv = np.unique(combined, return_inverse=True)
    return inv.astype(np.int32)


def _draw_binary_permutations(
    labels: np.ndarray,
    n_perm: int,
    seed: int,
    strata: np.ndarray | None,
    stratified: bool,
) -> np.ndarray:
    """Pre-draw ``(n_seqs, n_perm)`` uint8 binary foreground indicator matrix."""
    n_seqs = int(labels.size)
    labels_u8 = labels.astype(np.uint8, copy=False)
    rng = np.random.default_rng(seed)

    if stratified and strata is None:
        raise ValueError(
            "stratified=True was requested in permutation_max_t_c1, but corpus.strata is None; "
            "pass corpus.strata explicitly or set auto_gc_strata=True (Carbon [CRITICAL-3])."
        )

    if stratified and strata is not None:
        perm_fg = np.empty((n_seqs, n_perm), dtype=np.uint8)
        for s_val in np.unique(strata):
            s_idx = np.flatnonzero(strata == s_val)
            s_lbl = labels_u8[s_idx]
            s_sum = int(s_lbl.sum())
            if 0 < s_sum < int(s_idx.size):
                perm_fg[s_idx, :] = rng.permuted(
                    np.broadcast_to(s_lbl[:, None], (int(s_idx.size), n_perm)),
                    axis=0,
                )
            else:
                perm_fg[s_idx, :] = s_lbl[:, None]
        return perm_fg

    return rng.permuted(np.broadcast_to(labels_u8[:, None], (n_seqs, n_perm)), axis=0)


def _aggregate_perm_counts_for_mask(
    seq_offsets: np.ndarray,
    word_codes: np.ndarray,
    perm_fg_u8: np.ndarray,
    n_words: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute ``(n_total (n_words,), n_fg (n_words, n_perm))`` with bounded RAM.

    Streams sequences in chunks so dense histogram blocks never exceed ~8 MB,
    falling back to CSR sparse matmul for very high orders (``n_words > 2048``).
    """
    n_seqs, n_perm = perm_fg_u8.shape
    n_total = np.zeros(n_words, dtype=np.float64)
    n_fg = np.zeros((n_words, n_perm), dtype=np.float64)

    if word_codes.size == 0 or n_seqs == 0:
        return n_total, n_fg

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
            flat_idx = sub_seq * n_words + sub_w
            h_blk = np.bincount(flat_idx, minlength=m * n_words).reshape(m, n_words).astype(np.float64)
            n_total += h_blk.sum(axis=0)
            for p0 in range(0, n_perm, _PERM_CHUNK_SIZE):
                p1 = min(n_perm, p0 + _PERM_CHUNK_SIZE)
                n_fg[:, p0:p1] += h_blk.T @ perm_fg_u8[s0:s1, p0:p1].astype(np.float64)
        return n_total, n_fg

    # Sparse CSR fallback for large word spaces (r >= 6).
    seq_lens = np.diff(seq_offsets)
    col_idx = np.repeat(np.arange(n_seqs, dtype=np.int32), seq_lens)
    row_idx = word_codes.astype(np.int32, copy=False)
    h_csr = sparse.csr_matrix(
        (np.ones(row_idx.size, dtype=np.float64), (row_idx, col_idx)),
        shape=(n_words, n_seqs),
    )
    h_csr.sum_duplicates()
    n_total = np.asarray(h_csr.sum(axis=1), dtype=np.float64).ravel()
    for p0 in range(0, n_perm, _PERM_CHUNK_SIZE):
        p1 = min(n_perm, p0 + _PERM_CHUNK_SIZE)
        n_fg[:, p0:p1] = h_csr @ perm_fg_u8[:, p0:p1].astype(np.float64)
    return n_total, n_fg


def permutation_max_t_c1(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    n_perm: int = 200,
    seed: int = 0,
    stratified: bool = True,
    stat: Literal["t2b", "g2_mask", "g2_mask_z"] = "t2b",
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
    return_perm_matrix: bool = False,
    auto_gc_strata: bool = False,
    stratify_gc_var: bool = False,
    n_gc_strata: int = 8,
) -> MaxTAccumulator | tuple[MaxTAccumulator, np.ndarray]:
    """Streaming Westfall–Young max-T label-permutation null for binary ``C1`` contrasts.

    Pre-draws a deterministic ``(n_seqs, n_perm)`` matrix of permuted binary
    foreground indicators once from ``seed`` (permuting strictly within
    ``corpus.strata`` whenever ``stratified=True and corpus.strata is not None``),
    then streams **one mask at a time** via
    :func:`damask.counting.extract_sparse_seq_windows`, aggregates all
    permuted ``(4,)*r + (2,)`` tables via chunked matrix multiplication, solves
    all permutations with ``ipf_batch``, and updates a bounded-RAM
    :class:`MaxTAccumulator`.

    Parameters
    ----------
    corpus:
        Binary-labelled CSR :class:`Corpus` (``corpus.labels`` in ``{0, 1}``
        with both classes represented).
    masks:
        Sequence of sparse masks to stream.
    n_perm:
        Number of label permutations (``>= 1``).
    seed:
        Deterministic RNG seed.
    stratified:
        If ``True`` and ``corpus.strata is not None``, permute binary labels
        independently within each stratum (preserving exact per-stratum
        foreground/background counts).
    stat:
        ``"t2b"`` records ``max_a |z_a|`` per permutation (exact Haberman
        score, accounting for palindromic double-strand covariance when
        applicable); ``"g2_mask"`` records the mask-level ``T1`` ``G^2``
        statistic (halved on palindromic double-strand tables).
    tol, max_iter:
        IPF convergence parameters passed to :func:`damask.ipf.ipf_batch`.
    use_cpp:
        Dispatch window extraction and batched IPF to C++20/OpenMP kernels.

    Returns
    -------
    MaxTAccumulator
        Accumulator populated with one ``update()`` per mask in ``masks``.
    """
    if isinstance(n_perm, bool) or not isinstance(n_perm, (int, np.integer)) or n_perm < 1:
        raise ValueError(f"n_perm must be an integer >= 1, got {n_perm!r}")
    if stat not in ("t2b", "g2_mask", "g2_mask_z"):
        raise ValueError(f"stat must be 't2b', 'g2_mask', or 'g2_mask_z', got {stat!r}")
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError(f"tol must be finite and > 0, got {tol}")
    if max_iter < 1:
        raise ValueError(f"max_iter must be >= 1, got {max_iter}")

    labels = _validate_nonneg_int_labels(corpus.labels)
    uniq = np.unique(labels)
    if not np.array_equal(uniq, np.array([0, 1], dtype=uniq.dtype)):
        raise ValueError(
            "permutation_max_t_c1 requires binary corpus.labels containing both 0 and 1, "
            f"got unique labels {uniq.tolist()}"
        )

    n_perm_i = int(n_perm)
    acc = MaxTAccumulator(n_perm_i)
    mask_list = list(masks)
    if not mask_list:
        if return_perm_matrix:
            return acc, np.empty((0, n_perm_i), dtype=np.float64)
        return acc

    eff_strata = corpus.strata
    if stratified and eff_strata is None and auto_gc_strata:
        eff_strata = compute_gc_and_var_strata(
            corpus,
            n_gc_bins=max(1, min(int(n_gc_strata), max(1, corpus.n_seqs // 20))),
            n_var_bins=2 if stratify_gc_var else 1,
        )

    perm_fg_u8 = _draw_binary_permutations(
        labels, n_perm_i, seed=seed, strata=eff_strata, stratified=stratified
    )
    perm_matrix = (
        np.zeros((len(mask_list), n_perm_i), dtype=np.float64)
        if return_perm_matrix
        else None
    )

    for m_i, mask in enumerate(mask_list):
        r = mask.order
        n_words = ALPHABET_SIZE ** r
        table_shape = (ALPHABET_SIZE,) * r + (2,)
        is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
        rc_w = build_rc_word_perm(r).astype(np.intp) if is_pal_both else None

        seq_offsets, word_codes = counting.extract_sparse_seq_windows(
            corpus, mask, use_cpp=use_cpp
        )
        n_total, n_fg = _aggregate_perm_counts_for_mask(
            seq_offsets, word_codes, perm_fg_u8, n_words
        )
        total_windows = float(n_total.sum())
        if total_windows <= 0.0:
            acc.update(np.zeros(n_perm_i, dtype=np.float64))
            continue

        if stat == "t2b":
            if is_pal_both:
                b_mat = stats_mod._cached_default_symmetric_basis((ALPHABET_SIZE,) * r)
                pal_factor = 2.0
            else:
                b_mat = stats_mod.contrast_basis(r)
                pal_factor = 1.0
            b_mat_t = np.ascontiguousarray(b_mat.T, dtype=np.float64)

        perm_stats = np.zeros(n_perm_i, dtype=np.float64)
        for p0 in range(0, n_perm_i, _PERM_CHUNK_SIZE):
            p1 = min(n_perm_i, p0 + _PERM_CHUNK_SIZE)
            m_chunk = p1 - p0

            fg_blk = n_fg[:, p0:p1]  # (n_words, m_chunk)
            bg_blk = np.maximum(n_total[:, None] - fg_blk, 0.0)
            counts_2d = np.empty((m_chunk, n_words, 2), dtype=np.float64)
            counts_2d[:, :, 0] = bg_blk.T
            counts_2d[:, :, 1] = fg_blk.T
            counts_batch = counts_2d.reshape((m_chunk,) + table_shape)

            # Independence-table warm start lies in the exact same prior=1 fibre
            # (log(init[x, l]) = log(n_pos[x]) + log(f_l) => u_S(log init) == 0 identically),
            # halving IPF iterations while preserving exact I-projection convergence.
            fg_frac = np.clip(fg_blk.sum(axis=0) / total_windows, 1e-6, 1.0 - 1e-6)
            n_pos = np.where(n_total > 0.0, n_total, 1.0)
            init_2d = np.empty((m_chunk, n_words, 2), dtype=np.float64)
            init_2d[:, :, 1] = np.outer(fg_frac, n_pos)
            init_2d[:, :, 0] = np.outer(1.0 - fg_frac, n_pos)
            inits_batch = init_2d.reshape((m_chunk,) + table_shape)

            exp_b, _, _, _ = ipf_mod.ipf_batch(
                counts_batch,
                inits_batch=inits_batch,
                tol=tol,
                max_iter=max_iter,
                use_cpp=use_cpp,
            )

            if stat in ("g2_mask", "g2_mask_z"):
                pos = counts_batch > 0.0
                bad = np.any((pos & (exp_b <= 0.0)).reshape(m_chunk, -1), axis=1)
                safe_c = np.where(pos, counts_batch, 1.0)
                safe_e = np.where(pos & (exp_b > 0.0), exp_b, 1.0)
                terms = np.where(pos, safe_c * np.log(safe_c / safe_e), 0.0) - (
                    counts_batch - exp_b
                )
                g2_vals = np.maximum(0.0, 2.0 * terms.reshape(m_chunk, -1).sum(axis=1))
                g2_vals = np.where(bad, np.inf, g2_vals)
                if is_pal_both:
                    g2_vals = 0.5 * g2_vals
                perm_stats[p0:p1] = g2_vals
            else:
                zero_tol = 1e-11 * total_windows / (2 * n_words)
                for j in range(m_chunk):
                    mp = exp_b[j].reshape(n_words, 2)
                    obs_1 = counts_2d[j, :, 1]
                    m_0 = mp[:, 0]
                    m_1 = mp[:, 1]
                    if np.all(mp > zero_tol):
                        # Exact collapsed harmonic-weight Fisher for 4^r x 2 full-support tables:
                        # (Sigma)_{(a,1),(a,1)} == pal_factor * [B (B^T diag(v^{-1}) B)^{-1} B^T]_{a,a}
                        v_harm = (m_0 * m_1) / (m_0 + m_1)
                        inv_sqrt_v = 1.0 / np.sqrt(v_harm)
                        wb = np.ascontiguousarray(b_mat * inv_sqrt_v[:, None], dtype=np.float64)
                        f_mat = la.blas.dsyrk(1.0, wb.T, trans=0, lower=1)
                        chol_l = stats_mod._chol_lower_psd_safe(f_mat)
                        z_sol = la.solve_triangular(
                            chol_l, b_mat_t, lower=True, check_finite=False
                        )
                        dv = pal_factor * np.einsum("ij,ij->j", z_sol, z_sol)
                        ident = (v_harm > 0.0) & (dv > _LEVERAGE_GUARD * v_harm)
                    else:
                        f_p = stats_mod.build_null_space_fisher(
                            exp_b[j],
                            active_mask=None,
                            is_palindromic_both_strand=is_pal_both,
                            rc_word_perm=rc_w,
                            zero_tol=zero_tol,
                        )
                        if f_p.effective_df == 0:
                            perm_stats[p0 + j] = 0.0
                            continue
                        dv = f_p.diag_var.reshape(n_words, 2)[:, 1]
                        act_2d = f_p.active_mask.reshape(n_words, 2)
                        v_harm = np.where(
                            (m_0 > 0.0) & (m_1 > 0.0),
                            (m_0 * m_1) / np.maximum(m_0 + m_1, 1e-30),
                            0.0,
                        )
                        ident = act_2d[:, 0] & act_2d[:, 1] & (v_harm > 0.0) & (dv > _LEVERAGE_GUARD * v_harm)

                    if np.any(ident):
                        z_abs = np.abs(obs_1[ident] - m_1[ident]) / np.sqrt(dv[ident])
                        perm_stats[p0 + j] = float(np.max(z_abs))
                    else:
                        perm_stats[p0 + j] = 0.0

        if stat == "g2_mask_z":
            df_s = float(palindromic_sym_df(r)) if is_pal_both else float(3 ** r)
            # Behrens-Fisher per-class dispersion studentisation (DC-F7):
            # precompute per-sequence whitened pooled null-space score vectors z_i
            # so unequal dispersion across imbalanced classes stays pivotal.
            c_bf_obs = 1.0
            c_bf_perm = np.ones(n_perm_i, dtype=np.float64)
            n_seqs_c = perm_fg_u8.shape[0]
            seq_lens_f = np.diff(seq_offsets).astype(np.float64)
            pos_seqs = seq_lens_f > 0.0
            if int(np.count_nonzero(pos_seqs)) >= 4 and int(labels.sum()) >= 2 and int((1 - labels).sum()) >= 2:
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
                    rc_word_perm=rc_w,
                    zero_tol=zero_tol_bf,
                )
                if f_pool.effective_df > 0 and np.any(f_pool.active_mask):
                    act_p = f_pool.active_mask
                    exp_p = np.asarray(m_pool_res.expected, dtype=np.float64).ravel()[act_p]
                    inv_exp_p = 1.0 / np.maximum(exp_p, 1e-300)
                    kappa_bf = 2.0 if is_pal_both else 1.0
                    # (d_eff, n_active) operator mapping c_i[act_p] -> z_i
                    op_w = la.solve_triangular(
                        f_pool.chol_inv_fisher,
                        (f_pool.eff_basis * inv_exp_p[:, None]).T,
                        lower=True,
                        check_finite=False,
                    ) / math.sqrt(kappa_bf)
                    mu_unit = op_w @ (exp_p / total_windows)  # (d_eff,)
                    z_seq = np.zeros((f_pool.effective_df, n_seqs_c), dtype=np.float64)
                    # Build per-sequence score vectors in chunks to stay memory bounded.
                    chunk_s = max(1, min(n_seqs_c, 256))
                    for s0 in range(0, n_seqs_c, chunk_s):
                        s1 = min(n_seqs_c, s0 + chunk_s)
                        c_blk = np.zeros((n_words, s1 - s0), dtype=np.float64)
                        for jj, si in enumerate(range(s0, s1)):
                            o0 = int(seq_offsets[si])
                            o1 = int(seq_offsets[si + 1])
                            if o1 > o0:
                                wc_si = word_codes[o0:o1]
                                c_blk[:, jj] = np.bincount(wc_si, minlength=n_words)
                        z_blk = op_w @ c_blk[act_p, :] - np.outer(mu_unit, seq_lens_f[s0:s1])
                        z_seq[:, s0:s1] = z_blk
                    q_seq = np.einsum("ij,ij->j", z_seq, z_seq)
                    q_scaled = np.where(pos_seqs, q_seq * (total_windows / np.maximum(seq_lens_f, 1.0)), 0.0)
                    d_eff_bf = float(f_pool.effective_df)

                    def _compute_cbf(y_mat: np.ndarray) -> np.ndarray:
                        # y_mat: float64 (n_seqs_c, m_cols) in {0, 1}
                        y0 = 1.0 - y_mat
                        k1 = np.maximum(y_mat.sum(axis=0), 2.0)
                        k0 = np.maximum(y0.sum(axis=0), 2.0)
                        n1 = np.maximum(seq_lens_f @ y_mat, 1e-12)
                        n0 = np.maximum(seq_lens_f @ y0, 1e-12)
                        f1 = n1 / total_windows
                        f0 = 1.0 - f1
                        s1_vec = z_seq @ y_mat
                        s0_vec = z_seq @ y0
                        ss1 = (q_scaled @ y_mat) - (total_windows / n1) * np.einsum("ij,ij->j", s1_vec, s1_vec)
                        ss0 = (q_scaled @ y0) - (total_windows / n0) * np.einsum("ij,ij->j", s0_vec, s0_vec)
                        d1 = np.maximum(ss1 / (d_eff_bf * (k1 - 1.0)), 0.1)
                        d0 = np.maximum(ss0 / (d_eff_bf * (k0 - 1.0)), 0.1)
                        return np.maximum(f0 * d1 + f1 * d0, 1e-6)

                    c_bf_obs = float(_compute_cbf(labels.astype(np.float64)[:, None])[0])
                    c_bf_perm = _compute_cbf(perm_fg_u8.astype(np.float64))

            # Rescale perm_matrix so external callers computing mean(perm_matrix)/df_s
            # obtain c_bf_obs directly and compare observed G^2 / c_bf_obs on the exact
            # same studentised Behrens-Fisher scale as acc!
            perm_rescaled = perm_stats * (c_bf_obs / c_bf_perm)
            if perm_matrix is not None:
                perm_matrix[m_i, :] = perm_rescaled
            acc.update(wilson_hilferty_g2_z(perm_stats, c_bf_perm, df_s))
        else:
            if perm_matrix is not None:
                perm_matrix[m_i, :] = perm_stats
            acc.update(perm_stats)

    if perm_matrix is not None:
        return acc, perm_matrix
    return acc


def peel_contrast_mask_curve(
    table: MaskCountTable,
    *,
    max_peel: int | None = None,
    peel_alpha: float = 1e-4,
    cal_scale: float = 1.0,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
) -> PostPeelState:
    """Bounded full-fibre orbit peeling curve for ``C1``/``C3`` (``K >= 2``, Proposal v0.2 [Q3]).

    Uses order-adaptive ``K_max(S) = min(8, max(2, d_base // 3))``, calibrated
    peel gate ``min(peel_alpha, 0.05 / n_orbits)``, exact LR p-value ranking
    ``chi2.sf(g2_c / cal_scale, d_a)``, 1-df Fisher-collinear alias-class
    peeling, and early stopping at ``cur_fisher.effective_df <= df_init // 2``.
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
    n_orbits = int(sel.size)
    pal_scale = 0.5 if is_pal_both else 1.0
    cal_f = max(float(cal_scale), 1e-12)

    m0_cur = ipf_mod.ipf(obs, tol=tol, max_iter=max_iter, use_cpp=use_cpp, compute_diagnostics=True)
    zero_tol_0 = 1e-11 * total_count / n_cells if (m0_cur.has_boundary_zeros and total_count > 0.0) else 0.0
    fisher_cur = stats_mod.build_null_space_fisher(
        m0_cur.expected,
        active_mask=None,
        is_palindromic_both_strand=is_pal_both,
        rc_word_perm=rc_w,
        zero_tol=zero_tol_0,
    )
    df_init = int(fisher_cur.effective_df)
    d_base = max(1, df_init // max(1, k_levels - 1))
    k_max = min(8, max(2, d_base // 3)) if max_peel is None else max(0, int(max_peel))
    gate_alpha = min(float(peel_alpha), 0.05 / max(1, n_orbits))

    g2_init = max(0.0, pal_scale * _g2_masked(obs, m0_cur.expected, None))
    g2_prev = g2_init
    blank_mask = np.ones(obs.shape, dtype=bool)
    g2_res_trace: list[float] = []
    peel_g2_trace: list[float] = []
    n_aliased_peels = 0

    for _ in range(k_max):
        if fisher_cur.effective_df <= df_init // 2 or fisher_cur.effective_df <= 0:
            break
        m0_2d = np.asarray(m0_cur.expected, dtype=np.float64).reshape(n_words, k_levels)
        obs_2d = obs.reshape(n_words, k_levels)
        act_2d = fisher_cur.active_mask.reshape(n_words, k_levels)
        # Screen active orbits by per-cell deviance bound before exact fibre blanking.
        cand_rows: list[int] = []
        dev_scores: list[float] = []
        for row_i, code in enumerate(sel.tolist()):
            if not np.all(act_2d[code]):
                continue
            orb = (code,) if (not is_pal_both or rc_w[code] == code) else (code, int(rc_w[code]))
            dev = 0.0
            for x in orb:
                for lv in range(k_levels):
                    o_v = float(obs_2d[x, lv])
                    e_v = float(m0_2d[x, lv])
                    if o_v > 0.0 and e_v > 0.0:
                        dev += 2.0 * (o_v * math.log(o_v / e_v) - (o_v - e_v))
                    elif e_v > 0.0:
                        dev += 2.0 * e_v
            dev *= pal_scale
            cand_rows.append(row_i)
            dev_scores.append(dev)
        if not cand_rows:
            break
        top_idx = np.argsort(dev_scores)[::-1][: min(len(cand_rows), 24)]
        best_p = 1.0
        best_row = -1
        best_g2 = 0.0
        best_m1: IPFResult | None = None
        best_mask: np.ndarray | None = None
        for idx_pos in top_idx:
            row_i = cand_rows[int(idx_pos)]
            code = int(sel[row_i])
            orb = (code,) if (not is_pal_both or rc_w[code] == code) else (code, int(rc_w[code]))
            m_try = blank_mask.copy()
            m_try_2d = m_try.reshape(n_words, k_levels)
            for x in orb:
                m_try_2d[x, :] = False
            m1_res = ipf_mod.ipf(
                obs, mask=m_try, init=m0_cur.expected, tol=tol, max_iter=max_iter, use_cpp=use_cpp, compute_diagnostics=True
            )
            g2_after = max(0.0, pal_scale * _g2_masked(obs, m1_res.expected, m_try))
            dg2 = max(0.0, g2_prev - g2_after)
            # Compute df drop for this orbit
            f_try = stats_mod.build_null_space_fisher(
                m1_res.expected,
                active_mask=m_try,
                is_palindromic_both_strand=is_pal_both,
                rc_word_perm=rc_w,
                zero_tol=zero_tol_0,
            )
            df_step = max(1, fisher_cur.effective_df - f_try.effective_df)
            p_val = float(sp_stats.chi2.sf(dg2 / cal_f, df=df_step))
            if p_val < best_p or (p_val == best_p and dg2 > best_g2):
                best_p = p_val
                best_row = row_i
                best_g2 = dg2
                best_m1 = m1_res
                best_mask = m_try
        if best_row < 0 or best_p >= gate_alpha or best_m1 is None or best_mask is None:
            break

        # Detect Fisher-collinear 1-df alias equivalence class on binary contrast.
        if k_levels == 2 and fisher_cur.effective_df > 0:
            sel_cell_1 = sel * 2 + 1
            rc_cell_perm = (
                (rc_w[:, None] * k_levels + np.arange(k_levels, dtype=np.intp)[None, :]).ravel()
                if is_pal_both
                else None
            )
            alias_map = stats_mod._find_collinear_alias_groups(
                fisher_cur,
                sel_cell_1,
                cos_tol=1e-6,
                rc_cell_perm=rc_cell_perm,
            )
            if best_row in alias_map and len(alias_map[best_row]) >= 2:
                n_aliased_peels += 1

        blank_mask = best_mask
        m0_cur = best_m1
        fisher_cur = stats_mod.build_null_space_fisher(
            m0_cur.expected,
            active_mask=blank_mask,
            is_palindromic_both_strand=is_pal_both,
            rc_word_perm=rc_w,
            zero_tol=zero_tol_0,
        )
        g2_after_f = max(0.0, pal_scale * _g2_masked(obs, m0_cur.expected, blank_mask))
        peel_g2_trace.append(max(0.0, g2_prev - g2_after_f))
        g2_res_trace.append(g2_after_f)
        g2_prev = g2_after_f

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
    gc_window_bp: int = 5_000,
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
            else compute_gc_and_var_strata(corpus, n_gc_bins=int(gc_strata_n), n_var_bins=1, window_bp=min(50, max(4, gc_window_bp)))
        )
        gc_subs = [_subset_by_idx(corpus, np.flatnonzero(strata_ids == sv)) for sv in np.unique(strata_ids)]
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


def check_behrens_fisher_dispersion(
    corpus: Corpus,
    mask: Mask,
    *,
    max_blocks: int = 64,
) -> dict[str, float | bool]:
    """Compare per-class block-jackknife median design effects (DC-F7 Behrens-Fisher check)."""
    labels = _validate_nonneg_int_labels(corpus.labels)
    uniq = np.unique(labels)
    if not np.array_equal(uniq, np.array([0, 1], dtype=uniq.dtype)):
        raise ValueError("check_behrens_fisher_dispersion requires binary labels in {0, 1}")

    def _class_deff(idx: np.ndarray) -> float:
        parts = [corpus.concat_bases[int(corpus.offsets[i]):int(corpus.offsets[i + 1])] for i in idx.tolist()]
        offs = np.zeros(len(parts) + 1, dtype=np.int64)
        if parts:
            offs[1:] = np.cumsum([int(p.size) for p in parts], dtype=np.int64)
        concat = np.concatenate(parts) if parts else np.empty(0, dtype=np.uint8)
        sub_c = Corpus(
            concat_bases=concat,
            offsets=offs,
            seq_ids=tuple(corpus.seq_ids[i] for i in idx.tolist()),
            strand_mode=corpus.strand_mode,
        )
        tbl = counting.count_mask(sub_c, mask)
        blk = counting.count_mask_blocks(sub_c, mask, block_unit="sequence", max_blocks=max(2, int(max_blocks)))
        if blk.n_blocks < 2:
            return 1.0
        m0 = ipf_mod.ipf(tbl.counts)
        is_pb = bool(mask.is_palindromic and corpus.strand_mode == "both")
        rc_w = build_rc_word_perm(mask.order).astype(np.intp)
        fisher = stats_mod.build_null_space_fisher(m0.expected, is_palindromic_both_strand=is_pb, rc_word_perm=rc_w)
        if fisher.effective_df <= 0:
            return 1.0
        # Inline lightweight block variance estimate without importing calibration (keeps DAG acyclic!)
        n_cells = ALPHABET_SIZE ** mask.order
        bw = np.asarray(blk.block_windows, dtype=np.float64)
        bw_sum = float(bw.sum())
        if bw_sum <= 0.0:
            return 1.0
        w = bw / bw_sum
        denom = 1.0 - float(np.sum(w * w))
        if denom <= 0.0:
            return 1.0
        c_w = 1.0 / denom
        bc_2d = blk.block_counts.reshape(blk.n_blocks, n_cells).astype(np.float64)
        exp_f = np.asarray(m0.expected, dtype=np.float64).ravel()
        res_b = bc_2d[:, fisher.active_mask] - np.outer(w, exp_f[fisher.active_mask])
        inv_exp_act = 1.0 / np.maximum(exp_f[fisher.active_mask], 1e-300)
        u_tilde = fisher.eff_basis.T @ (res_b.T * inv_exp_act[:, None])
        v_mat = la.cho_solve((fisher.chol_inv_fisher, True), u_tilde, check_finite=False)
        r_mat = fisher.eff_basis @ v_mat
        v_emp = c_w * np.einsum("ij,ij->i", r_mat, r_mat)
        v_nom = fisher.diag_var[fisher.active_mask]
        pos = v_nom > 0.0
        if not np.any(pos):
            return 1.0
        return float(np.median(v_emp[pos] / v_nom[pos]))

    deff_bg = _class_deff(np.flatnonzero(labels == 0))
    deff_fg = _class_deff(np.flatnonzero(labels == 1))
    ratio = deff_fg / max(deff_bg, 1e-12)
    return {
        "deff_fg": float(deff_fg),
        "deff_bg": float(deff_bg),
        "ratio": float(ratio),
        "flag": bool(ratio > 2.0 or ratio < 0.5),
    }


__all__ = [
    "build_contrast_table",
    "check_behrens_fisher_dispersion",
    "compute_gc_and_var_strata",
    "count_seq_presence_by_label",
    "e4_gap_stratified_contrast_c1",
    "peel_contrast_mask_curve",
    "permutation_max_t_c1",
    "test_contrast_c1_exact_fibre",
    "test_contrast_c1_mask",
    "test_contrast_c2_prior",
    "wilson_hilferty_g2_z",
]
