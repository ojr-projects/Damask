#!/usr/bin/env python3
"""S1: Baseline null calibration for Damask (Proposal §8, Phase 3 audit remediation).

Evaluates:
  1A. i.i.d. nulls across r=2..5 (strand_mode="single" and "both", n_reps=100 each -> 200 pooled)
      with per-order QQ quantiles, tail counts (p < 1e-3, 1e-4), lambda_gc, T1 calibration,
      and empirical Holm FWER with Clopper-Pearson 95% CIs.
  1B. Markov orders m=1..5 nulls (strand_mode="single" and exact strand-symmetric "both",
      n_reps=25 each -> 250 pooled) comparing:
        - oracle generating prior (exact Markov-m marginal of the true generating chain; P3-W1)
        - deployable estimated-order E3 prior (order-m chain fitted from corpus (m+1)-mers; P3-W1)
        - native E3 on valid null orders (r >= m+1 gapped / r >= m+2 contiguous), plus explicit
          Markov-5 at r=5 order-cap excess documentation
        - t_{df_t} block-jackknife global Holm FWER vs oracle-fail Normal-BJ reference (P3-C1)
      Plus a dedicated high-replicate F8 arm (n_reps=200 per m in {1, 2}) for both-strand
      Markov r=2,3 under the oracle generating prior.
  1C. Exact Haberman leverage (1 - h_a) vs closed-form product prod_j(1 - p_{a_j}) and uniform
      naive (3/4)^r on:
        - skewed i.i.d. base-composition nulls (GC=30% and GC=70%, r=2..5, n_reps=100 each)
        - non-i.i.d. Markov-1 CpG-depleted leverage arm (r=3,4, n_reps=200) (P3-W2)
        - blanked / boundary-zero structural-zero table arm (P3-W2)
  1D. Palindromic double-strand T1 (d_+(r) vs naive 3^r, gating variance ratio AND rej_rate_05;
      F7 even/odd asymmetry documented honestly), T2b, and T2a calibration across r=2..5.
  1E. Sparse-N regime (N in {3k, 5k}, r=2..5, uniform & GC=19%, n_reps=60 each -> 240 pooled)
      comparing raw E2 (min_expected_cell=0.0, oracle-fail) vs sparse-guarded E2
      (min_expected_cell=5.0, sparse_policy="mask_nan") (P3-C3).

All metrics are computed verbatim from simulation outputs (zero hard-coded results).
"""

from __future__ import annotations

import json
import math
import os
import time
import warnings
from pathlib import Path
from typing import Any

import numpy as np
from scipy import special
from scipy import stats as sp_stats

from damask import calibration, counting, ipf, masks, multiplicity, pipeline, priors, stats, synth
from damask.types import ALPHABET_SIZE, Mask, MaskCountTable, ScanConfig, StrandMode

SEED_BASE = 20261221
OUT_PATH = Path(__file__).resolve().parent / "results" / "s01_null_calibration.json"
CHI2_MEDIAN_1DF = float(sp_stats.chi2.ppf(0.5, 1))
INV_SQRT2 = 1.0 / math.sqrt(2.0)

# Pre-registered FWER calibration gate thresholds (alpha = 0.05 nominal)
FWER_GATE_MAX_RATE = 0.08
FWER_GATE_MAX_CP_LO = 0.05


# ---------------------------------------------------------------------------
# Statistical summary helpers
# ---------------------------------------------------------------------------
def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> dict[str, Any]:
    """Exact two-sided Clopper-Pearson (1 - alpha) binomial confidence interval."""
    k_i = int(k)
    n_i = int(n)
    if n_i <= 0:
        return {"k": k_i, "n": n_i, "rate": None, "cp_lo_95": None, "cp_hi_95": None}
    lo = 0.0 if k_i <= 0 else float(sp_stats.beta.ppf(alpha / 2.0, k_i, n_i - k_i + 1))
    hi = 1.0 if k_i >= n_i else float(sp_stats.beta.ppf(1.0 - alpha / 2.0, k_i + 1, n_i - k_i))
    return {
        "k": k_i,
        "n": n_i,
        "rate": float(k_i / n_i),
        "cp_lo_95": lo,
        "cp_hi_95": hi,
    }


def _fwer_gate_ok(ci: dict[str, Any]) -> bool:
    """Honest pre-registered FWER gate: point <= 0.08 and 95% CP lower bound <= 0.05."""
    rate = ci.get("rate")
    cp_lo = ci.get("cp_lo_95")
    if rate is None or cp_lo is None:
        return False
    return bool(rate <= FWER_GATE_MAX_RATE and cp_lo <= FWER_GATE_MAX_CP_LO)


def tail_diagnostics(p_values: np.ndarray) -> dict[str, Any]:
    """Pooled extreme-tail diagnostics (observed vs expected counts at p < 1e-3, 1e-4; F9)."""
    p = np.asarray(p_values, dtype=np.float64)
    p = p[np.isfinite(p)]
    n = int(p.size)
    if n == 0:
        return {
            "n_finite": 0,
            "lt_1e3_obs": 0,
            "lt_1e3_exp": 0.0,
            "lt_1e3_ratio": None,
            "lt_1e4_obs": 0,
            "lt_1e4_exp": 0.0,
            "lt_1e4_ratio": None,
        }
    obs_1e3 = int(np.sum(p < 1e-3))
    obs_1e4 = int(np.sum(p < 1e-4))
    exp_1e3 = float(n * 1e-3)
    exp_1e4 = float(n * 1e-4)
    return {
        "n_finite": n,
        "lt_1e3_obs": obs_1e3,
        "lt_1e3_exp": exp_1e3,
        "lt_1e3_ratio": float(obs_1e3 / exp_1e3),
        "lt_1e4_obs": obs_1e4,
        "lt_1e4_exp": exp_1e4,
        "lt_1e4_ratio": float(obs_1e4 / exp_1e4),
    }


def qq_summary(p_values: np.ndarray, z_scores: np.ndarray | None = None) -> dict[str, Any]:
    """Compute QQ quantiles, tail rates, extreme tail counts, and genomic-control lambda_gc."""
    p = np.asarray(p_values, dtype=np.float64)
    p = p[np.isfinite(p)]
    if p.size == 0:
        return {"n": 0}
    q01, q05, q10, q50, q90 = (float(x) for x in np.quantile(p, [0.01, 0.05, 0.10, 0.50, 0.90]))
    if z_scores is not None:
        z = np.asarray(z_scores, dtype=np.float64)
        z = z[np.isfinite(z)]
        lam = float(np.median(z * z) / CHI2_MEDIAN_1DF) if z.size > 0 else float("nan")
    else:
        p_clip = np.clip(p, 1e-300, 1.0)
        chi2_vals = sp_stats.chi2.isf(p_clip, 1)
        lam = float(np.median(chi2_vals) / CHI2_MEDIAN_1DF)
    return {
        "n": int(p.size),
        "p01": q01,
        "p05": q05,
        "p10": q10,
        "p50": q50,
        "p90": q90,
        "frac_lt_01": float(np.mean(p < 0.01)),
        "frac_lt_05": float(np.mean(p < 0.05)),
        "lambda_gc": lam,
        "tail_counts": tail_diagnostics(p),
    }


def make_markov_chain(
    order: int,
    *,
    dirichlet_alpha: float = 2.0,
    strand_symmetric: bool = False,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Build stationary Markov-order chain (pi_m, T_m), optionally exact strand-symmetric."""
    _, pi0, t0 = synth.generate_markov(
        1, order + 2, order=order, dirichlet_alpha=dirichlet_alpha, seed=seed, strand_mode="single"
    )
    if not strand_symmetric:
        return pi0, t0

    j0 = pi0[..., None] * t0
    rc_perm = masks.build_rc_word_perm(order + 1).astype(np.intp)
    j_flat = j0.ravel()
    j_sym = (0.5 * (j_flat + j_flat[rc_perm])).reshape(j0.shape)
    pi_sym = j_sym.sum(axis=-1)
    t_sym = j_sym / pi_sym[..., None]

    flow_err = float(np.max(np.abs(j_sym.sum(axis=0) - j_sym.sum(axis=-1))))
    rc_err = float(np.max(np.abs(j_sym.ravel() - j_sym.ravel()[rc_perm])))
    assert flow_err < 1e-13, f"de Bruijn flow error {flow_err}"
    assert rc_err < 1e-13, f"strand symmetry error {rc_err}"
    return pi_sym, t_sym


def make_cpg_depleted_markov1(p_cg: float = 0.05) -> tuple[np.ndarray, np.ndarray]:
    """Doubly stochastic CpG-depleted Markov-1 chain (uniform stationary, strand-symmetric)."""
    p_other = (1.0 - p_cg) / 3.0
    t_mat = np.full((4, 4), 0.25, dtype=np.float64)
    # Base order: A=0, C=1, G=2, T=3. Match CG and keep row/col sums = 1.
    t_mat[1, :] = p_other
    t_mat[1, 2] = p_cg
    # Compensate col 2 (G) and others via rows 0, 2, 3 symmetrically (and RC pair C->G is C->G).
    delta = (0.25 - p_cg) / 3.0
    for r in (0, 2, 3):
        t_mat[r, :] = 0.25 - delta / 3.0
        t_mat[r, 2] = 0.25 + delta
    # Exact check: strand-symmetric? Symmetrize joint just in case.
    pi_s = synth._compute_stationary_markov(t_mat)
    j = pi_s[..., None] * t_mat
    rc_perm = masks.build_rc_word_perm(2).astype(np.intp)
    j_sym = (0.5 * (j.ravel() + j.ravel()[rc_perm])).reshape(4, 4)
    pi_sym = j_sym.sum(axis=-1)
    t_sym = j_sym / pi_sym[..., None]
    return pi_sym, t_sym


def _forward_markov_marginal_from_chain(
    mask: Mask,
    pi_m: np.ndarray,
    t_m: np.ndarray,
) -> np.ndarray:
    """Exact single-strand marginal q_S of an order-m Markov chain (pi_m, T_m) on mask S."""
    m = t_m.ndim - 1
    s_last = mask.positions[-1]
    pos_set = set(mask.positions)

    if s_last < m:
        drop_axes = tuple(ax for ax in range(m) if ax not in pos_set)
        q_s = pi_m.sum(axis=drop_axes) if drop_axes else pi_m.copy()
    else:
        tensor = pi_m.copy()
        axes_pos = list(range(m))
        alphabet = ALPHABET_SIZE
        w_size = alphabet ** (m - 1)
        t_mat_grouped = np.transpose(t_m.reshape(alphabet, w_size, alphabet), (1, 0, 2))

        for t in range(m - 1, s_last):
            drop_pos = t - m + 1
            next_pos = t + 1
            k_prefix = len(axes_pos) - m
            if drop_pos in pos_set:
                tensor = tensor[..., None] * t_m
                axes_pos.append(next_pos)
            else:
                prefix_shape = tensor.shape[:k_prefix]
                p_size = int(np.prod(prefix_shape)) if k_prefix > 0 else 1
                a_grouped = np.transpose(
                    tensor.reshape(p_size, alphabet, w_size), (2, 0, 1)
                )
                contracted = np.matmul(a_grouped, t_mat_grouped)
                tensor = np.transpose(contracted, (1, 0, 2)).reshape(
                    prefix_shape + (alphabet,) * m
                )
                axes_pos.pop(k_prefix)
                axes_pos.append(next_pos)

        drop_axes = tuple(idx for idx, pos in enumerate(axes_pos) if pos not in pos_set)
        q_s = tensor.sum(axis=drop_axes) if drop_axes else tensor

    q_s = np.ascontiguousarray(q_s, dtype=np.float64)
    q_s /= float(q_s.sum())
    return q_s


def exact_markov_marginal_for_mask(
    mask: Mask,
    pi_m: np.ndarray,
    t_m: np.ndarray,
    *,
    strand_mode: StrandMode = "single",
) -> np.ndarray:
    """Exact marginal distribution q_S of an arbitrary order-m Markov chain on mask S."""
    q_fwd = _forward_markov_marginal_from_chain(mask, pi_m, t_m)
    if strand_mode == "single":
        return q_fwd
    q_mir_fwd = _forward_markov_marginal_from_chain(mask.mirror(), pi_m, t_m)
    rc_perm = masks.build_rc_word_perm(mask.order).astype(np.intp)
    q_mix = 0.5 * (q_fwd.ravel() + q_mir_fwd.ravel()[rc_perm])
    q_mix /= float(q_mix.sum())
    return np.ascontiguousarray(q_mix.reshape(q_fwd.shape), dtype=np.float64)


def product_leverage_1_minus_h(expected: np.ndarray) -> np.ndarray:
    """Closed-form i.i.d. product leverage prod_j (1 - p_{a_j}) from empirical marginals."""
    exp = np.asarray(expected, dtype=np.float64)
    r = exp.ndim
    total = float(exp.sum())
    if total <= 0.0:
        return np.zeros(exp.size, dtype=np.float64)
    marginals = []
    for ax in range(r):
        drop = tuple(i for i in range(r) if i != ax)
        p_j = exp.sum(axis=drop) / total
        marginals.append(1.0 - p_j)
    lev = marginals[0]
    for j in range(1, r):
        lev = np.multiply.outer(lev, marginals[j])
    return np.ascontiguousarray(lev.ravel(), dtype=np.float64)


# ---------------------------------------------------------------------------
# Section 1A: i.i.d. baseline calibration (single & both strands, r=2..5)
# ---------------------------------------------------------------------------
def run_section_1a_iid() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 100  # 100 single + 100 both = 200 pooled reps
    seq_len = 200_000
    max_span = 5
    orders = (2, 3, 4, 5)
    resolved_masks = tuple(masks.enumerate_masks(max_span, orders))
    out: dict[str, Any] = {
        "params": {
            "n_reps_per_strand": n_reps,
            "n_reps_pooled": 2 * n_reps,
            "seq_len": seq_len,
            "max_span": max_span,
            "n_masks": len(resolved_masks),
            "orders": list(orders),
            "explainer": "E2",
            "alpha": 0.05,
        },
        "by_strand_mode": {},
    }

    pooled_glob_rej = 0
    pooled_p_all: list[np.ndarray] = []

    for s_idx, smode in enumerate(("single", "both")):
        p_by_r: dict[int, list[np.ndarray]] = {r: [] for r in orders}
        z_by_r: dict[int, list[np.ndarray]] = {r: [] for r in orders}
        t1_p_by_r: dict[int, list[float]] = {r: [] for r in orders}
        t1_ratio_by_r: dict[int, list[float]] = {r: [] for r in orders}
        global_holm_rej = 0
        order_holm_rej = {r: 0 for r in orders}
        n_pal_masks = sum(1 for m in resolved_masks if m.is_palindromic)
        n_words_total = 0

        for rep in range(n_reps):
            seed = SEED_BASE + 1000 * s_idx + rep
            corpus = synth.generate_iid(1, seq_len, seed=seed, strand_mode=smode)
            tbls = counting.count_masks(corpus, resolved_masks)
            rep_p_list: list[np.ndarray] = []
            rep_p_by_r: dict[int, list[np.ndarray]] = {r: [] for r in orders}

            for m, tbl in zip(resolved_masks, tbls):
                r = m.order
                ipf_res = ipf.ipf(
                    tbl.counts, prior=None, return_log_potentials=False, compute_diagnostics=False
                )
                is_pal_both = bool(m.is_palindromic and smode == "both")
                zero_tol = (
                    1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r)
                    if ipf_res.has_boundary_zeros
                    else 0.0
                )
                fisher = stats.build_null_space_fisher(
                    ipf_res.expected,
                    is_palindromic_both_strand=is_pal_both,
                    zero_tol=zero_tol,
                )
                t1_res = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)
                w_tbl = stats.score_words_t2b(tbl, ipf_res, fisher)

                p_by_r[r].append(w_tbl.p_value)
                z_by_r[r].append(w_tbl.z_score)
                rep_p_list.append(w_tbl.p_value)
                rep_p_by_r[r].append(w_tbl.p_value)
                t1_p_by_r[r].append(float(t1_res.p_value))
                if t1_res.df > 0:
                    t1_ratio_by_r[r].append(float(t1_res.g2 / t1_res.df))

            rep_p_cat = np.concatenate(rep_p_list)
            if rep == 0:
                n_words_total = int(rep_p_cat.size)
            pooled_p_all.append(rep_p_cat)
            _, rej_g, _ = multiplicity.holm_adjust(rep_p_cat, alpha=0.05)
            if bool(np.any(rej_g)):
                global_holm_rej += 1
                pooled_glob_rej += 1

            for r in orders:
                _, rej_r, _ = multiplicity.holm_adjust(np.concatenate(rep_p_by_r[r]), alpha=0.05)
                if bool(np.any(rej_r)):
                    order_holm_rej[r] += 1

        per_order: dict[str, Any] = {}
        for r in orders:
            p_all = np.concatenate(p_by_r[r])
            z_all = np.concatenate(z_by_r[r])
            t1_p = np.array(t1_p_by_r[r], dtype=np.float64)
            per_order[str(r)] = {
                "word_qq": qq_summary(p_all, z_all),
                "empirical_fwer_order_holm": float(order_holm_rej[r] / n_reps),
                "order_holm_ci": clopper_pearson_ci(order_holm_rej[r], n_reps),
                "t1_mean_g2_over_df": float(np.mean(t1_ratio_by_r[r])),
                "t1_qq": qq_summary(t1_p),
            }

        out["by_strand_mode"][smode] = {
            "n_masks": len(resolved_masks),
            "n_palindromic_masks": n_pal_masks,
            "n_words_per_rep": n_words_total,
            "empirical_fwer_global_holm": float(global_holm_rej / n_reps),
            "global_holm_ci": clopper_pearson_ci(global_holm_rej, n_reps),
            "n_reps_with_false_rejection": int(global_holm_rej),
            "per_order": per_order,
        }

    out["pooled_global_holm_ci"] = clopper_pearson_ci(pooled_glob_rej, 2 * n_reps)
    out["pooled_tail_counts"] = tail_diagnostics(np.concatenate(pooled_p_all))
    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 1B: Markov orders m=1..5 nulls (oracle vs deployable E3, t_{df_t} BJ vs Normal BJ, F8)
# ---------------------------------------------------------------------------
def run_section_1b_markov() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 25  # 2 strands x 5 orders x 25 = 250 pooled reps
    n_seqs = 40
    seq_len = 5_000
    dirichlet_alpha = 2.0
    rep_masks_by_r: dict[int, tuple[Mask, ...]] = {
        2: (Mask((0, 1)), Mask((0, 2))),
        3: (Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 2, 4))),
        4: (Mask((0, 1, 2, 3)), Mask((0, 1, 2, 4)), Mask((0, 1, 3, 4))),
        5: (Mask((0, 1, 2, 3, 4)), Mask((0, 1, 2, 3, 5))),
    }
    all_rep_masks: tuple[Mask, ...] = tuple(
        m for r in (2, 3, 4, 5) for m in rep_masks_by_r[r]
    )

    out: dict[str, Any] = {
        "params": {
            "n_reps_per_cell": n_reps,
            "n_reps_pooled": 2 * 5 * n_reps,
            "n_seqs": n_seqs,
            "seq_len": seq_len,
            "total_bases": n_seqs * seq_len,
            "markov_orders": [1, 2, 3, 4, 5],
            "dirichlet_alpha": dirichlet_alpha,
            "masks": [list(m.positions) for m in all_rep_masks],
            "alpha": 0.05,
        },
        "by_strand_mode": {},
    }

    pooled_oracle_nom_rej = 0
    pooled_oracle_bj_t_rej = 0
    pooled_oracle_bj_t_min5_rej = 0
    pooled_oracle_bj_norm_rej = 0
    pooled_est_e3_rej = 0
    pooled_native_e3_valid_rej = 0
    pooled_native_e3_valid_n = 0
    pooled_oracle_nom_p: list[np.ndarray] = []
    pooled_oracle_bj_t_p: list[np.ndarray] = []
    pooled_oracle_bj_norm_p: list[np.ndarray] = []
    pooled_est_e3_p: list[np.ndarray] = []
    bj_df_t_values: list[float] = []
    bj_raw_nonident_finite_count = 0

    for s_idx, smode in enumerate(("single", "both")):
        strand_sym = smode == "both"
        by_m: dict[str, Any] = {}

        for m_ord in (1, 2, 3, 4, 5):
            pi_m, t_m = make_markov_chain(
                m_ord,
                dirichlet_alpha=dirichlet_alpha,
                strand_symmetric=strand_sym,
                seed=SEED_BASE + 50_000 + 100 * s_idx + m_ord,
            )

            q_exact_by_mask = {
                m: exact_markov_marginal_for_mask(m, pi_m, t_m, strand_mode=smode)
                for m in all_rep_masks
            }

            p_oracle: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            z_oracle: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            p_bj_t: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            p_bj_norm: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            z_bj: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            p_est_e3: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            z_est_e3: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            t1_ratio_oracle: dict[int, list[float]] = {r: [] for r in (2, 3, 4, 5)}

            fwer_oracle_global = 0
            fwer_bj_t_global = 0
            fwer_bj_norm_global = 0
            fwer_est_e3_global = 0
            fwer_oracle_by_r = {r: 0 for r in (2, 3, 4, 5)}

            valid_e3_masks = tuple(
                m
                for m in all_rep_masks
                if (m.gaps > 0 and m.order >= m_ord + 1)
                or (m.gaps == 0 and m.order >= m_ord + 2)
            )
            p_e3_valid: dict[int, list[np.ndarray]] = {}
            z_e3_valid: dict[int, list[np.ndarray]] = {}
            fwer_e3_valid = 0
            e3_valid_sparse_masked = 0

            e3_m5_excess_rej = 0
            e3_m5_excess_p: list[np.ndarray] = []
            e3_m5_excess_z: list[np.ndarray] = []

            for rep in range(n_reps):
                rep_seed = SEED_BASE + 60_000 + 1000 * s_idx + 100 * m_ord + rep
                corpus, _, _ = synth.generate_markov(
                    n_seqs, seq_len, order=m_ord, transition_probs=t_m, seed=rep_seed, strand_mode=smode
                )

                # Deployable estimated-order E3 chain fitted from corpus single-strand (m+1)-mers
                single_corpus = corpus if smode == "single" else synth.Corpus(
                    concat_bases=corpus.concat_bases,
                    offsets=corpus.offsets,
                    seq_ids=corpus.seq_ids,
                    strand_mode="single",
                )
                kmer_cnt = counting.count_contiguous_kmers(single_corpus, m_ord + 1)
                pi_est, t_est = priors.fit_markov_chain(kmer_cnt, pseudocount=0.5, use_stationary=True)

                tbls = counting.count_masks(corpus, all_rep_masks)
                rep_p_oracle: list[np.ndarray] = []
                rep_p_bj_t: list[np.ndarray] = []
                rep_p_bj_t_min5: list[np.ndarray] = []
                rep_p_bj_norm: list[np.ndarray] = []
                rep_p_est_e3: list[np.ndarray] = []
                rep_p_by_r: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}

                for m, tbl in zip(all_rep_masks, tbls):
                    r = m.order
                    is_pal_both = bool(m.is_palindromic and smode == "both")

                    # 1. Oracle generating prior (exact marginal of true chain)
                    q_m = q_exact_by_mask[m]
                    ipf_res = ipf.ipf(
                        tbl.counts, prior=q_m, return_log_potentials=False, compute_diagnostics=False
                    )
                    zero_tol = (
                        1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r)
                        if ipf_res.has_boundary_zeros
                        else 0.0
                    )
                    fisher = stats.build_null_space_fisher(
                        ipf_res.expected,
                        is_palindromic_both_strand=is_pal_both,
                        zero_tol=zero_tol,
                    )
                    t1_res = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)
                    w_tbl = stats.score_words_t2b(tbl, ipf_res, fisher)

                    # Block jackknife: library t_{df_t} reference (P3-C1 fix) vs oracle-fail Normal reference
                    btbl = counting.count_mask_blocks(corpus, m, block_unit="sequence", max_blocks=n_seqs)
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", UserWarning)
                        bvar = calibration.block_jackknife_variance(tbl, btbl, ipf_res, fisher)
                    if bvar.df_t is not None:
                        bj_df_t_values.append(float(bvar.df_t))
                    codes = w_tbl.word_code.astype(np.intp)
                    z_cal = bvar.z_calibrated[codes].copy()
                    p_cal_t = bvar.p_calibrated[codes].copy()
                    # Match pipeline.py: exclude non-identifiable rows (where score_words_t2b emitted NaN).
                    nonident = ~np.isfinite(w_tbl.p_value)
                    bj_raw_nonident_finite_count += int(np.sum(nonident & np.isfinite(p_cal_t)))
                    z_cal[nonident] = np.nan
                    p_cal_t[nonident] = np.nan
                    p_cal_norm = np.full_like(p_cal_t, np.nan)
                    fin_z = np.isfinite(z_cal)
                    p_cal_norm[fin_z] = special.erfc(np.abs(z_cal[fin_z]) * INV_SQRT2)

                    p_oracle[r].append(w_tbl.p_value)
                    z_oracle[r].append(w_tbl.z_score)
                    p_bj_t[r].append(p_cal_t)
                    p_bj_norm[r].append(p_cal_norm)
                    z_bj[r].append(z_cal)
                    rep_p_oracle.append(w_tbl.p_value)
                    rep_p_bj_t.append(p_cal_t)
                    p_cal_t_min5 = p_cal_t.copy()
                    p_cal_t_min5[w_tbl.exp < 5.0] = np.nan
                    rep_p_bj_t_min5.append(p_cal_t_min5)
                    rep_p_bj_norm.append(p_cal_norm)
                    rep_p_by_r[r].append(w_tbl.p_value)
                    if t1_res.df > 0:
                        t1_ratio_oracle[r].append(float(t1_res.g2 / t1_res.df))

                    # 2. Deployable estimated-order E3 prior (order-m chain fitted from data)
                    q_est = exact_markov_marginal_for_mask(m, pi_est, t_est, strand_mode=smode)
                    ipf_est = ipf.ipf(
                        tbl.counts, prior=q_est, return_log_potentials=False, compute_diagnostics=False
                    )
                    zero_tol_est = (
                        1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r)
                        if ipf_est.has_boundary_zeros
                        else 0.0
                    )
                    fisher_est = stats.build_null_space_fisher(
                        ipf_est.expected,
                        is_palindromic_both_strand=is_pal_both,
                        zero_tol=zero_tol_est,
                    )
                    w_est = stats.score_words_t2b(tbl, ipf_est, fisher_est)
                    p_est_e3[r].append(w_est.p_value)
                    z_est_e3[r].append(w_est.z_score)
                    rep_p_est_e3.append(w_est.p_value)

                cat_oracle = np.concatenate(rep_p_oracle)
                cat_bj_t = np.concatenate(rep_p_bj_t)
                cat_bj_norm = np.concatenate(rep_p_bj_norm)
                cat_est = np.concatenate(rep_p_est_e3)
                pooled_oracle_nom_p.append(cat_oracle)
                pooled_oracle_bj_t_p.append(cat_bj_t)
                pooled_oracle_bj_norm_p.append(cat_bj_norm)
                pooled_est_e3_p.append(cat_est)

                _, rej_glob, _ = multiplicity.holm_adjust(cat_oracle, alpha=0.05)
                if bool(np.any(rej_glob)):
                    fwer_oracle_global += 1
                    pooled_oracle_nom_rej += 1

                _, rej_bj_t, _ = multiplicity.holm_adjust(cat_bj_t, alpha=0.05)
                if bool(np.any(rej_bj_t)):
                    fwer_bj_t_global += 1
                    pooled_oracle_bj_t_rej += 1

                _, rej_bj_t5, _ = multiplicity.holm_adjust(np.concatenate(rep_p_bj_t_min5), alpha=0.05)
                if bool(np.any(rej_bj_t5)):
                    pooled_oracle_bj_t_min5_rej += 1

                _, rej_bj_norm, _ = multiplicity.holm_adjust(cat_bj_norm, alpha=0.05)
                if bool(np.any(rej_bj_norm)):
                    fwer_bj_norm_global += 1
                    pooled_oracle_bj_norm_rej += 1

                _, rej_est, _ = multiplicity.holm_adjust(cat_est, alpha=0.05)
                if bool(np.any(rej_est)):
                    fwer_est_e3_global += 1
                    pooled_est_e3_rej += 1

                for r in (2, 3, 4, 5):
                    _, rej_r, _ = multiplicity.holm_adjust(np.concatenate(rep_p_by_r[r]), alpha=0.05)
                    if bool(np.any(rej_r)):
                        fwer_oracle_by_r[r] += 1

                if valid_e3_masks:
                    cfg_e3 = ScanConfig(
                        max_span=6,
                        orders=tuple(sorted({m.order for m in valid_e3_masks})),
                        explainer="E3",
                        strand_mode=smode,
                        t2a_screen_z=2.5,
                        min_expected_cell=5.0,
                        sparse_policy="mask_nan",
                    )
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", UserWarning)
                        res_e3 = pipeline.run_background_scan(
                            corpus, cfg_e3, masks=valid_e3_masks, multiplicity_mode="holm", alpha=0.05, max_peel=2
                        )
                    e3_valid_sparse_masked += int(np.sum(res_e3.words.test_kind == "sparse_untested"))
                    if bool(np.any(res_e3.rejected)):
                        fwer_e3_valid += 1
                        pooled_native_e3_valid_rej += 1
                    pooled_native_e3_valid_n += 1
                    for r in sorted({m.order for m in valid_e3_masks}):
                        sel = res_e3.words.order == r
                        p_e3_valid.setdefault(r, []).append(res_e3.words.p_value[sel])
                        z_e3_valid.setdefault(r, []).append(res_e3.words.z_score[sel])
                else:
                    m5_gapped = (Mask((0, 1, 2, 3, 5)),)
                    cfg_e3_5 = ScanConfig(
                        max_span=6,
                        orders=(5,),
                        explainer="E3",
                        strand_mode=smode,
                        t2a_screen_z=2.5,
                        min_expected_cell=5.0,
                        sparse_policy="mask_nan",
                    )
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore", UserWarning)
                        res_e3_5 = pipeline.run_background_scan(
                            corpus, cfg_e3_5, masks=m5_gapped, multiplicity_mode="holm", alpha=0.05, max_peel=2
                        )
                    if bool(np.any(res_e3_5.rejected)):
                        e3_m5_excess_rej += 1
                    e3_m5_excess_p.append(res_e3_5.words.p_value)
                    e3_m5_excess_z.append(res_e3_5.words.z_score)

            per_order_out: dict[str, Any] = {}
            for r in (2, 3, 4, 5):
                per_order_out[str(r)] = {
                    "word_qq_oracle_nominal": qq_summary(
                        np.concatenate(p_oracle[r]), np.concatenate(z_oracle[r])
                    ),
                    "word_qq_block_jackknife_t": qq_summary(
                        np.concatenate(p_bj_t[r]), np.concatenate(z_bj[r])
                    ),
                    "word_qq_block_jackknife_normal_oracle_fail": qq_summary(
                        np.concatenate(p_bj_norm[r]), np.concatenate(z_bj[r])
                    ),
                    "word_qq_estimated_order_e3": qq_summary(
                        np.concatenate(p_est_e3[r]), np.concatenate(z_est_e3[r])
                    ),
                    "empirical_fwer_order_holm_oracle": float(fwer_oracle_by_r[r] / n_reps),
                    "t1_mean_g2_over_df": float(np.mean(t1_ratio_oracle[r])),
                }

            entry: dict[str, Any] = {
                "oracle_matched_markov_prior": {
                    "prior_kind": "oracle_generating_chain_marginal",
                    "empirical_fwer_global_holm": float(fwer_oracle_global / n_reps),
                    "global_holm_ci": clopper_pearson_ci(fwer_oracle_global, n_reps),
                    "empirical_fwer_global_holm_block_jackknife_t": float(fwer_bj_t_global / n_reps),
                    "global_holm_block_jackknife_t_ci": clopper_pearson_ci(fwer_bj_t_global, n_reps),
                    "empirical_fwer_global_holm_block_jackknife_normal_oracle_fail": float(
                        fwer_bj_norm_global / n_reps
                    ),
                    "global_holm_block_jackknife_normal_ci": clopper_pearson_ci(
                        fwer_bj_norm_global, n_reps
                    ),
                    "n_reps_with_false_rejection": int(fwer_oracle_global),
                    "per_order": per_order_out,
                },
                "deployable_estimated_order_e3_prior": {
                    "prior_kind": "estimated_order_m_chain_from_corpus",
                    "empirical_fwer_global_holm": float(fwer_est_e3_global / n_reps),
                    "global_holm_ci": clopper_pearson_ci(fwer_est_e3_global, n_reps),
                },
            }

            if valid_e3_masks:
                entry["native_e3_valid_nulls"] = {
                    "valid_masks": [list(m.positions) for m in valid_e3_masks],
                    "empirical_fwer_holm": float(fwer_e3_valid / n_reps),
                    "holm_ci": clopper_pearson_ci(fwer_e3_valid, n_reps),
                    "n_reps_with_false_rejection": int(fwer_e3_valid),
                    "mean_sparse_untested_words_per_rep": float(e3_valid_sparse_masked / n_reps),
                    "per_order": {
                        str(r): qq_summary(np.concatenate(p_e3_valid[r]), np.concatenate(z_e3_valid[r]))
                        for r in sorted(p_e3_valid)
                    },
                }
            else:
                entry["native_e3_order_excess_m5_on_r5"] = {
                    "note": (
                        "Markov-5 exceeds native E3 max order m_E3 = min(r-1, span-2) = 4 at r=5; "
                        "documents expected excess (P3-W1)."
                    ),
                    "mask": [0, 1, 2, 3, 5],
                    "empirical_rejection_rate_holm": float(e3_m5_excess_rej / n_reps),
                    "holm_ci": clopper_pearson_ci(e3_m5_excess_rej, n_reps),
                    "word_qq": qq_summary(np.concatenate(e3_m5_excess_p), np.concatenate(e3_m5_excess_z)),
                }

            by_m[f"markov_{m_ord}"] = entry

        out["by_strand_mode"][smode] = by_m

    # Dedicated high-replicate F8 arm: both-strand Markov m=1,2 on r=2,3 masks (n_reps=200 each)
    f8_reps = 200
    f8_masks = (Mask((0, 1)), Mask((0, 2)), Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 2, 4)))
    f8_out: dict[str, Any] = {"n_reps_per_m": f8_reps, "by_m": {}}
    f8_pooled_rej = 0
    f8_pooled_n = 0
    for m_ord in (1, 2):
        pi_m, t_m = make_markov_chain(
            m_ord,
            dirichlet_alpha=dirichlet_alpha,
            strand_symmetric=True,
            seed=SEED_BASE + 50_000 + 100 * 1 + m_ord,
        )
        q_map = {m: exact_markov_marginal_for_mask(m, pi_m, t_m, strand_mode="both") for m in f8_masks}
        t1_r2: list[float] = []
        t1_r3: list[float] = []
        p_r2: list[np.ndarray] = []
        p_r3: list[np.ndarray] = []
        z_r2: list[np.ndarray] = []
        z_r3: list[np.ndarray] = []
        fwer_m = 0
        for rep in range(f8_reps):
            rep_seed = SEED_BASE + 75_000 + 1000 * m_ord + rep
            corpus, _, _ = synth.generate_markov(
                n_seqs, seq_len, order=m_ord, transition_probs=t_m, seed=rep_seed, strand_mode="both"
            )
            tbls = counting.count_masks(corpus, f8_masks)
            rep_ps: list[np.ndarray] = []
            for m, tbl in zip(f8_masks, tbls):
                ipf_res = ipf.ipf(
                    tbl.counts, prior=q_map[m], return_log_potentials=False, compute_diagnostics=False
                )
                fisher = stats.build_null_space_fisher(
                    ipf_res.expected, is_palindromic_both_strand=bool(m.is_palindromic)
                )
                t1_res = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)
                w_tbl = stats.score_words_t2b(tbl, ipf_res, fisher)
                rep_ps.append(w_tbl.p_value)
                if m.order == 2:
                    t1_r2.append(float(t1_res.g2 / t1_res.df))
                    p_r2.append(w_tbl.p_value)
                    z_r2.append(w_tbl.z_score)
                else:
                    t1_r3.append(float(t1_res.g2 / t1_res.df))
                    p_r3.append(w_tbl.p_value)
                    z_r3.append(w_tbl.z_score)
            _, rej_f8, _ = multiplicity.holm_adjust(np.concatenate(rep_ps), alpha=0.05)
            if bool(np.any(rej_f8)):
                fwer_m += 1
                f8_pooled_rej += 1
            f8_pooled_n += 1
        f8_out["by_m"][f"markov_{m_ord}"] = {
            "fwer_holm_ci": clopper_pearson_ci(fwer_m, f8_reps),
            "r2_t1_mean_g2_over_df": float(np.mean(t1_r2)),
            "r3_t1_mean_g2_over_df": float(np.mean(t1_r3)),
            "r2_word_qq": qq_summary(np.concatenate(p_r2), np.concatenate(z_r2)),
            "r3_word_qq": qq_summary(np.concatenate(p_r3), np.concatenate(z_r3)),
        }
    f8_out["pooled_fwer_ci"] = clopper_pearson_ci(f8_pooled_rej, f8_pooled_n)
    out["f8_both_strand_r2_r3_high_rep"] = f8_out

    n_pooled = 2 * 5 * n_reps
    out["pooled_summary"] = {
        "bj_df_t_min": float(np.min(bj_df_t_values)),
        "bj_df_t_median": float(np.median(bj_df_t_values)),
        "bj_df_t_max": float(np.max(bj_df_t_values)),
        "bj_raw_nonidentifiable_spurious_finite_count": int(bj_raw_nonident_finite_count),
        "oracle_nominal_global_holm_ci": clopper_pearson_ci(pooled_oracle_nom_rej, n_pooled),
        "oracle_block_jackknife_t_global_holm_ci": clopper_pearson_ci(pooled_oracle_bj_t_rej, n_pooled),
        "oracle_block_jackknife_t_min5_global_holm_ci": clopper_pearson_ci(
            pooled_oracle_bj_t_min5_rej, n_pooled
        ),
        "oracle_block_jackknife_normal_oracle_fail_ci": clopper_pearson_ci(
            pooled_oracle_bj_norm_rej, n_pooled
        ),
        "deployable_estimated_order_e3_global_holm_ci": clopper_pearson_ci(
            pooled_est_e3_rej, n_pooled
        ),
        "native_e3_valid_nulls_global_holm_ci": clopper_pearson_ci(
            pooled_native_e3_valid_rej, pooled_native_e3_valid_n
        ),
        "tail_counts_oracle_nominal": tail_diagnostics(np.concatenate(pooled_oracle_nom_p)),
        "tail_counts_block_jackknife_t": tail_diagnostics(np.concatenate(pooled_oracle_bj_t_p)),
        "tail_counts_block_jackknife_normal_oracle_fail": tail_diagnostics(
            np.concatenate(pooled_oracle_bj_norm_p)
        ),
        "tail_counts_estimated_order_e3": tail_diagnostics(np.concatenate(pooled_est_e3_p)),
    }
    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 1C: Exact Haberman leverage vs product prod(1-p_j) & uniform (3/4)^r + non-i.i.d. arm (P3-W2)
# ---------------------------------------------------------------------------
def _count_gc_bases(order: int) -> np.ndarray:
    """Count number of C/G bases in each MSB-first word code 0..4^r-1."""
    n = ALPHABET_SIZE ** order
    codes = np.arange(n, dtype=np.int64)
    gc_cnt = np.zeros(n, dtype=np.int32)
    for j in range(order):
        b = (codes >> (2 * (order - 1 - j))) & 3
        gc_cnt += ((b == 1) | (b == 2)).astype(np.int32)
    return gc_cnt


def run_section_1c_skewed_leverage() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 100  # 100 reps x 2 GC settings = 200 reps per order, 800 mask-reps pooled
    seq_len = 250_000
    target_masks = (
        Mask((0, 1)),
        Mask((0, 1, 2)),
        Mask((0, 1, 2, 3)),
        Mask((0, 1, 2, 3, 4)),
    )
    gc_settings = {
        "gc30": (0.35, 0.15, 0.15, 0.35),
        "gc70": (0.15, 0.35, 0.35, 0.15),
    }

    out: dict[str, Any] = {
        "params": {
            "n_reps_per_gc": n_reps,
            "n_reps_pooled_mask_reps": 2 * len(target_masks) * n_reps,
            "seq_len": seq_len,
            "strand_mode": "single",
            "masks": [list(m.positions) for m in target_masks],
            "gc_settings": {k: list(v) for k, v in gc_settings.items()},
            "alpha": 0.05,
        },
        "by_gc": {},
    }

    gc_counts_by_r = {m.order: _count_gc_bases(m.order) for m in target_masks}
    pooled_exact_rej = 0
    pooled_prod_rej = 0
    pooled_naive_r5_rej = 0
    pooled_exact_n = 0
    pooled_naive_r5_n = 0
    max_diff_iid_exact_vs_prod = 0.0
    pooled_exact_p: list[np.ndarray] = []

    for g_idx, (gc_label, probs) in enumerate(gc_settings.items()):
        rare_is_gc = gc_label == "gc30"
        by_r: dict[str, Any] = {}
        z_ex_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_ex_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        z_pr_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_pr_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        z_nv_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_nv_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        z_ex_rare: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_ex_rare: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        z_nv_rare: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_nv_rare: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        z_ex_abund: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_ex_abund: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        z_nv_abund: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_nv_abund: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        lev_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        fwer_ex_by_r = {m.order: 0 for m in target_masks}
        fwer_pr_by_r = {m.order: 0 for m in target_masks}
        fwer_nv_by_r = {m.order: 0 for m in target_masks}

        for rep in range(n_reps):
            seed = SEED_BASE + 80_000 + 1000 * g_idx + rep
            corpus = synth.generate_iid(1, seq_len, base_probs=probs, seed=seed, strand_mode="single")
            tbls = counting.count_masks(corpus, target_masks)

            for m, tbl in zip(target_masks, tbls):
                r = m.order
                ipf_res = ipf.ipf(
                    tbl.counts, prior=None, return_log_potentials=False, compute_diagnostics=False
                )
                zero_tol = (
                    1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r)
                    if ipf_res.has_boundary_zeros
                    else 0.0
                )
                fisher = stats.build_null_space_fisher(
                    ipf_res.expected, is_palindromic_both_strand=False, zero_tol=zero_tol
                )
                w_tbl = stats.score_words_t2b(tbl, ipf_res, fisher)

                lev_prod = product_leverage_1_minus_h(ipf_res.expected)[w_tbl.word_code]
                lev_diff = float(np.max(np.abs(w_tbl.leverage_1_minus_h - lev_prod)))
                if lev_diff > max_diff_iid_exact_vs_prod:
                    max_diff_iid_exact_vs_prod = lev_diff

                pos = w_tbl.exp > 0.0
                z_prod = np.zeros_like(w_tbl.z_score)
                z_prod[pos] = (w_tbl.obs[pos] - w_tbl.exp[pos]) / np.sqrt(w_tbl.exp[pos] * lev_prod[pos])
                p_prod = np.asarray(special.erfc(np.abs(z_prod) * INV_SQRT2), dtype=np.float64)

                const_lev = 0.75 ** r
                z_naive = np.zeros_like(w_tbl.z_score)
                z_naive[pos] = (w_tbl.obs[pos] - w_tbl.exp[pos]) / np.sqrt(w_tbl.exp[pos] * const_lev)
                p_naive = np.asarray(special.erfc(np.abs(z_naive) * INV_SQRT2), dtype=np.float64)

                gc_c = gc_counts_by_r[r][w_tbl.word_code]
                rare_sel = (gc_c == r) if rare_is_gc else (gc_c == 0)
                abund_sel = (gc_c == 0) if rare_is_gc else (gc_c == r)

                z_ex_by_r[r].append(w_tbl.z_score)
                p_ex_by_r[r].append(w_tbl.p_value)
                z_pr_by_r[r].append(z_prod)
                p_pr_by_r[r].append(p_prod)
                z_nv_by_r[r].append(z_naive)
                p_nv_by_r[r].append(p_naive)
                pooled_exact_p.append(w_tbl.p_value)

                z_ex_rare[r].append(w_tbl.z_score[rare_sel])
                p_ex_rare[r].append(w_tbl.p_value[rare_sel])
                z_nv_rare[r].append(z_naive[rare_sel])
                p_nv_rare[r].append(p_naive[rare_sel])

                z_ex_abund[r].append(w_tbl.z_score[abund_sel])
                p_ex_abund[r].append(w_tbl.p_value[abund_sel])
                z_nv_abund[r].append(z_naive[abund_sel])
                p_nv_abund[r].append(p_naive[abund_sel])

                lev_by_r[r].append(w_tbl.leverage_1_minus_h[pos])

                _, rej_ex, _ = multiplicity.holm_adjust(w_tbl.p_value, alpha=0.05)
                _, rej_pr, _ = multiplicity.holm_adjust(p_prod, alpha=0.05)
                _, rej_nv, _ = multiplicity.holm_adjust(p_naive, alpha=0.05)
                pooled_exact_n += 1
                if bool(np.any(rej_ex)):
                    fwer_ex_by_r[r] += 1
                    pooled_exact_rej += 1
                if bool(np.any(rej_pr)):
                    fwer_pr_by_r[r] += 1
                    pooled_prod_rej += 1
                if bool(np.any(rej_nv)):
                    fwer_nv_by_r[r] += 1
                    if r == 5:
                        pooled_naive_r5_rej += 1
                if r == 5:
                    pooled_naive_r5_n += 1

        for m in target_masks:
            r = m.order
            lev_all = np.concatenate(lev_by_r[r])
            by_r[str(r)] = {
                "const_three_quarters_pow_r": float(0.75 ** r),
                "exact_leverage_min": float(np.min(lev_all)),
                "exact_leverage_median": float(np.median(lev_all)),
                "exact_leverage_max": float(np.max(lev_all)),
                "exact_haberman": {
                    **qq_summary(np.concatenate(p_ex_by_r[r]), np.concatenate(z_ex_by_r[r])),
                    "empirical_fwer_holm": float(fwer_ex_by_r[r] / n_reps),
                    "holm_ci": clopper_pearson_ci(fwer_ex_by_r[r], n_reps),
                },
                "product_1_minus_p": {
                    **qq_summary(np.concatenate(p_pr_by_r[r]), np.concatenate(z_pr_by_r[r])),
                    "empirical_fwer_holm": float(fwer_pr_by_r[r] / n_reps),
                    "holm_ci": clopper_pearson_ci(fwer_pr_by_r[r], n_reps),
                },
                "naive_three_quarters_r": {
                    **qq_summary(np.concatenate(p_nv_by_r[r]), np.concatenate(z_nv_by_r[r])),
                    "empirical_fwer_holm": float(fwer_nv_by_r[r] / n_reps),
                    "holm_ci": clopper_pearson_ci(fwer_nv_by_r[r], n_reps),
                },
                "rare_base_words_stratum": {
                    "exact_haberman": qq_summary(
                        np.concatenate(p_ex_rare[r]), np.concatenate(z_ex_rare[r])
                    ),
                    "naive_three_quarters_r": qq_summary(
                        np.concatenate(p_nv_rare[r]), np.concatenate(z_nv_rare[r])
                    ),
                },
                "abundant_base_words_stratum": {
                    "exact_haberman": qq_summary(
                        np.concatenate(p_ex_abund[r]), np.concatenate(z_ex_abund[r])
                    ),
                    "naive_three_quarters_r": qq_summary(
                        np.concatenate(p_nv_abund[r]), np.concatenate(z_nv_abund[r])
                    ),
                },
            }

        out["by_gc"][gc_label] = by_r

    # Non-i.i.d. leverage arm (P3-W2): Markov-1 CpG-depleted background + structural zero table
    n_non_iid = 200
    pi_cpg, t_cpg = make_cpg_depleted_markov1(p_cg=0.05)
    m_non_iid = Mask((0, 1, 2, 3))
    q_cpg = exact_markov_marginal_for_mask(m_non_iid, pi_cpg, t_cpg, strand_mode="single")
    z_ex_ni, p_ex_ni = [], []
    z_pr_ni, p_pr_ni = [], []
    z_nv_ni, p_nv_ni = [], []
    fwer_ex_ni = fwer_pr_ni = fwer_nv_ni = 0
    max_lev_diff_markov = 0.0
    lev_ratio_samples: list[np.ndarray] = []

    for rep in range(n_non_iid):
        corpus, _, _ = synth.generate_markov(
            1, 200_000, order=1, transition_probs=t_cpg, seed=SEED_BASE + 88_000 + rep, strand_mode="single"
        )
        tbl = counting.count_mask(corpus, m_non_iid)
        ipf_res = ipf.ipf(
            tbl.counts, prior=q_cpg, return_log_potentials=False, compute_diagnostics=False
        )
        fisher = stats.build_null_space_fisher(ipf_res.expected, is_palindromic_both_strand=False)
        w_tbl = stats.score_words_t2b(tbl, ipf_res, fisher)

        lev_ex = w_tbl.leverage_1_minus_h
        lev_pr = product_leverage_1_minus_h(ipf_res.expected)[w_tbl.word_code]
        const_lev = 0.75 ** m_non_iid.order
        pos = (w_tbl.exp > 0.0) & np.isfinite(lev_ex) & (lev_ex > 0.0)
        d_lev = float(np.max(np.abs(lev_ex[pos] - lev_pr[pos])))
        if d_lev > max_lev_diff_markov:
            max_lev_diff_markov = d_lev
        lev_ratio_samples.append(lev_pr[pos] / lev_ex[pos])

        z_pr = np.zeros_like(w_tbl.z_score)
        z_pr[pos] = (w_tbl.obs[pos] - w_tbl.exp[pos]) / np.sqrt(w_tbl.exp[pos] * lev_pr[pos])
        p_pr = np.asarray(special.erfc(np.abs(z_pr) * INV_SQRT2), dtype=np.float64)

        z_nv = np.zeros_like(w_tbl.z_score)
        z_nv[pos] = (w_tbl.obs[pos] - w_tbl.exp[pos]) / np.sqrt(w_tbl.exp[pos] * const_lev)
        p_nv = np.asarray(special.erfc(np.abs(z_nv) * INV_SQRT2), dtype=np.float64)

        z_ex_ni.append(w_tbl.z_score)
        p_ex_ni.append(w_tbl.p_value)
        z_pr_ni.append(z_pr)
        p_pr_ni.append(p_pr)
        z_nv_ni.append(z_nv)
        p_nv_ni.append(p_nv)

        if bool(np.any(multiplicity.holm_adjust(w_tbl.p_value, alpha=0.05)[1])):
            fwer_ex_ni += 1
        if bool(np.any(multiplicity.holm_adjust(p_pr, alpha=0.05)[1])):
            fwer_pr_ni += 1
        if bool(np.any(multiplicity.holm_adjust(p_nv, alpha=0.05)[1])):
            fwer_nv_ni += 1

    # Blanked-cell structural-zero table (boundary zero): exact NullSpaceFisher restricts ker(B[S_0])
    # whereas prod(1 - p_j) and (3/4)^r ignore support zeros completely.
    rng_z = np.random.default_rng(SEED_BASE + 89_001)
    blanked_counts = rng_z.poisson(500.0, size=(4, 4, 4)).astype(np.float64)
    # Zero out an entire 2-cell corner face plus one interior cell so boundary zeros are exact.
    blanked_counts[0, 0, :] = 0.0
    blanked_counts[1, 2, 3] = 0.0
    ipf_z = ipf.ipf(blanked_counts, prior=None, return_log_potentials=False, compute_diagnostics=False)
    fisher_z = stats.build_null_space_fisher(
        ipf_z.expected, is_palindromic_both_strand=False, zero_tol=1e-9
    )
    exp_z_flat = ipf_z.expected.ravel()
    nz_z = exp_z_flat > 1e-9
    lev_z_exact = np.zeros_like(exp_z_flat)
    lev_z_exact[nz_z] = fisher_z.diag_var[nz_z] / exp_z_flat[nz_z]
    lev_z_prod = product_leverage_1_minus_h(ipf_z.expected)
    lev_z_unif = np.full_like(lev_z_exact, 0.75 ** 3)

    ratio_cat = np.concatenate(lev_ratio_samples)
    out["non_iid_leverage_arm"] = {
        "markov1_cpg_depleted": {
            "mask": list(m_non_iid.positions),
            "n_reps": n_non_iid,
            "p_cg": 0.05,
            "max_abs_diff_exact_vs_product": max_lev_diff_markov,
            "ratio_product_over_exact_min": float(np.min(ratio_cat)),
            "ratio_product_over_exact_max": float(np.max(ratio_cat)),
            "exact_haberman": {
                **qq_summary(np.concatenate(p_ex_ni), np.concatenate(z_ex_ni)),
                "holm_ci": clopper_pearson_ci(fwer_ex_ni, n_non_iid),
            },
            "product_1_minus_p": {
                **qq_summary(np.concatenate(p_pr_ni), np.concatenate(z_pr_ni)),
                "holm_ci": clopper_pearson_ci(fwer_pr_ni, n_non_iid),
            },
            "naive_three_quarters_r": {
                **qq_summary(np.concatenate(p_nv_ni), np.concatenate(z_nv_ni)),
                "holm_ci": clopper_pearson_ci(fwer_nv_ni, n_non_iid),
            },
        },
        "blanked_structural_zero_r3": {
            "n_zero_expected_cells": int(np.sum(~nz_z)),
            "n_non_identifiable_active_cells": int(np.sum(nz_z & (lev_z_exact <= 1e-12))),
            "max_abs_diff_exact_vs_product_active": float(np.max(np.abs(lev_z_exact[nz_z] - lev_z_prod[nz_z]))),
            "max_abs_diff_exact_vs_uniform_active": float(np.max(np.abs(lev_z_exact[nz_z] - lev_z_unif[nz_z]))),
            "note": (
                "On blanked/zero-face tables, NullSpaceFisher restricts ker(B[S_0]) so exact leverage "
                "diverges sharply from both closed-form prod(1-p_j) and uniform (3/4)^r."
            ),
        },
    }

    # Verify exact algebraic identity on noiseless i.i.d. product table (r=2..5)
    noiseless_max_diff = 0.0
    for probs in gc_settings.values():
        p_arr = np.asarray(probs, dtype=np.float64)
        for m in target_masks:
            r = m.order
            prod_tbl = p_arr
            for _ in range(r - 1):
                prod_tbl = np.multiply.outer(prod_tbl, p_arr)
            exp_nl = prod_tbl * 250_000.0
            fi_nl = stats.build_null_space_fisher(exp_nl, is_palindromic_both_strand=False)
            lev_ex_nl = fi_nl.diag_var / exp_nl.ravel()
            lev_pr_nl = product_leverage_1_minus_h(exp_nl)
            noiseless_max_diff = max(noiseless_max_diff, float(np.max(np.abs(lev_ex_nl - lev_pr_nl))))

    out["pooled_summary"] = {
        "iid_noiseless_max_abs_diff_exact_vs_product": noiseless_max_diff,
        "iid_empirical_m0_max_abs_diff_exact_vs_product": max_diff_iid_exact_vs_prod,
        "exact_haberman_pooled_holm_ci": clopper_pearson_ci(pooled_exact_rej, pooled_exact_n),
        "product_1_minus_p_pooled_holm_ci": clopper_pearson_ci(pooled_prod_rej, pooled_exact_n),
        "naive_three_quarters_r5_pooled_holm_ci": clopper_pearson_ci(
            pooled_naive_r5_rej, pooled_naive_r5_n
        ),
        "tail_counts_exact_haberman": tail_diagnostics(np.concatenate(pooled_exact_p)),
    }
    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 1D: Palindromic double-strand T1 (d_+(r)), T2b, and T2a calibration (F7)
# ---------------------------------------------------------------------------
def _hamming_to_rc(order: int) -> np.ndarray:
    rc_perm = masks.build_rc_word_perm(order).astype(np.intp)
    n = ALPHABET_SIZE ** order
    dists = np.zeros(n, dtype=np.int32)
    for c in range(n):
        rc = int(rc_perm[c])
        d = 0
        for j in range(order):
            shift = 2 * (order - 1 - j)
            if ((c >> shift) & 3) != ((rc >> shift) & 3):
                d += 1
        dists[c] = d
    return dists


def run_section_1d_palindromic() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 120  # 7 masks x 120 = 840 pooled mask-reps
    seq_len = 160_000
    pal_masks = (
        Mask((0, 1)),
        Mask((0, 2)),
        Mask((0, 1, 2)),
        Mask((0, 2, 4)),
        Mask((0, 1, 2, 3)),
        Mask((0, 1, 3, 4)),
        Mask((0, 1, 2, 3, 4)),
    )
    t2a_reps_by_r = {2: 120, 3: 120, 4: 30, 5: 20}

    out: dict[str, Any] = {
        "params": {
            "n_reps": n_reps,
            "n_pooled_mask_reps": n_reps * len(pal_masks),
            "seq_len": seq_len,
            "strand_mode": "both",
            "palindromic_masks": [list(m.positions) for m in pal_masks],
            "t2a_reps_by_order": {str(k): v for k, v in t2a_reps_by_r.items()},
            "alpha": 0.05,
        },
        "by_mask": {},
    }

    h_dists_by_r = {r: _hamming_to_rc(r) for r in (2, 3, 4, 5)}
    pooled_t1_rej05 = 0
    pooled_t2b_fwer_rej = 0
    pooled_t1_n = 0
    pooled_t2b_p: list[np.ndarray] = []

    for m_idx, m in enumerate(pal_masks):
        r = m.order
        d_plus = masks.palindromic_sym_df(r)
        d_naive = 3 ** r
        h_dist = h_dists_by_r[r]

        t1_g2_adj: list[float] = []
        t1_p_adj: list[float] = []
        t1_g2_naive: list[float] = []
        t1_p_naive: list[float] = []

        t2b_p_all: list[np.ndarray] = []
        t2b_z_all: list[np.ndarray] = []
        t2b_p_self: list[np.ndarray] = []
        t2b_z_self: list[np.ndarray] = []
        t2b_p_dh1: list[np.ndarray] = []
        t2b_z_dh1: list[np.ndarray] = []
        t2b_fwer_rej = 0

        t2a_g2_vals: list[np.ndarray] = []
        t2a_p_vals: list[np.ndarray] = []
        t2a_fwer_rej = 0

        n_t2a_reps = t2a_reps_by_r[r]

        for rep in range(n_reps):
            seed = SEED_BASE + 90_000 + 1000 * m_idx + rep
            corpus = synth.generate_iid(1, seq_len, seed=seed, strand_mode="both")
            tbl = counting.count_mask(corpus, m)
            ipf_res = ipf.ipf(
                tbl.counts, prior=None, return_log_potentials=False, compute_diagnostics=False
            )
            zero_tol = (
                1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r)
                if ipf_res.has_boundary_zeros
                else 0.0
            )
            fisher = stats.build_null_space_fisher(
                ipf_res.expected, is_palindromic_both_strand=True, zero_tol=zero_tol
            )
            t1_res = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)

            t1_g2_adj.append(float(t1_res.g2))
            t1_p_adj.append(float(t1_res.p_value))
            g2_raw = 2.0 * float(t1_res.g2)
            t1_g2_naive.append(g2_raw)
            t1_p_naive.append(float(sp_stats.chi2.sf(g2_raw, d_naive)))

            w_t2b = stats.score_words_t2b(tbl, ipf_res, fisher)
            t2b_p_all.append(w_t2b.p_value)
            t2b_z_all.append(w_t2b.z_score)
            pooled_t2b_p.append(w_t2b.p_value)

            if np.any(w_t2b.is_self_conjugate):
                t2b_p_self.append(w_t2b.p_value[w_t2b.is_self_conjugate])
                t2b_z_self.append(w_t2b.z_score[w_t2b.is_self_conjugate])

            dh1_mask = h_dist[w_t2b.word_code] == 1
            if np.any(dh1_mask):
                t2b_p_dh1.append(w_t2b.p_value[dh1_mask])
                t2b_z_dh1.append(w_t2b.z_score[dh1_mask])

            _, rej_t2b, _ = multiplicity.holm_adjust(w_t2b.p_value, alpha=0.05)
            if bool(np.any(rej_t2b)):
                t2b_fwer_rej += 1
                pooled_t2b_fwer_rej += 1

            if rep < n_t2a_reps:
                if r <= 4:
                    _, w_t2a, _ = stats.scan_mask_with_peeling(
                        tbl, prior=None, t2a_screen_z=0.0, max_peel=0
                    )
                    g2_abs = np.abs(w_t2a.g2_1)
                    t2a_g2_vals.append(g2_abs)
                    t2a_p_vals.append(w_t2a.p_value)
                    _, rej_t2a, _ = multiplicity.holm_adjust(w_t2a.p_value, alpha=0.05)
                    if bool(np.any(rej_t2a)):
                        t2a_fwer_rej += 1
                else:
                    rng_sub = np.random.default_rng(seed + 777)
                    sample_idx = rng_sub.choice(len(w_t2b.word_code), size=48, replace=False)
                    g2_s = np.empty(len(sample_idx), dtype=np.float64)
                    p_s = np.empty(len(sample_idx), dtype=np.float64)
                    for k_i, row_idx in enumerate(sample_idx):
                        code = int(w_t2b.word_code[int(row_idx)])
                        signed_g2_1, _, _, _, _ = stats.test_word_t2a(
                            tbl, code, ipf_res, prior=None, compute_se=False, fisher_m0=fisher
                        )
                        g2_mag = abs(float(signed_g2_1))
                        g2_s[k_i] = g2_mag
                        p_s[k_i] = float(special.erfc(math.sqrt(0.5 * g2_mag)))
                    t2a_g2_vals.append(g2_s)
                    t2a_p_vals.append(p_s)
                    _, rej_t2a, _ = multiplicity.holm_adjust(p_s, alpha=0.05)
                    if bool(np.any(rej_t2a)):
                        t2a_fwer_rej += 1

        g2_adj_arr = np.array(t1_g2_adj, dtype=np.float64)
        p_adj_arr = np.array(t1_p_adj, dtype=np.float64)
        g2_nv_arr = np.array(t1_g2_naive, dtype=np.float64)
        p_nv_arr = np.array(t1_p_naive, dtype=np.float64)
        n_rej_t1 = int(np.sum(p_adj_arr < 0.05))
        pooled_t1_rej05 += n_rej_t1
        pooled_t1_n += n_reps

        t2a_g2_cat = np.concatenate(t2a_g2_vals)
        t2a_p_cat = np.concatenate(t2a_p_vals)

        mask_key = ",".join(str(x) for x in m.positions)
        mask_entry: dict[str, Any] = {
            "order": r,
            "df_d_plus": d_plus,
            "df_naive_3_pow_r": d_naive,
            "t1_calibrated": {
                "mean_g2": float(np.mean(g2_adj_arr)),
                "var_g2": float(np.var(g2_adj_arr, ddof=1)),
                "expected_mean": float(d_plus),
                "expected_var": float(2 * d_plus),
                "mean_g2_over_df": float(np.mean(g2_adj_arr) / d_plus),
                "var_g2_over_2df": float(np.var(g2_adj_arr, ddof=1) / (2 * d_plus)),
                "rej_rate_05": float(n_rej_t1 / n_reps),
                "rej_rate_05_ci": clopper_pearson_ci(n_rej_t1, n_reps),
                "qq": qq_summary(p_adj_arr),
            },
            "t1_naive_unhalved_3_pow_r": {
                "mean_g2_raw": float(np.mean(g2_nv_arr)),
                "var_g2_raw": float(np.var(g2_nv_arr, ddof=1)),
                "var_g2_raw_over_2df_naive": float(np.var(g2_nv_arr, ddof=1) / (2 * d_naive)),
                "rej_rate_05": float(np.mean(p_nv_arr < 0.05)),
                "mean_g2_over_3_pow_r": float(np.mean(g2_nv_arr) / d_naive),
            },
            "t2b_all_orbits": {
                **qq_summary(np.concatenate(t2b_p_all), np.concatenate(t2b_z_all)),
                "empirical_fwer_holm": float(t2b_fwer_rej / n_reps),
                "holm_ci": clopper_pearson_ci(t2b_fwer_rej, n_reps),
            },
            "t2a_orbit_blanked": {
                "n_reps": n_t2a_reps,
                "exhaustive_orbits": bool(r <= 4),
                "mean_g2_1": float(np.mean(t2a_g2_cat)),
                "lambda_gc": float(np.median(t2a_g2_cat) / CHI2_MEDIAN_1DF),
                "empirical_fwer_holm": float(t2a_fwer_rej / n_t2a_reps),
                "holm_ci": clopper_pearson_ci(t2a_fwer_rej, n_t2a_reps),
                **qq_summary(t2a_p_cat),
            },
        }
        if t2b_p_self:
            mask_entry["t2b_self_conjugate"] = qq_summary(
                np.concatenate(t2b_p_self), np.concatenate(t2b_z_self)
            )
        if t2b_p_dh1:
            mask_entry["t2b_dh1_conjugate_pairs"] = qq_summary(
                np.concatenate(t2b_p_dh1), np.concatenate(t2b_z_dh1)
            )

        out["by_mask"][mask_key] = mask_entry

    out["pooled_summary"] = {
        "t1_rej_rate_05_ci": clopper_pearson_ci(pooled_t1_rej05, pooled_t1_n),
        "t2b_holm_ci": clopper_pearson_ci(pooled_t2b_fwer_rej, pooled_t1_n),
        "tail_counts_t2b": tail_diagnostics(np.concatenate(pooled_t2b_p)),
    }
    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 1E: Sparse-N regime (P3-C3) — raw E2 oracle-fail vs sparse-guarded E2
# ---------------------------------------------------------------------------
def run_section_1e_sparse_n() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 60  # 60 x 4 regimes = 240 pooled reps
    max_span = 5
    orders = (2, 3, 4, 5)
    resolved_masks = tuple(masks.enumerate_masks(max_span, orders))
    regimes = [
        ("uniform_N3k", 3_000, (0.25, 0.25, 0.25, 0.25)),
        ("uniform_N5k", 5_000, (0.25, 0.25, 0.25, 0.25)),
        ("gc19_N3k", 3_000, (0.405, 0.095, 0.095, 0.405)),
        ("gc19_N5k", 5_000, (0.405, 0.095, 0.095, 0.405)),
    ]

    cfg_raw = ScanConfig(
        max_span=max_span,
        orders=orders,
        explainer="E2",
        strand_mode="single",
        min_expected_cell=0.0,
        sparse_policy="none",
    )
    cfg_guarded = ScanConfig(
        max_span=max_span,
        orders=orders,
        explainer="E2",
        strand_mode="single",
        min_expected_cell=5.0,
        sparse_policy="mask_nan",
    )

    out: dict[str, Any] = {
        "params": {
            "n_reps_per_regime": n_reps,
            "n_reps_pooled": n_reps * len(regimes),
            "max_span": max_span,
            "n_masks": len(resolved_masks),
            "n_words_total": sum(4 ** m.order for m in resolved_masks),
            "orders": list(orders),
            "alpha": 0.05,
        },
        "regimes": {},
    }

    pooled_raw_rej = 0
    pooled_guard_rej = 0
    pooled_n = 0
    pooled_raw_p: list[np.ndarray] = []
    pooled_guard_p: list[np.ndarray] = []

    for reg_idx, (reg_name, n_bp, probs) in enumerate(regimes):
        raw_rej = 0
        guard_rej = 0
        raw_p_all: list[np.ndarray] = []
        guard_p_all: list[np.ndarray] = []
        tested_by_r: dict[int, list[int]] = {r: [] for r in orders}
        masked_by_r: dict[int, list[int]] = {r: [] for r in orders}

        for rep in range(n_reps):
            seed = SEED_BASE + 120_000 + 1000 * reg_idx + rep
            corpus = synth.generate_iid(1, n_bp, base_probs=probs, seed=seed, strand_mode="single")
            res_raw = pipeline.run_background_scan(
                corpus, cfg_raw, masks=resolved_masks, multiplicity_mode="holm", alpha=0.05, max_peel=0
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                res_guard = pipeline.run_background_scan(
                    corpus, cfg_guarded, masks=resolved_masks, multiplicity_mode="holm", alpha=0.05, max_peel=0
                )

            if bool(np.any(res_raw.rejected)):
                raw_rej += 1
                pooled_raw_rej += 1
            if bool(np.any(res_guard.rejected)):
                guard_rej += 1
                pooled_guard_rej += 1
            pooled_n += 1

            raw_p_all.append(res_raw.words.p_value)
            guard_p_all.append(res_guard.words.p_value)
            pooled_raw_p.append(res_raw.words.p_value)
            pooled_guard_p.append(res_guard.words.p_value)

            for r in orders:
                sel = res_guard.words.order == r
                tested_by_r[r].append(int(np.sum(np.isfinite(res_guard.words.p_value[sel]))))
                masked_by_r[r].append(int(np.sum(res_guard.words.test_kind[sel] == "sparse_untested")))

        out["regimes"][reg_name] = {
            "n_bp": n_bp,
            "base_probs": list(probs),
            "raw_e2_oracle_fail_holm_ci": clopper_pearson_ci(raw_rej, n_reps),
            "guarded_e2_min5_holm_ci": clopper_pearson_ci(guard_rej, n_reps),
            "raw_e2_tail_counts": tail_diagnostics(np.concatenate(raw_p_all)),
            "guarded_e2_tail_counts": tail_diagnostics(np.concatenate(guard_p_all)),
            "per_order_coverage_guarded": {
                str(r): {
                    "mean_tested_words": float(np.mean(tested_by_r[r])),
                    "mean_masked_sparse_words": float(np.mean(masked_by_r[r])),
                }
                for r in orders
            },
        }

    out["pooled_summary"] = {
        "raw_e2_oracle_fail_holm_ci": clopper_pearson_ci(pooled_raw_rej, pooled_n),
        "guarded_e2_min5_holm_ci": clopper_pearson_ci(pooled_guard_rej, pooled_n),
        "raw_e2_tail_counts": tail_diagnostics(np.concatenate(pooled_raw_p)),
        "guarded_e2_tail_counts": tail_diagnostics(np.concatenate(pooled_guard_p)),
    }
    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Main entrypoint & verdict evaluation
# ---------------------------------------------------------------------------
def main() -> None:
    t_total = time.perf_counter()
    s1a = run_section_1a_iid()
    print(f"[S1] 1A done in {s1a['elapsed_sec']:.2f}s", flush=True)
    s1b = run_section_1b_markov()
    print(f"[S1] 1B done in {s1b['elapsed_sec']:.2f}s", flush=True)
    s1c = run_section_1c_skewed_leverage()
    print(f"[S1] 1C done in {s1c['elapsed_sec']:.2f}s", flush=True)
    s1d = run_section_1d_palindromic()
    print(f"[S1] 1D done in {s1d['elapsed_sec']:.2f}s", flush=True)
    s1e = run_section_1e_sparse_n()
    print(f"[S1] 1E done in {s1e['elapsed_sec']:.2f}s", flush=True)
    elapsed = float(time.perf_counter() - t_total)

    # Extract metrics for pre-registered gates (all can genuinely FAIL).
    iid_lams = [
        s1a["by_strand_mode"][sm]["per_order"][str(r)]["word_qq"]["lambda_gc"]
        for sm in ("single", "both")
        for r in (2, 3, 4, 5)
    ]
    iid_pooled_ci = s1a["pooled_global_holm_ci"]

    mk_pool = s1b["pooled_summary"]
    f8_pool = s1b["f8_both_strand_r2_r3_high_rep"]["pooled_fwer_ci"]
    m5_single_excess_rej = s1b["by_strand_mode"]["single"]["markov_5"][
        "native_e3_order_excess_m5_on_r5"
    ]["empirical_rejection_rate_holm"]

    sk_pool = s1c["pooled_summary"]
    ni_mk = s1c["non_iid_leverage_arm"]["markov1_cpg_depleted"]
    ni_bz = s1c["non_iid_leverage_arm"]["blanked_structural_zero_r3"]

    pal_t1_ratios = [v["t1_calibrated"]["mean_g2_over_df"] for v in s1d["by_mask"].values()]
    pal_t1_var_ratios = [v["t1_calibrated"]["var_g2_over_2df"] for v in s1d["by_mask"].values()]
    pal_t1_rejs = [v["t1_calibrated"]["rej_rate_05"] for v in s1d["by_mask"].values()]
    pal_t1_pooled_ci = s1d["pooled_summary"]["t1_rej_rate_05_ci"]
    pal_t2b_lams = [v["t2b_all_orbits"]["lambda_gc"] for v in s1d["by_mask"].values()]
    pal_t2a_lams = [v["t2a_orbit_blanked"]["lambda_gc"] for v in s1d["by_mask"].values()]
    pal_t2b_pooled_ci = s1d["pooled_summary"]["t2b_holm_ci"]
    pal_t1_naive_even_rejs = [
        v["t1_naive_unhalved_3_pow_r"]["rej_rate_05"]
        for v in s1d["by_mask"].values()
        if v["order"] % 2 == 0
    ]
    pal_t1_naive_odd_rejs = [
        v["t1_naive_unhalved_3_pow_r"]["rej_rate_05"]
        for v in s1d["by_mask"].values()
        if v["order"] % 2 == 1
    ]
    pal_t1_naive_var_ratios = [
        v["t1_naive_unhalved_3_pow_r"]["var_g2_raw_over_2df_naive"]
        for v in s1d["by_mask"].values()
    ]

    sp_pool = s1e["pooled_summary"]

    gates = {
        "1a_iid_lambda_gc_090_110": all(0.90 <= x <= 1.10 for x in iid_lams),
        "1a_iid_pooled_fwer_cp": _fwer_gate_ok(iid_pooled_ci),
        "1b_markov_oracle_nominal_pooled_fwer_cp": _fwer_gate_ok(
            mk_pool["oracle_nominal_global_holm_ci"]
        ),
        "1b_markov_bj_t_pooled_fwer_cp": _fwer_gate_ok(
            mk_pool["oracle_block_jackknife_t_global_holm_ci"]
        ),
        "1b_markov_bj_normal_oracle_fail": bool(
            mk_pool["oracle_block_jackknife_normal_oracle_fail_ci"]["cp_lo_95"] > 0.05
            and mk_pool["oracle_block_jackknife_normal_oracle_fail_ci"]["rate"] >= 0.10
        ),
        "1b_markov_estimated_order_e3_pooled_fwer_cp": _fwer_gate_ok(
            mk_pool["deployable_estimated_order_e3_global_holm_ci"]
        ),
        "1b_markov_native_e3_valid_pooled_fwer_cp": _fwer_gate_ok(
            mk_pool["native_e3_valid_nulls_global_holm_ci"]
        ),
        "1b_f8_both_strand_r2_r3_pooled_fwer_cp": _fwer_gate_ok(f8_pool),
        "1c_skewed_exact_pooled_fwer_cp": _fwer_gate_ok(sk_pool["exact_haberman_pooled_holm_ci"]),
        "1c_skewed_naive_r5_oracle_fail": bool(
            sk_pool["naive_three_quarters_r5_pooled_holm_ci"]["cp_lo_95"] > 0.05
            and sk_pool["naive_three_quarters_r5_pooled_holm_ci"]["rate"] >= 0.15
        ),
        "1c_non_iid_exact_vs_prod_diverges": bool(
            ni_mk["max_abs_diff_exact_vs_product"] > 0.01
            and ni_bz["max_abs_diff_exact_vs_product_active"] > 0.05
        ),
        "1c_non_iid_markov_exact_fwer_cp": _fwer_gate_ok(ni_mk["exact_haberman"]["holm_ci"]),
        "1d_pal_t1_mean_ratio_090_110": all(0.90 <= x <= 1.10 for x in pal_t1_ratios),
        "1d_pal_t1_var_ratio_065_145": all(0.65 <= x <= 1.45 for x in pal_t1_var_ratios),
        "1d_pal_t1_pooled_rej05_cp": _fwer_gate_ok(pal_t1_pooled_ci),
        "1d_pal_t2b_lambda_085_115": all(0.85 <= x <= 1.15 for x in pal_t2b_lams),
        "1d_pal_t2a_lambda_085_115": all(0.85 <= x <= 1.15 for x in pal_t2a_lams),
        "1d_pal_t2b_pooled_fwer_cp": _fwer_gate_ok(pal_t2b_pooled_ci),
        "1d_pal_naive_even_oracle_fail": bool(
            min(pal_t1_naive_even_rejs) >= 0.15 and min(pal_t1_naive_var_ratios) >= 1.40
        ),
        "1e_sparse_guarded_e2_pooled_fwer_cp": _fwer_gate_ok(sp_pool["guarded_e2_min5_holm_ci"]),
        "1e_sparse_raw_e2_oracle_fail": bool(
            sp_pool["raw_e2_oracle_fail_holm_ci"]["cp_lo_95"] > 0.05
            and sp_pool["raw_e2_oracle_fail_holm_ci"]["rate"] >= 0.10
        ),
    }
    failed_gates = [k for k, v in gates.items() if not v]
    status = "PASS" if not failed_gates else "FAIL"

    key_findings = [
        (
            f"1A i.i.d. baseline (r=2..5, single & both, pooled n={iid_pooled_ci['n']} reps): "
            f"lambda_gc in [{min(iid_lams):.3f}, {max(iid_lams):.3f}], pooled Holm FWER="
            f"{iid_pooled_ci['rate']:.3f} ({iid_pooled_ci['k']}/{iid_pooled_ci['n']}, "
            f"95% CP [{iid_pooled_ci['cp_lo_95']:.3f}, {iid_pooled_ci['cp_hi_95']:.3f}]); "
            f"tail p<1e-3 obs/exp={s1a['pooled_tail_counts']['lt_1e3_obs']}/"
            f"{s1a['pooled_tail_counts']['lt_1e3_exp']:.1f}."
        ),
        (
            f"1B Markov m=1..5 (pooled n={mk_pool['oracle_nominal_global_holm_ci']['n']} reps, B=40 blocks): "
            f"oracle generating prior nominal FWER={mk_pool['oracle_nominal_global_holm_ci']['rate']:.3f} "
            f"(95% CP [{mk_pool['oracle_nominal_global_holm_ci']['cp_lo_95']:.3f}, "
            f"{mk_pool['oracle_nominal_global_holm_ci']['cp_hi_95']:.3f}]); "
            f"t_{{df_t}} block-jackknife FWER={mk_pool['oracle_block_jackknife_t_global_holm_ci']['rate']:.3f} "
            f"(95% CP [{mk_pool['oracle_block_jackknife_t_global_holm_ci']['cp_lo_95']:.3f}, "
            f"{mk_pool['oracle_block_jackknife_t_global_holm_ci']['cp_hi_95']:.3f}]; "
            f"with exp>=5 guard: {mk_pool['oracle_block_jackknife_t_min5_global_holm_ci']['rate']:.3f}, "
            f"raw direct-API non-identifiable finite hits={mk_pool['bj_raw_nonidentifiable_spurious_finite_count']}) vs "
            f"oracle-fail Normal-BJ={mk_pool['oracle_block_jackknife_normal_oracle_fail_ci']['rate']:.3f} "
            f"(95% CP [{mk_pool['oracle_block_jackknife_normal_oracle_fail_ci']['cp_lo_95']:.3f}, "
            f"{mk_pool['oracle_block_jackknife_normal_oracle_fail_ci']['cp_hi_95']:.3f}]); "
            f"deployable estimated-order E3 FWER={mk_pool['deployable_estimated_order_e3_global_holm_ci']['rate']:.3f}; "
            f"native E3 valid-order FWER={mk_pool['native_e3_valid_nulls_global_holm_ci']['rate']:.3f}, "
            f"while Markov-5 exceeds E3's r-1=4 cap at r=5 (single-strand rej={m5_single_excess_rej:.2f}); "
            f"F8 both-strand r=2,3 high-rep pooled FWER={f8_pool['rate']:.3f} "
            f"({f8_pool['k']}/{f8_pool['n']}, 95% CP [{f8_pool['cp_lo_95']:.3f}, {f8_pool['cp_hi_95']:.3f}])."
        ),
        (
            f"1C Skewed & non-i.i.d. leverage: on noiseless i.i.d. product tables (GC=30%/70%, r=2..5), "
            f"exact Haberman matches prod(1-p_j) to {sk_pool['iid_noiseless_max_abs_diff_exact_vs_product']:.2e} "
            f"(finite-sample M0 (r-1)-margin fits diverge up to {sk_pool['iid_empirical_m0_max_abs_diff_exact_vs_product']:.2e} "
            f"at small cells), with pooled FWER={sk_pool['exact_haberman_pooled_holm_ci']['rate']:.3f} "
            f"(95% CP [{sk_pool['exact_haberman_pooled_holm_ci']['cp_lo_95']:.3f}, "
            f"{sk_pool['exact_haberman_pooled_holm_ci']['cp_hi_95']:.3f}]) vs naive (3/4)^r at r=5 "
            f"FWER={sk_pool['naive_three_quarters_r5_pooled_holm_ci']['rate']:.3f}. "
            f"Off i.i.d., exact NullSpaceFisher diverges from prod(1-p_j) by "
            f"{ni_mk['max_abs_diff_exact_vs_product']:.4f} (Markov-1 CpG-depleted, FWER="
            f"{ni_mk['exact_haberman']['holm_ci']['rate']:.3f} vs prod="
            f"{ni_mk['product_1_minus_p']['holm_ci']['rate']:.3f} vs uniform="
            f"{ni_mk['naive_three_quarters_r']['holm_ci']['rate']:.3f}) and "
            f"{ni_bz['max_abs_diff_exact_vs_product_active']:.4f} (blanked structural-zero r=3 table)."
        ),
        (
            f"1D Palindromic double-strand (7 masks, r=2..5, pooled n={pal_t1_pooled_ci['n']} mask-reps): "
            f"T1(d_+(r)) mean(G^2)/df in [{min(pal_t1_ratios):.3f}, {max(pal_t1_ratios):.3f}], "
            f"var(G^2)/(2df) in [{min(pal_t1_var_ratios):.3f}, {max(pal_t1_var_ratios):.3f}], "
            f"pooled rej_05={pal_t1_pooled_ci['rate']:.3f} "
            f"(95% CP [{pal_t1_pooled_ci['cp_lo_95']:.3f}, {pal_t1_pooled_ci['cp_hi_95']:.3f}]), "
            f"T2b pooled FWER={pal_t2b_pooled_ci['rate']:.3f}; naive unhalved 3^r shows strong even/odd asymmetry: "
            f"even-r rej=[{min(pal_t1_naive_even_rejs):.2f}, {max(pal_t1_naive_even_rejs):.2f}] vs "
            f"odd-r rej=[{min(pal_t1_naive_odd_rejs):.2f}, {max(pal_t1_naive_odd_rejs):.2f}] "
            f"(var/(2*3^r)=[{min(pal_t1_naive_var_ratios):.2f}, {max(pal_t1_naive_var_ratios):.2f}])."
        ),
        (
            f"1E Sparse-N regime (N=3k,5k; uniform & GC=19%; r=2..5; pooled n={sp_pool['raw_e2_oracle_fail_holm_ci']['n']} reps): "
            f"raw E2 (min_expected_cell=0.0, oracle-fail) FWER="
            f"{sp_pool['raw_e2_oracle_fail_holm_ci']['rate']:.3f} "
            f"({sp_pool['raw_e2_oracle_fail_holm_ci']['k']}/{sp_pool['raw_e2_oracle_fail_holm_ci']['n']}, "
            f"95% CP [{sp_pool['raw_e2_oracle_fail_holm_ci']['cp_lo_95']:.3f}, "
            f"{sp_pool['raw_e2_oracle_fail_holm_ci']['cp_hi_95']:.3f}]) vs "
            f"sparse-guarded E2 (min_expected_cell=5.0, mask_nan) FWER="
            f"{sp_pool['guarded_e2_min5_holm_ci']['rate']:.3f} "
            f"({sp_pool['guarded_e2_min5_holm_ci']['k']}/{sp_pool['guarded_e2_min5_holm_ci']['n']}, "
            f"95% CP [{sp_pool['guarded_e2_min5_holm_ci']['cp_lo_95']:.3f}, "
            f"{sp_pool['guarded_e2_min5_holm_ci']['cp_hi_95']:.3f}])."
        ),
    ]

    result = {
        "experiment": "S1_null_calibration",
        "status": status,
        "seed": SEED_BASE,
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        "runtime_sec": elapsed,
        "gate_thresholds": {
            "fwer_max_point_rate": FWER_GATE_MAX_RATE,
            "fwer_max_cp_lo_95": FWER_GATE_MAX_CP_LO,
            "note": "Pre-registered Clopper-Pearson 95% CI gates; every gate can genuinely FAIL.",
        },
        "gates": gates,
        "failed_gates": failed_gates,
        "key_findings": key_findings,
        "section_1a_iid_baseline": s1a,
        "section_1b_markov_1_to_5": s1b,
        "section_1c_skewed_leverage": s1c,
        "section_1d_palindromic_double_strand": s1d,
        "section_1e_sparse_n": s1e,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"[S1] status={status} failed_gates={failed_gates} runtime={elapsed:.2f}s -> {OUT_PATH}")
    for line in key_findings:
        print(f"  - {line}")


if __name__ == "__main__":
    main()
