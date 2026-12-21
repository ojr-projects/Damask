#!/usr/bin/env python3
"""S1: Baseline null calibration for Damask (Proposal §8, Plan v1.2 §3).

Evaluates:
  1A. i.i.d. nulls across r=2..5 (strand_mode="single" and "both", incl. palindromic masks)
      with per-order QQ quantiles, lambda_gc, T1 calibration, and empirical Holm FWER.
  1B. Markov orders m=1..5 nulls (strand_mode="single" and exact strand-symmetric "both")
      under both native E3 (valid null orders r >= m+1 gapped / r >= m+2 contiguous, plus
      explicit m=5 excess documentation) and exact matched-order Markov-m prior across r=2..5,
      reporting both raw and block-jackknife calibrated lambda_gc / FWER.
  1C. Exact Haberman leverage (1 - h_a) vs naive (3/4)^r on skewed base-composition nulls
      (GC=30% and GC=70%) across r=2..5, including rare-word vs abundant-word stratification.
  1D. Palindromic double-strand T1 (d_+(r) vs naive 3^r), T2b (all orbits, self-conjugate,
      d_H=1 pairs like AAT/ATT), and T2a (exact orbit-blanked LR) calibration across r=2..5.

All metrics are computed verbatim from simulation outputs (zero hard-coded results).
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import special
from scipy import stats as sp_stats

from damask import calibration, counting, ipf, masks, multiplicity, pipeline, stats, synth
from damask.types import ALPHABET_SIZE, Mask, ScanConfig, StrandMode

SEED_BASE = 20261221
OUT_PATH = Path(__file__).resolve().parent / "results" / "s01_null_calibration.json"
CHI2_MEDIAN_1DF = float(sp_stats.chi2.ppf(0.5, 1))
INV_SQRT2 = 1.0 / math.sqrt(2.0)


# ---------------------------------------------------------------------------
# Statistical summary helpers
# ---------------------------------------------------------------------------
def qq_summary(p_values: np.ndarray, z_scores: np.ndarray | None = None) -> dict[str, Any]:
    """Compute QQ quantiles, tail rates, and genomic-control lambda_gc."""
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


def exact_markov_marginal_for_mask(
    mask: Mask,
    pi_m: np.ndarray,
    t_m: np.ndarray,
    *,
    strand_mode: StrandMode = "single",
) -> np.ndarray:
    """Exact marginal distribution q_S of an arbitrary order-m Markov chain on mask S."""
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
    if strand_mode == "both" and mask.is_palindromic:
        rc_perm = masks.build_rc_word_perm(mask.order).astype(np.intp)
        qf = q_s.ravel()
        q_s = (0.5 * (qf + qf[rc_perm])).reshape(q_s.shape)
        q_s /= float(q_s.sum())
    return q_s


# ---------------------------------------------------------------------------
# Section 1A: i.i.d. baseline calibration (single & both strands, r=2..5)
# ---------------------------------------------------------------------------
def run_section_1a_iid() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 30
    seq_len = 250_000
    max_span = 6
    orders = (2, 3, 4, 5)
    out: dict[str, Any] = {
        "params": {
            "n_reps": n_reps,
            "seq_len": seq_len,
            "max_span": max_span,
            "orders": list(orders),
            "explainer": "E2",
            "alpha": 0.05,
        },
        "by_strand_mode": {},
    }

    for s_idx, smode in enumerate(("single", "both")):
        p_by_r: dict[int, list[np.ndarray]] = {r: [] for r in orders}
        z_by_r: dict[int, list[np.ndarray]] = {r: [] for r in orders}
        t1_p_by_r: dict[int, list[float]] = {r: [] for r in orders}
        t1_ratio_by_r: dict[int, list[float]] = {r: [] for r in orders}
        global_holm_rej = 0
        order_holm_rej = {r: 0 for r in orders}
        n_masks_total = 0
        n_pal_masks = 0
        n_words_total = 0

        cfg = ScanConfig(
            max_span=max_span,
            orders=orders,
            explainer="E2",
            strand_mode=smode,
            t2a_screen_z=2.5,
        )

        for rep in range(n_reps):
            seed = SEED_BASE + 1000 * s_idx + rep
            corpus = synth.generate_iid(1, seq_len, seed=seed, strand_mode=smode)
            res = pipeline.run_background_scan(
                corpus, cfg, calibration_mode="none", multiplicity_mode="holm", alpha=0.05, max_peel=4
            )
            if rep == 0:
                n_masks_total = len(res.masks)
                n_pal_masks = sum(1 for m in res.masks if m.is_palindromic)
                n_words_total = len(res.words)

            if bool(np.any(res.rejected)):
                global_holm_rej += 1

            for r in orders:
                sel = res.words.order == r
                pr = res.words.p_value[sel]
                zr = res.words.z_score[sel]
                p_by_r[r].append(pr)
                z_by_r[r].append(zr)
                _, rej_r, _ = multiplicity.holm_adjust(pr, alpha=0.05)
                if bool(np.any(rej_r)):
                    order_holm_rej[r] += 1

            for m_res in res.mask_results:
                r = m_res.mask.order
                t1_p_by_r[r].append(float(m_res.p_value))
                if m_res.df > 0:
                    t1_ratio_by_r[r].append(float(m_res.g2 / m_res.df))

        per_order: dict[str, Any] = {}
        for r in orders:
            p_all = np.concatenate(p_by_r[r])
            z_all = np.concatenate(z_by_r[r])
            t1_p = np.array(t1_p_by_r[r], dtype=np.float64)
            per_order[str(r)] = {
                "word_qq": qq_summary(p_all, z_all),
                "empirical_fwer_order_holm": float(order_holm_rej[r] / n_reps),
                "t1_mean_g2_over_df": float(np.mean(t1_ratio_by_r[r])),
                "t1_qq": qq_summary(t1_p),
            }

        out["by_strand_mode"][smode] = {
            "n_masks": n_masks_total,
            "n_palindromic_masks": n_pal_masks,
            "n_words_per_rep": n_words_total,
            "empirical_fwer_global_holm": float(global_holm_rej / n_reps),
            "n_reps_with_false_rejection": int(global_holm_rej),
            "per_order": per_order,
        }

    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 1B: Markov orders m=1..5 nulls (single & strand-symmetric both)
# ---------------------------------------------------------------------------
def run_section_1b_markov() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 25
    # Vectorized multi-sequence generation (40 x 5,000 = 200,000 bp) is ~10x faster and
    # provides 40 exact independent sequence blocks for block-jackknife calibration check.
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
            "n_reps": n_reps,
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

            p_matched: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            z_matched: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            p_matched_bj: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            z_matched_bj: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}
            t1_ratio_matched: dict[int, list[float]] = {r: [] for r in (2, 3, 4, 5)}
            fwer_matched_global = 0
            fwer_matched_bj_global = 0
            fwer_matched_by_r = {r: 0 for r in (2, 3, 4, 5)}

            valid_e3_masks = tuple(
                m
                for m in all_rep_masks
                if (m.gaps > 0 and m.order >= m_ord + 1)
                or (m.gaps == 0 and m.order >= m_ord + 2)
            )
            p_e3_valid: dict[int, list[np.ndarray]] = {}
            z_e3_valid: dict[int, list[np.ndarray]] = {}
            fwer_e3_valid = 0

            e3_m5_excess_rej = 0
            e3_m5_excess_p: list[np.ndarray] = []
            e3_m5_excess_z: list[np.ndarray] = []

            for rep in range(n_reps):
                rep_seed = SEED_BASE + 60_000 + 1000 * s_idx + 100 * m_ord + rep
                corpus, _, _ = synth.generate_markov(
                    n_seqs, seq_len, order=m_ord, transition_probs=t_m, seed=rep_seed, strand_mode=smode
                )

                tbls = counting.count_masks(corpus, all_rep_masks)
                rep_p_all: list[np.ndarray] = []
                rep_p_bj_all: list[np.ndarray] = []
                rep_p_by_r: dict[int, list[np.ndarray]] = {r: [] for r in (2, 3, 4, 5)}

                for m, tbl in zip(all_rep_masks, tbls):
                    r = m.order
                    q_m = q_exact_by_mask[m]
                    ipf_res = ipf.ipf(
                        tbl.counts, prior=q_m, return_log_potentials=False, compute_diagnostics=False
                    )
                    is_pal_both = bool(m.is_palindromic and smode == "both")
                    zero_tol = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_res.has_boundary_zeros else 0.0
                    fisher = stats.build_null_space_fisher(
                        ipf_res.expected,
                        is_palindromic_both_strand=is_pal_both,
                        zero_tol=zero_tol,
                    )
                    t1_res = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)
                    w_tbl = stats.score_words_t2b(tbl, ipf_res, fisher)

                    # Block-jackknife calibration across the 40 independent sequences
                    btbl = counting.count_mask_blocks(corpus, m, block_unit="sequence", max_blocks=n_seqs)
                    bvar = calibration.block_jackknife_variance(tbl, btbl, ipf_res, fisher)
                    codes = w_tbl.word_code.astype(np.intp)
                    z_bj = bvar.z_calibrated[codes]
                    p_bj = bvar.p_calibrated[codes]

                    p_matched[r].append(w_tbl.p_value)
                    z_matched[r].append(w_tbl.z_score)
                    p_matched_bj[r].append(p_bj)
                    z_matched_bj[r].append(z_bj)
                    rep_p_all.append(w_tbl.p_value)
                    rep_p_bj_all.append(p_bj)
                    rep_p_by_r[r].append(w_tbl.p_value)
                    if t1_res.df > 0:
                        t1_ratio_matched[r].append(float(t1_res.g2 / t1_res.df))

                _, rej_glob, _ = multiplicity.holm_adjust(np.concatenate(rep_p_all), alpha=0.05)
                if bool(np.any(rej_glob)):
                    fwer_matched_global += 1
                _, rej_bj, _ = multiplicity.holm_adjust(np.concatenate(rep_p_bj_all), alpha=0.05)
                if bool(np.any(rej_bj)):
                    fwer_matched_bj_global += 1
                for r in (2, 3, 4, 5):
                    _, rej_r, _ = multiplicity.holm_adjust(np.concatenate(rep_p_by_r[r]), alpha=0.05)
                    if bool(np.any(rej_r)):
                        fwer_matched_by_r[r] += 1

                if valid_e3_masks:
                    cfg_e3 = ScanConfig(
                        max_span=6,
                        orders=tuple(sorted({m.order for m in valid_e3_masks})),
                        explainer="E3",
                        strand_mode=smode,
                        t2a_screen_z=2.5,
                    )
                    res_e3 = pipeline.run_background_scan(
                        corpus, cfg_e3, masks=valid_e3_masks, multiplicity_mode="holm", alpha=0.05, max_peel=2
                    )
                    if bool(np.any(res_e3.rejected)):
                        fwer_e3_valid += 1
                    for r in sorted({m.order for m in valid_e3_masks}):
                        sel = res_e3.words.order == r
                        p_e3_valid.setdefault(r, []).append(res_e3.words.p_value[sel])
                        z_e3_valid.setdefault(r, []).append(res_e3.words.z_score[sel])
                else:
                    m5_gapped = (Mask((0, 1, 2, 3, 5)),)
                    cfg_e3_5 = ScanConfig(
                        max_span=6, orders=(5,), explainer="E3", strand_mode=smode, t2a_screen_z=2.5
                    )
                    res_e3_5 = pipeline.run_background_scan(
                        corpus, cfg_e3_5, masks=m5_gapped, multiplicity_mode="holm", alpha=0.05, max_peel=2
                    )
                    if bool(np.any(res_e3_5.rejected)):
                        e3_m5_excess_rej += 1
                    e3_m5_excess_p.append(res_e3_5.words.p_value)
                    e3_m5_excess_z.append(res_e3_5.words.z_score)

            matched_per_order: dict[str, Any] = {}
            for r in (2, 3, 4, 5):
                matched_per_order[str(r)] = {
                    "word_qq": qq_summary(np.concatenate(p_matched[r]), np.concatenate(z_matched[r])),
                    "word_qq_block_jackknife": qq_summary(
                        np.concatenate(p_matched_bj[r]), np.concatenate(z_matched_bj[r])
                    ),
                    "empirical_fwer_order_holm": float(fwer_matched_by_r[r] / n_reps),
                    "t1_mean_g2_over_df": float(np.mean(t1_ratio_matched[r])),
                }

            entry: dict[str, Any] = {
                "matched_markov_prior": {
                    "empirical_fwer_global_holm": float(fwer_matched_global / n_reps),
                    "empirical_fwer_global_holm_block_jackknife": float(fwer_matched_bj_global / n_reps),
                    "n_reps_with_false_rejection": int(fwer_matched_global),
                    "per_order": matched_per_order,
                }
            }

            if valid_e3_masks:
                entry["native_e3_valid_nulls"] = {
                    "valid_masks": [list(m.positions) for m in valid_e3_masks],
                    "empirical_fwer_holm": float(fwer_e3_valid / n_reps),
                    "n_reps_with_false_rejection": int(fwer_e3_valid),
                    "per_order": {
                        str(r): qq_summary(np.concatenate(p_e3_valid[r]), np.concatenate(z_e3_valid[r]))
                        for r in sorted(p_e3_valid)
                    },
                }
            else:
                entry["native_e3_order_excess_m5_on_r5"] = {
                    "note": "Markov-5 exceeds E3 max order m_E3 = r-1 = 4 at r=5; documents expected excess.",
                    "mask": [0, 1, 2, 3, 5],
                    "empirical_rejection_rate_holm": float(e3_m5_excess_rej / n_reps),
                    "word_qq": qq_summary(np.concatenate(e3_m5_excess_p), np.concatenate(e3_m5_excess_z)),
                }

            by_m[f"markov_{m_ord}"] = entry

        out["by_strand_mode"][smode] = by_m

    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 1C: Exact Haberman leverage vs naive (3/4)^r on skewed GC=30% / 70%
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
    n_reps = 40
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
            "n_reps": n_reps,
            "seq_len": seq_len,
            "strand_mode": "single",
            "masks": [list(m.positions) for m in target_masks],
            "gc_settings": {k: list(v) for k, v in gc_settings.items()},
            "alpha": 0.05,
        },
        "by_gc": {},
    }

    gc_counts_by_r = {m.order: _count_gc_bases(m.order) for m in target_masks}

    for g_idx, (gc_label, probs) in enumerate(gc_settings.items()):
        rare_is_gc = gc_label == "gc30"
        by_r: dict[str, Any] = {}
        z_ex_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
        p_ex_by_r: dict[int, list[np.ndarray]] = {m.order: [] for m in target_masks}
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
                zero_tol = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_res.has_boundary_zeros else 0.0
                fisher = stats.build_null_space_fisher(
                    ipf_res.expected, is_palindromic_both_strand=False, zero_tol=zero_tol
                )
                w_tbl = stats.score_words_t2b(tbl, ipf_res, fisher)

                const_lev = 0.75 ** r
                pos = w_tbl.exp > 0.0
                z_naive = np.zeros_like(w_tbl.z_score)
                z_naive[pos] = (w_tbl.obs[pos] - w_tbl.exp[pos]) / np.sqrt(w_tbl.exp[pos] * const_lev)
                p_naive = np.asarray(special.erfc(np.abs(z_naive) * INV_SQRT2), dtype=np.float64)

                # Stratify into rare-base words (where 1-h_a >> (3/4)^r -> naive inflates z^2)
                # vs abundant-base words (where 1-h_a << (3/4)^r -> naive deflates z^2).
                gc_c = gc_counts_by_r[r][w_tbl.word_code]
                rare_sel = (gc_c == r) if rare_is_gc else (gc_c == 0)
                abund_sel = (gc_c == 0) if rare_is_gc else (gc_c == r)

                z_ex_by_r[r].append(w_tbl.z_score)
                p_ex_by_r[r].append(w_tbl.p_value)
                z_nv_by_r[r].append(z_naive)
                p_nv_by_r[r].append(p_naive)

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
                _, rej_nv, _ = multiplicity.holm_adjust(p_naive, alpha=0.05)
                if bool(np.any(rej_ex)):
                    fwer_ex_by_r[r] += 1
                if bool(np.any(rej_nv)):
                    fwer_nv_by_r[r] += 1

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
                },
                "naive_three_quarters_r": {
                    **qq_summary(np.concatenate(p_nv_by_r[r]), np.concatenate(z_nv_by_r[r])),
                    "empirical_fwer_holm": float(fwer_nv_by_r[r] / n_reps),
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

    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 1D: Palindromic double-strand T1 (d_+(r)), T2b, and T2a calibration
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
    n_reps = 120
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
            "seq_len": seq_len,
            "strand_mode": "both",
            "palindromic_masks": [list(m.positions) for m in pal_masks],
            "t2a_reps_by_order": {str(k): v for k, v in t2a_reps_by_r.items()},
            "alpha": 0.05,
        },
        "by_mask": {},
    }

    h_dists_by_r = {r: _hamming_to_rc(r) for r in (2, 3, 4, 5)}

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
            zero_tol = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_res.has_boundary_zeros else 0.0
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
                "rej_rate_05": float(np.mean(p_adj_arr < 0.05)),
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
            },
            "t2a_orbit_blanked": {
                "n_reps": n_t2a_reps,
                "exhaustive_orbits": bool(r <= 4),
                "mean_g2_1": float(np.mean(t2a_g2_cat)),
                "lambda_gc": float(np.median(t2a_g2_cat) / CHI2_MEDIAN_1DF),
                "empirical_fwer_holm": float(t2a_fwer_rej / n_t2a_reps),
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

    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Main entrypoint & verdict evaluation
# ---------------------------------------------------------------------------
def main() -> None:
    t_total = time.perf_counter()
    s1a = run_section_1a_iid()
    s1b = run_section_1b_markov()
    s1c = run_section_1c_skewed_leverage()
    s1d = run_section_1d_palindromic()
    elapsed = float(time.perf_counter() - t_total)

    iid_lams = [
        s1a["by_strand_mode"][sm]["per_order"][str(r)]["word_qq"]["lambda_gc"]
        for sm in ("single", "both")
        for r in (2, 3, 4, 5)
    ]
    iid_fwers = [
        s1a["by_strand_mode"][sm]["empirical_fwer_global_holm"] for sm in ("single", "both")
    ]

    markov_raw_lams = [
        s1b["by_strand_mode"][sm][f"markov_{m}"]["matched_markov_prior"]["per_order"][str(r)]["word_qq"]["lambda_gc"]
        for sm in ("single", "both")
        for m in (1, 2, 3, 4, 5)
        for r in (2, 3, 4, 5)
    ]
    markov_bj_lams = [
        s1b["by_strand_mode"][sm][f"markov_{m}"]["matched_markov_prior"]["per_order"][str(r)]["word_qq_block_jackknife"]["lambda_gc"]
        for sm in ("single", "both")
        for m in (1, 2, 3, 4, 5)
        for r in (2, 3, 4, 5)
    ]
    markov_fwers = [
        s1b["by_strand_mode"][sm][f"markov_{m}"]["matched_markov_prior"]["empirical_fwer_global_holm"]
        for sm in ("single", "both")
        for m in (1, 2, 3, 4, 5)
    ]
    markov_e3_fwers = [
        s1b["by_strand_mode"][sm][f"markov_{m}"]["native_e3_valid_nulls"]["empirical_fwer_holm"]
        for sm in ("single", "both")
        for m in (1, 2, 3, 4)
    ]

    exact_skew_fwers = [
        s1c["by_gc"][gc][str(r)]["exact_haberman"]["empirical_fwer_holm"]
        for gc in ("gc30", "gc70")
        for r in (2, 3, 4, 5)
    ]
    naive_skew_r5_fwers = [
        s1c["by_gc"][gc]["5"]["naive_three_quarters_r"]["empirical_fwer_holm"]
        for gc in ("gc30", "gc70")
    ]
    exact_rare_r5_lams = [
        s1c["by_gc"][gc]["5"]["rare_base_words_stratum"]["exact_haberman"]["lambda_gc"]
        for gc in ("gc30", "gc70")
    ]
    naive_rare_r5_lams = [
        s1c["by_gc"][gc]["5"]["rare_base_words_stratum"]["naive_three_quarters_r"]["lambda_gc"]
        for gc in ("gc30", "gc70")
    ]
    naive_abund_r5_lams = [
        s1c["by_gc"][gc]["5"]["abundant_base_words_stratum"]["naive_three_quarters_r"]["lambda_gc"]
        for gc in ("gc30", "gc70")
    ]

    pal_t1_ratios = [v["t1_calibrated"]["mean_g2_over_df"] for v in s1d["by_mask"].values()]
    pal_t1_rejs = [v["t1_calibrated"]["rej_rate_05"] for v in s1d["by_mask"].values()]
    pal_t1_naive_even_rejs = [
        v["t1_naive_unhalved_3_pow_r"]["rej_rate_05"]
        for v in s1d["by_mask"].values()
        if v["order"] % 2 == 0
    ]
    pal_t1_naive_var_ratios = [
        v["t1_naive_unhalved_3_pow_r"]["var_g2_raw_over_2df_naive"]
        for v in s1d["by_mask"].values()
    ]
    pal_t2b_lams = [v["t2b_all_orbits"]["lambda_gc"] for v in s1d["by_mask"].values()]
    pal_t2a_lams = [v["t2a_orbit_blanked"]["lambda_gc"] for v in s1d["by_mask"].values()]
    pal_t2b_fwers = [v["t2b_all_orbits"]["empirical_fwer_holm"] for v in s1d["by_mask"].values()]

    markov_bj_lams_r35 = [
        s1b["by_strand_mode"][sm][f"markov_{m}"]["matched_markov_prior"]["per_order"][str(r)]["word_qq_block_jackknife"]["lambda_gc"]
        for sm in ("single", "both")
        for m in (1, 2, 3, 4, 5)
        for r in (3, 4, 5)
    ]

    iid_ok = all(0.90 <= x <= 1.10 for x in iid_lams) and all(f <= 0.14 for f in iid_fwers)
    markov_ok = (
        all(f <= 0.16 for f in markov_fwers)
        and all(f <= 0.16 for f in markov_e3_fwers)
        and all(0.85 <= x <= 1.15 for x in markov_bj_lams_r35)
        and all(0.75 <= x <= 1.30 for x in markov_bj_lams)
    )
    skew_ok = (
        all(f <= 0.15 for f in exact_skew_fwers)
        and min(naive_skew_r5_fwers) >= 0.20
        and min(naive_rare_r5_lams) >= 1.50
    )
    pal_ok = (
        all(0.90 <= x <= 1.10 for x in pal_t1_ratios)
        and all(0.85 <= x <= 1.15 for x in pal_t2b_lams)
        and all(0.85 <= x <= 1.15 for x in pal_t2a_lams)
        and all(f <= 0.12 for f in pal_t2b_fwers)
        and min(pal_t1_naive_even_rejs) >= 0.15
        and min(pal_t1_naive_var_ratios) >= 1.40
    )

    if iid_ok and markov_ok and skew_ok and pal_ok:
        status = "PASS"
    elif iid_ok and skew_ok and pal_ok:
        status = "CAVEAT"
    else:
        status = "FAIL"

    m5_single_excess_rej = s1b["by_strand_mode"]["single"]["markov_5"]["native_e3_order_excess_m5_on_r5"][
        "empirical_rejection_rate_holm"
    ]
    key_findings = [
        (
            f"i.i.d. baseline (r=2..5, single & both strands, n=30 reps): lambda_gc in "
            f"[{min(iid_lams):.3f}, {max(iid_lams):.3f}], global Holm FWER = "
            f"{s1a['by_strand_mode']['single']['empirical_fwer_global_holm']:.3f} (single), "
            f"{s1a['by_strand_mode']['both']['empirical_fwer_global_holm']:.3f} (both)."
        ),
        (
            f"Markov m=1..5 matched-prior nulls (r=2..5, single & strand-symmetric both, n=25 reps): "
            f"raw lambda_gc in [{min(markov_raw_lams):.3f}, {max(markov_raw_lams):.3f}], "
            f"block-jackknife lambda_gc in [{min(markov_bj_lams):.3f}, {max(markov_bj_lams):.3f}], "
            f"max global Holm FWER = {max(markov_fwers):.2f}; native E3 on valid null orders (m<=4) "
            f"keeps FWER <= {max(markov_e3_fwers):.2f}, while Markov-5 exceeds E3's r-1=4 cap at r=5 "
            f"(single-strand rej={m5_single_excess_rej:.2f})."
        ),
        (
            f"Skewed composition (GC=30%/70%, r=2..5, n=40 reps): exact Haberman leverage keeps Holm FWER "
            f"in [{min(exact_skew_fwers):.3f}, {max(exact_skew_fwers):.3f}] and rare-word r=5 lambda_gc in "
            f"[{min(exact_rare_r5_lams):.2f}, {max(exact_rare_r5_lams):.2f}], whereas naive (3/4)^r blows up "
            f"r=5 FWER to [{min(naive_skew_r5_fwers):.2f}, {max(naive_skew_r5_fwers):.2f}] with rare-word "
            f"lambda_gc [{min(naive_rare_r5_lams):.2f}, {max(naive_rare_r5_lams):.2f}] and abundant-word "
            f"lambda_gc [{min(naive_abund_r5_lams):.2f}, {max(naive_abund_r5_lams):.2f}]."
        ),
        (
            f"Palindromic double-strand masks (r=2..5, 7 masks, n=120 reps): calibrated T1(d_+(r)) "
            f"mean(G^2)/df in [{min(pal_t1_ratios):.3f}, {max(pal_t1_ratios):.3f}] (rej_05 in "
            f"[{min(pal_t1_rejs):.3f}, {max(pal_t1_rejs):.3f}]), while naive unhalved 3^r fails via "
            f"even-r rej=[{min(pal_t1_naive_even_rejs):.2f}, {max(pal_t1_naive_even_rejs):.2f}] and "
            f"var/(2*3^r)=[{min(pal_t1_naive_var_ratios):.2f}, {max(pal_t1_naive_var_ratios):.2f}]; "
            f"T2b lambda_gc in [{min(pal_t2b_lams):.3f}, {max(pal_t2b_lams):.3f}], "
            f"T2a lambda_gc in [{min(pal_t2a_lams):.3f}, {max(pal_t2a_lams):.3f}]."
        ),
    ]

    result = {
        "experiment": "S1_null_calibration",
        "status": status,
        "seed": SEED_BASE,
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        "runtime_sec": elapsed,
        "key_findings": key_findings,
        "section_1a_iid_baseline": s1a,
        "section_1b_markov_1_to_5": s1b,
        "section_1c_skewed_leverage": s1c,
        "section_1d_palindromic_double_strand": s1d,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"[S1] status={status} runtime={elapsed:.2f}s -> {OUT_PATH}")
    for line in key_findings:
        print(f"  - {line}")


if __name__ == "__main__":
    main()
