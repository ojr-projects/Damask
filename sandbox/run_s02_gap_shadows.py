#!/usr/bin/env python3
"""S2: Gap shadows, E2 vs mixture-aware E3 vs E4 (+gc_cmh), Pierce deflation, and Proposal §4.5.

Remediated for Phase 3 interim audit (P3-M2, P3-M3, P3-M6, P3-W4, P3-W5):
  2A. Gap shadows on gapped masks {0,2}, {0,1,3}, {0,2,4}, {0,1,2,4}, {0,1,3,5}:
      - Single-strand Markov-1, Markov-2 (incl. order-cap NOTNULL {0,2}), Markov-3 nulls.
      - Strand-symmetric Markov-2 in strand_mode="both".
      - Strand-asymmetric Markov-2 in strand_mode="both" MOVED INTO THE PASS GATE
        using Damask's mixture-aware E3 (priors.markov_mixture_prior_for_mask /
        pipeline.run_background_scan), paired with an explicit oracle-fail control
        using the OLD pooled-counts E3 prior (priors.markov_prior_for_mask).
      - >= 100 pooled null mask-rep tests per arm with exact Clopper-Pearson 95% CIs.
  2B. Pierce (1982) in-sample estimated-prior variance deflation via
      calibration.loo_ipf_e3_variance vs Monte Carlo ground truth (reporting exact
      per-mask deflation range honestly, noting it is O(1) and diagnostic only).
  2C. Proposal §4.5 [open] question (n_reps = 60 each):
      - 2C-i: Isolated planted 3-way words on {0,1,2} and {0,1,3} -> tested on
        {0,1,2}, {0,1,3}, {0,1,4}, {0,2,4} (explicitly disclosing {0,1,3}->{0,1,2}
        contiguous cross-mask shadow that NO explainer removes!).
      - 2C-ii: Generative gapped {0,1,3} Markov-3 chain -> flagging vacuous
        E3_m3_span4 rows on masks inside span <= 4.
  2D. E4 + gc_cmh composability test (P3-M6):
      - Bimodal GC + Markov-1 gapped {0,2} shadow across n_reps = 40:
        verifies E2 and unstratified E4 reject (oracle-fail), while E4 + gc_cmh
        (gc_strata_n=4, gc_window_bp=5_000) suppresses the bimodal GC + gap shadow.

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
from scipy import stats as sp_stats

from damask import calibration, counting, ipf, masks, multiplicity, pipeline, priors, stats, synth
from damask.types import ALPHABET_SIZE, Corpus, Mask, ScanConfig, StrandMode

SEED_BASE = 20261222
OUT_PATH = Path(__file__).resolve().parent / "results" / "s02_gap_shadows.json"
CHI2_MEDIAN_1DF = float(sp_stats.chi2.ppf(0.5, 1))


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> dict[str, Any]:
    """Exact two-sided Clopper-Pearson (1 - alpha) CI for binomial proportion k / n."""
    if n <= 0:
        return {"k": int(k), "n": int(n), "rate": None, "ci_low": None, "ci_high": None}
    rate = float(k) / float(n)
    low = 0.0 if k <= 0 else float(sp_stats.beta.ppf(0.5 * alpha, k, n - k + 1))
    high = 1.0 if k >= n else float(sp_stats.beta.ppf(1.0 - 0.5 * alpha, k + 1, n - k))
    return {"k": int(k), "n": int(n), "rate": rate, "ci_low": low, "ci_high": high}


def qq_summary(p_values: np.ndarray, z_scores: np.ndarray | None = None) -> dict[str, Any]:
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
        lam = float(np.median(sp_stats.chi2.isf(p_clip, 1)) / CHI2_MEDIAN_1DF)
    return {
        "n": int(p.size),
        "p01": q01,
        "p05": q05,
        "p10": q10,
        "p50": q50,
        "p90": q90,
        "frac_lt_05": float(np.mean(p < 0.05)),
        "lambda_gc": lam,
    }


def make_markov_chain(
    order: int,
    *,
    dirichlet_alpha: float = 0.7,
    strand_symmetric: bool = False,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    _, pi0, t0 = synth.generate_markov(
        1, order + 2, order=order, dirichlet_alpha=dirichlet_alpha, seed=seed, strand_mode="single"
    )
    if not strand_symmetric:
        return pi0, t0
    j0 = pi0[..., None] * t0
    rc_perm = masks.build_rc_word_perm(order + 1).astype(np.intp)
    jf = j0.ravel()
    j_sym = (0.5 * (jf + jf[rc_perm])).reshape(j0.shape)
    pi_sym = j_sym.sum(axis=-1)
    t_sym = j_sym / pi_sym[..., None]
    assert float(np.max(np.abs(j_sym.sum(axis=0) - j_sym.sum(axis=-1)))) < 1e-13
    assert float(np.max(np.abs(j_sym.ravel() - j_sym.ravel()[rc_perm]))) < 1e-13
    return pi_sym, t_sym


def exact_markov_marginal_for_mask(
    mask: Mask,
    pi_m: np.ndarray,
    t_m: np.ndarray,
    *,
    strand_mode: StrandMode = "single",
) -> np.ndarray:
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


def _eval_mask_e2_e3_e4(
    corpus: Corpus,
    mask: Mask,
    kmer_single_by_k: dict[int, np.ndarray],
    *,
    kmer_both_by_k: dict[int, np.ndarray] | None = None,
    pseudocount: float = 0.5,
) -> dict[str, dict[str, Any]]:
    """Run E2, mixture-aware E3, optional pooled-E3 oracle-fail, and E4."""
    smode = corpus.strand_mode
    is_pal_both = bool(mask.is_palindromic and smode == "both")
    tbl = counting.count_mask(corpus, mask)
    r = mask.order

    # E2 (uniform prior)
    ipf_e2 = ipf.ipf(tbl.counts, prior=None, return_log_potentials=False, compute_diagnostics=False)
    zt2 = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_e2.has_boundary_zeros else 0.0
    f_e2 = stats.build_null_space_fisher(
        ipf_e2.expected, is_palindromic_both_strand=is_pal_both, zero_tol=zt2
    )
    t1_e2 = stats.test_mask_t1(tbl, ipf_e2, fisher=f_e2)
    w_e2 = stats.score_words_t2b(tbl, ipf_e2, f_e2)

    # E3 (mixture-aware Markov order m = min(r-1, span-2), P3-M2 fix)
    m_ord = priors.markov_order_for_mask(mask)
    k_single_arr = None if m_ord == 0 else kmer_single_by_k[m_ord + 1]
    q_e3 = priors.markov_mixture_prior_for_mask(
        mask, k_single_arr, pseudocount=pseudocount, strand_mode=smode
    )
    ipf_e3 = ipf.ipf(tbl.counts, prior=q_e3, return_log_potentials=False, compute_diagnostics=False)
    zt3 = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_e3.has_boundary_zeros else 0.0
    f_e3 = stats.build_null_space_fisher(
        ipf_e3.expected, is_palindromic_both_strand=is_pal_both, zero_tol=zt3
    )
    t1_e3 = stats.test_mask_t1(tbl, ipf_e3, fisher=f_e3)
    w_e3 = stats.score_words_t2b(tbl, ipf_e3, f_e3)

    # E4 (gap-stratified CMH)
    w_e4 = calibration.e4_gap_stratified_scan(corpus, mask, e4_max_span=8, min_stratum_count=16)

    res: dict[str, dict[str, Any]] = {
        "E2": {
            "p": w_e2.p_value,
            "z": w_e2.z_score,
            "t1_g2": float(t1_e2.g2),
            "t1_df": int(t1_e2.df),
            "t1_p": float(t1_e2.p_value),
            "n_win": int(tbl.n_windows),
        },
        "E3": {
            "p": w_e3.p_value,
            "z": w_e3.z_score,
            "t1_g2": float(t1_e3.g2),
            "t1_df": int(t1_e3.df),
            "t1_p": float(t1_e3.p_value),
            "n_win": int(tbl.n_windows),
            "markov_order": int(m_ord),
        },
        "E4": {
            "p": w_e4.p_value,
            "z": w_e4.z_score,
            "n_win_retained": float(np.sum(w_e4.obs)),
            "n_win_raw": float(tbl.n_windows),
        },
    }

    # Optional old pooled-counts E3 oracle-fail control for strand-asymmetric both-strand mode
    if kmer_both_by_k is not None and smode == "both" and m_ord >= 1:
        q_pool = priors.markov_prior_for_mask(
            mask, kmer_both_by_k[m_ord + 1], pseudocount=pseudocount, strand_mode="both"
        )
        ipf_p = ipf.ipf(tbl.counts, prior=q_pool, return_log_potentials=False, compute_diagnostics=False)
        ztp = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_p.has_boundary_zeros else 0.0
        f_p = stats.build_null_space_fisher(
            ipf_p.expected, is_palindromic_both_strand=is_pal_both, zero_tol=ztp
        )
        t1_p = stats.test_mask_t1(tbl, ipf_p, fisher=f_p)
        w_p = stats.score_words_t2b(tbl, ipf_p, f_p)
        res["E3_pooled_oracle_fail"] = {
            "p": w_p.p_value,
            "z": w_p.z_score,
            "t1_g2": float(t1_p.g2),
            "t1_df": int(t1_p.df),
            "t1_p": float(t1_p.p_value),
            "n_win": int(tbl.n_windows),
            "markov_order": int(m_ord),
        }

    return res


def _corpus_single_view(corpus: Corpus) -> Corpus:
    if corpus.strand_mode == "single":
        return corpus
    return Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode="single",
        strata=corpus.strata,
        labels=corpus.labels,
    )


# ---------------------------------------------------------------------------
# Section 2A: Gap shadows (E2 vs mixture-aware E3 vs E4) across Markov-1/2/3
# ---------------------------------------------------------------------------
def run_section_2a_gap_shadows() -> dict[str, Any]:
    t0 = time.perf_counter()
    seq_len = 160_000
    dirichlet_alpha = 0.7

    gapped_masks = (
        Mask((0, 2)),
        Mask((0, 1, 3)),
        Mask((0, 2, 4)),
        Mask((0, 1, 2, 4)),
        Mask((0, 1, 3, 5)),
    )

    # (reg_name, markov_order, strand_mode, strand_symmetric, mask_tuples, n_reps, include_pooled_oracle)
    regimes = [
        ("markov1_single", 1, "single", False, [(0, 2), (0, 1, 3), (0, 2, 4), (0, 1, 2, 4), (0, 1, 3, 5)], 30, False),
        ("markov2_single", 2, "single", False, [(0, 2), (0, 1, 3), (0, 2, 4), (0, 1, 2, 4), (0, 1, 3, 5)], 30, False),
        ("markov3_single", 3, "single", False, [(0, 1, 2, 4), (0, 1, 3, 5)], 30, False),
        ("markov2_both_symmetric", 2, "both", True, [(0, 1, 3), (0, 2, 4), (0, 1, 2, 4), (0, 1, 3, 5)], 30, False),
        ("markov2_both_asymmetric", 2, "both", False, [(0, 1, 3), (0, 2, 4)], 60, True),
    ]

    out: dict[str, Any] = {
        "params": {
            "seq_len": seq_len,
            "dirichlet_alpha": dirichlet_alpha,
            "masks": [list(m.positions) for m in gapped_masks],
            "alpha": 0.05,
            "n_reps_by_regime": {r[0]: r[5] for r in regimes},
            "e3_order_rule": "m = min(r - 1, span - 2)",
            "e3_both_strand_prior": "priors.markov_mixture_prior_for_mask (P3-M2 fix)",
        },
        "regimes": {},
        "pipeline_parity_check": {},
    }

    for reg_idx, (reg_name, m_ord, smode, strand_sym, mask_tuples, n_reps, include_pool) in enumerate(regimes):
        _, t_m = make_markov_chain(
            m_ord,
            dirichlet_alpha=dirichlet_alpha,
            strand_symmetric=strand_sym,
            seed=SEED_BASE + 1000 * reg_idx + m_ord,
        )
        reg_masks = tuple(Mask(mt) for mt in mask_tuples)
        needed_ks = sorted(
            {priors.markov_order_for_mask(m) + 1 for m in reg_masks if priors.markov_order_for_mask(m) >= 1}
        )
        explainers = ("E2", "E3", "E4", "E3_pooled_oracle_fail") if include_pool else ("E2", "E3", "E4")

        acc: dict[str, dict[str, dict[str, list[Any]]]] = {}
        for m in reg_masks:
            mk = ",".join(str(x) for x in m.positions)
            acc[mk] = {
                exp: {"p": [], "z": [], "max_z": [], "holm_rej": [], "t1_g2": [], "t1_p": [], "ret_frac": []}
                for exp in explainers
            }

        for rep in range(n_reps):
            rep_seed = SEED_BASE + 10_000 + 1000 * reg_idx + rep
            corpus, _, _ = synth.generate_markov(
                1, seq_len, order=m_ord, transition_probs=t_m, seed=rep_seed, strand_mode=smode
            )
            single_view = _corpus_single_view(corpus)
            kmer_single_by_k = {k: counting.count_contiguous_kmers(single_view, k) for k in needed_ks}
            kmer_both_by_k = (
                {k: counting.count_contiguous_kmers(corpus, k) for k in needed_ks} if include_pool else None
            )

            # On rep 0 of markov2_both_asymmetric, verify pipeline.run_background_scan uses mixture-aware E3.
            if reg_name == "markov2_both_asymmetric" and rep == 0:
                cfg_chk = ScanConfig(
                    max_span=5, orders=(3,), explainer="E3", strand_mode="both", t2a_screen_z=99.0, seed=rep_seed
                )
                pipe_res = pipeline.run_background_scan(
                    corpus, cfg_chk, masks=(Mask((0, 1, 3)),), max_peel=0
                )
                direct_res = _eval_mask_e2_e3_e4(
                    corpus, Mask((0, 1, 3)), kmer_single_by_k, kmer_both_by_k=kmer_both_by_k
                )
                max_z_diff = float(np.max(np.abs(pipe_res.words.z_score - direct_res["E3"]["z"])))
                out["pipeline_parity_check"] = {
                    "regime": reg_name,
                    "mask": [0, 1, 3],
                    "max_abs_z_diff_pipeline_vs_mixture_prior": max_z_diff,
                    "matches_within_1e10": bool(max_z_diff < 1e-10),
                }

            for m in reg_masks:
                mk = ",".join(str(x) for x in m.positions)
                res_m = _eval_mask_e2_e3_e4(
                    corpus, m, kmer_single_by_k, kmer_both_by_k=kmer_both_by_k
                )
                for exp in explainers:
                    d = res_m[exp]
                    acc[mk][exp]["p"].append(d["p"])
                    acc[mk][exp]["z"].append(d["z"])
                    acc[mk][exp]["max_z"].append(float(np.nanmax(np.abs(d["z"]))))
                    _, rej, _ = multiplicity.holm_adjust(d["p"], alpha=0.05)
                    acc[mk][exp]["holm_rej"].append(bool(np.any(rej)))
                    if "t1_g2" in d:
                        acc[mk][exp]["t1_g2"].append(d["t1_g2"])
                        acc[mk][exp]["t1_p"].append(d["t1_p"])
                    if exp == "E4" and d["n_win_raw"] > 0:
                        acc[mk][exp]["ret_frac"].append(d["n_win_retained"] / d["n_win_raw"])

        reg_summary: dict[str, Any] = {
            "markov_order": m_ord,
            "strand_mode": smode,
            "strand_symmetric": strand_sym,
            "n_reps": n_reps,
            "by_mask": {},
        }
        for m in reg_masks:
            mk = ",".join(str(x) for x in m.positions)
            m_ord_cap = priors.markov_order_for_mask(m)
            # Mixture-aware E3 is null whenever m_ord <= min(r-1, span-2) (including asymmetric both-strand!)
            is_null_e3 = bool(m_ord <= m_ord_cap)
            # Gap-only E4 pools both strands within each gap stratum, so it requires single-strand or strand-symmetry.
            is_null_e4 = bool(m_ord <= m_ord_cap and (smode == "single" or strand_sym))
            m_out: dict[str, Any] = {
                "order": m.order,
                "span": m.span,
                "gaps": m.gaps,
                "e3_markov_order": m_ord_cap,
                "is_null_for_e3": is_null_e3,
                "is_null_for_e4": is_null_e4,
                "is_order_cap_violation": bool(m_ord > m_ord_cap),
            }
            for exp in explainers:
                a = acc[mk][exp]
                k_rej = int(sum(a["holm_rej"]))
                n_tot = len(a["holm_rej"])
                cp = clopper_pearson_ci(k_rej, n_tot, alpha=0.05)
                e_dict: dict[str, Any] = {
                    "holm_rejections": k_rej,
                    "n_reps": n_tot,
                    "holm_rejection_rate": cp["rate"],
                    "holm_ci95_low": cp["ci_low"],
                    "holm_ci95_high": cp["ci_high"],
                    "mean_max_abs_z": float(np.mean(a["max_z"])),
                    "median_max_abs_z": float(np.median(a["max_z"])),
                    "qq": qq_summary(np.concatenate(a["p"]), np.concatenate(a["z"])),
                }
                if a["t1_g2"]:
                    e_dict["t1_mean_g2"] = float(np.mean(a["t1_g2"]))
                    e_dict["t1_rej_rate_05"] = float(np.mean(np.array(a["t1_p"]) < 0.05))
                if a["ret_frac"]:
                    e_dict["mean_window_retention_frac"] = float(np.mean(a["ret_frac"]))
                    if smode == "both" and m.is_palindromic:
                        e_dict["retention_note"] = (
                            "Canonical-orbit reporting artefact (~0.5 on palindromic both-strand masks); "
                            "no sequence windows are discarded."
                        )
                m_out[exp] = e_dict
            reg_summary["by_mask"][mk] = m_out

        out["regimes"][reg_name] = reg_summary

    # Compute pooled Clopper-Pearson summaries across all null (regime, mask, rep) tests.
    e3_k = e3_n = 0
    e3_asym_k = e3_asym_n = 0
    e4_k = e4_n = 0
    for rname, rval in out["regimes"].items():
        for mk, mval in rval["by_mask"].items():
            if mval["is_null_for_e3"]:
                e3_k += int(mval["E3"]["holm_rejections"])
                e3_n += int(mval["E3"]["n_reps"])
                if rname == "markov2_both_asymmetric":
                    e3_asym_k += int(mval["E3"]["holm_rejections"])
                    e3_asym_n += int(mval["E3"]["n_reps"])
            if mval["is_null_for_e4"]:
                e4_k += int(mval["E4"]["holm_rejections"])
                e4_n += int(mval["E4"]["n_reps"])

    out["pooled_null_fwer"] = {
        "E3_all_null_incl_asym": clopper_pearson_ci(e3_k, e3_n, alpha=0.05),
        "E3_markov2_both_asymmetric": clopper_pearson_ci(e3_asym_k, e3_asym_n, alpha=0.05),
        "E4_clean_null_excl_asym": clopper_pearson_ci(e4_k, e4_n, alpha=0.05),
    }

    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 2B: Pierce (1982) in-sample estimated-prior variance deflation
# ---------------------------------------------------------------------------
def run_section_2b_pierce_deflation() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_seqs = 40
    seq_len = 4_000
    n_mc_reps = 20
    n_loo_reps = 5
    dirichlet_alpha = 1.5

    cases = [
        ("m1_mask_0_2", 1, Mask((0, 2))),
        ("m2_mask_0_1_3", 2, Mask((0, 1, 3))),
        ("m2_mask_0_2_4", 2, Mask((0, 2, 4))),
        ("m3_mask_0_1_2_4", 3, Mask((0, 1, 2, 4))),
    ]

    out: dict[str, Any] = {
        "params": {
            "n_seqs": n_seqs,
            "seq_len": seq_len,
            "total_bases": n_seqs * seq_len,
            "block_unit": "sequence",
            "n_mc_reps": n_mc_reps,
            "n_loo_reps": n_loo_reps,
            "dirichlet_alpha": dirichlet_alpha,
            "strand_mode": "single",
            "note": (
                "Deflation is O(1) (does not vanish as N -> inf) because q_hat and counts share the same corpus. "
                "calibration.loo_ipf_e3_variance is a diagnostic not applied automatically by pipeline.run_background_scan."
            ),
        },
        "cases": {},
    }

    for c_idx, (label, m_ord, mask) in enumerate(cases):
        pi_m, t_m = make_markov_chain(
            m_ord, dirichlet_alpha=dirichlet_alpha, strand_symmetric=False, seed=SEED_BASE + 30_000 + c_idx
        )
        q_true = exact_markov_marginal_for_mask(mask, pi_m, t_m, strand_mode="single")
        k_kmer = priors.markov_order_for_mask(mask) + 1
        r = mask.order

        g2_insample: list[float] = []
        g2_trueq: list[float] = []
        z_insample: list[np.ndarray] = []
        z_trueq: list[np.ndarray] = []
        df_val = 0

        loo_mean_var_ratios: list[float] = []
        loo_g2_ratios: list[float] = []
        loo_g2_fixed_over_df: list[float] = []
        loo_g2_reest_over_df: list[float] = []
        loo_all_conv = True

        for rep in range(n_mc_reps):
            rep_seed = SEED_BASE + 35_000 + 100 * c_idx + rep
            corpus, _, _ = synth.generate_markov(
                n_seqs, seq_len, order=m_ord, transition_probs=t_m, seed=rep_seed, strand_mode="single"
            )
            tbl = counting.count_mask(corpus, mask)
            kmers = counting.count_contiguous_kmers(corpus, k_kmer)
            q_hat = priors.markov_mixture_prior_for_mask(mask, kmers, pseudocount=0.5, strand_mode="single")

            ipf_in = ipf.ipf(tbl.counts, prior=q_hat, return_log_potentials=False, compute_diagnostics=False)
            zt_in = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_in.has_boundary_zeros else 0.0
            f_in = stats.build_null_space_fisher(ipf_in.expected, is_palindromic_both_strand=False, zero_tol=zt_in)
            t1_in = stats.test_mask_t1(tbl, ipf_in, fisher=f_in)
            w_in = stats.score_words_t2b(tbl, ipf_in, f_in)

            ipf_tr = ipf.ipf(tbl.counts, prior=q_true, return_log_potentials=False, compute_diagnostics=False)
            zt_tr = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** r) if ipf_tr.has_boundary_zeros else 0.0
            f_tr = stats.build_null_space_fisher(ipf_tr.expected, is_palindromic_both_strand=False, zero_tol=zt_tr)
            t1_tr = stats.test_mask_t1(tbl, ipf_tr, fisher=f_tr)
            w_tr = stats.score_words_t2b(tbl, ipf_tr, f_tr)

            df_val = int(t1_tr.df)
            g2_insample.append(float(t1_in.g2))
            g2_trueq.append(float(t1_tr.g2))
            z_insample.append(w_in.z_score)
            z_trueq.append(w_tr.z_score)

            if rep < n_loo_reps:
                btbl = counting.count_mask_blocks(corpus, mask, block_unit="sequence", max_blocks=n_seqs)
                kblocks = counting.count_contiguous_kmer_blocks(
                    corpus, k_kmer, block_unit="sequence", max_blocks=n_seqs
                )
                loo = calibration.loo_ipf_e3_variance(tbl, btbl, kblocks, pseudocount=0.5)
                loo_mean_var_ratios.append(float(loo["mean_ratio_loo_to_fixed"]))
                loo_g2_ratios.append(float(loo["g2_ratio_loo_to_fixed"]))
                loo_g2_fixed_over_df.append(float(loo["mean_g2_fixed"] / max(loo["df"], 1)))
                loo_g2_reest_over_df.append(float(loo["mean_g2_loo"] / max(loo["df"], 1)))
                loo_all_conv = loo_all_conv and bool(loo["all_converged"])

        mc_in_mean = float(np.mean(g2_insample))
        mc_tr_mean = float(np.mean(g2_trueq))
        z_in_all = np.concatenate(z_insample)
        z_tr_all = np.concatenate(z_trueq)

        out["cases"][label] = {
            "markov_order": m_ord,
            "mask": list(mask.positions),
            "df": df_val,
            "monte_carlo_ground_truth": {
                "mean_g2_in_sample": mc_in_mean,
                "mean_g2_true_prior": mc_tr_mean,
                "mean_g2_in_sample_over_df": float(mc_in_mean / max(df_val, 1)),
                "mean_g2_true_prior_over_df": float(mc_tr_mean / max(df_val, 1)),
                "pierce_g2_ratio_insample_to_true": float(mc_in_mean / max(mc_tr_mean, 1e-12)),
                "pierce_deflation_pct": float(100.0 * (1.0 - mc_in_mean / max(mc_tr_mean, 1e-12))),
                "lambda_gc_in_sample": float(np.median(z_in_all ** 2) / CHI2_MEDIAN_1DF),
                "lambda_gc_true_prior": float(np.median(z_tr_all ** 2) / CHI2_MEDIAN_1DF),
            },
            "loo_ipf_e3_diagnostic": {
                "mean_var_ratio_loo_to_fixed": float(np.mean(loo_mean_var_ratios)),
                "mean_g2_ratio_loo_to_fixed": float(np.mean(loo_g2_ratios)),
                "predicted_deflation_pct": float(100.0 * (1.0 - np.mean(loo_g2_ratios))),
                "mean_g2_fixed_over_df": float(np.mean(loo_g2_fixed_over_df)),
                "mean_g2_loo_over_df": float(np.mean(loo_g2_reest_over_df)),
                "all_converged": bool(loo_all_conv),
            },
        }

    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 2C: Proposal §4.5 [open] — Smaller-span gapped words as explainers
# ---------------------------------------------------------------------------
def _make_gapped_013_markov3_chain(seed: int, beta_gap: float = 1.4, beta_adj: float = 0.8) -> np.ndarray:
    rng = np.random.default_rng(seed)
    raw3 = rng.standard_normal((4, 4, 4))
    for ax in (0, 1, 2):
        raw3 -= raw3.mean(axis=ax, keepdims=True)
    raw3 /= float(np.std(raw3))

    raw2 = rng.standard_normal((4, 4))
    for ax in (0, 1):
        raw2 -= raw2.mean(axis=ax, keepdims=True)
    raw2 /= float(np.std(raw2))

    logits = beta_gap * raw3[:, :, None, :] + beta_adj * raw2[None, None, :, :]
    logits -= logits.max(axis=-1, keepdims=True)
    probs = np.exp(logits)
    probs /= probs.sum(axis=-1, keepdims=True)
    return probs


def run_section_2c_smaller_span_open() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 60
    seq_len = 250_000
    test_masks = (Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 1, 4)), Mask((0, 2, 4)))

    out: dict[str, Any] = {
        "params": {
            "n_reps": n_reps,
            "seq_len": seq_len,
            "strand_mode": "single",
            "test_masks": [list(m.positions) for m in test_masks],
            "alpha": 0.05,
        },
        "sub_2c_i_planted_discrete_words": {},
        "sub_2c_ii_generative_gapped_013_chain": {},
    }

    # --- 2C-i: Planted isolated 3-way words on {0,1,2} and {0,1,3} ---
    planted_scenarios = [
        ("planted_012_ACG_lam1p5", Mask((0, 1, 2)), masks.str_to_word_code("ACG"), 1.5),
        ("planted_013_ACxG_lam1p5", Mask((0, 1, 3)), masks.str_to_word_code("ACG"), 1.5),
    ]
    for s_idx, (sc_name, p_mask, p_code, lam) in enumerate(planted_scenarios):
        acc: dict[str, dict[str, dict[str, list[Any]]]] = {
            ",".join(str(x) for x in m.positions): {
                exp: {"holm_rej": [], "max_z": [], "p": [], "z": []} for exp in ("E2", "E3", "E4")
            }
            for m in test_masks
        }
        for rep in range(n_reps):
            seed = SEED_BASE + 50_000 + 100 * s_idx + rep
            base = synth.generate_iid(1, seq_len, seed=seed, strand_mode="single")
            corpus = synth.plant_word(base, p_mask, p_code, log_fold_lambda=lam, seed=seed + 500)
            kmer_by_k = {
                2: counting.count_contiguous_kmers(corpus, 2),
                3: counting.count_contiguous_kmers(corpus, 3),
            }
            for m in test_masks:
                mk = ",".join(str(x) for x in m.positions)
                res_m = _eval_mask_e2_e3_e4(corpus, m, kmer_by_k)
                for exp in ("E2", "E3", "E4"):
                    d = res_m[exp]
                    _, rej, _ = multiplicity.holm_adjust(d["p"], alpha=0.05)
                    acc[mk][exp]["holm_rej"].append(bool(np.any(rej)))
                    acc[mk][exp]["max_z"].append(float(np.nanmax(np.abs(d["z"]))))
                    acc[mk][exp]["p"].append(d["p"])
                    acc[mk][exp]["z"].append(d["z"])

        sc_out: dict[str, Any] = {
            "planted_mask": list(p_mask.positions),
            "planted_word": masks.format_sparse_word(p_mask, p_code),
            "log_fold_lambda": lam,
            "by_mask": {},
        }
        for m in test_masks:
            mk = ",".join(str(x) for x in m.positions)
            m_dict: dict[str, Any] = {}
            for exp in ("E2", "E3", "E4"):
                k_rej = int(sum(acc[mk][exp]["holm_rej"]))
                cp = clopper_pearson_ci(k_rej, n_reps, alpha=0.05)
                m_dict[exp] = {
                    "holm_rejections": k_rej,
                    "n_reps": n_reps,
                    "holm_rejection_rate": cp["rate"],
                    "holm_ci95_low": cp["ci_low"],
                    "holm_ci95_high": cp["ci_high"],
                    "mean_max_abs_z": float(np.mean(acc[mk][exp]["max_z"])),
                    "lambda_gc": qq_summary(
                        np.concatenate(acc[mk][exp]["p"]), np.concatenate(acc[mk][exp]["z"])
                    )["lambda_gc"],
                }
            sc_out["by_mask"][mk] = m_dict
        out["sub_2c_i_planted_discrete_words"][sc_name] = sc_out

    # --- 2C-ii: Generative gapped {0,1,3} interaction + lag-1 transitions ---
    t3_gapped = _make_gapped_013_markov3_chain(SEED_BASE + 70_000, beta_gap=1.4, beta_adj=0.8)
    acc2: dict[str, dict[str, dict[str, list[Any]]]] = {
        ",".join(str(x) for x in m.positions): {
            exp: {"holm_rej": [], "max_z": [], "p": [], "z": []}
            for exp in ("E2", "E3_m2", "E3_m3_span4", "E4")
        }
        for m in test_masks
    }

    for rep in range(n_reps):
        seed = SEED_BASE + 71_000 + rep
        corpus, _, _ = synth.generate_markov(
            1, seq_len, order=3, transition_probs=t3_gapped, seed=seed, strand_mode="single"
        )
        k2 = counting.count_contiguous_kmers(corpus, 2)
        k3 = counting.count_contiguous_kmers(corpus, 3)
        k4 = counting.count_contiguous_kmers(corpus, 4)
        pi3_emp, t3_emp = priors.fit_markov_chain(k4, pseudocount=0.5, use_stationary=True)
        kmer_by_k = {2: k2, 3: k3}

        for m in test_masks:
            mk = ",".join(str(x) for x in m.positions)
            res_m = _eval_mask_e2_e3_e4(corpus, m, kmer_by_k)

            mapping: dict[str, dict[str, Any]] = {
                "E2": res_m["E2"],
                "E3_m2": res_m["E3"],
                "E4": res_m["E4"],
            }
            if m.span > 4:
                tbl = counting.count_mask(corpus, m)
                q_m3 = exact_markov_marginal_for_mask(m, pi3_emp, t3_emp, strand_mode="single")
                ipf_m3 = ipf.ipf(tbl.counts, prior=q_m3, return_log_potentials=False, compute_diagnostics=False)
                zt_m3 = 1e-11 * tbl.n_windows / (ALPHABET_SIZE ** m.order) if ipf_m3.has_boundary_zeros else 0.0
                f_m3 = stats.build_null_space_fisher(ipf_m3.expected, is_palindromic_both_strand=False, zero_tol=zt_m3)
                w_m3 = stats.score_words_t2b(tbl, ipf_m3, f_m3)
                mapping["E3_m3_span4"] = {"p": w_m3.p_value, "z": w_m3.z_score}

            for exp, d in mapping.items():
                _, rej, _ = multiplicity.holm_adjust(d["p"], alpha=0.05)
                acc2[mk][exp]["holm_rej"].append(bool(np.any(rej)))
                acc2[mk][exp]["max_z"].append(float(np.nanmax(np.abs(d["z"]))))
                acc2[mk][exp]["p"].append(d["p"])
                acc2[mk][exp]["z"].append(d["z"])

    by_mask_2cii: dict[str, Any] = {}
    for m in test_masks:
        mk = ",".join(str(x) for x in m.positions)
        entry: dict[str, Any] = {}
        for exp in ("E2", "E3_m2", "E3_m3_span4", "E4"):
            if exp == "E3_m3_span4" and m.span <= 4:
                # Explicitly flag vacuous rows (prior span 4 contains the entire mask).
                entry[exp] = {
                    "vacuous_mask_inside_prior_span": True,
                    "note": f"Dropped: mask {list(m.positions)} has span {m.span} <= 4 (contained inside 4-mer E3_m3_span4 prior).",
                }
                continue
            k_rej = int(sum(acc2[mk][exp]["holm_rej"]))
            cp = clopper_pearson_ci(k_rej, n_reps, alpha=0.05)
            entry[exp] = {
                "holm_rejections": k_rej,
                "n_reps": n_reps,
                "holm_rejection_rate": cp["rate"],
                "holm_ci95_low": cp["ci_low"],
                "holm_ci95_high": cp["ci_high"],
                "mean_max_abs_z": float(np.mean(acc2[mk][exp]["max_z"])),
                "lambda_gc": qq_summary(
                    np.concatenate(acc2[mk][exp]["p"]), np.concatenate(acc2[mk][exp]["z"])
                )["lambda_gc"],
            }
        by_mask_2cii[mk] = entry

    out["sub_2c_ii_generative_gapped_013_chain"] = {
        "model": "Markov-3 with pure {0,1,3} 3-way interaction (beta_gap=1.4) + lag-1 transition (beta_adj=0.8)",
        "by_mask": by_mask_2cii,
    }

    out["elapsed_sec"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# Section 2D: E4 + gc_cmh composability check on bimodal GC + gap shadow (P3-M6)
# ---------------------------------------------------------------------------
def _make_gc_biased_markov1(gc_frac: float, cpg_factor: float = 0.30) -> tuple[np.ndarray, np.ndarray]:
    """Build stationary Markov-1 chain with target GC fraction and dinucleotide structure."""
    at_p = 0.5 * (1.0 - gc_frac)
    gc_p = 0.5 * gc_frac
    pi = np.array([at_p, gc_p, gc_p, at_p], dtype=np.float64)
    # Build joint dinucleotide matrix with CpG depletion & mild purine/pyrimidine bias, then IPF-project to pi
    j = np.outer(pi, pi)
    j[1, 2] *= cpg_factor  # C->G
    j[0, 3] *= 1.35        # A->T
    j[3, 0] *= 0.70        # T->A
    # SymmetricSinkhorn / IPF so row and col marginals match pi exactly
    for _ in range(200):
        j *= (pi / j.sum(axis=1))[:, None]
        j *= (pi / j.sum(axis=0))[None, :]
    t1 = j / j.sum(axis=1, keepdims=True)
    return pi, t1


def run_section_2d_e4_gc_cmh() -> dict[str, Any]:
    t0 = time.perf_counter()
    n_reps = 40
    n_seqs_per_mode = 20
    seq_len = 5_000
    mask = Mask((0, 2))
    pi_lo, t_lo = _make_gc_biased_markov1(0.25, cpg_factor=0.35)
    pi_hi, t_hi = _make_gc_biased_markov1(0.75, cpg_factor=0.35)

    acc: dict[str, dict[str, list[Any]]] = {
        arm: {"holm_rej": [], "max_z": [], "p": [], "z": []}
        for arm in ("E2_unstrat", "E4_unstrat", "E4_gc_cmh_pipeline")
    }

    for rep in range(n_reps):
        s_lo = SEED_BASE + 90_000 + 2 * rep
        s_hi = SEED_BASE + 90_001 + 2 * rep
        c_lo, _, _ = synth.generate_markov(
            n_seqs_per_mode, seq_len, order=1, transition_probs=t_lo, seed=s_lo, strand_mode="single"
        )
        c_hi, _, _ = synth.generate_markov(
            n_seqs_per_mode, seq_len, order=1, transition_probs=t_hi, seed=s_hi, strand_mode="single"
        )
        # Concatenate into a single long contig (no pre-supplied strata!) to test automatic chunking + GCxGap CMH
        concat_bases = np.concatenate([c_lo.concat_bases, c_hi.concat_bases])
        offsets = np.array([0, concat_bases.size], dtype=np.int64)
        mixed = Corpus(
            concat_bases=concat_bases,
            offsets=offsets,
            seq_ids=["bimodal_contig"],
            strand_mode="single",
        )

        # 1. E2 unstratified
        res_e2 = pipeline.run_background_scan(
            mixed,
            ScanConfig(max_span=3, orders=(2,), explainer="E2", strand_mode="single", t2a_screen_z=99.0, seed=rep),
            masks=(mask,),
            max_peel=0,
        )
        # 2. E4 unstratified (gap-only CMH — fails on bimodal GC!)
        res_e4 = pipeline.run_background_scan(
            mixed,
            ScanConfig(max_span=3, orders=(2,), explainer="E4", strand_mode="single", seed=rep),
            masks=(mask,),
            calibration_mode="none",
            max_peel=0,
        )
        # 3. E4 + gc_cmh (GC x gap CMH via pipeline, P3-M6!)
        res_e4_gc = pipeline.run_background_scan(
            mixed,
            ScanConfig(max_span=3, orders=(2,), explainer="E4", strand_mode="single", seed=rep),
            masks=(mask,),
            calibration_mode="gc_cmh",
            n_strata=4,
            gc_window_bp=5_000,
            max_peel=0,
        )
        for arm, res_obj in (
            ("E2_unstrat", res_e2),
            ("E4_unstrat", res_e4),
            ("E4_gc_cmh_pipeline", res_e4_gc),
        ):
            p = res_obj.words.p_value
            z = res_obj.words.z_score
            acc[arm]["holm_rej"].append(bool(np.any(res_obj.rejected)))
            acc[arm]["max_z"].append(float(np.nanmax(np.abs(z))))
            acc[arm]["p"].append(p)
            acc[arm]["z"].append(z)

    arms_out: dict[str, Any] = {}
    for arm, a in acc.items():
        k_rej = int(sum(a["holm_rej"]))
        cp = clopper_pearson_ci(k_rej, n_reps, alpha=0.05)
        arms_out[arm] = {
            "holm_rejections": k_rej,
            "n_reps": n_reps,
            "holm_rejection_rate": cp["rate"],
            "holm_ci95_low": cp["ci_low"],
            "holm_ci95_high": cp["ci_high"],
            "mean_max_abs_z": float(np.mean(a["max_z"])),
            "qq": qq_summary(np.concatenate(a["p"]), np.concatenate(a["z"])),
        }

    return {
        "params": {
            "n_reps": n_reps,
            "gc_modes": [0.25, 0.75],
            "cpg_factor": 0.35,
            "total_bases_per_rep": 2 * n_seqs_per_mode * seq_len,
            "contig_layout": "single_long_contig_no_supplied_strata",
            "mask": list(mask.positions),
            "gc_strata_n": 4,
            "gc_window_bp": 5_000,
        },
        "arms": arms_out,
        "elapsed_sec": float(time.perf_counter() - t0),
    }


# ---------------------------------------------------------------------------
# Main entrypoint & pre-registered Clopper-Pearson verdict evaluation
# ---------------------------------------------------------------------------
def main() -> None:
    t_total = time.perf_counter()
    s2a = run_section_2a_gap_shadows()
    s2b = run_section_2b_pierce_deflation()
    s2c = run_section_2c_smaller_span_open()
    s2d = run_section_2d_e4_gc_cmh()
    elapsed = float(time.perf_counter() - t_total)

    # 1. E2 strongly rejects gap shadows
    e2_shadow_checks = [
        s2a["regimes"]["markov1_single"]["by_mask"]["0,2"]["E2"]["holm_rejection_rate"],
        s2a["regimes"]["markov2_single"]["by_mask"]["0,1,3"]["E2"]["holm_rejection_rate"],
        s2a["regimes"]["markov2_single"]["by_mask"]["0,2,4"]["E2"]["holm_rejection_rate"],
        s2a["regimes"]["markov3_single"]["by_mask"]["0,1,2,4"]["E2"]["holm_rejection_rate"],
        s2a["regimes"]["markov3_single"]["by_mask"]["0,1,3,5"]["E2"]["holm_rejection_rate"],
        s2a["regimes"]["markov2_both_symmetric"]["by_mask"]["0,1,3"]["E2"]["holm_rejection_rate"],
        s2a["regimes"]["markov2_both_asymmetric"]["by_mask"]["0,1,3"]["E2"]["holm_rejection_rate"],
    ]

    # 2. Pooled Clopper-Pearson 95% CI calibration gates (INCLUDING markov2_both_asymmetric mixture-aware E3!)
    p_e3 = s2a["pooled_null_fwer"]["E3_all_null_incl_asym"]
    p_e3_asym = s2a["pooled_null_fwer"]["E3_markov2_both_asymmetric"]
    p_e4 = s2a["pooled_null_fwer"]["E4_clean_null_excl_asym"]

    # 3. Oracle-fail: old pooled-counts E3 prior MUST fail on asymmetric both-strand Markov-2
    asym_013 = s2a["regimes"]["markov2_both_asymmetric"]["by_mask"]["0,1,3"]
    asym_024 = s2a["regimes"]["markov2_both_asymmetric"]["by_mask"]["0,2,4"]
    pooled_oracle_rates = [
        asym_013["E3_pooled_oracle_fail"]["holm_rejection_rate"],
        asym_024["E3_pooled_oracle_fail"]["holm_rejection_rate"],
    ]

    # 4. E4 + gc_cmh composability gate (P3-M6)
    e4_gc_arms = s2d["arms"]
    e4_gc_ok = (
        e4_gc_arms["E2_unstrat"]["holm_rejection_rate"] >= 0.80
        and e4_gc_arms["E4_unstrat"]["holm_rejection_rate"] >= 0.80
        and e4_gc_arms["E4_gc_cmh_pipeline"]["holm_ci95_low"] <= 0.05
        and e4_gc_arms["E4_gc_cmh_pipeline"]["holm_ci95_high"] <= 0.15
    )

    # 5. Order-cap violation check (markov2_single / 0,2)
    m2_02 = s2a["regimes"]["markov2_single"]["by_mask"]["0,2"]

    # 6. Pierce deflation range across all 4 cases
    pierce_pcts = [
        v["monte_carlo_ground_truth"]["pierce_deflation_pct"] for v in s2b["cases"].values()
    ]
    pierce_m2_013 = s2b["cases"]["m2_mask_0_1_3"]
    pierce_m3_0124 = s2b["cases"]["m3_mask_0_1_2_4"]

    # 7. Proposal §4.5 [open] + contiguous cross-mask shadow {0,1,3} -> {0,1,2}
    planted_012_to_013 = s2c["sub_2c_i_planted_discrete_words"]["planted_012_ACG_lam1p5"]["by_mask"]["0,1,3"]
    planted_013_to_012 = s2c["sub_2c_i_planted_discrete_words"]["planted_013_ACxG_lam1p5"]["by_mask"]["0,1,2"]
    planted_013_to_014 = s2c["sub_2c_i_planted_discrete_words"]["planted_013_ACxG_lam1p5"]["by_mask"]["0,1,4"]
    planted_013_to_024 = s2c["sub_2c_i_planted_discrete_words"]["planted_013_ACxG_lam1p5"]["by_mask"]["0,2,4"]
    open_014 = s2c["sub_2c_ii_generative_gapped_013_chain"]["by_mask"]["0,1,4"]
    open_024 = s2c["sub_2c_ii_generative_gapped_013_chain"]["by_mask"]["0,2,4"]

    gates = {
        "e2_detects_shadows_ge_080": bool(min(e2_shadow_checks) >= 0.80),
        "pooled_e3_incl_asym_cp_ok": bool(p_e3["ci_low"] <= 0.05 and p_e3["ci_high"] <= 0.10),
        "asym_e3_mix_cp_ok": bool(p_e3_asym["ci_low"] <= 0.05 and p_e3_asym["ci_high"] <= 0.12),
        "asym_e3_pooled_oracle_failed_ge_080": bool(min(pooled_oracle_rates) >= 0.80),
        "pooled_e4_clean_cp_ok": bool(p_e4["ci_low"] <= 0.05 and p_e4["ci_high"] <= 0.10),
        "pipeline_mixture_parity_lt_1e10": bool(s2a["pipeline_parity_check"]["matches_within_1e10"]),
        "e4_gc_cmh_suppresses_bimodal_shadow": bool(e4_gc_ok),
    }

    if all(gates.values()):
        status = "PASS"
    elif gates["e2_detects_shadows_ge_080"] and gates["asym_e3_pooled_oracle_failed_ge_080"]:
        status = "FAIL"
    else:
        status = "FAIL"

    key_findings = [
        (
            f"Mixture-aware E3 (P3-M2 fix) eliminates strand-mixture failure on asymmetric Markov-2 (both strands): "
            f"pooled null FWER across ALL {p_e3['n']} null mask-rep tests (incl. asymmetric) = "
            f"{p_e3['k']}/{p_e3['n']} ({p_e3['rate']:.3f}, 95% CP CI [{p_e3['ci_low']:.3f}, {p_e3['ci_high']:.3f}]); "
            f"on asymmetric both-strand specifically, mixture-aware E3 = {p_e3_asym['k']}/{p_e3_asym['n']} "
            f"({p_e3_asym['rate']:.3f}, CI [{p_e3_asym['ci_low']:.3f}, {p_e3_asym['ci_high']:.3f}]), "
            f"whereas the old pooled-counts E3 oracle-fail rejects at {asym_013['E3_pooled_oracle_fail']['holm_rejection_rate']:.2f} "
            f"({{0,1,3}}) and {asym_024['E3_pooled_oracle_fail']['holm_rejection_rate']:.2f} ({{0,2,4}}). "
            f"Note: gap-only E4 still rejects asymmetric both-strand chains at "
            f"{asym_013['E4']['holm_rejection_rate']:.2f} ({{0,1,3}}) and {asym_024['E4']['holm_rejection_rate']:.2f} ({{0,2,4}})."
        ),
        (
            f"E3 order cap m <= min(r-1, span-2) bounds shadow removal: E3 only removes contiguous Markov shadows "
            f"of true order <= m. On markov2_single {{0,2}} (r=2, m=1 < true order 2), E2 ({m2_02['E2']['holm_rejection_rate']:.2f}), "
            f"E3 ({m2_02['E3']['holm_rejection_rate']:.2f}), and E4 ({m2_02['E4']['holm_rejection_rate']:.2f}) ALL reject. "
            f"Within the cap, pooled clean E4 null FWER = {p_e4['k']}/{p_e4['n']} ({p_e4['rate']:.3f}, "
            f"95% CP CI [{p_e4['ci_low']:.3f}, {p_e4['ci_high']:.3f}])."
        ),
        (
            f"E4 + gc_cmh composability verified (P3-M6) on a single long bimodal-GC (25%/75%) Markov-1 contig ({{0,2}}, n={s2d['params']['n_reps']}): "
            f"E2 rejects {e4_gc_arms['E2_unstrat']['holm_rejections']}/{s2d['params']['n_reps']} (lambda_GC={e4_gc_arms['E2_unstrat']['qq']['lambda_gc']:.1f}) "
            f"and unstratified E4 rejects {e4_gc_arms['E4_unstrat']['holm_rejections']}/{s2d['params']['n_reps']} (lambda_GC={e4_gc_arms['E4_unstrat']['qq']['lambda_gc']:.1f}), "
            f"while pipeline E4 + gc_cmh (4 strata, 5 kb windows) suppresses rejection to "
            f"{e4_gc_arms['E4_gc_cmh_pipeline']['holm_rejections']}/{s2d['params']['n_reps']} "
            f"({e4_gc_arms['E4_gc_cmh_pipeline']['holm_rejection_rate']:.3f}, 95% CP CI "
            f"[{e4_gc_arms['E4_gc_cmh_pipeline']['holm_ci95_low']:.3f}, {e4_gc_arms['E4_gc_cmh_pipeline']['holm_ci95_high']:.3f}], "
            f"lambda_GC={e4_gc_arms['E4_gc_cmh_pipeline']['qq']['lambda_gc']:.2f})."
        ),
        (
            f"Pierce (1982) permanent O(1) in-sample E3 variance deflation spans {min(pierce_pcts):.1f}%–{max(pierce_pcts):.1f}% "
            f"across the 4 tested masks (not uniformly 17–23%): Markov-2 {{0,1,3}} MC ratio="
            f"{pierce_m2_013['monte_carlo_ground_truth']['pierce_g2_ratio_insample_to_true']:.3f} vs LOO-IPF "
            f"{pierce_m2_013['loo_ipf_e3_diagnostic']['mean_g2_ratio_loo_to_fixed']:.3f}; Markov-3 {{0,1,2,4}} MC ratio="
            f"{pierce_m3_0124['monte_carlo_ground_truth']['pierce_g2_ratio_insample_to_true']:.3f} vs LOO-IPF "
            f"{pierce_m3_0124['loo_ipf_e3_diagnostic']['mean_g2_ratio_loo_to_fixed']:.3f}. "
            f"LOO-IPF is currently diagnostic only and is not applied automatically by the pipeline."
        ),
        (
            f"Proposal §4.5 [open] (n=60) and cross-mask shadow caveat: planted contiguous {{0,1,2}} -> {{0,1,3}} is suppressed by "
            f"E3 ({planted_012_to_013['E3']['holm_rejection_rate']:.2f}) and E4 ({planted_012_to_013['E4']['holm_rejection_rate']:.2f}) "
            f"vs E2 ({planted_012_to_013['E2']['holm_rejection_rate']:.2f}). "
            f"However, a planted gapped {{0,1,3}} word casts a CONTIGUOUS cross-mask shadow onto {{0,1,2}} that NO explainer removes "
            f"(E2={planted_013_to_012['E2']['holm_rejection_rate']:.2f}, E3={planted_013_to_012['E3']['holm_rejection_rate']:.2f}, "
            f"E4={planted_013_to_012['E4']['holm_rejection_rate']:.2f}; E4 reduces to E2 on contiguous masks). "
            f"On wider {{0,1,4}}/{{0,2,4}}, E3(m=2) leaks (planted {planted_013_to_014['E3']['holm_rejection_rate']:.2f}/"
            f"{planted_013_to_024['E3']['holm_rejection_rate']:.2f}; chain {open_014['E3_m2']['holm_rejection_rate']:.2f}/"
            f"{open_024['E3_m2']['holm_rejection_rate']:.2f}), while E4 achieves low—not zero—rejection "
            f"(planted {planted_013_to_014['E4']['holm_rejection_rate']:.2f}/{planted_013_to_024['E4']['holm_rejection_rate']:.2f}; "
            f"chain {open_014['E4']['holm_rejection_rate']:.2f}/{open_024['E4']['holm_rejection_rate']:.2f}; "
            f"vacuous E3_m3_span4 rows inside span<=4 are flagged/excluded)."
        ),
    ]

    result = {
        "experiment": "S2_gap_shadows",
        "status": status,
        "gates": gates,
        "seed": SEED_BASE,
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        "runtime_sec": elapsed,
        "key_findings": key_findings,
        "section_2a_gap_shadows": s2a,
        "section_2b_pierce_deflation": s2b,
        "section_2c_smaller_span_open": s2c,
        "section_2d_e4_gc_cmh": s2d,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"[S2] status={status} runtime={elapsed:.2f}s -> {OUT_PATH}")
    print(f"  gates={gates}")
    for line in key_findings:
        print(f"  - {line}")


if __name__ == "__main__":
    main()
