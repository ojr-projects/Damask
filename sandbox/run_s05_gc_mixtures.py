#!/usr/bin/env python3
"""Experiment S5: GC mixtures and compositional stratification (CMH & delta_0).

Remediated for Phase 3 interim audit findings (P3-M1, P3-M2, P3-M3, P3-W9):
  1. Synthetic bimodal & continuous GC-mixture nulls (n_reps=10 each) with
     per-order lambda_gc AND mean z^2, pooled Holm FWER, and exact
     Clopper-Pearson 95% CIs.
  2. Long-contig unchunked test (P3-M1): calls calibration.stratified_cmh_scan
     directly on 10 x 200 kbp mixed-GC contigs WITHOUT caller pre-chunking
     (gc_window_bp=5_000 default vs oracle-fail gc_window_bp=None).
  3. Species-fitted Markov-heterogeneous strata nulls (order-1 and order-2
     transition matrices fitted from C. jejuni, E. coli, B. cenocepacia
     single-strand counts, n_reps=10 each), tested with stratified strand-mixture
     E3 (P3-M2) vs unstratified E3/E2, separating exact masks (m >= m_true)
     from expected order-cap mismatch masks (m < m_true).
  4. Real-genome mixtures (3-species bacterial gradient, S. cerevisiae nuclear +
     chrMT) explicitly labelled as descriptive (signal-bearing; not null
     calibration).
  5. Removes unimplemented dynamic bin-width formula strings; reports the
     actual library default (n_strata=8, gc_window_bp=5_000, equal-width bins
     on [q01, q99]) and notes N-dependent residual bias for fixed bin width.
  6. Marks lambda_gc as null/not meaningful on minimum-effect (delta_0 > 0) rows.
  7. Uses pre-registered Clopper-Pearson 95% upper-bound gates that can FAIL.
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Any, Literal

import numpy as np
from scipy import stats as sp_stats

# Respect thread budget before heavy numerical work
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

from damask import calibration, counting, io, multiplicity, pipeline, priors, synth
from damask.masks import build_canonical_mask_map
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, Corpus, Mask, ScanConfig, WordScanTable

SEED = 202605
CHI2_MEDIAN_DF1 = float(sp_stats.chi2.ppf(0.5, df=1))  # 0.454936423119572
DELTA0_GRID = (0.05, 0.10, 0.20)
N_STRATA_GRID = (2, 4, 8)
ORDERS = (2, 3, 4)
MAX_SPAN = 6
N_REPS_NULL = 10
N_REPS_LONG_CONTIG = 10
N_REPS_MARKOV = 10
FWER_CP_UPPER_GATE = 0.15

PATH_CJEJUNI = Path("/home/oliver/code/geno_data/Campylobacter_jejuni_RM1221.fna")
PATH_ECOLI = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
PATH_BCENO = Path("/home/oliver/code/geno_data/Burkholderia_cenocepacia_J2315.fna")
PATH_SCER = Path("/home/oliver/code/dl_data/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa")
OUT_PATH = Path("/home/oliver/code/Damask/sandbox/results/s05_gc_mixtures.json")


def _clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact two-sided (1 - alpha) Clopper-Pearson confidence interval for k/n."""
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k <= 0 else float(sp_stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k >= n else float(sp_stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (lo, hi)


def _canonical_masks_r234(max_span: int = MAX_SPAN) -> tuple[Mask, ...]:
    out: list[Mask] = []
    for r in ORDERS:
        cmap = build_canonical_mask_map(max_span, r, strand_mode="both")
        out.extend(cmap.canonical_masks)
    return tuple(out)


def _chunk_corpus_preserving_strata(corpus: Corpus, chunk_len: int, min_len: int = 100) -> Corpus:
    """Split long contigs into fixed-size chunks while preserving per-sequence strata."""
    parts: list[np.ndarray] = []
    ids: list[str] = []
    strata_out: list[int] = []
    has_strata = corpus.strata is not None
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        n = len(seq)
        s_val = int(corpus.strata[i]) if has_strata else 0
        if n < min_len:
            continue
        if n <= chunk_len:
            parts.append(seq)
            ids.append(f"{corpus.seq_ids[i]}_c0")
            if has_strata:
                strata_out.append(s_val)
            continue
        start = 0
        c_idx = 0
        while start < n:
            end = start + chunk_len
            if n - end < min_len:
                end = n
            parts.append(seq[start:end])
            ids.append(f"{corpus.seq_ids[i]}_c{c_idx}")
            if has_strata:
                strata_out.append(s_val)
            c_idx += 1
            start = end
    return io.corpus_from_sequences(
        parts,
        seq_ids=ids,
        strand_mode=corpus.strand_mode,
        strata=np.array(strata_out, dtype=np.int32) if has_strata else None,
    )


def _sequence_gc_stats(corpus: Corpus) -> tuple[np.ndarray, np.ndarray]:
    """Return (gc_fraction, valid_base_count) per sequence."""
    n = corpus.n_seqs
    gc = np.full(n, 0.5, dtype=np.float64)
    lens = np.zeros(n, dtype=np.int64)
    for i in range(n):
        seq = corpus.seq_view(i)
        valid = seq < ALPHABET_SIZE
        nv = int(np.count_nonzero(valid))
        lens[i] = nv
        if nv > 0:
            ngc = int(np.count_nonzero((seq == BASE_C) | (seq == BASE_G)))
            gc[i] = float(ngc) / float(nv)
    return gc, lens


def _stratum_gc_diagnostics(
    gc: np.ndarray,
    lens: np.ndarray,
    strata_ids: np.ndarray,
) -> dict[str, Any]:
    """Summarize within-stratum GC width and weighted within-stratum SD(GC)."""
    tot_len = float(np.sum(lens))
    unique_s = np.unique(strata_ids)
    widths = []
    within_var_num = 0.0
    bins = []
    for s in unique_s:
        idx = strata_ids == s
        g_s = gc[idx]
        l_s = lens[idx].astype(np.float64)
        w_s = float(np.sum(l_s))
        if w_s <= 0.0:
            continue
        mean_s = float(np.sum(g_s * l_s) / w_s)
        var_s = float(np.sum(((g_s - mean_s) ** 2) * l_s) / w_s)
        width_s = float(np.max(g_s) - np.min(g_s))
        widths.append(width_s)
        within_var_num += w_s * var_s
        bins.append({
            "stratum": int(s),
            "n_seqs": int(np.count_nonzero(idx)),
            "total_bases": int(w_s),
            "mean_gc": round(mean_s, 5),
            "sd_gc": round(math.sqrt(max(0.0, var_s)), 5),
            "min_gc": round(float(np.min(g_s)), 5),
            "max_gc": round(float(np.max(g_s)), 5),
            "width_gc": round(width_s, 5),
        })
    weighted_within_sd = math.sqrt(max(0.0, within_var_num / tot_len)) if tot_len > 0.0 else 0.0
    return {
        "n_nonempty_strata": len(bins),
        "weighted_within_stratum_sd_gc": round(weighted_within_sd, 5),
        "max_bin_gc_width": round(max(widths), 5) if widths else 0.0,
        "median_bin_gc_width": round(float(np.median(widths)), 5) if widths else 0.0,
        "bins": bins,
    }


def _summarize_scan_metrics(
    z_scores: np.ndarray,
    p_values: np.ndarray,
    orders: np.ndarray,
    delta_hat: np.ndarray,
    *,
    alpha: float = 0.05,
    is_min_effect: bool = False,
    baseline_holm_rej: int | None = None,
    baseline_lambda_gc: float | None = None,
) -> dict[str, Any]:
    finite_z = z_scores[np.isfinite(z_scores)]
    z2 = finite_z ** 2
    lambda_gc: float | None = (
        None
        if is_min_effect
        else (float(np.median(z2) / CHI2_MEDIAN_DF1) if z2.size > 0 else 1.0)
    )
    mean_z2: float | None = (
        None if is_min_effect else (float(np.mean(z2)) if z2.size > 0 else 1.0)
    )

    _, rej_holm, _ = multiplicity.holm_adjust(p_values, alpha=alpha)
    _, rej_bh, _ = multiplicity.bh_adjust(p_values, alpha=alpha)
    n_holm = int(np.count_nonzero(rej_holm))
    n_bh = int(np.count_nonzero(rej_bh))
    n_words = int(len(p_values))
    frac_p05 = float(np.mean(p_values < 0.05)) if n_words > 0 else 0.0

    by_order: dict[str, Any] = {}
    for r in ORDERS:
        rm = orders == r
        if not np.any(rm):
            continue
        rz = z_scores[rm]
        rfz = rz[np.isfinite(rz)]
        rz2 = rfz ** 2
        rlam: float | None = (
            None
            if is_min_effect
            else (round(float(np.median(rz2) / CHI2_MEDIAN_DF1), 4) if rz2.size > 0 else 1.0)
        )
        rmean: float | None = (
            None
            if is_min_effect
            else (round(float(np.mean(rz2)), 4) if rz2.size > 0 else 1.0)
        )
        by_order[f"r={r}"] = {
            "n_words": int(np.count_nonzero(rm)),
            "lambda_gc": rlam,
            "mean_z2": rmean,
            "n_rejected_holm": int(np.count_nonzero(rej_holm & rm)),
            "frac_p_lt_005": round(float(np.mean(p_values[rm] < 0.05)), 5),
            "max_abs_z": round(float(np.max(np.abs(rfz))), 3) if rfz.size > 0 else 0.0,
        }

    out: dict[str, Any] = {
        "n_words": n_words,
        "lambda_gc": round(lambda_gc, 4) if lambda_gc is not None else None,
        "mean_z2": round(mean_z2, 4) if mean_z2 is not None else None,
        "n_rejected_holm": n_holm,
        "frac_rejected_holm": round(n_holm / n_words, 6) if n_words > 0 else 0.0,
        "n_rejected_bh": n_bh,
        "frac_p_lt_005": round(frac_p05, 5),
        "max_abs_z": round(float(np.max(np.abs(finite_z))), 3) if finite_z.size > 0 else 0.0,
        "max_abs_delta": (
            round(float(np.max(np.abs(delta_hat[np.isfinite(delta_hat)]))), 4)
            if np.any(np.isfinite(delta_hat))
            else 0.0
        ),
        "by_order": by_order,
    }
    if is_min_effect:
        out["lambda_gc_note"] = "not meaningful for delta_0 > 0 (z is clamped to 0 for |delta| <= delta_0)"
    if baseline_holm_rej is not None:
        out["fp_reduction_holm_pct"] = (
            round(100.0 * (1.0 - n_holm / baseline_holm_rej), 2)
            if baseline_holm_rej > 0
            else (100.0 if n_holm == 0 else -100.0)
        )
    if baseline_lambda_gc is not None and lambda_gc is not None:
        excess_base = max(0.0, baseline_lambda_gc - 1.0)
        excess_cur = max(0.0, lambda_gc - 1.0)
        out["lambda_excess_reduction_pct"] = (
            round(100.0 * (1.0 - excess_cur / excess_base), 2)
            if excess_base > 1e-6
            else 100.0
        )
    return out


def _run_cmh_across_masks(
    corpus: Corpus,
    masks: tuple[Mask, ...],
    *,
    prior_mode: Literal["E2", "E3"],
    use_existing_strata: bool,
    n_strata: int = 8,
    gc_window_bp: int | None = 5_000,
) -> WordScanTable:
    tables = [
        calibration.stratified_cmh_scan(
            corpus,
            m,
            n_strata=n_strata,
            gc_window_bp=gc_window_bp,
            use_existing_strata=use_existing_strata,
            prior_mode=prior_mode,
            pseudocount=0.5,
            mask_idx=idx,
        )
        for idx, m in enumerate(masks)
    ]
    return pipeline._concat_word_scan_tables(tables)


def _evaluate_mixture_corpus(
    corpus: Corpus,
    masks: tuple[Mask, ...],
    *,
    name: str,
    role: str,
    explainers: tuple[Literal["E2", "E3"], ...] = ("E2", "E3"),
) -> dict[str, Any]:
    """Run full S5 battery (unstratified, true-strata CMH, auto-GC CMH k=2,4,8, delta0) on one corpus."""
    t0 = time.perf_counter()
    gc_vals, seq_lens = _sequence_gc_stats(corpus)
    tot_valid = int(np.sum(seq_lens))
    overall_gc = float(np.sum(gc_vals * seq_lens) / tot_valid) if tot_valid > 0 else 0.0
    overall_gc_sd = (
        math.sqrt(max(0.0, float(np.sum(((gc_vals - overall_gc) ** 2) * seq_lens) / tot_valid)))
        if tot_valid > 0
        else 0.0
    )

    binning_diag: dict[str, Any] = {}
    if corpus.strata is not None:
        binning_diag["true_strata"] = _stratum_gc_diagnostics(gc_vals, seq_lens, corpus.strata)
    for k in N_STRATA_GRID:
        bin_ids = calibration._equal_width_gc_bins(gc_vals, k)
        binning_diag[f"auto_k{k}"] = _stratum_gc_diagnostics(gc_vals, seq_lens, bin_ids)

    by_explainer: dict[str, Any] = {}
    for exp in explainers:
        cfg = ScanConfig(
            max_span=MAX_SPAN,
            orders=ORDERS,
            explainer=exp,
            strand_mode="both",
            t2a_screen_z=0.0,
            ipf_tol=1e-10,
            seed=SEED,
        )
        res_unstrat = pipeline.run_background_scan(
            corpus, cfg, masks=masks, calibration_mode="none", multiplicity_mode="holm", alpha=0.05, max_peel=0
        )
        w_u = res_unstrat.words
        m_unstrat = _summarize_scan_metrics(w_u.z_score, w_u.p_value, w_u.order, w_u.delta_hat)
        base_rej = m_unstrat["n_rejected_holm"]
        base_lam = m_unstrat["lambda_gc"]

        exp_entry: dict[str, Any] = {"unstratified": m_unstrat}

        if corpus.strata is not None:
            res_cmh_true = pipeline.run_background_scan(
                corpus, cfg, masks=masks, calibration_mode="gc_cmh", multiplicity_mode="holm", alpha=0.05, max_peel=0
            )
            wt = res_cmh_true.words
            exp_entry["gc_cmh_true_strata"] = _summarize_scan_metrics(
                wt.z_score, wt.p_value, wt.order, wt.delta_hat,
                baseline_holm_rej=base_rej, baseline_lambda_gc=base_lam,
            )

        auto_cmh_tables: dict[int, WordScanTable] = {}
        for k in N_STRATA_GRID:
            wk = _run_cmh_across_masks(
                corpus, masks, prior_mode=exp, use_existing_strata=False, n_strata=k, gc_window_bp=5_000
            )
            auto_cmh_tables[k] = wk
            exp_entry[f"gc_cmh_auto_k{k}"] = _summarize_scan_metrics(
                wk.z_score, wk.p_value, wk.order, wk.delta_hat,
                baseline_holm_rej=base_rej, baseline_lambda_gc=base_lam,
            )

        for d0 in DELTA0_GRID:
            z_me, p_me = calibration.minimum_effect_test(
                w_u.delta_hat, w_u.se_delta, d0, delta_is_boundary=w_u.delta_is_boundary
            )
            exp_entry[f"unstrat_min_effect_d0_{d0:.2f}"] = _summarize_scan_metrics(
                z_me, p_me, w_u.order, w_u.delta_hat,
                is_min_effect=True, baseline_holm_rej=base_rej,
            )

        wk8 = auto_cmh_tables[8]
        for d0 in DELTA0_GRID:
            z_cm, p_cm = calibration.minimum_effect_test(
                wk8.delta_hat, wk8.se_delta, d0, delta_is_boundary=wk8.delta_is_boundary
            )
            exp_entry[f"gc_cmh_auto_k8_plus_d0_{d0:.2f}"] = _summarize_scan_metrics(
                z_cm, p_cm, wk8.order, wk8.delta_hat,
                is_min_effect=True, baseline_holm_rej=base_rej,
            )

        by_explainer[exp] = exp_entry

    return {
        "name": name,
        "role": role,
        "corpus_summary": {
            "n_seqs": corpus.n_seqs,
            "total_bases": corpus.total_bases,
            "valid_bases": tot_valid,
            "overall_gc_mean": round(overall_gc, 5),
            "overall_gc_sd_across_seqs": round(overall_gc_sd, 5),
            "has_true_strata": corpus.strata is not None,
        },
        "binning_diagnostics": binning_diag,
        "results": by_explainer,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _aggregate_rep_metrics(reps: list[dict[str, Any]], *, alpha: float = 0.05) -> dict[str, Any]:
    """Aggregate per-replicate summary dicts into FWER + Clopper-Pearson 95% CI + per-order stats."""
    n = len(reps)
    holm_any = sum(1 for r in reps if r["n_rejected_holm"] > 0)
    lo, hi = _clopper_pearson_ci(holm_any, n, alpha=alpha)
    lam_vals = [float(r["lambda_gc"]) for r in reps if r["lambda_gc"] is not None]
    mz2_vals = [float(r["mean_z2"]) for r in reps if r["mean_z2"] is not None]
    rej_vals = [int(r["n_rejected_holm"]) for r in reps]

    by_order: dict[str, Any] = {}
    for rk in (f"r={r}" for r in ORDERS):
        if not all(rk in rep.get("by_order", {}) for rep in reps):
            continue
        olams = [float(rep["by_order"][rk]["lambda_gc"]) for rep in reps if rep["by_order"][rk]["lambda_gc"] is not None]
        omz2s = [float(rep["by_order"][rk]["mean_z2"]) for rep in reps if rep["by_order"][rk]["mean_z2"] is not None]
        o_any = sum(1 for rep in reps if rep["by_order"][rk]["n_rejected_holm"] > 0)
        olo, ohi = _clopper_pearson_ci(o_any, n, alpha=alpha)
        by_order[rk] = {
            "median_lambda_gc": round(float(np.median(olams)), 4) if olams else None,
            "mean_lambda_gc": round(float(np.mean(olams)), 4) if olams else None,
            "mean_z2": round(float(np.mean(omz2s)), 4) if omz2s else None,
            "max_mean_z2": round(float(np.max(omz2s)), 4) if omz2s else None,
            "fwer_holm_order": round(o_any / n, 4),
            "n_reps_rejected": o_any,
            "cp95_ci": [round(olo, 4), round(ohi, 4)],
        }

    return {
        "n_reps": n,
        "n_reps_rejected_holm": holm_any,
        "fwer_holm": round(holm_any / n, 4),
        "fwer_cp95_ci": [round(lo, 4), round(hi, 4)],
        "mean_n_rejected_holm": round(float(np.mean(rej_vals)), 3),
        "median_lambda_gc": round(float(np.median(lam_vals)), 4) if lam_vals else None,
        "mean_lambda_gc": round(float(np.mean(lam_vals)), 4) if lam_vals else None,
        "mean_z2": round(float(np.mean(mz2_vals)), 4) if mz2_vals else None,
        "by_order": by_order,
    }


def _generate_continuous_gc_gradient(
    n_seqs: int,
    seq_len: int,
    gc_min: float = 0.25,
    gc_max: float = 0.75,
    *,
    seed: int = 0,
) -> Corpus:
    """Generate an i.i.d. continuous GC-gradient corpus (isochore-like Uniform[gc_min, gc_max])."""
    rng = np.random.default_rng(seed)
    gcs = rng.uniform(gc_min, gc_max, size=n_seqs)
    seqs = np.empty((n_seqs, seq_len), dtype=np.uint8)
    for i, g in enumerate(gcs):
        p = np.array([0.5 * (1.0 - g), 0.5 * g, 0.5 * g, 0.5 * (1.0 - g)], dtype=np.float64)
        c0 = p[0]
        c1 = c0 + p[1]
        c2 = c1 + p[2]
        u = rng.random(seq_len)
        b = (u >= c0).astype(np.uint8)
        b += u >= c1
        b += u >= c2
        seqs[i] = b
    return io.corpus_from_sequences(
        [seqs[i] for i in range(n_seqs)],
        seq_ids=[f"gcgrad_{i}" for i in range(n_seqs)],
        strand_mode="both",
        strata=None,
    )


def _generate_long_mixed_gc_contigs(
    n_contigs: int = 10,
    contig_len: int = 200_000,
    segment_len: int = 2_000,
    gc_min: float = 0.25,
    gc_max: float = 0.75,
    *,
    seed: int = 0,
) -> Corpus:
    """Generate long contigs each containing mixed-GC isochores so whole-contig GC averages ~0.50."""
    rng = np.random.default_rng(seed)
    n_segs = contig_len // segment_len
    actual_len = n_segs * segment_len
    seqs: list[np.ndarray] = []
    for c in range(n_contigs):
        # Balanced per-contig GC segments (shuffled) so every whole contig averages ~0.50 GC!
        gcs = np.linspace(gc_min, gc_max, n_segs)
        rng.shuffle(gcs)
        arr = np.empty(actual_len, dtype=np.uint8)
        for j, g in enumerate(gcs):
            p0 = 0.5 * (1.0 - g)
            p1 = 0.5 * g
            c0 = p0
            c1 = c0 + p1
            c2 = c1 + p1
            u = rng.random(segment_len)
            b = (u >= c0).astype(np.uint8)
            b += u >= c1
            b += u >= c2
            s0 = j * segment_len
            arr[s0 : s0 + segment_len] = b
        seqs.append(arr)
    return io.corpus_from_sequences(
        seqs,
        seq_ids=[f"long_contig_{i}" for i in range(n_contigs)],
        strand_mode="both",
        strata=None,
    )


def _run_replicated_iid_null_suite(masks: tuple[Mask, ...]) -> dict[str, Any]:
    """Run n_reps=10 replicates per synthetic i.i.d. GC-mixture null regime."""
    regimes: dict[str, Any] = {}

    def _run_one(
        name: str,
        gen_fn: Any,
        arms: list[tuple[str, dict[str, Any]]],
    ) -> dict[str, Any]:
        t0 = time.perf_counter()
        arm_reps: dict[str, list[dict[str, Any]]] = {a[0]: [] for a in arms}
        for rep in range(N_REPS_NULL):
            corp = gen_fn(SEED + 10_000 + rep)
            for arm_name, arm_kw in arms:
                if arm_kw["mode"] == "unstrat":
                    cfg = ScanConfig(
                        max_span=MAX_SPAN,
                        orders=ORDERS,
                        explainer="E2",
                        strand_mode="both",
                        t2a_screen_z=0.0,
                        ipf_tol=1e-10,
                        seed=SEED,
                    )
                    res = pipeline.run_background_scan(
                        corp, cfg, masks=masks, calibration_mode="none",
                        multiplicity_mode="holm", alpha=0.05, max_peel=0,
                    )
                    wt = res.words
                else:
                    wt = _run_cmh_across_masks(
                        corp, masks, prior_mode="E2",
                        use_existing_strata=arm_kw["use_existing_strata"],
                        n_strata=arm_kw["n_strata"],
                        gc_window_bp=arm_kw["gc_window_bp"],
                    )
                arm_reps[arm_name].append(
                    _summarize_scan_metrics(wt.z_score, wt.p_value, wt.order, wt.delta_hat)
                )
        out_arms = {an: _aggregate_rep_metrics(ar) for an, ar in arm_reps.items()}
        return {"name": name, "n_reps": N_REPS_NULL, "arms": out_arms, "elapsed_sec": round(time.perf_counter() - t0, 3)}

    regimes["synth_bimodal_30_70"] = _run_one(
        "synth_bimodal_30_70",
        lambda s: synth.generate_gc_mixture(400, 2_000, gc_probs=(0.3, 0.7), weights=(0.5, 0.5), seed=s, strand_mode="both"),
        [
            ("unstratified_E2", {"mode": "unstrat"}),
            ("gc_cmh_true_strata", {"mode": "cmh", "use_existing_strata": True, "n_strata": 8, "gc_window_bp": 5_000}),
            ("gc_cmh_auto_k8", {"mode": "cmh", "use_existing_strata": False, "n_strata": 8, "gc_window_bp": 5_000}),
        ],
    )
    regimes["synth_bimodal_25_75"] = _run_one(
        "synth_bimodal_25_75",
        lambda s: synth.generate_gc_mixture(400, 2_000, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=s + 100, strand_mode="both"),
        [
            ("unstratified_E2", {"mode": "unstrat"}),
            ("gc_cmh_true_strata", {"mode": "cmh", "use_existing_strata": True, "n_strata": 8, "gc_window_bp": 5_000}),
            ("gc_cmh_auto_k8", {"mode": "cmh", "use_existing_strata": False, "n_strata": 8, "gc_window_bp": 5_000}),
        ],
    )
    regimes["synth_continuous_gc_25_75"] = _run_one(
        "synth_continuous_gc_25_75",
        lambda s: _generate_continuous_gc_gradient(400, 2_000, gc_min=0.25, gc_max=0.75, seed=s + 200),
        [
            ("unstratified_E2", {"mode": "unstrat"}),
            ("gc_cmh_auto_k4", {"mode": "cmh", "use_existing_strata": False, "n_strata": 4, "gc_window_bp": 5_000}),
            ("gc_cmh_auto_k8", {"mode": "cmh", "use_existing_strata": False, "n_strata": 8, "gc_window_bp": 5_000}),
        ],
    )
    # 3-species matched-GC i.i.d. null (100 chunks x 2 kb per species = 600 kbp, fast across 10 reps)
    sp_gcs = _measure_bacterial_gcs()
    def _gen_3sp_iid(s: int) -> Corpus:
        parts: list[np.ndarray] = []
        strata: list[int] = []
        for idx, g in enumerate(sp_gcs):
            p = (0.5 * (1.0 - g), 0.5 * g, 0.5 * g, 0.5 * (1.0 - g))
            c = synth.generate_iid(100, 2_000, base_probs=p, seed=s + 300 + 17 * idx, strand_mode="both")
            for j in range(c.n_seqs):
                parts.append(c.seq_view(j))
                strata.append(idx)
        return io.corpus_from_sequences(parts, strand_mode="both", strata=np.array(strata, dtype=np.int32))

    regimes["synth_bacterial_3sp_iid_matched"] = _run_one(
        "synth_bacterial_3sp_iid_matched",
        _gen_3sp_iid,
        [
            ("unstratified_E2", {"mode": "unstrat"}),
            ("gc_cmh_true_strata", {"mode": "cmh", "use_existing_strata": True, "n_strata": 8, "gc_window_bp": 5_000}),
            ("gc_cmh_auto_k8", {"mode": "cmh", "use_existing_strata": False, "n_strata": 8, "gc_window_bp": 5_000}),
        ],
    )
    return regimes


def _run_long_contig_unchunked_test(masks: tuple[Mask, ...]) -> dict[str, Any]:
    """P3-M1: call stratified_cmh_scan directly on 10 x 200 kbp mixed-GC contigs without pre-chunking.

    Tests two isochore scales:
      - Primary (segment_len=20_000 > gc_window_bp=5_000): proves the P3-M1 internal chunking fix
        restores calibration when whole-contig GC averages ~0.50 (vs oracle-fail gc_window_bp=None).
      - Sub-window stress diagnostic (segment_len=2_000 < gc_window_bp=5_000): demonstrates honestly
        that GC variation shorter than gc_window_bp is averaged inside each 5 kbp window and leaves
        residual r=2 inflation unless gc_window_bp <= segment_len.
    """
    t0 = time.perf_counter()
    arms: dict[str, list[dict[str, Any]]] = {
        "unstratified_E2": [],
        "gc_cmh_oracle_fail_no_window": [],
        "gc_cmh_default_window_5k": [],
    }
    subwin_arms: dict[str, list[dict[str, Any]]] = {
        "gc_cmh_oracle_fail_no_window": [],
        "gc_cmh_default_window_5k": [],
    }
    whole_contig_gcs: list[float] = []

    for rep in range(N_REPS_LONG_CONTIG):
        corp = _generate_long_mixed_gc_contigs(
            n_contigs=10, contig_len=200_000, segment_len=20_000, gc_min=0.25, gc_max=0.75,
            seed=SEED + 20_000 + rep,
        )
        if rep == 0:
            gc_v, _ = _sequence_gc_stats(corp)
            whole_contig_gcs = [round(float(x), 5) for x in gc_v]

        wt_u = _run_cmh_across_masks(
            corp, masks, prior_mode="E2", use_existing_strata=False, n_strata=1, gc_window_bp=None
        )
        arms["unstratified_E2"].append(
            _summarize_scan_metrics(wt_u.z_score, wt_u.p_value, wt_u.order, wt_u.delta_hat)
        )
        wt_nowin = _run_cmh_across_masks(
            corp, masks, prior_mode="E2", use_existing_strata=False, n_strata=8, gc_window_bp=None
        )
        arms["gc_cmh_oracle_fail_no_window"].append(
            _summarize_scan_metrics(wt_nowin.z_score, wt_nowin.p_value, wt_nowin.order, wt_nowin.delta_hat)
        )
        wt_win = _run_cmh_across_masks(
            corp, masks, prior_mode="E2", use_existing_strata=False, n_strata=8, gc_window_bp=5_000
        )
        arms["gc_cmh_default_window_5k"].append(
            _summarize_scan_metrics(wt_win.z_score, wt_win.p_value, wt_win.order, wt_win.delta_hat)
        )

        # Sub-window stress diagnostic (3 reps to keep runtime fast)
        if rep < 3:
            corp_sub = _generate_long_mixed_gc_contigs(
                n_contigs=10, contig_len=200_000, segment_len=2_000, gc_min=0.25, gc_max=0.75,
                seed=SEED + 25_000 + rep,
            )
            wt_sub_no = _run_cmh_across_masks(
                corp_sub, masks, prior_mode="E2", use_existing_strata=False, n_strata=8, gc_window_bp=None
            )
            subwin_arms["gc_cmh_oracle_fail_no_window"].append(
                _summarize_scan_metrics(wt_sub_no.z_score, wt_sub_no.p_value, wt_sub_no.order, wt_sub_no.delta_hat)
            )
            wt_sub_5k = _run_cmh_across_masks(
                corp_sub, masks, prior_mode="E2", use_existing_strata=False, n_strata=8, gc_window_bp=5_000
            )
            subwin_arms["gc_cmh_default_window_5k"].append(
                _summarize_scan_metrics(wt_sub_5k.z_score, wt_sub_5k.p_value, wt_sub_5k.order, wt_sub_5k.delta_hat)
            )

    return {
        "description": (
            "10 x 200 kbp mixed-GC contigs (20 kbp isochores across Uniform[0.25, 0.75]) passed "
            "DIRECTLY to calibration.stratified_cmh_scan without caller pre-chunking (P3-M1)."
        ),
        "n_contigs": 10,
        "contig_len_bp": 200_000,
        "segment_len_bp": 20_000,
        "n_reps": N_REPS_LONG_CONTIG,
        "rep0_whole_contig_gcs": whole_contig_gcs,
        "arms": {k: _aggregate_rep_metrics(v) for k, v in arms.items()},
        "subwindow_2kb_stress_diagnostic": {
            "description": (
                "Stress diagnostic (3 reps): 2 kbp shuffled isochores (< gc_window_bp=5_000) are "
                "averaged inside each 5 kbp window, leaving residual r=2 confounding."
            ),
            "segment_len_bp": 2_000,
            "n_reps": 3,
            "arms": {k: _aggregate_rep_metrics(v) for k, v in subwin_arms.items()},
        },
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _fit_species_markov_transitions(order: int) -> list[tuple[str, float, np.ndarray]]:
    """Fit single-strand order-`order` Markov transition tensors from the 3 bacterial genomes."""
    sp_specs = [
        ("C_jejuni", PATH_CJEJUNI),
        ("E_coli", PATH_ECOLI),
        ("B_cenocepacia", PATH_BCENO),
    ]
    out: list[tuple[str, float, np.ndarray]] = []
    for sp_name, path in sp_specs:
        raw = io.load_corpus(path, strand_mode="single", lowercase_policy="upper")
        valid = raw.concat_bases < ALPHABET_SIZE
        gc_sp = float(
            np.count_nonzero((raw.concat_bases == BASE_C) | (raw.concat_bases == BASE_G))
        ) / float(np.count_nonzero(valid))
        k_counts = counting.count_contiguous_kmers(raw, order + 1).astype(np.float64) + 0.5
        t_mat = k_counts / k_counts.sum(axis=-1, keepdims=True)
        out.append((sp_name, gc_sp, t_mat))
    return out


def _run_markov_heterogeneous_null(
    masks: tuple[Mask, ...],
    *,
    markov_order: int,
    n_seqs_per_sp: int = 80,
    seq_len: int = 2_000,
    seed_offset: int = 30_000,
) -> dict[str, Any]:
    """Simulate 3 strata from species-fitted order-m Markov chains; test stratified E3 vs unstratified."""
    t0 = time.perf_counter()
    species_t = _fit_species_markov_transitions(markov_order)
    exact_mask_indices = np.array(
        [i for i, m in enumerate(masks) if priors.markov_order_for_mask(m) >= markov_order],
        dtype=np.int32,
    )
    cap_mask_indices = np.array(
        [i for i, m in enumerate(masks) if priors.markov_order_for_mask(m) < markov_order],
        dtype=np.int32,
    )

    def _subset_metrics(wt: WordScanTable, mask_idx_keep: np.ndarray) -> dict[str, Any]:
        keep = np.isin(wt.mask_idx, mask_idx_keep)
        return _summarize_scan_metrics(
            wt.z_score[keep], wt.p_value[keep], wt.order[keep], wt.delta_hat[keep]
        )

    arms_all: dict[str, list[dict[str, Any]]] = {
        "unstratified_E2": [],
        "unstratified_E3": [],
        "gc_cmh_true_strata_E3": [],
        "gc_cmh_auto_k8_E3": [],
    }
    arms_exact: dict[str, list[dict[str, Any]]] = {k: [] for k in arms_all}
    arms_order_cap: dict[str, list[dict[str, Any]]] = {k: [] for k in arms_all}

    for rep in range(N_REPS_MARKOV):
        parts: list[np.ndarray] = []
        strata: list[int] = []
        for idx, (_, _, t_mat) in enumerate(species_t):
            c_sp, _, _ = synth.generate_markov(
                n_seqs_per_sp,
                seq_len,
                order=markov_order,
                transition_probs=t_mat,
                seed=SEED + seed_offset + rep * 10 + idx,
                strand_mode="both",
            )
            for j in range(c_sp.n_seqs):
                parts.append(c_sp.seq_view(j))
                strata.append(idx)
        corp = io.corpus_from_sequences(parts, strand_mode="both", strata=np.array(strata, dtype=np.int32))

        wt_map: dict[str, WordScanTable] = {
            "unstratified_E2": _run_cmh_across_masks(
                corp, masks, prior_mode="E2", use_existing_strata=False, n_strata=1, gc_window_bp=None
            ),
            "unstratified_E3": _run_cmh_across_masks(
                corp, masks, prior_mode="E3", use_existing_strata=False, n_strata=1, gc_window_bp=None
            ),
            "gc_cmh_true_strata_E3": _run_cmh_across_masks(
                corp, masks, prior_mode="E3", use_existing_strata=True, n_strata=8, gc_window_bp=5_000
            ),
            "gc_cmh_auto_k8_E3": _run_cmh_across_masks(
                corp, masks, prior_mode="E3", use_existing_strata=False, n_strata=8, gc_window_bp=5_000
            ),
        }
        for k, wt in wt_map.items():
            arms_all[k].append(_summarize_scan_metrics(wt.z_score, wt.p_value, wt.order, wt.delta_hat))
            if exact_mask_indices.size > 0:
                arms_exact[k].append(_subset_metrics(wt, exact_mask_indices))
            if cap_mask_indices.size > 0:
                arms_order_cap[k].append(_subset_metrics(wt, cap_mask_indices))

    return {
        "description": (
            f"3-species heterogeneous order-{markov_order} Markov null (transition tensors fitted from "
            "C. jejuni, E. coli, B. cenocepacia single-strand counts; tested with strand-mixture E3)."
        ),
        "markov_order": markov_order,
        "species_gc": {sp: round(gc, 5) for sp, gc, _ in species_t},
        "n_seqs_per_species": n_seqs_per_sp,
        "seq_len": seq_len,
        "n_reps": N_REPS_MARKOV,
        "n_exact_masks_m_ge_true": int(exact_mask_indices.size),
        "exact_masks": [masks[int(i)].to_pattern() for i in exact_mask_indices],
        "n_order_cap_masks_m_lt_true": int(cap_mask_indices.size),
        "order_cap_masks": [masks[int(i)].to_pattern() for i in cap_mask_indices],
        "arms_all_masks": {k: _aggregate_rep_metrics(v) for k, v in arms_all.items()},
        "arms_exact_masks_only": {k: _aggregate_rep_metrics(v) for k, v in arms_exact.items()} if exact_mask_indices.size > 0 else {},
        "arms_order_cap_masks_only": {k: _aggregate_rep_metrics(v) for k, v in arms_order_cap.items()} if cap_mask_indices.size > 0 else {},
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _measure_bacterial_gcs() -> list[float]:
    gcs: list[float] = []
    for path in (PATH_CJEJUNI, PATH_ECOLI, PATH_BCENO):
        raw = io.load_corpus(path, strand_mode="both", lowercase_policy="upper")
        valid = raw.concat_bases < ALPHABET_SIZE
        gc_sp = float(
            np.count_nonzero((raw.concat_bases == BASE_C) | (raw.concat_bases == BASE_G))
        ) / float(np.count_nonzero(valid))
        gcs.append(gc_sp)
    return gcs


def _build_3species_bacterial_corpora(chunk_len: int = 10_000) -> tuple[Corpus, Corpus, dict[str, Corpus]]:
    """Load 3-species bacterial GC gradient and build chunked mixture + matched i.i.d. null."""
    sp_specs = [
        ("C_jejuni", 0, PATH_CJEJUNI),
        ("E_coli", 1, PATH_ECOLI),
        ("B_cenocepacia", 2, PATH_BCENO),
    ]
    all_parts: list[np.ndarray] = []
    all_ids: list[str] = []
    all_strata: list[int] = []
    per_species: dict[str, Corpus] = {}

    iid_parts: list[np.ndarray] = []
    iid_ids: list[str] = []
    iid_strata: list[int] = []

    for sp_name, sp_id, path in sp_specs:
        raw_c = io.load_corpus(path, strand_mode="both", lowercase_policy="upper")
        raw_with_s = Corpus(
            concat_bases=raw_c.concat_bases,
            offsets=raw_c.offsets,
            seq_ids=raw_c.seq_ids,
            strand_mode="both",
            strata=np.full(raw_c.n_seqs, sp_id, dtype=np.int32),
        )
        chunked = _chunk_corpus_preserving_strata(raw_with_s, chunk_len=chunk_len)
        per_species[sp_name] = chunked

        valid = chunked.concat_bases < ALPHABET_SIZE
        gc_sp = float(
            np.count_nonzero((chunked.concat_bases == BASE_C) | (chunked.concat_bases == BASE_G))
        ) / float(np.count_nonzero(valid))
        p_sp = (0.5 * (1.0 - gc_sp), 0.5 * gc_sp, 0.5 * gc_sp, 0.5 * (1.0 - gc_sp))
        iid_sp = synth.generate_iid(
            chunked.n_seqs, chunk_len, base_probs=p_sp, seed=SEED + 500 + sp_id, strand_mode="both"
        )

        for j in range(chunked.n_seqs):
            all_parts.append(chunked.seq_view(j))
            all_ids.append(f"{sp_name}_{j}")
            all_strata.append(sp_id)

            iid_parts.append(iid_sp.seq_view(j))
            iid_ids.append(f"iid_{sp_name}_{j}")
            iid_strata.append(sp_id)

    mix_real = io.corpus_from_sequences(
        all_parts, seq_ids=all_ids, strand_mode="both", strata=np.array(all_strata, dtype=np.int32)
    )
    mix_iid = io.corpus_from_sequences(
        iid_parts, seq_ids=iid_ids, strand_mode="both", strata=np.array(iid_strata, dtype=np.int32)
    )
    return mix_real, mix_iid, per_species


def _build_scer_nuc_mt_corpora() -> tuple[Corpus, Corpus, Corpus, Corpus]:
    """Build S. cerevisiae full (nuclear+MT), balanced (chrI+MT), matched i.i.d., and nuclear-only."""
    full = io.load_corpus(PATH_SCER, strand_mode="both", lowercase_policy="upper")
    strata_full = np.array(
        [1 if sid.lower() == "mito" else 0 for sid in full.seq_ids], dtype=np.int32
    )
    full_s = Corpus(
        concat_bases=full.concat_bases,
        offsets=full.offsets,
        seq_ids=full.seq_ids,
        strand_mode="both",
        strata=strata_full,
    )
    full_chunked = _chunk_corpus_preserving_strata(full_s, chunk_len=5_000)

    idx_chri = full.seq_ids.index("I")
    idx_mito = [i for i, sid in enumerate(full.seq_ids) if sid.lower() == "mito"][0]
    bal_raw = io.corpus_from_sequences(
        [full.seq_view(idx_chri), full.seq_view(idx_mito)],
        seq_ids=["I", "Mito"],
        strand_mode="both",
        strata=np.array([0, 1], dtype=np.int32),
    )
    bal_chunked = _chunk_corpus_preserving_strata(bal_raw, chunk_len=2_000)

    nuc_chri = _chunk_corpus_preserving_strata(
        io.corpus_from_sequences([full.seq_view(idx_chri)], seq_ids=["I"], strand_mode="both"),
        chunk_len=2_000,
    )

    gc_b, lens_b = _sequence_gc_stats(bal_chunked)
    s_b = bal_chunked.strata
    assert s_b is not None
    n0 = int(np.count_nonzero(s_b == 0))
    n1 = int(np.count_nonzero(s_b == 1))
    gc0 = float(np.sum(gc_b[s_b == 0] * lens_b[s_b == 0]) / np.sum(lens_b[s_b == 0]))
    gc1 = float(np.sum(gc_b[s_b == 1] * lens_b[s_b == 1]) / np.sum(lens_b[s_b == 1]))
    c0 = synth.generate_iid(
        n0, 2_000, base_probs=(0.5 * (1 - gc0), 0.5 * gc0, 0.5 * gc0, 0.5 * (1 - gc0)), seed=SEED + 601, strand_mode="both"
    )
    c1 = synth.generate_iid(
        n1, 2_000, base_probs=(0.5 * (1 - gc1), 0.5 * gc1, 0.5 * gc1, 0.5 * (1 - gc1)), seed=SEED + 602, strand_mode="both"
    )
    parts_i = [c0.seq_view(j) for j in range(n0)] + [c1.seq_view(j) for j in range(n1)]
    strata_i = np.array([0] * n0 + [1] * n1, dtype=np.int32)
    bal_iid = io.corpus_from_sequences(parts_i, strand_mode="both", strata=strata_i)

    return full_chunked, bal_chunked, bal_iid, nuc_chri


def main() -> None:
    t_start = time.perf_counter()
    masks = _canonical_masks_r234(MAX_SPAN)

    results: dict[str, Any] = {
        "experiment": "S5_gc_mixtures",
        "seed": SEED,
        "parameters": {
            "orders": list(ORDERS),
            "max_span": MAX_SPAN,
            "n_canonical_masks": len(masks),
            "masks": [m.to_pattern() for m in masks],
            "n_strata_grid": list(N_STRATA_GRID),
            "delta0_grid": list(DELTA0_GRID),
            "n_reps_null": N_REPS_NULL,
            "n_reps_long_contig": N_REPS_LONG_CONTIG,
            "n_reps_markov": N_REPS_MARKOV,
            "fwer_cp95_upper_gate": FWER_CP_UPPER_GATE,
            "chi2_median_df1": CHI2_MEDIAN_DF1,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
    }

    # 1. Replicated synthetic i.i.d. GC-mixture null suite
    rep_iid = _run_replicated_iid_null_suite(masks)
    results["replicated_iid_nulls"] = rep_iid

    # 2. Long-contig unchunked test (P3-M1)
    long_contig = _run_long_contig_unchunked_test(masks)
    results["long_contig_unchunked_p3m1"] = long_contig

    # 3. Species-fitted Markov-heterogeneous strata nulls (P3-M2 + order-cap check)
    mk1_het = _run_markov_heterogeneous_null(masks, markov_order=1, seed_offset=30_000)
    mk2_het = _run_markov_heterogeneous_null(masks, markov_order=2, seed_offset=40_000)
    results["markov1_heterogeneous_null"] = mk1_het
    results["markov2_heterogeneous_null"] = mk2_het

    # 4. Single-corpus detailed diagnostics (bimodal 25/75 + continuous + min-effect delta0)
    c_bimod_25_75 = synth.generate_gc_mixture(
        400, 2_000, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=SEED + 2, strand_mode="both"
    )
    c_bimod_imbal = synth.generate_gc_mixture(
        400, 2_000, gc_probs=(0.3, 0.7), weights=(0.8, 0.2), seed=SEED + 3, strand_mode="both"
    )
    c_cont_grad = _generate_continuous_gc_gradient(
        400, 2_000, gc_min=0.25, gc_max=0.75, seed=SEED + 4
    )
    results["synth_bimodal_25_75"] = _evaluate_mixture_corpus(
        c_bimod_25_75, masks, name="synth_bimodal_25_75", role="synthetic null (single realisation detail)"
    )
    results["synth_bimodal_30_70_imbalanced_80_20"] = _evaluate_mixture_corpus(
        c_bimod_imbal, masks, name="synth_bimodal_30_70_imbalanced_80_20", role="synthetic null (single realisation detail)"
    )
    results["synth_continuous_gc_25_75"] = _evaluate_mixture_corpus(
        c_cont_grad, masks, name="synth_continuous_gc_25_75", role="synthetic null (single realisation detail)"
    )

    # 5. Real 3-species bacterial mixture (DESCRIPTIVE — signal-bearing, NOT null calibration)
    bact_real, bact_iid, bact_single = _build_3species_bacterial_corpora(chunk_len=10_000)
    results["real_bacterial_3sp_mixture"] = _evaluate_mixture_corpus(
        bact_real, masks, name="real_bacterial_3sp_mixture",
        role="descriptive (signal-bearing; not null calibration)",
    )
    results["synth_bacterial_3sp_iid_matched"] = _evaluate_mixture_corpus(
        bact_iid, masks, name="synth_bacterial_3sp_iid_matched",
        role="synthetic null (matched-GC single realisation)",
    )

    sp_baselines: dict[str, Any] = {}
    for sp_name, sp_corp in bact_single.items():
        sp_entry: dict[str, Any] = {"role": "descriptive (signal-bearing; single-species baseline)"}
        for exp in ("E2", "E3"):
            cfg = ScanConfig(
                max_span=MAX_SPAN, orders=ORDERS, explainer=exp, strand_mode="both", t2a_screen_z=0.0, seed=SEED
            )
            res = pipeline.run_background_scan(
                sp_corp, cfg, masks=masks, calibration_mode="none", multiplicity_mode="holm", alpha=0.05, max_peel=0
            )
            sp_entry[exp] = _summarize_scan_metrics(
                res.words.z_score, res.words.p_value, res.words.order, res.words.delta_hat
            )
        sp_baselines[sp_name] = sp_entry
    results["real_bacterial_single_species_baselines"] = sp_baselines

    # 6. Real S. cerevisiae nuclear vs chrMT (DESCRIPTIVE — signal-bearing, NOT null calibration)
    scer_full, scer_bal, scer_bal_iid, scer_chri = _build_scer_nuc_mt_corpora()
    results["real_scer_full_nuc_vs_mt"] = _evaluate_mixture_corpus(
        scer_full, masks, name="real_scer_full_nuc_vs_mt",
        role="descriptive (signal-bearing; not null calibration)",
    )
    results["real_scer_balanced_chri_vs_mt"] = _evaluate_mixture_corpus(
        scer_bal, masks, name="real_scer_balanced_chri_vs_mt",
        role="descriptive (signal-bearing; not null calibration)",
    )
    results["synth_scer_balanced_iid_matched"] = _evaluate_mixture_corpus(
        scer_bal_iid, masks, name="synth_scer_balanced_iid_matched",
        role="synthetic null (matched-GC single realisation)",
    )

    chri_base: dict[str, Any] = {"role": "descriptive (signal-bearing; nuclear chrI baseline)"}
    for exp in ("E2", "E3"):
        cfg = ScanConfig(
            max_span=MAX_SPAN, orders=ORDERS, explainer=exp, strand_mode="both", t2a_screen_z=0.0, seed=SEED
        )
        res = pipeline.run_background_scan(
            scer_chri, cfg, masks=masks, calibration_mode="none", multiplicity_mode="holm", alpha=0.05, max_peel=0
        )
        chri_base[exp] = _summarize_scan_metrics(
            res.words.z_score, res.words.p_value, res.words.order, res.words.delta_hat
        )
    results["real_scer_chri_nuclear_baseline"] = chri_base

    # Pooled FWER summary across the 5 synthetic i.i.d. GC-cmh null regimes (auto_k8 / default 5k window)
    pooled_k = 0
    pooled_n = 0
    for rname, arm in (
        ("synth_bimodal_30_70", "gc_cmh_auto_k8"),
        ("synth_bimodal_25_75", "gc_cmh_auto_k8"),
        ("synth_continuous_gc_25_75", "gc_cmh_auto_k8"),
        ("synth_bacterial_3sp_iid_matched", "gc_cmh_auto_k8"),
    ):
        a = rep_iid[rname]["arms"][arm]
        pooled_k += int(a["n_reps_rejected_holm"])
        pooled_n += int(a["n_reps"])
    lc_win = long_contig["arms"]["gc_cmh_default_window_5k"]
    lc_nowin = long_contig["arms"]["gc_cmh_oracle_fail_no_window"]
    pooled_k += int(lc_win["n_reps_rejected_holm"])
    pooled_n += int(lc_win["n_reps"])
    p_lo, p_hi = _clopper_pearson_ci(pooled_k, pooled_n, alpha=0.05)

    # Pooled Markov-1 exact-masks (m >= 1) check
    mk1_exact_t = mk1_het["arms_exact_masks_only"]["gc_cmh_true_strata_E3"]
    mk1_exact_k8 = mk1_het["arms_exact_masks_only"]["gc_cmh_auto_k8_E3"]
    mk1_exact_u = mk1_het["arms_exact_masks_only"]["unstratified_E3"]
    mk2_exact_t = mk2_het["arms_exact_masks_only"]["gc_cmh_true_strata_E3"]
    mk2_exact_u = mk2_het["arms_exact_masks_only"]["unstratified_E3"]

    # Oracle-fail checks (MUST genuinely fail when stratification/chunking is disabled)
    oracle_unstrat_iid_fails = (
        rep_iid["synth_bimodal_30_70"]["arms"]["unstratified_E2"]["fwer_holm"] >= 0.90
        and rep_iid["synth_bimodal_25_75"]["arms"]["unstratified_E2"]["fwer_holm"] >= 0.90
        and rep_iid["synth_continuous_gc_25_75"]["arms"]["unstratified_E2"]["fwer_holm"] >= 0.90
        and rep_iid["synth_bacterial_3sp_iid_matched"]["arms"]["unstratified_E2"]["fwer_holm"] >= 0.90
    )
    oracle_long_contig_nowin_fails = (
        lc_nowin["by_order"]["r=2"]["median_lambda_gc"] > 10.0
        and lc_nowin["fwer_holm"] >= 0.90
    )
    oracle_mk1_unstrat_fails = mk1_exact_u["fwer_holm"] >= 0.90

    # Pre-registered calibration gates (Clopper-Pearson 95% upper bound <= FWER_CP_UPPER_GATE)
    pooled_iid_fwer_ok = p_hi <= FWER_CP_UPPER_GATE
    long_contig_fixed_ok = (
        lc_win["median_lambda_gc"] < 1.35
        and lc_win["by_order"]["r=2"]["mean_z2"] < 2.2
        and lc_win["fwer_holm"] <= 0.10
    )
    mk1_exact_true_ok = mk1_exact_t["median_lambda_gc"] < 1.35 and mk1_exact_t["fwer_holm"] <= 0.10
    mk1_exact_k8_ok = mk1_exact_k8["median_lambda_gc"] < 1.35 and mk1_exact_k8["fwer_holm"] <= 0.10

    all_pass = (
        oracle_unstrat_iid_fails
        and oracle_long_contig_nowin_fails
        and oracle_mk1_unstrat_fails
        and pooled_iid_fwer_ok
        and long_contig_fixed_ok
        and mk1_exact_true_ok
        and mk1_exact_k8_ok
    )
    status = "PASS" if all_pass else "FAIL"

    results["pooled_iid_gc_cmh_summary"] = {
        "regimes": [
            "synth_bimodal_30_70 (auto_k8)",
            "synth_bimodal_25_75 (auto_k8)",
            "synth_continuous_gc_25_75 (auto_k8)",
            "synth_bacterial_3sp_iid_matched (auto_k8)",
            "long_contig_unchunked_p3m1 (window_5k, k=8)",
        ],
        "n_reps_rejected_holm": pooled_k,
        "n_reps_total": pooled_n,
        "pooled_fwer_holm": round(pooled_k / pooled_n, 4),
        "pooled_fwer_cp95_ci": [round(p_lo, 4), round(p_hi, 4)],
        "gate_cp95_upper_le": FWER_CP_UPPER_GATE,
    }

    results["oracle_checks"] = {
        "unstratified_fails_on_iid_gc_mixtures": bool(oracle_unstrat_iid_fails),
        "long_contig_gc_window_none_fails": bool(oracle_long_contig_nowin_fails),
        "unstratified_fails_on_markov1_heterogeneous": bool(oracle_mk1_unstrat_fails),
        "pooled_iid_gc_cmh_cp95_gate_pass": bool(pooled_iid_fwer_ok),
        "long_contig_window_5k_restores_calibration": bool(long_contig_fixed_ok),
        "markov1_exact_masks_true_strata_e3_ok": bool(mk1_exact_true_ok),
        "markov1_exact_masks_auto_k8_e3_ok": bool(mk1_exact_k8_ok),
    }

    cont_d = results["synth_continuous_gc_25_75"]
    cont_w_k8 = cont_d["binning_diagnostics"]["auto_k8"]["max_bin_gc_width"]
    cont_e2_k4 = cont_d["results"]["E2"]["gc_cmh_auto_k4"]
    cont_e2_k8 = cont_d["results"]["E2"]["gc_cmh_auto_k8"]
    b25_me20 = results["synth_bimodal_25_75"]["results"]["E2"]["unstrat_min_effect_d0_0.20"]
    breal_e2_u = results["real_bacterial_3sp_mixture"]["results"]["E2"]["unstratified"]
    breal_e2_k8 = results["real_bacterial_3sp_mixture"]["results"]["E2"]["gc_cmh_auto_k8"]
    scer_bal_u = results["real_scer_balanced_chri_vs_mt"]["results"]["E2"]["unstratified"]
    scer_bal_k8 = results["real_scer_balanced_chri_vs_mt"]["results"]["E2"]["gc_cmh_auto_k8"]

    results["recommendations"] = {
        "default_gc_cmh_settings": (
            f"Library default uses fixed n_strata=8 equal-width GC bins on [q01, q99] with automatic "
            f"chunking to gc_window_bp=5_000 (P3-M1). No adaptive bin-count formula is implemented. "
            f"On Uniform[0.25, 0.75] continuous GC (800 kbp single realisation), k=4 leaves r=2 "
            f"lambda_gc={cont_e2_k4['by_order']['r=2']['lambda_gc']} (mean z^2={cont_e2_k4['by_order']['r=2']['mean_z2']}), "
            f"while k=8 (max bin width {cont_w_k8:.3f}) yields r=2 lambda_gc={cont_e2_k8['by_order']['r=2']['lambda_gc']} "
            f"(mean z^2={cont_e2_k8['by_order']['r=2']['mean_z2']}). Note that for any fixed bin width w, "
            f"residual bias grows with total base count N, so very large multi-Mbp continuous-GC genomes "
            f"may require larger n_strata."
        ),
        "default_delta0_policy": (
            "Minimum-effect testing (delta_0 in 0.05..0.20) is a COMPLEMENT to, not a replacement for, "
            f"GC stratification: unstratified bimodal (0.25, 0.75) still leaves {b25_me20['n_rejected_holm']} "
            "Holm FPs even at delta_0=0.20. Run gc_cmh first; lambda_gc is not reported for delta_0 > 0 "
            "because z is clamped to 0 when |delta| <= delta_0."
        ),
        "mask_level_t1_note": (
            "Mask-level T1 remains unstratified under calibration_mode='gc_cmh'; use word-level CMH "
            "z/p values when GC heterogeneity is present."
        ),
    }

    results["status"] = status
    results["key_findings"] = [
        (
            f"Pooled synthetic i.i.d. gc_cmh (auto k=8, 5k window) across {pooled_n} replicates "
            f"(5 regimes including long-contig unchunked): global Holm FWER={pooled_k}/{pooled_n} = "
            f"{pooled_k/pooled_n:.4f} (CP 95% CI [{p_lo:.4f}, {p_hi:.4f}], gate upper <= {FWER_CP_UPPER_GATE:.2f})."
        ),
        (
            f"Long-contig unchunked test (P3-M1, 10 x 200 kbp contigs, 20 kbp isochores, {N_REPS_LONG_CONTIG} reps): "
            f"oracle-fail gc_window_bp=None gives r=2 median lambda_gc={lc_nowin['by_order']['r=2']['median_lambda_gc']} "
            f"(mean z^2={lc_nowin['by_order']['r=2']['mean_z2']}, FWER={lc_nowin['fwer_holm']:.2f}), "
            f"whereas library default gc_window_bp=5_000 restores r=2 median lambda_gc={lc_win['by_order']['r=2']['median_lambda_gc']} "
            f"(mean z^2={lc_win['by_order']['r=2']['mean_z2']}, FWER={lc_win['fwer_holm']:.2f}, CP95 {lc_win['fwer_cp95_ci']}). "
            f"Sub-window stress diagnostic (2 kbp isochores < 5 kbp window, 3 reps): "
            f"gc_window_bp=5_000 leaves r=2 median lambda_gc="
            f"{long_contig['subwindow_2kb_stress_diagnostic']['arms']['gc_cmh_default_window_5k']['by_order']['r=2']['median_lambda_gc']}."
        ),
        (
            f"Species-fitted order-1 Markov heterogeneous null ({N_REPS_MARKOV} reps, exact m>=1 masks={mk1_het['n_exact_masks_m_ge_true']}): "
            f"unstratified E3 FWER={mk1_exact_u['fwer_holm']:.2f} (lambda_gc={mk1_exact_u['median_lambda_gc']}), "
            f"stratified strand-mixture E3 true strata FWER={mk1_exact_t['fwer_holm']:.2f} "
            f"(lambda_gc={mk1_exact_t['median_lambda_gc']}, CP95 {mk1_exact_t['fwer_cp95_ci']}), "
            f"auto k=8 FWER={mk1_exact_k8['fwer_holm']:.2f} (lambda_gc={mk1_exact_k8['median_lambda_gc']})."
        ),
        (
            f"Species-fitted order-2 Markov heterogeneous null ({N_REPS_MARKOV} reps, exact m>=2 masks={mk2_het['n_exact_masks_m_ge_true']}): "
            f"unstratified E3 FWER={mk2_exact_u['fwer_holm']:.2f} (lambda_gc={mk2_exact_u['median_lambda_gc']}), "
            f"stratified strand-mixture E3 true strata FWER={mk2_exact_t['fwer_holm']:.2f} "
            f"(lambda_gc={mk2_exact_t['median_lambda_gc']}, CP95 {mk2_exact_t['fwer_cp95_ci']})."
        ),
        (
            f"Descriptive (signal-bearing; NOT null calibration) real-genome mixtures: "
            f"3-species bacterial E2 lambda_gc {breal_e2_u['lambda_gc']} ({breal_e2_u['n_rejected_holm']} rej) -> "
            f"auto k=8 lambda_gc {breal_e2_k8['lambda_gc']} ({breal_e2_k8['n_rejected_holm']} rej); "
            f"S. cerevisiae chrI+chrMT E2 lambda_gc {scer_bal_u['lambda_gc']} ({scer_bal_u['n_rejected_holm']} rej) -> "
            f"auto k=8 lambda_gc {scer_bal_k8['lambda_gc']} ({scer_bal_k8['n_rejected_holm']} rej)."
        ),
    ]
    results["runtime_sec"] = round(time.perf_counter() - t_start, 3)

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"Wrote {OUT_PATH} ({OUT_PATH.stat().st_size} bytes) in {results['runtime_sec']:.2f}s | status={results['status']}")
    for kf in results["key_findings"]:
        print("  -", kf)


if __name__ == "__main__":
    main()
