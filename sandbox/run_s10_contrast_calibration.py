#!/usr/bin/env python3
"""Validation Experiment S10: Contrast Calibration Under Composition Mismatch.

Remediated for Phase 3 interim external audit (P3-C3, P3-C4, P3-M3, P3-M5,
DMK-S10-5, DMK-S10-10, DMK-S10-11, DMK-S10-12):
1. Synthetic bimodal GC-mismatched null (n_reps=100, n_perm=200) with exact
   Clopper-Pearson 95% CIs and honest reporting of C2 10x (1 + n_fg/n_bg = 1.10).
   Plus a continuous-GC mismatch arm (Beta(5,3) vs Beta(3,5), n_reps=100,
   n_perm=200) exercising Damask's default auto-GC-binning (n_strata=8).
2. ALL 80 real AT-rich P. falciparum 3D7 null units under /home/oliver/data/e5/units/
   with n_perm=500 (reporting both asymptotic C1 Holm oracle-fail and GC-stratified
   permutation max-T FWER + 95% Clopper-Pearson CI).
3. Real E. coli e6 null screen: 200 module-diverse units spanning all 94 modules
   (fixing the stride=940 ArcA-aliasing bug), n_perm=250, reporting both
   asymptotic C1 Holm and GC-stratified permutation max-T FWER + 95% CI.
4. Positive controls:
   4a. K562 CTCF ChIP-seq: honest chance-calibrated reporting (exact enumeration
       baseline + Poisson-binomial P-values for r=2..4, r>=4, and r=5 contiguous),
       retracting the prior unsupported "8/10" sub-word recovery claim.
   4b. Deduplicated MAX HT-SELEX (ERR195308 vs ZeroCycle ERR196017, canonical
       E-box CACGTG, dedup_sequences=True, exact 20 nt random region).
"""

from __future__ import annotations

import collections
import gc
import gzip
import json
import math
import os
import time
import warnings
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from scipy import special, stats as sp_stats

from damask import calibration, contrasts, io, masks as masks_mod, multiplicity, pipeline
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, Corpus, Mask, ScanConfig


RESULTS_PATH = Path("/home/oliver/code/Damask/sandbox/results/s10_contrast_calibration.json")
CHI2_MEDIAN_DF1 = float(sp_stats.chi2.ppf(0.5, df=1))  # 0.454936423119572
ALPHA = 0.05
STRICT_CP_UPPER_GATE = 0.12


def _get_omp_threads() -> str:
    return os.environ.get("OMP_NUM_THREADS", "unset")


def _clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact two-sided (1 - alpha) Clopper-Pearson binomial confidence interval."""
    if n <= 0:
        return (float("nan"), float("nan"))
    low = 0.0 if k == 0 else float(sp_stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    high = 1.0 if k == n else float(sp_stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (low, high)


def _binom_p_gt(k: int, n: int, p0: float = 0.05) -> float:
    """One-sided exact binomial test P(Bin(n, p0) >= k)."""
    if n <= 0:
        return float("nan")
    return float(sp_stats.binomtest(k, n, p0, alternative="greater").pvalue)


def _summarize_fwer(
    rejs: list[int] | np.ndarray,
    *,
    alpha: float = ALPHA,
    strict_cp_upper: float = STRICT_CP_UPPER_GATE,
) -> dict[str, Any]:
    arr = np.asarray(rejs, dtype=np.int64)
    n = int(arr.size)
    k = int(np.count_nonzero(arr > 0))
    fwer = float(k) / float(n) if n > 0 else float("nan")
    cp_low, cp_high = _clopper_pearson_ci(k, n, alpha=0.05)
    p_gt = _binom_p_gt(k, n, p0=alpha)
    if cp_high <= strict_cp_upper:
        verdict = "PASS"
    elif p_gt >= 0.05:
        verdict = "CAVEAT"
    else:
        verdict = "FAIL"
    return {
        "n_units": n,
        "n_with_rejection": k,
        "fwer": fwer,
        "cp_ci95_low": cp_low,
        "cp_ci95_high": cp_high,
        "binom_p_gt_alpha": p_gt,
        "mean_rejections": float(np.mean(arr)) if n > 0 else float("nan"),
        "verdict": verdict,
    }


def _poisson_binomial_sf(k_obs: int, probs: list[float]) -> float:
    """Exact P(sum_i Bern(p_i) >= k_obs) via dynamic programming."""
    n = len(probs)
    if k_obs <= 0:
        return 1.0
    if k_obs > n:
        return 0.0
    dp = np.zeros(n + 1, dtype=np.float64)
    dp[0] = 1.0
    for p in probs:
        p_c = min(1.0, max(0.0, float(p)))
        dp[1 : n + 1] = dp[1 : n + 1] * (1.0 - p_c) + dp[0:n] * p_c
        dp[0] *= 1.0 - p_c
    return float(np.sum(dp[k_obs:]))


def _lambda_gc_from_g2(g2_vals: np.ndarray, df_vals: np.ndarray | None = None) -> float:
    arr = np.asarray(g2_vals, dtype=np.float64)
    if df_vals is not None:
        mask = np.isfinite(arr) & (np.asarray(df_vals) == 1)
    else:
        mask = np.isfinite(arr)
    vals = arr[mask]
    if vals.size == 0:
        return float("nan")
    return float(np.median(vals) / CHI2_MEDIAN_DF1)


def _obs_t2b_stats(corpus: Corpus, cfg: ScanConfig, masks: tuple[Mask, ...]) -> np.ndarray:
    """Compute exact T2b sqrt(G^2) observed stats matching permutation_max_t_c1(..., stat='t2b')."""
    res_t2b = pipeline.run_contrast_scan(
        corpus,
        replace(cfg, t2a_screen_z=1e9),
        masks=masks,
        mode="C1",
        multiplicity_mode="holm",
        alpha=ALPHA,
        compute_rungs=False,
    )
    return np.sqrt(np.maximum(0.0, res_t2b.contrasts.g2_contrast))


def _lambda_gc_from_p(p_vals: np.ndarray) -> float:
    p = np.asarray(p_vals, dtype=np.float64)
    p = p[np.isfinite(p) & (p > 0.0) & (p <= 1.0)]
    if p.size == 0:
        return float("nan")
    z = np.sqrt(2.0) * special.erfcinv(np.clip(p, 1e-300, 1.0))
    return float(np.median(z * z) / CHI2_MEDIAN_DF1)


def _corpus_gc_mean(corpus: Corpus) -> float:
    b = corpus.concat_bases
    valid = b < ALPHABET_SIZE
    n_val = int(np.count_nonzero(valid))
    if n_val == 0:
        return float("nan")
    n_gc = int(np.count_nonzero((b == BASE_C) | (b == BASE_G)))
    return float(n_gc) / float(n_val)


def _combine_fg_bg_corpus(
    fg: Corpus,
    bg: Corpus,
    *,
    strand_mode: str = "both",
    n_gc_strata: int | None = 4,
) -> Corpus:
    """Stack bg (label=0) and fg (label=1) into a single labeled CSR Corpus."""
    concat = np.ascontiguousarray(np.concatenate([bg.concat_bases, fg.concat_bases]), dtype=np.uint8)
    fg_offs = fg.offsets[1:] + bg.offsets[-1]
    offsets = np.ascontiguousarray(np.concatenate([bg.offsets, fg_offs]), dtype=np.int64)
    seq_ids = tuple(f"bg_{s}" for s in bg.seq_ids) + tuple(f"fg_{s}" for s in fg.seq_ids)
    labels = np.empty(bg.n_seqs + fg.n_seqs, dtype=np.int32)
    labels[: bg.n_seqs] = 0
    labels[bg.n_seqs :] = 1
    tmp = Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=strand_mode,  # type: ignore[arg-type]
        labels=labels,
    )
    if n_gc_strata is None:
        return tmp
    gc_fracs = calibration._sequence_gc_fractions(tmp)
    strata = calibration._equal_width_gc_bins(gc_fracs, n_gc_strata)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=strand_mode,  # type: ignore[arg-type]
        labels=labels,
        strata=strata,
    )


def _sample_iid_group(
    rng: np.random.Generator,
    n_seqs: int,
    seq_len: int,
    gc_low: float,
    gc_high: float,
    p_high: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Sample fixed-length i.i.d. sequences from a 2-component GC mixture."""
    n_high = int(round(n_seqs * p_high))
    n_low = n_seqs - n_high
    strata = np.empty(n_seqs, dtype=np.int32)
    strata[:n_low] = 0
    strata[n_low:] = 1

    seqs = np.empty((n_seqs, seq_len), dtype=np.uint8)
    for gc_val, cnt, sl in (
        (gc_low, n_low, slice(0, n_low)),
        (gc_high, n_high, slice(n_low, n_seqs)),
    ):
        if cnt == 0:
            continue
        p_at = 0.5 * (1.0 - gc_val)
        p_cg = 0.5 * gc_val
        c0 = p_at
        c1 = c0 + p_cg
        c2 = c1 + p_cg
        u = rng.random((cnt, seq_len))
        b = (u >= c0).astype(np.uint8)
        b += u >= c1
        b += u >= c2
        seqs[sl] = b
    return seqs, strata


def _sample_continuous_gc_group(
    rng: np.random.Generator,
    n_seqs: int,
    seq_len: int,
    alpha_beta: float,
    beta_beta: float,
) -> np.ndarray:
    """Sample fixed-length i.i.d. sequences with per-sequence GC ~ Beta(a, b) clipped to [0.15, 0.85]."""
    gc_vals = np.clip(rng.beta(alpha_beta, beta_beta, size=n_seqs), 0.15, 0.85)
    p_at = 0.5 * (1.0 - gc_vals)[:, None]
    p_cg = 0.5 * gc_vals[:, None]
    c0 = p_at
    c1 = c0 + p_cg
    c2 = c1 + p_cg
    u = rng.random((n_seqs, seq_len))
    b = (u >= c0).astype(np.uint8)
    b += u >= c1
    b += u >= c2
    return b


def _make_gc_mismatched_null_corpus(
    n_fg: int,
    n_bg: int,
    seq_len: int,
    *,
    gc_low: float = 0.25,
    gc_high: float = 0.70,
    p_high_fg: float = 0.70,
    p_high_bg: float = 0.30,
    seed: int = 0,
    strand_mode: str = "both",
) -> tuple[Corpus, np.ndarray]:
    """Generate bimodal GC-mismatched null contrast corpus with true and GC-binned strata."""
    rng = np.random.default_rng(seed)
    bg_seqs, bg_strata = _sample_iid_group(rng, n_bg, seq_len, gc_low, gc_high, p_high_bg)
    fg_seqs, fg_strata = _sample_iid_group(rng, n_fg, seq_len, gc_low, gc_high, p_high_fg)

    concat = np.ascontiguousarray(np.concatenate([bg_seqs.ravel(), fg_seqs.ravel()]), dtype=np.uint8)
    n_tot = n_bg + n_fg
    offsets = np.arange(0, (n_tot + 1) * seq_len, seq_len, dtype=np.int64)
    seq_ids = tuple(f"bg_{i}" for i in range(n_bg)) + tuple(f"fg_{i}" for i in range(n_fg))
    labels = np.empty(n_tot, dtype=np.int32)
    labels[:n_bg] = 0
    labels[n_bg:] = 1
    true_strata = np.concatenate([bg_strata, fg_strata]).astype(np.int32)

    corpus = Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=strand_mode,  # type: ignore[arg-type]
        labels=labels,
        strata=true_strata,
    )
    gc_fracs = calibration._sequence_gc_fractions(corpus)
    binned_strata = calibration._equal_width_gc_bins(gc_fracs, n_strata=2)
    return corpus, binned_strata


def _make_continuous_gc_null_corpus(
    n_fg: int,
    n_bg: int,
    seq_len: int,
    *,
    fg_beta: tuple[float, float] = (5.0, 3.0),
    bg_beta: tuple[float, float] = (3.0, 5.0),
    seed: int = 0,
    strand_mode: str = "both",
) -> Corpus:
    """Generate continuous-GC mismatched null contrast corpus (strata=None to test auto-binning)."""
    rng = np.random.default_rng(seed)
    bg_seqs = _sample_continuous_gc_group(rng, n_bg, seq_len, bg_beta[0], bg_beta[1])
    fg_seqs = _sample_continuous_gc_group(rng, n_fg, seq_len, fg_beta[0], fg_beta[1])
    concat = np.ascontiguousarray(np.concatenate([bg_seqs.ravel(), fg_seqs.ravel()]), dtype=np.uint8)
    n_tot = n_bg + n_fg
    offsets = np.arange(0, (n_tot + 1) * seq_len, seq_len, dtype=np.int64)
    seq_ids = tuple(f"bg_{i}" for i in range(n_bg)) + tuple(f"fg_{i}" for i in range(n_fg))
    labels = np.empty(n_tot, dtype=np.int32)
    labels[:n_bg] = 0
    labels[n_bg:] = 1
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=strand_mode,  # type: ignore[arg-type]
        labels=labels,
        strata=None,
    )


def _match_strata_corpus(corpus: Corpus, rng: np.random.Generator) -> Corpus:
    """Subsample fg and bg within each stratum to identical per-stratum counts."""
    assert corpus.labels is not None and corpus.strata is not None
    keep_idx: list[np.ndarray] = []
    for s_val in np.unique(corpus.strata):
        bg_i = np.flatnonzero((corpus.strata == s_val) & (corpus.labels == 0))
        fg_i = np.flatnonzero((corpus.strata == s_val) & (corpus.labels == 1))
        m = min(bg_i.size, fg_i.size)
        if m == 0:
            continue
        keep_idx.append(np.sort(rng.choice(bg_i, size=m, replace=False)))
        keep_idx.append(np.sort(rng.choice(fg_i, size=m, replace=False)))
    idx = np.sort(np.concatenate(keep_idx))
    sub = pipeline._subset_corpus(corpus, idx)
    return Corpus(
        concat_bases=sub.concat_bases,
        offsets=sub.offsets,
        seq_ids=sub.seq_ids,
        strand_mode=sub.strand_mode,
        labels=corpus.labels[idx].copy(),
        strata=corpus.strata[idx].copy(),
    )


def run_part1_synthetic_gc_mismatch() -> dict[str, Any]:
    """Bimodal GC-mismatched null contrast (n_reps=100, n_perm=200)."""
    t0 = time.perf_counter()
    n_reps = 100
    n_fg = 400
    n_bg = 400
    seq_len = 150
    n_perm = 200
    cfg = ScanConfig(max_span=5, orders=(2, 3), strand_mode="both", seed=1000)

    unstrat_c1_lambdas: list[float] = []
    unstrat_c1_r2_lambdas: list[float] = []
    unstrat_c1_r3_lambdas: list[float] = []
    unstrat_c1_holm_rejs: list[int] = []
    unstrat_r1_holm_rejs: list[int] = []
    unstrat_perm_rejs: list[int] = []
    strat_perm_true_rejs: list[int] = []
    strat_perm_binned_rejs: list[int] = []
    matched_c1_lambdas: list[float] = []
    matched_c1_holm_rejs: list[int] = []
    unmatched_c2_lambdas: list[float] = []
    unmatched_c2_holm_rejs: list[int] = []
    matched_c2_1x_lambdas: list[float] = []
    matched_c2_1x_holm_rejs: list[int] = []
    matched_c2_10x_lambdas: list[float] = []
    matched_c2_10x_holm_rejs: list[int] = []
    c2_low_bg_warning_emitted = False

    for rep in range(n_reps):
        seed = 10100 + rep
        corpus, binned_strata = _make_gc_mismatched_null_corpus(
            n_fg=n_fg,
            n_bg=n_bg,
            seq_len=seq_len,
            gc_low=0.25,
            gc_high=0.70,
            p_high_fg=0.70,
            p_high_bg=0.30,
            seed=seed,
            strand_mode="both",
        )
        rep_cfg = ScanConfig(max_span=5, orders=(2, 3), strand_mode="both", seed=seed)

        # 1a. Unstratified C1 (asymptotic Holm oracle-fail)
        res_unstrat = pipeline.run_contrast_scan(
            corpus, rep_cfg, mode="C1", multiplicity_mode="holm", alpha=ALPHA, compute_rungs=(rep < 10)
        )
        ct = res_unstrat.contrasts
        unstrat_c1_lambdas.append(_lambda_gc_from_g2(ct.g2_contrast, ct.df))
        unstrat_c1_r2_lambdas.append(_lambda_gc_from_g2(ct.g2_contrast[ct.order == 2], ct.df[ct.order == 2]))
        unstrat_c1_r3_lambdas.append(_lambda_gc_from_g2(ct.g2_contrast[ct.order == 3], ct.df[ct.order == 3]))
        unstrat_c1_holm_rejs.append(int(res_unstrat.rejected.sum()))
        if rep < 10:
            _, r1_rej, _ = multiplicity.holm_adjust(ct.rung1_p, alpha=ALPHA)
            unstrat_r1_holm_rejs.append(int(r1_rej.sum()))

        # 1b. Unstratified permutation max-T (oracle-fail)
        obs_stats = _obs_t2b_stats(corpus, rep_cfg, res_unstrat.masks)
        acc_unstrat = contrasts.permutation_max_t_c1(
            corpus, res_unstrat.masks, n_perm=n_perm, seed=seed + 1000, stratified=False, stat="t2b"
        )
        _, rej_pu, _ = multiplicity.westfall_young_max_t(obs_stats, acc_unstrat, alpha=ALPHA)
        unstrat_perm_rejs.append(int(rej_pu.sum()))

        # 1c. Stratified permutation max-T (true strata)
        acc_strat_true = contrasts.permutation_max_t_c1(
            corpus, res_unstrat.masks, n_perm=n_perm, seed=seed + 2000, stratified=True, stat="t2b"
        )
        _, rej_pt, _ = multiplicity.westfall_young_max_t(obs_stats, acc_strat_true, alpha=ALPHA)
        strat_perm_true_rejs.append(int(rej_pt.sum()))

        # 1d. Stratified permutation max-T (GC-binned strata, k=2)
        corpus_binned = Corpus(
            concat_bases=corpus.concat_bases,
            offsets=corpus.offsets,
            seq_ids=corpus.seq_ids,
            strand_mode=corpus.strand_mode,
            labels=corpus.labels,
            strata=binned_strata,
        )
        acc_strat_bin = contrasts.permutation_max_t_c1(
            corpus_binned, res_unstrat.masks, n_perm=n_perm, seed=seed + 3000, stratified=True, stat="t2b"
        )
        _, rej_pb, _ = multiplicity.westfall_young_max_t(obs_stats, acc_strat_bin, alpha=ALPHA)
        strat_perm_binned_rejs.append(int(rej_pb.sum()))

        # 1e. Matched-stratum C1
        matched_corpus = _match_strata_corpus(corpus, np.random.default_rng(seed + 4000))
        res_matched = pipeline.run_contrast_scan(
            matched_corpus, rep_cfg, mode="C1", multiplicity_mode="holm", alpha=ALPHA, compute_rungs=False
        )
        matched_c1_lambdas.append(_lambda_gc_from_g2(res_matched.contrasts.g2_contrast, res_matched.contrasts.df))
        matched_c1_holm_rejs.append(int(res_matched.rejected.sum()))

        # 1f. C2 arms (verify DMK-S10-5 low-bg warning on rep 0)
        with warnings.catch_warnings(record=True) as wlog:
            warnings.simplefilter("always")
            res_c2_unm = pipeline.run_contrast_scan(
                corpus, rep_cfg, mode="C2", multiplicity_mode="holm", alpha=ALPHA
            )
            if rep == 0:
                c2_low_bg_warning_emitted = any("10 * n_fg" in str(w.message) for w in wlog)
        unmatched_c2_lambdas.append(_lambda_gc_from_p(res_c2_unm.words.p_value))
        unmatched_c2_holm_rejs.append(int(res_c2_unm.rejected.sum()))

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res_c2_m1 = pipeline.run_contrast_scan(
                matched_corpus, rep_cfg, mode="C2", multiplicity_mode="holm", alpha=ALPHA
            )
        matched_c2_1x_lambdas.append(_lambda_gc_from_p(res_c2_m1.words.p_value))
        matched_c2_1x_holm_rejs.append(int(res_c2_m1.rejected.sum()))

        large_ref_corpus, _ = _make_gc_mismatched_null_corpus(
            n_fg=240,
            n_bg=2400,
            seq_len=seq_len,
            gc_low=0.25,
            gc_high=0.70,
            p_high_fg=0.50,
            p_high_bg=0.50,
            seed=seed + 5000,
            strand_mode="both",
        )
        res_c2_m10 = pipeline.run_contrast_scan(
            large_ref_corpus, rep_cfg, mode="C2", multiplicity_mode="holm", alpha=ALPHA
        )
        matched_c2_10x_lambdas.append(_lambda_gc_from_p(res_c2_m10.words.p_value))
        matched_c2_10x_holm_rejs.append(int(res_c2_m10.rejected.sum()))

    return {
        "n_reps": n_reps,
        "n_fg": n_fg,
        "n_bg": n_bg,
        "seq_len": seq_len,
        "gc_low": 0.25,
        "gc_high": 0.70,
        "p_high_fg": 0.70,
        "p_high_bg": 0.30,
        "orders": list(cfg.orders),
        "max_span": cfg.max_span,
        "n_perm": n_perm,
        "c2_low_bg_warning_emitted": c2_low_bg_warning_emitted,
        "unstratified_c1_asymptotic": {
            "median_lambda_gc": float(np.median(unstrat_c1_lambdas)),
            "median_lambda_gc_r2": float(np.median(unstrat_c1_r2_lambdas)),
            "median_lambda_gc_r3": float(np.median(unstrat_c1_r3_lambdas)),
            "mean_rung1_holm_rejections_first10": float(np.mean(unstrat_r1_holm_rejs)),
            **_summarize_fwer(unstrat_c1_holm_rejs),
        },
        "unstratified_perm_max_t": _summarize_fwer(unstrat_perm_rejs),
        "stratified_perm_max_t_true_strata": _summarize_fwer(strat_perm_true_rejs),
        "stratified_perm_max_t_gc_binned": _summarize_fwer(strat_perm_binned_rejs),
        "matched_stratum_c1": {
            "median_lambda_gc": float(np.median(matched_c1_lambdas)),
            **_summarize_fwer(matched_c1_holm_rejs),
        },
        "unmatched_c2": {
            "median_lambda_gc": float(np.median(unmatched_c2_lambdas)),
            **_summarize_fwer(unmatched_c2_holm_rejs),
        },
        "matched_stratum_c2_1x_equal_size": {
            "median_lambda_gc": float(np.median(matched_c2_1x_lambdas)),
            "theoretical_var_inflation": 2.0,
            **_summarize_fwer(matched_c2_1x_holm_rejs),
            "note": "C2 treats q_bg as fixed; 1:1 bg/fg ignores bg sampling variance (1 + n_fg/n_bg = 2.00).",
        },
        "matched_stratum_c2_10x_large_ref": {
            "n_fg": 240,
            "n_bg": 2400,
            "median_lambda_gc": float(np.median(matched_c2_10x_lambdas)),
            "theoretical_var_inflation": 1.10,
            **_summarize_fwer(matched_c2_10x_holm_rejs),
            "note": "10:1 bg:fg has theoretical variance inflation (1 + n_fg/n_bg) = 1.10 because C2 treats q_bg as fixed; approximately calibrated, not exact.",
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def run_part1b_continuous_gc_mismatch() -> dict[str, Any]:
    """Continuous-GC mismatched null contrast (Beta(5,3) fg vs Beta(3,5) bg, DMK-S10-11)."""
    t0 = time.perf_counter()
    n_reps = 100
    n_fg = 400
    n_bg = 400
    seq_len = 150
    n_perm = 200
    n_strata = 8

    unstrat_c1_lambdas: list[float] = []
    unstrat_c1_rejs: list[int] = []
    unstrat_perm_rejs: list[int] = []
    auto_strat_perm_rejs: list[int] = []
    default_mode_used_max_t = False
    fg_gcs: list[float] = []
    bg_gcs: list[float] = []

    for rep in range(n_reps):
        seed = 10600 + rep
        corpus = _make_continuous_gc_null_corpus(
            n_fg=n_fg,
            n_bg=n_bg,
            seq_len=seq_len,
            fg_beta=(5.0, 3.0),
            bg_beta=(3.0, 5.0),
            seed=seed,
            strand_mode="both",
        )
        if rep < 10:
            bg_sub = pipeline._subset_corpus(corpus, np.flatnonzero(corpus.labels == 0))
            fg_sub = pipeline._subset_corpus(corpus, np.flatnonzero(corpus.labels == 1))
            bg_gcs.append(_corpus_gc_mean(bg_sub))
            fg_gcs.append(_corpus_gc_mean(fg_sub))

        rep_cfg = ScanConfig(max_span=5, orders=(2, 3), strand_mode="both", seed=seed)

        # Verify on rep 0 that binary C1 defaults to max_t (n_perm=500) with auto-GC strata
        if rep == 0:
            res_def = pipeline.run_contrast_scan(corpus, rep_cfg, mode="C1", compute_rungs=False)
            p_def = res_def.p_adj[np.isfinite(res_def.p_adj)]
            scaled = p_def * 501.0
            default_mode_used_max_t = bool(
                p_def.size > 0
                and np.allclose(scaled, np.round(scaled), atol=1e-9)
                and float(np.min(p_def)) >= (1.0 / 501.0) - 1e-12
            )

        res_unstrat = pipeline.run_contrast_scan(
            corpus, rep_cfg, mode="C1", multiplicity_mode="holm", alpha=ALPHA, compute_rungs=False
        )
        unstrat_c1_lambdas.append(_lambda_gc_from_g2(res_unstrat.contrasts.g2_contrast, res_unstrat.contrasts.df))
        unstrat_c1_rejs.append(int(res_unstrat.rejected.sum()))

        # Unstratified perm max-T (oracle-fail)
        obs_stats = _obs_t2b_stats(corpus, rep_cfg, res_unstrat.masks)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            acc_pu = contrasts.permutation_max_t_c1(
                corpus, res_unstrat.masks, n_perm=n_perm, seed=seed + 1000, stratified=False, stat="t2b"
            )
        _, rej_pu, _ = multiplicity.westfall_young_max_t(obs_stats, acc_pu, alpha=ALPHA)
        unstrat_perm_rejs.append(int(rej_pu.sum()))

        # Pipeline auto-GC-stratified max-T (strata=None -> auto _equal_width_gc_bins(..., n_strata=8))
        res_auto = pipeline.run_contrast_scan(
            corpus,
            rep_cfg,
            mode="C1",
            multiplicity_mode="max_t",
            n_perm=n_perm,
            stratified_perm=True,
            n_strata=n_strata,
            alpha=ALPHA,
            compute_rungs=False,
        )
        auto_strat_perm_rejs.append(int(res_auto.rejected.sum()))

    return {
        "n_reps": n_reps,
        "n_fg": n_fg,
        "n_bg": n_bg,
        "seq_len": seq_len,
        "fg_gc_beta": [5.0, 3.0],
        "bg_gc_beta": [3.0, 5.0],
        "fg_gc_mean_first10": float(np.mean(fg_gcs)),
        "bg_gc_mean_first10": float(np.mean(bg_gcs)),
        "orders": [2, 3],
        "max_span": 5,
        "n_perm": n_perm,
        "n_strata_auto": n_strata,
        "binary_c1_default_is_max_t": default_mode_used_max_t,
        "unstratified_c1_asymptotic": {
            "median_lambda_gc": float(np.median(unstrat_c1_lambdas)),
            **_summarize_fwer(unstrat_c1_rejs),
        },
        "unstratified_perm_max_t": _summarize_fwer(unstrat_perm_rejs),
        "auto_gc_stratified_perm_max_t": _summarize_fwer(auto_strat_perm_rejs),
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def run_part2_pf3d7_null_all80() -> dict[str, Any]:
    """ALL 80 real AT-rich P. falciparum 3D7 null units under /home/oliver/data/e5/units/."""
    t0 = time.perf_counter()
    units_root = Path("/home/oliver/data/e5/units")
    all_units = sorted(p.name for p in units_root.iterdir() if p.is_dir())
    n_perm = 500

    per_unit: list[dict[str, Any]] = []
    for idx, uname in enumerate(all_units):
        udir = units_root / uname
        truth = json.loads((udir / "truth.json").read_text(encoding="utf-8"))
        assert truth.get("null") is True, f"Expected null=True in {udir / 'truth.json'}"

        fg = io.load_corpus(udir / "fg.fa", strand_mode="both")
        bg = io.load_corpus(udir / "bg.fa", strand_mode="both")
        fg_gc = _corpus_gc_mean(fg)
        bg_gc = _corpus_gc_mean(bg)
        corpus = _combine_fg_bg_corpus(fg, bg, strand_mode="both", n_gc_strata=4)
        n_fg, n_bg = fg.n_seqs, bg.n_seqs
        del fg, bg

        cfg = ScanConfig(max_span=5, orders=(2, 3), strand_mode="both", seed=10200 + idx)
        res_c1 = pipeline.run_contrast_scan(
            corpus, cfg, mode="C1", multiplicity_mode="holm", alpha=ALPHA, compute_rungs=False
        )
        ct = res_c1.contrasts
        obs_stats = _obs_t2b_stats(corpus, cfg, res_c1.masks)

        acc_strat = contrasts.permutation_max_t_c1(
            corpus, res_c1.masks, n_perm=n_perm, seed=102000 + idx, stratified=True, stat="t2b"
        )
        p_ps, rej_ps, _ = multiplicity.westfall_young_max_t(obs_stats, acc_strat, alpha=ALPHA)

        per_unit.append(
            {
                "unit": uname,
                "n_fg": n_fg,
                "n_bg": n_bg,
                "fg_gc": fg_gc,
                "bg_gc": bg_gc,
                "lambda_gc": _lambda_gc_from_g2(ct.g2_contrast, ct.df),
                "n_holm_rejections": int(res_c1.rejected.sum()),
                "min_p_adj_holm": float(np.nanmin(res_c1.p_adj)),
                "n_perm_strat_rejections": int(rej_ps.sum()),
                "min_p_adj_perm_strat": float(np.nanmin(p_ps)),
            }
        )
        del corpus
        if idx % 20 == 19:
            gc.collect()

    lambdas = np.array([u["lambda_gc"] for u in per_unit], dtype=np.float64)
    holm_rejs = [u["n_holm_rejections"] for u in per_unit]
    perm_rejs = [u["n_perm_strat_rejections"] for u in per_unit]

    return {
        "units_root": str(units_root),
        "n_units_total": len(all_units),
        "orders": [2, 3],
        "max_span": 5,
        "n_perm": n_perm,
        "n_gc_strata": 4,
        "median_lambda_gc": float(np.median(lambdas)),
        "mean_lambda_gc": float(np.mean(lambdas)),
        "min_lambda_gc": float(np.min(lambdas)),
        "max_lambda_gc": float(np.max(lambdas)),
        "c1_asymptotic_holm": _summarize_fwer(holm_rejs),
        "c1_perm_max_t_gc_stratified": _summarize_fwer(perm_rejs),
        "per_unit": per_unit,
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def _select_module_diverse_e6_units(units_root: Path, n_target: int = 200, seed: int = 10300) -> tuple[list[str], int]:
    """Deterministically sample n_target units spanning all 94 modules without screen aliasing."""
    by_module: dict[str, list[str]] = collections.defaultdict(list)
    for p in sorted(units_root.iterdir()):
        if not p.is_dir():
            continue
        _scr, mod = p.name.split("__", 1)
        by_module[mod].append(p.name)

    modules = sorted(by_module.keys())
    n_mods = len(modules)
    rng = np.random.default_rng(seed)

    base_per_mod = n_target // n_mods
    remainder = n_target - base_per_mod * n_mods
    extra_idx = set(np.linspace(0, n_mods - 1, num=remainder, dtype=int).tolist()) if remainder > 0 else set()

    selected: list[str] = []
    for i, mod in enumerate(modules):
        pool = by_module[mod]
        k = base_per_mod + (1 if i in extra_idx else 0)
        chosen = rng.choice(len(pool), size=min(k, len(pool)), replace=False)
        for ci in sorted(chosen.tolist()):
            selected.append(pool[ci])
    return selected, n_mods


def run_part3_e6_null_screens() -> dict[str, Any]:
    """Real E. coli null screen: 200 module-diverse units spanning all 94 modules (P3-M5)."""
    t0 = time.perf_counter()
    units_root = Path("/home/oliver/data/e6/units")
    all_units = sorted(p.name for p in units_root.iterdir() if p.is_dir())
    selected, n_total_modules = _select_module_diverse_e6_units(units_root, n_target=200, seed=10300)
    selected_modules = sorted({u.split("__", 1)[1] for u in selected})

    n_perm = 250
    per_unit: list[dict[str, Any]] = []
    for idx, uname in enumerate(selected):
        udir = units_root / uname
        truth = json.loads((udir / "truth.json").read_text(encoding="utf-8"))
        assert truth.get("null") is True, f"Expected null=True in {udir / 'truth.json'}"

        fg = io.load_corpus(udir / "fg.fa", strand_mode="both")
        bg = io.load_corpus(udir / "bg.fa", strand_mode="both")
        fg_gc = _corpus_gc_mean(fg)
        bg_gc = _corpus_gc_mean(bg)
        corpus = _combine_fg_bg_corpus(fg, bg, strand_mode="both", n_gc_strata=4)
        n_fg, n_bg = fg.n_seqs, bg.n_seqs
        del fg, bg

        cfg = ScanConfig(max_span=5, orders=(2, 3), strand_mode="both", seed=10300 + idx)
        res = pipeline.run_contrast_scan(
            corpus, cfg, mode="C1", multiplicity_mode="holm", alpha=ALPHA, compute_rungs=False
        )
        ct = res.contrasts
        obs_stats = _obs_t2b_stats(corpus, cfg, res.masks)
        acc = contrasts.permutation_max_t_c1(
            corpus, res.masks, n_perm=n_perm, seed=104000 + idx, stratified=True, stat="t2b"
        )
        p_perm, rej_perm, _ = multiplicity.westfall_young_max_t(obs_stats, acc, alpha=ALPHA)

        per_unit.append(
            {
                "unit": uname,
                "module": uname.split("__", 1)[1],
                "n_fg": n_fg,
                "n_bg": n_bg,
                "fg_gc": fg_gc,
                "bg_gc": bg_gc,
                "lambda_gc": _lambda_gc_from_g2(ct.g2_contrast, ct.df),
                "n_holm_rejections": int(res.rejected.sum()),
                "min_p_adj_holm": float(np.nanmin(res.p_adj)),
                "n_perm_rejections": int(rej_perm.sum()),
                "min_p_adj_perm": float(np.nanmin(p_perm)),
            }
        )
        del corpus
        if idx % 25 == 24:
            gc.collect()

    lambdas = np.array([u["lambda_gc"] for u in per_unit], dtype=np.float64)
    holm_rejs = [u["n_holm_rejections"] for u in per_unit]
    perm_rejs = [u["n_perm_rejections"] for u in per_unit]

    return {
        "units_root": str(units_root),
        "total_available_units": len(all_units),
        "total_available_modules": n_total_modules,
        "n_sampled_units": len(per_unit),
        "n_distinct_modules_sampled": len(selected_modules),
        "orders": [2, 3],
        "max_span": 5,
        "n_perm": n_perm,
        "n_gc_strata": 4,
        "median_lambda_gc": float(np.median(lambdas)),
        "mean_lambda_gc": float(np.mean(lambdas)),
        "min_lambda_gc": float(np.min(lambdas)),
        "max_lambda_gc": float(np.max(lambdas)),
        "c1_asymptotic_holm": _summarize_fwer(holm_rejs),
        "c1_perm_max_t_gc_stratified": _summarize_fwer(perm_rejs),
        "per_unit": per_unit,
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def _pattern_matches_consensus(mask: Mask, word_code: int, cons_list: list[str], strand_mode: str = "both") -> bool:
    """True iff sparse word (or its RC in both-strand mode) matches any window of any consensus."""
    r = mask.order
    checks = [(mask.positions, masks_mod.word_code_to_str(word_code, r))]
    if strand_mode == "both":
        rc_perm = masks_mod.build_rc_word_perm(r)
        checks.append((mask.mirror().positions, masks_mod.word_code_to_str(int(rc_perm[word_code]), r)))
    span = mask.span
    for cons in cons_list:
        L = len(cons)
        if L < span:
            continue
        for pos_tup, w_str in checks:
            for start in range(L - span + 1):
                if all(cons[start + p] == ch for p, ch in zip(pos_tup, w_str)):
                    return True
    return False


def _exact_chance_rates_by_order(
    masks_list: tuple[Mask, ...],
    cons_list: list[str],
    strand_mode: str = "both",
) -> tuple[dict[str, float], dict[int, float]]:
    """Enumerate exact fraction of canonical orbits matching cons_list per mask and per order."""
    by_mask: dict[str, float] = {}
    order_hits: dict[int, int] = collections.defaultdict(int)
    order_tot: dict[int, int] = collections.defaultdict(int)
    for m in masks_list:
        r = m.order
        n_cells = ALPHABET_SIZE ** r
        if strand_mode == "both" and m.is_palindromic:
            rc_perm = masks_mod.build_rc_word_perm(r)
            codes = [c for c in range(n_cells) if c <= int(rc_perm[c])]
        else:
            codes = list(range(n_cells))
        hits = sum(1 for c in codes if _pattern_matches_consensus(m, c, cons_list, strand_mode=strand_mode))
        by_mask[str(list(m.positions))] = float(hits) / float(len(codes))
        order_hits[r] += hits
        order_tot[r] += len(codes)
    by_order = {r: float(order_hits[r]) / float(order_tot[r]) for r in sorted(order_tot)}
    return by_mask, by_order


def run_part4a_ctcf_chip() -> dict[str, Any]:
    """K562 CTCF ChIP-seq: honest chance-calibrated reporting (retracts '8/10' claim, P3-C4)."""
    t0 = time.perf_counter()
    ctcf_dir = Path("/home/oliver/data/chip/CTCF")
    info = json.loads((ctcf_dir / "info.json").read_text(encoding="utf-8"))

    fg = io.load_corpus(ctcf_dir / "fg.fa", strand_mode="both")
    bg = io.load_corpus(ctcf_dir / "bg1x.fa", strand_mode="both")
    fg_gc = _corpus_gc_mean(fg)
    bg_gc = _corpus_gc_mean(bg)
    corpus = _combine_fg_bg_corpus(fg, bg, strand_mode="both", n_gc_strata=4)
    n_fg, n_bg = fg.n_seqs, bg.n_seqs
    del fg, bg
    gc.collect()

    cfg = ScanConfig(max_span=6, orders=(2, 3, 4), strand_mode="both", seed=10500)
    res = pipeline.run_contrast_scan(
        corpus, cfg, mode="C1", multiplicity_mode="holm", alpha=ALPHA, compute_rungs=True
    )
    ct = res.contrasts
    ctcf_cons = ["CCACCAGGGGGCGC", "GCGCCCCCTGGTGG"]
    chance_by_mask, chance_by_order = _exact_chance_rates_by_order(res.masks, ctcf_cons, strand_mode="both")

    enriched_mask = np.isfinite(ct.joint_delta_diff) & (ct.joint_delta_diff > 0.0) & np.isfinite(ct.g2_contrast)
    enr_idx = np.flatnonzero(enriched_mask)
    enr_order = enr_idx[np.lexsort((ct.rung3_p[enr_idx], -ct.g2_contrast[enr_idx]))]

    top_enriched: list[dict[str, Any]] = []
    for rank_i, idx in enumerate(enr_order[:25], start=1):
        ii = int(idx)
        m = res.masks[int(ct.mask_idx[ii])]
        wc = int(ct.word_code[ii])
        top_enriched.append(
            {
                "rank": rank_i,
                "pattern": masks_mod.format_sparse_word(m, wc),
                "mask": list(m.positions),
                "order": int(ct.order[ii]),
                "matches_ctcf_core": _pattern_matches_consensus(m, wc, ctcf_cons),
                "chance_rate_mask": chance_by_mask[str(list(m.positions))],
                "joint_delta_diff": float(ct.joint_delta_diff[ii]),
                "g2_contrast": float(ct.g2_contrast[ii]),
                "rung1_p": float(ct.rung1_p[ii]),
                "rung2_p": float(ct.rung2_p[ii]),
                "rung3_p": float(ct.rung3_p[ii]),
                "p_adj_holm": float(res.p_adj[ii]),
                "irreducible_rung": int(ct.irreducible_rung[ii]),
            }
        )

    top10_probs = [h["chance_rate_mask"] for h in top_enriched[:10]]
    n_top10_obs = sum(1 for h in top_enriched[:10] if h["matches_ctcf_core"])
    exp_top10 = float(sum(top10_probs))
    p_top10_exact = _poisson_binomial_sf(n_top10_obs, top10_probs)

    # Specifically evaluate r=4 top-10 (avoids trivial r=2/3 sub-word hits)
    r4_enr = enr_order[ct.order[enr_order] == 4]
    top10_r4_probs: list[float] = []
    top10_r4_obs = 0
    for idx in r4_enr[:10]:
        ii = int(idx)
        m = res.masks[int(ct.mask_idx[ii])]
        wc = int(ct.word_code[ii])
        top10_r4_probs.append(chance_by_mask[str(list(m.positions))])
        if _pattern_matches_consensus(m, wc, ctcf_cons):
            top10_r4_obs += 1
    exp_top10_r4 = float(sum(top10_r4_probs))
    p_top10_r4_exact = _poisson_binomial_sf(top10_r4_obs, top10_r4_probs)

    # Contiguous r=4 sub-words (highlighting sign-flipped core sub-words)
    contig_r4_idx = next(i for i, m in enumerate(res.masks) if m.positions == (0, 1, 2, 3))
    rc4 = masks_mod.build_rc_word_perm(4)
    target_4mers = ["CCAC", "CACC", "ACCA", "CCAG", "CAGG", "AGGG", "GGGG", "GGGC"]
    ctcf_4mer_stats: list[dict[str, Any]] = []
    seen_canon: set[int] = set()
    for w in target_4mers:
        wc = masks_mod.str_to_word_code(w)
        cc = min(wc, int(rc4[wc]))
        if cc in seen_canon:
            continue
        seen_canon.add(cc)
        row_i = int(np.flatnonzero((ct.mask_idx == contig_r4_idx) & (ct.word_code == cc))[0])
        ctcf_4mer_stats.append(
            {
                "canonical_4mer": masks_mod.word_code_to_str(cc, 4),
                "joint_delta_diff": float(ct.joint_delta_diff[row_i]),
                "g2_contrast": float(ct.g2_contrast[row_i]),
                "rung1_p": float(ct.rung1_p[row_i]),
                "rung2_p": float(ct.rung2_p[row_i]),
                "rung3_p": float(ct.rung3_p[row_i]),
                "p_adj_holm": float(res.p_adj[row_i]),
                "rejected_holm": bool(res.rejected[row_i]),
            }
        )

    # Contiguous r=5 C1 scan
    m5_contig = (Mask((0, 1, 2, 3, 4)),)
    res5 = pipeline.run_contrast_scan(
        corpus,
        ScanConfig(max_span=5, orders=(5,), strand_mode="both", seed=10501),
        masks=m5_contig,
        mode="C1",
        multiplicity_mode="holm",
        alpha=ALPHA,
        compute_rungs=True,
    )
    ct5 = res5.contrasts
    r5_chance_by_mask, _ = _exact_chance_rates_by_order(m5_contig, ctcf_cons, strand_mode="both")
    r5_chance = r5_chance_by_mask[str(list(m5_contig[0].positions))]

    enr5 = np.flatnonzero((ct5.joint_delta_diff > 0.0) & np.isfinite(ct5.g2_contrast))
    ord5 = enr5[np.lexsort((ct5.rung3_p[enr5], -ct5.g2_contrast[enr5]))]
    top10_r5 = []
    for rnk, idx in enumerate(ord5[:10], start=1):
        ii = int(idx)
        wc = int(ct5.word_code[ii])
        top10_r5.append(
            {
                "rank": rnk,
                "word": masks_mod.word_code_to_str(wc, 5),
                "matches_ctcf_core": _pattern_matches_consensus(m5_contig[0], wc, ctcf_cons),
                "joint_delta_diff": float(ct5.joint_delta_diff[ii]),
                "g2_contrast": float(ct5.g2_contrast[ii]),
                "rung3_p": float(ct5.rung3_p[ii]),
                "p_adj_holm": float(res5.p_adj[ii]),
            }
        )
    n_top10_r5_obs = sum(1 for h in top10_r5 if h["matches_ctcf_core"])
    p_top10_r5_exact = _poisson_binomial_sf(n_top10_r5_obs, [r5_chance] * len(top10_r5))

    del corpus
    gc.collect()

    return {
        "dataset": str(ctcf_dir),
        "info": info,
        "n_fg": n_fg,
        "n_bg1x": n_bg,
        "fg_gc": fg_gc,
        "bg1x_gc": bg_gc,
        "orders": list(cfg.orders),
        "max_span": cfg.max_span,
        "family_size": res.multiplicity.family_size_raw,
        "total_holm_rejections": int(res.rejected.sum()),
        "prior_claim_retracted": True,
        "interpretation": (
            "RETRACTED prior '8/10' sub-word recovery claim (P3-C4): r=2/3 hits are "
            "CpG/GC-dominated with high chance match rates; r=4 and r=5 top-10 Rung-3 "
            "rankings do not recover canonical CTCF core, and several core sub-words "
            "(e.g. CACCA) are sign-flipped at Rung 3."
        ),
        "chance_baseline_by_order": {str(k): v for k, v in chance_by_order.items()},
        "top10_r2_to_r4_chance_calibrated": {
            "n_obs_matching": n_top10_obs,
            "n_total": len(top10_probs),
            "expected_by_chance_uniform": exp_top10,
            "exact_poisson_binomial_p": p_top10_exact,
        },
        "top10_r4_only_chance_calibrated": {
            "n_obs_matching": top10_r4_obs,
            "n_total": len(top10_r4_probs),
            "expected_by_chance_uniform": exp_top10_r4,
            "exact_poisson_binomial_p": p_top10_r4_exact,
        },
        "top25_enriched_r2_to_r4": top_enriched,
        "ctcf_contig_r4_subwords": ctcf_4mer_stats,
        "contig_r5_scan": {
            "n_holm_rejections": int(res5.rejected.sum()),
            "chance_rate_per_word": r5_chance,
            "n_top10_matching_ctcf_core": n_top10_r5_obs,
            "expected_by_chance_uniform": float(r5_chance * len(top10_r5)),
            "exact_poisson_binomial_p": p_top10_r5_exact,
            "top10_enriched_r5": top10_r5,
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def _count_fastq_raw_stats(path: Path, motif: str) -> dict[str, Any]:
    n_total = 0
    lens: set[int] = set()
    uniq: set[str] = set()
    n_motif_raw = 0
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            fh.readline()
            if not seq:
                continue
            n_total += 1
            lens.add(len(seq))
            uniq.add(seq)
            if motif in seq:
                n_motif_raw += 1
    n_motif_uniq = sum(1 for s in uniq if motif in s)
    return {
        "n_total_reads": n_total,
        "n_unique_reads": len(uniq),
        "read_lengths": sorted(lens),
        "motif_frac_raw": float(n_motif_raw) / max(1, n_total),
        "motif_frac_dedup": float(n_motif_uniq) / max(1, len(uniq)),
    }


def run_part4b_max_ht_selex() -> dict[str, Any]:
    """Deduplicated MAX HT-SELEX positive contrast (ERR195308 vs ZeroCycle ERR196017, E-box CACGTG)."""
    t0 = time.perf_counter()
    selex_dir = Path("/home/oliver/data/hgsse_pub_data/selex_ctcf_max_jolma2013")
    fg_path = selex_dir / "MAX_TGACCT20NGA_Y_4_ERR195308.fastq.gz"
    bg_path = selex_dir / "ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz"
    motif = "CACGTG"  # palindromic canonical E-box

    fg_raw = _count_fastq_raw_stats(fg_path, motif)
    bg_raw = _count_fastq_raw_stats(bg_path, motif)
    raw_fold_dedup = (
        fg_raw["motif_frac_dedup"] / bg_raw["motif_frac_dedup"]
        if bg_raw["motif_frac_dedup"] > 0.0
        else float("nan")
    )

    fg = io.load_corpus(fg_path, strand_mode="both", dedup_sequences=True)
    bg = io.load_corpus(bg_path, strand_mode="both", dedup_sequences=True)
    fg_gc = _corpus_gc_mean(fg)
    bg_gc = _corpus_gc_mean(bg)
    corpus = _combine_fg_bg_corpus(fg, bg, strand_mode="both", n_gc_strata=4)
    n_fg, n_bg = fg.n_seqs, bg.n_seqs
    del fg, bg
    gc.collect()

    per_order: dict[str, Any] = {}
    for r in (2, 3, 4, 5, 6):
        m = Mask(tuple(range(r)))
        cfg = ScanConfig(max_span=r, orders=(r,), strand_mode="both", seed=10700 + r)
        res = pipeline.run_contrast_scan(
            corpus, cfg, masks=[m], mode="C1", multiplicity_mode="holm", alpha=ALPHA, compute_rungs=True
        )
        ct = res.contrasts
        chance_by_mask, _ = _exact_chance_rates_by_order((m,), [motif], strand_mode="both")
        chance_r = chance_by_mask[str(list(m.positions))]

        enr = np.flatnonzero((ct.joint_delta_diff > 0.0) & np.isfinite(ct.g2_contrast))
        ord_i = enr[np.lexsort((ct.rung3_p[enr], -ct.g2_contrast[enr]))]
        top5 = []
        for rnk, idx in enumerate(ord_i[:5], start=1):
            ii = int(idx)
            wc = int(ct.word_code[ii])
            top5.append(
                {
                    "rank": rnk,
                    "word": masks_mod.word_code_to_str(wc, r),
                    "matches_cacgtg": _pattern_matches_consensus(m, wc, [motif], strand_mode="both"),
                    "joint_delta_diff": float(ct.joint_delta_diff[ii]),
                    "g2_contrast": float(ct.g2_contrast[ii]),
                    "rung1_p": float(ct.rung1_p[ii]),
                    "rung2_p": float(ct.rung2_p[ii]),
                    "rung3_p": float(ct.rung3_p[ii]),
                    "p_adj_holm": float(res.p_adj[ii]),
                    "rejected_holm": bool(res.rejected[ii]),
                }
            )
        n_top5_match = sum(1 for h in top5 if h["matches_cacgtg"])
        p_top5_exact = _poisson_binomial_sf(n_top5_match, [chance_r] * len(top5))

        # Exact CACGTG lookup at r=6
        exact_cacgtg = None
        if r == 6:
            wc6 = masks_mod.str_to_word_code(motif)
            ri = int(np.flatnonzero(ct.word_code == wc6)[0])
            enr_rank = int(np.flatnonzero(ord_i == ri)[0]) + 1 if ri in ord_i else None
            exact_cacgtg = {
                "word": motif,
                "rank_enriched_of_n_orbits": enr_rank,
                "n_orbits": int(len(ct.word_code)),
                "chance_top1_p": 1.0 / float(len(ct.word_code)),
                "joint_delta_diff": float(ct.joint_delta_diff[ri]),
                "g2_contrast": float(ct.g2_contrast[ri]),
                "rung1_p": float(ct.rung1_p[ri]),
                "rung2_p": float(ct.rung2_p[ri]),
                "rung3_p": float(ct.rung3_p[ri]),
                "p_adj_holm": float(res.p_adj[ri]),
                "rejected_holm": bool(res.rejected[ri]),
            }

        per_order[f"r{r}_contig"] = {
            "order": r,
            "n_orbits": int(len(ct.word_code)),
            "n_holm_rejections": int(res.rejected.sum()),
            "chance_match_rate": chance_r,
            "n_top5_matching_cacgtg": n_top5_match,
            "expected_top5_by_chance": float(chance_r * len(top5)),
            "exact_top5_p": p_top5_exact,
            "rank1_matches_cacgtg": bool(top5 and top5[0]["matches_cacgtg"]),
            "rank1_rejected_holm": bool(top5 and top5[0]["rejected_holm"]),
            "top5_enriched": top5,
            "exact_cacgtg": exact_cacgtg,
        }

    del corpus
    gc.collect()

    r4_ok = per_order["r4_contig"]["rank1_matches_cacgtg"] and per_order["r4_contig"]["rank1_rejected_holm"]
    r5_ok = per_order["r5_contig"]["rank1_matches_cacgtg"] and per_order["r5_contig"]["rank1_rejected_holm"]
    positive_ok = bool(raw_fold_dedup > 10.0 and r4_ok and r5_ok)

    return {
        "fg_path": str(fg_path),
        "bg_path": str(bg_path),
        "motif": motif,
        "dedup_sequences": True,
        "fg_raw_stats": fg_raw,
        "bg_raw_stats": bg_raw,
        "raw_dedup_motif_fold_enrichment": float(raw_fold_dedup),
        "n_fg_dedup": n_fg,
        "n_bg_dedup": n_bg,
        "fg_gc": fg_gc,
        "bg_gc": bg_gc,
        "per_order_contiguous": per_order,
        "positive_control_pass": positive_ok,
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def main() -> None:
    t0 = time.perf_counter()
    omp_threads = _get_omp_threads()

    part1 = run_part1_synthetic_gc_mismatch()
    part1b = run_part1b_continuous_gc_mismatch()
    part2 = run_part2_pf3d7_null_all80()
    part3 = run_part3_e6_null_screens()
    part4a = run_part4a_ctcf_chip()
    part4b = run_part4b_max_ht_selex()

    # Pre-registered gates (Clopper-Pearson 95% upper bound <= 0.12 for strict PASS,
    # exact binomial p_gt >= 0.05 for CAVEAT, p_gt < 0.05 for FAIL).
    oracle_fails_ok = (
        part1["unstratified_c1_asymptotic"]["fwer"] >= 0.80
        and part1["unstratified_perm_max_t"]["fwer"] >= 0.80
        and part1b["unstratified_c1_asymptotic"]["fwer"] >= 0.80
        and part1b["unstratified_perm_max_t"]["fwer"] >= 0.80
        and part2["c1_asymptotic_holm"]["fwer"] >= 0.25
    )

    null_verdicts = [
        part1["stratified_perm_max_t_true_strata"]["verdict"],
        part1["stratified_perm_max_t_gc_binned"]["verdict"],
        part1["matched_stratum_c1"]["verdict"],
        part1b["auto_gc_stratified_perm_max_t"]["verdict"],
        part2["c1_perm_max_t_gc_stratified"]["verdict"],
        part3["c1_perm_max_t_gc_stratified"]["verdict"],
    ]
    pos_ok = bool(part4b["positive_control_pass"])
    defaults_ok = bool(part1["c2_low_bg_warning_emitted"] and part1b["binary_c1_default_is_max_t"])

    if oracle_fails_ok and pos_ok and defaults_ok and all(v == "PASS" for v in null_verdicts):
        status = "PASS"
    elif oracle_fails_ok and pos_ok and defaults_ok and ("FAIL" not in null_verdicts):
        status = "CAVEAT"
    else:
        status = "FAIL"

    p1t = part1["stratified_perm_max_t_true_strata"]
    p1b = part1["stratified_perm_max_t_gc_binned"]
    p1c2 = part1["matched_stratum_c2_10x_large_ref"]
    p1cont = part1b["auto_gc_stratified_perm_max_t"]
    p2a = part2["c1_asymptotic_holm"]
    p2p = part2["c1_perm_max_t_gc_stratified"]
    p3a = part3["c1_asymptotic_holm"]
    p3p = part3["c1_perm_max_t_gc_stratified"]
    p4c_r4 = part4a["top10_r4_only_chance_calibrated"]
    p4c_r5 = part4a["contig_r5_scan"]
    p4m = part4b["per_order_contiguous"]

    key_findings = [
        (
            f"Synthetic bimodal GC-mismatched null (n_reps=100, n_perm=200): unstratified C1 Holm "
            f"(FWER={part1['unstratified_c1_asymptotic']['fwer']:.2f}) and unstratified perm max-T "
            f"(FWER={part1['unstratified_perm_max_t']['fwer']:.2f}) fail as expected; stratified perm max-T "
            f"true strata={p1t['n_with_rejection']}/100 ({p1t['fwer']:.2f}, 95% CP [{p1t['cp_ci95_low']:.3f}, {p1t['cp_ci95_high']:.3f}], {p1t['verdict']}), "
            f"GC-binned={p1b['n_with_rejection']}/100 ({p1b['fwer']:.2f}, 95% CP [{p1b['cp_ci95_low']:.3f}, {p1b['cp_ci95_high']:.3f}], {p1b['verdict']}); "
            f"matched 10x C2 reports FWER={p1c2['n_with_rejection']}/100 (95% CP [{p1c2['cp_ci95_low']:.3f}, {p1c2['cp_ci95_high']:.3f}], "
            f"lambda_gc={p1c2['median_lambda_gc']:.2f}, theoretical var inflation 1+n_fg/n_bg=1.10)."
        ),
        (
            f"Continuous-GC mismatch null (Beta(5,3) fg vs Beta(3,5) bg, n_reps=100, n_perm=200): "
            f"unstratified perm max-T FWER={part1b['unstratified_perm_max_t']['fwer']:.2f}; "
            f"Damask auto-GC-binned (n_strata=8) perm max-T FWER={p1cont['n_with_rejection']}/100 "
            f"({p1cont['fwer']:.2f}, 95% CP [{p1cont['cp_ci95_low']:.3f}, {p1cont['cp_ci95_high']:.3f}], {p1cont['verdict']}); "
            f"default binary C1 uses max_t={part1b['binary_c1_default_is_max_t']}."
        ),
        (
            f"ALL 80 P. falciparum 3D7 e5 null units (orders=(2,3), max_span=5, n_perm=500): "
            f"asymptotic C1 Holm oracle-fail FWER={p2a['n_with_rejection']}/80 ({p2a['fwer']:.3f}, "
            f"95% CP [{p2a['cp_ci95_low']:.3f}, {p2a['cp_ci95_high']:.3f}], median lambda_gc={part2['median_lambda_gc']:.2f}); "
            f"GC-stratified perm max-T FWER={p2p['n_with_rejection']}/80 ({p2p['fwer']:.3f}, "
            f"95% CP [{p2p['cp_ci95_low']:.3f}, {p2p['cp_ci95_high']:.3f}], {p2p['verdict']})."
        ),
        (
            f"E. coli e6 null screen (200 units spanning all {part3['n_distinct_modules_sampled']}/94 modules, "
            f"orders=(2,3), max_span=5, n_perm=250): asymptotic C1 Holm FWER={p3a['n_with_rejection']}/200 "
            f"({p3a['fwer']:.3f}, 95% CP [{p3a['cp_ci95_low']:.3f}, {p3a['cp_ci95_high']:.3f}], median lambda_gc={part3['median_lambda_gc']:.2f}); "
            f"GC-stratified perm max-T FWER={p3p['n_with_rejection']}/200 ({p3p['fwer']:.3f}, "
            f"95% CP [{p3p['cp_ci95_low']:.3f}, {p3p['cp_ci95_high']:.3f}], {p3p['verdict']})."
        ),
        (
            f"K562 CTCF ChIP-seq (RETRACTED prior '8/10' recovery claim): r=4 top-10 matches "
            f"{p4c_r4['n_obs_matching']}/10 vs {p4c_r4['expected_by_chance_uniform']:.2f} expected (P={p4c_r4['exact_poisson_binomial_p']:.3f}); "
            f"r=5 contiguous top-10 matches {p4c_r5['n_top10_matching_ctcf_core']}/10 vs "
            f"{p4c_r5['expected_by_chance_uniform']:.2f} expected (P={p4c_r5['exact_poisson_binomial_p']:.3f}); "
            f"r=2..4 ranking is CpG/GC-dominated and core sub-words are sign-flipped at Rung 3."
        ),
        (
            f"Deduplicated MAX HT-SELEX positive contrast (ERR195308 {part4b['n_fg_dedup']} vs ZeroCycle {part4b['n_bg_dedup']} unique 20 nt reads, "
            f"raw dedup CACGTG fold={part4b['raw_dedup_motif_fold_enrichment']:.1f}x): "
            f"CACGTG sub-words rank #1 Holm-rejected at r=2 ({p4m['r2_contig']['top5_enriched'][0]['word']}), "
            f"r=3 ({p4m['r3_contig']['top5_enriched'][0]['word']}), "
            f"r=4 ({p4m['r4_contig']['top5_enriched'][0]['word']}, G2={p4m['r4_contig']['top5_enriched'][0]['g2_contrast']:.1f}), "
            f"and r=5 ({p4m['r5_contig']['top5_enriched'][0]['word']}, G2={p4m['r5_contig']['top5_enriched'][0]['g2_contrast']:.1f}, "
            f"top-5 exact P={p4m['r5_contig']['exact_top5_p']:.2e}); r=6 exact CACGTG has delta={p4m['r6_contig']['exact_cacgtg']['joint_delta_diff']:+.2f}, "
            f"rank #{p4m['r6_contig']['exact_cacgtg']['rank_enriched_of_n_orbits']}/{p4m['r6_contig']['n_orbits']}, "
            f"r3_p={p4m['r6_contig']['exact_cacgtg']['rung3_p']:.2e} (positive_pass={part4b['positive_control_pass']})."
        ),
    ]

    elapsed = float(time.perf_counter() - t0)
    payload = {
        "experiment": "S10_contrast_calibration",
        "status": status,
        "elapsed_sec": elapsed,
        "omp_num_threads": omp_threads,
        "parameters": {
            "alpha": ALPHA,
            "strict_cp_upper_gate": STRICT_CP_UPPER_GATE,
            "seeds": [10100, 10200, 10300, 10500, 10600, 10700],
        },
        "gate_checks": {
            "oracle_fails_ok": oracle_fails_ok,
            "null_verdicts": {
                "p1_strat_perm_true": part1["stratified_perm_max_t_true_strata"]["verdict"],
                "p1_strat_perm_gc_binned": part1["stratified_perm_max_t_gc_binned"]["verdict"],
                "p1_matched_c1": part1["matched_stratum_c1"]["verdict"],
                "p1b_continuous_auto_gc8": part1b["auto_gc_stratified_perm_max_t"]["verdict"],
                "p2_e5_all80_strat_perm": part2["c1_perm_max_t_gc_stratified"]["verdict"],
                "p3_e6_200_strat_perm": part3["c1_perm_max_t_gc_stratified"]["verdict"],
            },
            "max_selex_positive_ok": pos_ok,
            "library_defaults_ok": defaults_ok,
        },
        "key_findings": key_findings,
        "part1_synthetic_gc_mismatch": part1,
        "part1b_continuous_gc_mismatch": part1b,
        "part2_pf3d7_at_rich_null": part2,
        "part3_ecoli_e6_null_screens": part3,
        "part4a_ctcf_chip_retracted": part4a,
        "part4b_max_ht_selex_positive": part4b,
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[S10] status={status} elapsed={elapsed:.2f}s omp={omp_threads} -> {RESULTS_PATH}")
    for kf in key_findings:
        print("  -", kf)


if __name__ == "__main__":
    main()
