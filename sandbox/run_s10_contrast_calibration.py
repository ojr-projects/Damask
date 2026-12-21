#!/usr/bin/env python3
"""Validation Experiment S10: Contrast Calibration Under Composition Mismatch.

Tests contrast calibration (Proposal §7.1, §8 S10) across four tiers:
1. Synthetic GC-mismatched null contrast (fg tilted 70% high-GC / 30% low-GC vs
   bg tilted 30% high-GC / 70% low-GC): compares unstratified C1, unstratified
   permutation_max_t_c1 (stratified=False), stratified permutation_max_t_c1
   (stratified=True, both true and GC-binned strata), matched-stratum C1, and
   unmatched vs GC-matched C2.
2. Real AT-rich null contrast: P. falciparum 3D7 e5/units/pf3d7_n100__r0
   (verifying truth.json null=True).
3. Real E. coli null screens: 10 deterministic units from e6/units/ reporting
   lambda_gc and Holm / stratified permutation max-T rejection rates.
4. Real GC-matched ChIP-seq positive control: ENCODE K562 CTCF fg.fa vs bg1x.fa
   (C1 across r=2..4, reporting top enriched words vs canonical CTCF core
   CCACCAGGGGGC / AGGGGG sub-words).
"""

from __future__ import annotations

import gc
import json
import math
import os
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from scipy import special, stats as sp_stats

from damask import calibration, contrasts, counting, io, masks as masks_mod, multiplicity, pipeline
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, Corpus, Mask, ScanConfig


RESULTS_PATH = Path("/home/oliver/code/Damask/sandbox/results/s10_contrast_calibration.json")
CHI2_MEDIAN_DF1 = float(sp_stats.chi2.ppf(0.5, df=1))  # 0.454936423119572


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
        alpha=0.05,
        compute_rungs=False,
    )
    return np.sqrt(np.maximum(0.0, res_t2b.contrasts.g2_contrast))


def _lambda_gc_from_p(p_vals: np.ndarray) -> float:
    p = np.asarray(p_vals, dtype=np.float64)
    p = p[np.isfinite(p) & (p > 0.0) & (p <= 1.0)]
    if p.size == 0:
        return float("nan")
    # Convert two-sided p to chi2_1 via 2 * erfcinv(p)^2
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
    n_gc_strata: int = 4,
) -> Corpus:
    """Stack bg (label=0) and fg (label=1) into a single labeled CSR Corpus with GC strata."""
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
    gc_fracs = calibration._sequence_gc_fractions(tmp)
    strata = calibration._quantile_bin_indices(gc_fracs, n_gc_strata)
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
    for k, gc_val, cnt, sl in (
        (0, gc_low, n_low, slice(0, n_low)),
        (1, gc_high, n_high, slice(n_low, n_seqs)),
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
    """Generate GC-mismatched null contrast corpus with both true and GC-binned strata."""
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
    binned_strata = calibration._quantile_bin_indices(gc_fracs, n_strata=2)
    return corpus, binned_strata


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
    """Synthetic GC-mismatched null contrast (fg 70% high-GC / bg 70% low-GC)."""
    t0 = time.perf_counter()
    n_reps = 10
    n_fg = 400
    n_bg = 400
    seq_len = 150
    n_perm = 150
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

        # 1a. Unstratified C1 (asymptotic Holm)
        res_unstrat = pipeline.run_contrast_scan(
            corpus, rep_cfg, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=True
        )
        ct = res_unstrat.contrasts
        unstrat_c1_lambdas.append(_lambda_gc_from_g2(ct.g2_contrast, ct.df))
        unstrat_c1_r2_lambdas.append(_lambda_gc_from_g2(ct.g2_contrast[ct.order == 2], ct.df[ct.order == 2]))
        unstrat_c1_r3_lambdas.append(_lambda_gc_from_g2(ct.g2_contrast[ct.order == 3], ct.df[ct.order == 3]))
        unstrat_c1_holm_rejs.append(int(res_unstrat.rejected.sum()))
        _, r1_rej, _ = multiplicity.holm_adjust(ct.rung1_p, alpha=0.05)
        unstrat_r1_holm_rejs.append(int(r1_rej.sum()))

        # 1b. Unstratified permutation max-T (stratified=False)
        obs_stats = _obs_t2b_stats(corpus, rep_cfg, res_unstrat.masks)
        acc_unstrat = contrasts.permutation_max_t_c1(
            corpus, res_unstrat.masks, n_perm=n_perm, seed=seed + 1000, stratified=False, stat="t2b"
        )
        _, rej_pu, _ = multiplicity.westfall_young_max_t(obs_stats, acc_unstrat, alpha=0.05)
        unstrat_perm_rejs.append(int(rej_pu.sum()))

        # 1c. Stratified permutation max-T (stratified=True, true strata)
        acc_strat_true = contrasts.permutation_max_t_c1(
            corpus, res_unstrat.masks, n_perm=n_perm, seed=seed + 2000, stratified=True, stat="t2b"
        )
        _, rej_pt, _ = multiplicity.westfall_young_max_t(obs_stats, acc_strat_true, alpha=0.05)
        strat_perm_true_rejs.append(int(rej_pt.sum()))

        # 1d. Stratified permutation max-T (stratified=True, data-driven GC-binned strata)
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
        _, rej_pb, _ = multiplicity.westfall_young_max_t(obs_stats, acc_strat_bin, alpha=0.05)
        strat_perm_binned_rejs.append(int(rej_pb.sum()))

        # 1e. Matched-stratum C1
        matched_corpus = _match_strata_corpus(corpus, np.random.default_rng(seed + 4000))
        res_matched = pipeline.run_contrast_scan(
            matched_corpus, rep_cfg, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=False
        )
        matched_c1_lambdas.append(_lambda_gc_from_g2(res_matched.contrasts.g2_contrast, res_matched.contrasts.df))
        matched_c1_holm_rejs.append(int(res_matched.rejected.sum()))

        # 1f. Unmatched C2 vs Matched C2 (1:1 equal size vs 10:1 large reference background)
        res_c2_unm = pipeline.run_contrast_scan(
            corpus, rep_cfg, mode="C2", multiplicity_mode="holm", alpha=0.05
        )
        unmatched_c2_lambdas.append(_lambda_gc_from_p(res_c2_unm.words.p_value))
        unmatched_c2_holm_rejs.append(int(res_c2_unm.rejected.sum()))

        res_c2_m1 = pipeline.run_contrast_scan(
            matched_corpus, rep_cfg, mode="C2", multiplicity_mode="holm", alpha=0.05
        )
        matched_c2_1x_lambdas.append(_lambda_gc_from_p(res_c2_m1.words.p_value))
        matched_c2_1x_holm_rejs.append(int(res_c2_m1.rejected.sum()))

        # Proposal §7.2: C2 is the limit of C1 when bg >> fg (here 10x GC-matched bg)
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
            large_ref_corpus, rep_cfg, mode="C2", multiplicity_mode="holm", alpha=0.05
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
        "unstratified_c1_asymptotic": {
            "median_lambda_gc": float(np.median(unstrat_c1_lambdas)),
            "median_lambda_gc_r2": float(np.median(unstrat_c1_r2_lambdas)),
            "median_lambda_gc_r3": float(np.median(unstrat_c1_r3_lambdas)),
            "fwer_holm": float(np.mean(np.array(unstrat_c1_holm_rejs) > 0)),
            "mean_holm_rejections": float(np.mean(unstrat_c1_holm_rejs)),
            "mean_rung1_holm_rejections": float(np.mean(unstrat_r1_holm_rejs)),
        },
        "unstratified_perm_max_t": {
            "fwer": float(np.mean(np.array(unstrat_perm_rejs) > 0)),
            "mean_rejections": float(np.mean(unstrat_perm_rejs)),
        },
        "stratified_perm_max_t_true_strata": {
            "fwer": float(np.mean(np.array(strat_perm_true_rejs) > 0)),
            "mean_rejections": float(np.mean(strat_perm_true_rejs)),
        },
        "stratified_perm_max_t_gc_binned": {
            "fwer": float(np.mean(np.array(strat_perm_binned_rejs) > 0)),
            "mean_rejections": float(np.mean(strat_perm_binned_rejs)),
        },
        "matched_stratum_c1": {
            "median_lambda_gc": float(np.median(matched_c1_lambdas)),
            "fwer_holm": float(np.mean(np.array(matched_c1_holm_rejs) > 0)),
            "mean_holm_rejections": float(np.mean(matched_c1_holm_rejs)),
        },
        "unmatched_c2": {
            "median_lambda_gc": float(np.median(unmatched_c2_lambdas)),
            "fwer_holm": float(np.mean(np.array(unmatched_c2_holm_rejs) > 0)),
            "mean_holm_rejections": float(np.mean(unmatched_c2_holm_rejs)),
        },
        "matched_stratum_c2_1x_equal_size": {
            "median_lambda_gc": float(np.median(matched_c2_1x_lambdas)),
            "fwer_holm": float(np.mean(np.array(matched_c2_1x_holm_rejs) > 0)),
            "mean_holm_rejections": float(np.mean(matched_c2_1x_holm_rejs)),
            "note": "C2 treats q_bg as noiseless; equal 1:1 bg/fg ignores bg sampling variance (~2x variance inflation).",
        },
        "matched_stratum_c2_10x_large_ref": {
            "median_lambda_gc": float(np.median(matched_c2_10x_lambdas)),
            "fwer_holm": float(np.mean(np.array(matched_c2_10x_holm_rejs) > 0)),
            "mean_holm_rejections": float(np.mean(matched_c2_10x_holm_rejs)),
            "note": "Large GC-matched reference (10:1 bg:fg) matches Proposal §7.2 C2 regime.",
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def run_part2_pf3d7_null() -> dict[str, Any]:
    """Real AT-rich null contrast: P. falciparum 3D7 e5/units/pf3d7_n100__r0."""
    t0 = time.perf_counter()
    unit_dir = Path("/home/oliver/data/e5/units/pf3d7_n100__r0")
    truth = json.loads((unit_dir / "truth.json").read_text(encoding="utf-8"))
    assert truth.get("null") is True, f"Expected null=True in {unit_dir / 'truth.json'}"

    fg = io.load_corpus(unit_dir / "fg.fa", strand_mode="both")
    bg = io.load_corpus(unit_dir / "bg.fa", strand_mode="both")
    fg_gc = _corpus_gc_mean(fg)
    bg_gc = _corpus_gc_mean(bg)
    corpus = _combine_fg_bg_corpus(fg, bg, strand_mode="both", n_gc_strata=4)
    n_fg, n_bg = fg.n_seqs, bg.n_seqs
    del fg, bg
    gc.collect()

    cfg = ScanConfig(max_span=5, orders=(2, 3), strand_mode="both", seed=10200)
    res_c1 = pipeline.run_contrast_scan(
        corpus, cfg, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=True
    )
    ct = res_c1.contrasts
    obs_stats = _obs_t2b_stats(corpus, cfg, res_c1.masks)

    n_perm = 150
    acc_unstrat = contrasts.permutation_max_t_c1(
        corpus, res_c1.masks, n_perm=n_perm, seed=10201, stratified=False, stat="t2b"
    )
    p_pu, rej_pu, _ = multiplicity.westfall_young_max_t(obs_stats, acc_unstrat, alpha=0.05)

    acc_strat = contrasts.permutation_max_t_c1(
        corpus, res_c1.masks, n_perm=n_perm, seed=10202, stratified=True, stat="t2b"
    )
    p_ps, rej_ps, _ = multiplicity.westfall_young_max_t(obs_stats, acc_strat, alpha=0.05)

    res_c2 = pipeline.run_contrast_scan(
        corpus, cfg, mode="C2", multiplicity_mode="holm", alpha=0.05
    )

    _, r1_rej, _ = multiplicity.holm_adjust(ct.rung1_p, alpha=0.05)
    _, r2_rej, _ = multiplicity.holm_adjust(ct.rung2_p, alpha=0.05)

    out = {
        "dataset": str(unit_dir),
        "truth_null_verified": bool(truth.get("null")),
        "n_fg": n_fg,
        "n_bg": n_bg,
        "fg_gc": fg_gc,
        "bg_gc": bg_gc,
        "orders": list(cfg.orders),
        "max_span": cfg.max_span,
        "family_size": res_c1.multiplicity.family_size_raw,
        "c1_asymptotic": {
            "lambda_gc_overall": _lambda_gc_from_g2(ct.g2_contrast, ct.df),
            "lambda_gc_r2": _lambda_gc_from_g2(ct.g2_contrast[ct.order == 2], ct.df[ct.order == 2]),
            "lambda_gc_r3": _lambda_gc_from_g2(ct.g2_contrast[ct.order == 3], ct.df[ct.order == 3]),
            "n_holm_rejections_rung3": int(res_c1.rejected.sum()),
            "n_holm_rejections_rung1": int(r1_rej.sum()),
            "n_holm_rejections_rung2": int(r2_rej.sum()),
            "min_rung3_p": float(np.nanmin(ct.rung3_p)),
            "min_p_adj_holm": float(np.nanmin(res_c1.p_adj)),
        },
        "c1_perm_max_t_unstratified": {
            "n_perm": n_perm,
            "n_rejections": int(rej_pu.sum()),
            "min_p_adj": float(np.nanmin(p_pu)),
        },
        "c1_perm_max_t_gc_stratified": {
            "n_perm": n_perm,
            "n_rejections": int(rej_ps.sum()),
            "min_p_adj": float(np.nanmin(p_ps)),
        },
        "c2_reference_prior": {
            "lambda_gc": _lambda_gc_from_p(res_c2.words.p_value),
            "n_holm_rejections": int(res_c2.rejected.sum()),
            "min_p_adj_holm": float(np.nanmin(res_c2.p_adj)),
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }
    del corpus
    gc.collect()
    return out


def run_part3_e6_null_screens() -> dict[str, Any]:
    """Real E. coli null screens: 10 deterministic units from /home/oliver/data/e6/units/."""
    t0 = time.perf_counter()
    units_root = Path("/home/oliver/data/e6/units")
    all_units = sorted(p.name for p in units_root.iterdir() if p.is_dir())
    n_sample = 10
    stride = max(1, len(all_units) // n_sample)
    selected = [all_units[i * stride] for i in range(n_sample)]

    n_perm = 100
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
            corpus, cfg, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=False
        )
        ct = res.contrasts
        obs_stats = _obs_t2b_stats(corpus, cfg, res.masks)
        acc = contrasts.permutation_max_t_c1(
            corpus, res.masks, n_perm=n_perm, seed=10400 + idx, stratified=True, stat="t2b"
        )
        p_perm, rej_perm, _ = multiplicity.westfall_young_max_t(obs_stats, acc, alpha=0.05)

        per_unit.append(
            {
                "unit": uname,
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
        gc.collect()

    lambdas = np.array([u["lambda_gc"] for u in per_unit], dtype=np.float64)
    holm_any = np.array([u["n_holm_rejections"] > 0 for u in per_unit], dtype=bool)
    perm_any = np.array([u["n_perm_rejections"] > 0 for u in per_unit], dtype=bool)

    return {
        "units_root": str(units_root),
        "total_available_units": len(all_units),
        "n_sampled_units": len(per_unit),
        "orders": [2, 3],
        "max_span": 5,
        "n_perm": n_perm,
        "summary": {
            "median_lambda_gc": float(np.median(lambdas)),
            "mean_lambda_gc": float(np.mean(lambdas)),
            "min_lambda_gc": float(np.min(lambdas)),
            "max_lambda_gc": float(np.max(lambdas)),
            "holm_unit_fwer": float(np.mean(holm_any)),
            "n_units_with_holm_rejection": int(holm_any.sum()),
            "perm_max_t_unit_fwer": float(np.mean(perm_any)),
            "n_units_with_perm_rejection": int(perm_any.sum()),
        },
        "per_unit": per_unit,
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def _pattern_matches_consensus(mask: Mask, word_code: int, cons_list: list[str]) -> bool:
    """True iff sparse word (or its reverse complement) matches any window of any consensus."""
    r = mask.order
    rc_perm = masks_mod.build_rc_word_perm(r)
    words_to_check = [
        (mask.positions, masks_mod.word_code_to_str(word_code, r)),
        (mask.mirror().positions, masks_mod.word_code_to_str(int(rc_perm[word_code]), r)),
    ]
    span = mask.span
    for cons in cons_list:
        L = len(cons)
        if L < span:
            continue
        for pos_tup, w_str in words_to_check:
            for start in range(L - span + 1):
                if all(cons[start + p] == ch for p, ch in zip(pos_tup, w_str)):
                    return True
    return False


def run_part4_ctcf_chip() -> dict[str, Any]:
    """Real GC-matched ChIP positive control: CTCF fg.fa vs bg1x.fa."""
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
        corpus, cfg, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=True
    )
    ct = res.contrasts

    # Canonical CTCF consensus (JASPAR MA0139.1 / Kim et al. core 14-mer):
    # CCACCAGGGGGCGC (and revcomp GCGCCCCCTGGTGG)
    ctcf_cons = ["CCACCAGGGGGCGC", "GCGCCCCCTGGTGG"]

    # Sort enriched words (joint_delta_diff > 0) by g2_contrast descending (tie-break by rung3_p)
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
                "joint_delta_diff": float(ct.joint_delta_diff[ii]),
                "quick_delta_diff": float(ct.quick_delta_diff[ii]),
                "g2_contrast": float(ct.g2_contrast[ii]),
                "rung1_p": float(ct.rung1_p[ii]),
                "rung2_p": float(ct.rung2_p[ii]),
                "rung3_p": float(ct.rung3_p[ii]),
                "p_adj_holm": float(res.p_adj[ii]),
                "irreducible_rung": int(ct.irreducible_rung[ii]),
            }
        )

    # Also inspect contiguous r=4 sub-words of CCACCAGGGGGC specifically.
    contig_r4_idx = next(i for i, m in enumerate(res.masks) if m.positions == (0, 1, 2, 3))
    r4_rows = np.flatnonzero(ct.mask_idx == contig_r4_idx)
    r4_enr_order = r4_rows[np.lexsort((ct.rung3_p[r4_rows], -ct.g2_contrast[r4_rows]))]
    r4_rank_map = {int(ct.word_code[int(idx)]): rnk for rnk, idx in enumerate(r4_enr_order, start=1)}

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
                "query_4mer": w,
                "canonical_4mer": masks_mod.word_code_to_str(cc, 4),
                "rank_in_contig_r4": r4_rank_map[cc],
                "n_contig_r4_orbits": int(r4_rows.size),
                "joint_delta_diff": float(ct.joint_delta_diff[row_i]),
                "g2_contrast": float(ct.g2_contrast[row_i]),
                "rung1_p": float(ct.rung1_p[row_i]),
                "rung2_p": float(ct.rung2_p[row_i]),
                "rung3_p": float(ct.rung3_p[row_i]),
                "p_adj_holm": float(res.p_adj[row_i]),
                "rejected_holm": bool(res.rejected[row_i]),
                "irreducible_rung": int(ct.irreducible_rung[row_i]),
            }
        )

    # Check r=5 contiguous C1 for 5-mer CTCF core (CCACC, CACCA, ACCAG, CCAGG, CAGGG, AGGGG, GGGGG, GGGGC)
    m5_contig = [Mask((0, 1, 2, 3, 4))]
    res5 = pipeline.run_contrast_scan(
        corpus,
        ScanConfig(max_span=5, orders=(5,), strand_mode="both", seed=10501),
        masks=m5_contig,
        mode="C1",
        multiplicity_mode="holm",
        alpha=0.05,
        compute_rungs=True,
    )
    ct5 = res5.contrasts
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
                "rung1_p": float(ct5.rung1_p[ii]),
                "rung2_p": float(ct5.rung2_p[ii]),
                "rung3_p": float(ct5.rung3_p[ii]),
                "p_adj_holm": float(res5.p_adj[ii]),
                "irreducible_rung": int(ct5.irreducible_rung[ii]),
            }
        )

    rc5 = masks_mod.build_rc_word_perm(5)
    target_5mers = ["CCACC", "CACCA", "ACCAG", "CCAGG", "CAGGG", "AGGGG", "GGGGG", "GGGGC"]
    ctcf_5mer_stats: list[dict[str, Any]] = []
    seen_c5: set[int] = set()
    for w in target_5mers:
        wc = masks_mod.str_to_word_code(w)
        cc = min(wc, int(rc5[wc]))
        if cc in seen_c5:
            continue
        seen_c5.add(cc)
        row_i = int(np.flatnonzero(ct5.word_code == cc)[0])
        ctcf_5mer_stats.append(
            {
                "query_5mer": w,
                "canonical_5mer": masks_mod.word_code_to_str(cc, 5),
                "joint_delta_diff": float(ct5.joint_delta_diff[row_i]),
                "g2_contrast": float(ct5.g2_contrast[row_i]),
                "rung1_p": float(ct5.rung1_p[row_i]),
                "rung2_p": float(ct5.rung2_p[row_i]),
                "rung3_p": float(ct5.rung3_p[row_i]),
                "p_adj_holm": float(res5.p_adj[row_i]),
                "rejected_holm": bool(res5.rejected[row_i]),
                "irreducible_rung": int(ct5.irreducible_rung[row_i]),
            }
        )

    n_top10_ctcf = sum(1 for h in top_enriched[:10] if h["matches_ctcf_core"])
    n_top25_ctcf = sum(1 for h in top_enriched[:25] if h["matches_ctcf_core"])
    n_top10_r5_ctcf = sum(1 for h in top10_r5 if h["matches_ctcf_core"])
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
        "irreducible_rung_counts_all": {
            str(k): int(np.count_nonzero(ct.irreducible_rung == k)) for k in (0, 1, 2, 3)
        },
        "n_top10_enriched_matching_ctcf_core": n_top10_ctcf,
        "n_top25_enriched_matching_ctcf_core": n_top25_ctcf,
        "top25_enriched_r2_to_r4": top_enriched,
        "ctcf_contig_r4_subwords": ctcf_4mer_stats,
        "contig_r5_scan": {
            "n_holm_rejections": int(res5.rejected.sum()),
            "n_top10_matching_ctcf_core": n_top10_r5_ctcf,
            "top10_enriched_r5": top10_r5,
            "ctcf_contig_r5_subwords": ctcf_5mer_stats,
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def main() -> None:
    t0 = time.perf_counter()

    part1 = run_part1_synthetic_gc_mismatch()
    part2 = run_part2_pf3d7_null()
    part3 = run_part3_e6_null_screens()
    part4 = run_part4_ctcf_chip()

    # Evaluate overall pass/caveat/fail criteria
    p1_unstrat_fails = (
        part1["unstratified_c1_asymptotic"]["fwer_holm"] >= 0.8
        and part1["unstratified_perm_max_t"]["fwer"] >= 0.8
    )
    p1_strat_calibrated = (
        part1["stratified_perm_max_t_true_strata"]["fwer"] <= 0.15
        and part1["stratified_perm_max_t_gc_binned"]["fwer"] <= 0.15
        and part1["matched_stratum_c1"]["fwer_holm"] <= 0.15
        and part1["matched_stratum_c2_10x_large_ref"]["fwer_holm"] <= 0.20
    )
    p2_perm_ok = part2["c1_perm_max_t_gc_stratified"]["n_rejections"] == 0
    p3_perm_ok = part3["summary"]["perm_max_t_unit_fwer"] <= 0.20
    p4_ctcf_ok = (
        part4["total_holm_rejections"] > 0
        and part4["n_top10_enriched_matching_ctcf_core"] >= 5
    )

    if p1_unstrat_fails and p1_strat_calibrated and p2_perm_ok and p3_perm_ok and p4_ctcf_ok:
        status = "PASS"
    elif p1_strat_calibrated and p4_ctcf_ok:
        status = "CAVEAT"
    else:
        status = "FAIL"

    key_findings = [
        (
            f"Synthetic GC-mismatched null (fg 70% high-GC / bg 70% low-GC): unstratified C1 "
            f"(lambda_gc={part1['unstratified_c1_asymptotic']['median_lambda_gc']:.2f}, "
            f"FWER={part1['unstratified_c1_asymptotic']['fwer_holm']:.2f}) and unstratified "
            f"perm max-T (FWER={part1['unstratified_perm_max_t']['fwer']:.2f}) fail; "
            f"stratified perm max-T (true FWER={part1['stratified_perm_max_t_true_strata']['fwer']:.2f}, "
            f"GC-binned FWER={part1['stratified_perm_max_t_gc_binned']['fwer']:.2f}), "
            f"matched C1 (lambda_gc={part1['matched_stratum_c1']['median_lambda_gc']:.2f}, "
            f"FWER={part1['matched_stratum_c1']['fwer_holm']:.2f}), and large-ref 10x matched C2 "
            f"(lambda_gc={part1['matched_stratum_c2_10x_large_ref']['median_lambda_gc']:.2f}, "
            f"FWER={part1['matched_stratum_c2_10x_large_ref']['fwer_holm']:.2f}) restore calibration "
            f"(whereas 1:1 matched C2 inflates to lambda_gc={part1['matched_stratum_c2_1x_equal_size']['median_lambda_gc']:.2f} "
            f"because C2 ignores bg sampling variance unless bg >> fg)."
        ),
        (
            f"Real AT-rich P. falciparum 3D7 null (e5 pf3d7_n100__r0, GC={part2['fg_gc']:.1%}/{part2['bg_gc']:.1%}): "
            f"C1 lambda_gc={part2['c1_asymptotic']['lambda_gc_overall']:.2f}, "
            f"asymptotic Holm rejs={part2['c1_asymptotic']['n_holm_rejections_rung3']}, "
            f"GC-stratified perm max-T rejs={part2['c1_perm_max_t_gc_stratified']['n_rejections']} "
            f"(min p_adj={part2['c1_perm_max_t_gc_stratified']['min_p_adj']:.3f})."
        ),
        (
            f"Real E. coli null screen (10 e6 units): median C1 lambda_gc="
            f"{part3['summary']['median_lambda_gc']:.3f} (range "
            f"{part3['summary']['min_lambda_gc']:.2f}..{part3['summary']['max_lambda_gc']:.2f}), "
            f"Holm FWER={part3['summary']['n_units_with_holm_rejection']}/10, "
            f"GC-stratified perm max-T FWER={part3['summary']['n_units_with_perm_rejection']}/10."
        ),
        (
            f"Real GC-matched K562 CTCF ChIP-seq (fg vs bg1x, GC={part4['fg_gc']:.1%}/{part4['bg1x_gc']:.1%}): "
            f"{part4['total_holm_rejections']} Holm-rejected words in r=2..4 (max_span=6); "
            f"{part4['n_top10_enriched_matching_ctcf_core']}/10 top r=2..4 enriched words and "
            f"{part4['contig_r5_scan']['n_top10_matching_ctcf_core']}/10 top r=5 contiguous words "
            f"match canonical CTCF core CCACCAGGGGGCGC."
        ),
    ]

    elapsed = float(time.perf_counter() - t0)
    payload = {
        "experiment": "S10_contrast_calibration",
        "status": status,
        "elapsed_sec": elapsed,
        "parameters": {
            "alpha": 0.05,
            "seeds": [10100, 10200, 10300, 10500],
        },
        "key_findings": key_findings,
        "part1_synthetic_gc_mismatch": part1,
        "part2_pf3d7_at_rich_null": part2,
        "part3_ecoli_e6_null_screens": part3,
        "part4_ctcf_chip_positive": part4,
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[S10] status={status} elapsed={elapsed:.2f}s -> {RESULTS_PATH}")
    for kf in key_findings:
        print("  -", kf)


if __name__ == "__main__":
    main()
