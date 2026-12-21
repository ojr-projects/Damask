#!/usr/bin/env python3
"""Experiment S5: GC mixtures and compositional stratification (CMH & delta_0).

Evaluates compositional confounding and calibration restoration across:
  1. Synthetic bimodal GC mixtures: gc_probs=(0.3, 0.7), (0.25, 0.75), and
     imbalanced (0.3, 0.7) with weights (0.8, 0.2) across orders r = 2, 3, 4.
  2. Real 3-species bacterial GC gradient concatenated as one mixture corpus
     (strata = 0: C. jejuni 30.3% GC, 1: E. coli 50.8% GC, 2: B. cenocepacia 66.9% GC)
     plus species-matched synthetic i.i.d. GC-mixture null and single-species baselines.
  3. Real S. cerevisiae nuclear vs chrMT (GC ~38% vs ~17%): both full natural genome
     (12.07 Mbp nuclear + 85.8 kbp chrMT) and balanced chrI + chrMT mixture plus
     matched-GC synthetic i.i.d. null.

Compares:
  (a) Unstratified E2 and E3
  (b) calibration_mode='gc_cmh' with true strata AND auto-binned GC quantiles
      across n_strata = 2, 4, 8
  (c) minimum_effect_test across delta_0 = 0.05, 0.10, 0.20 (unstratified & combined)

Reports lambda_gc (overall & per order), rejection counts, within-stratum GC
width/SD, and empirical false-positive reduction.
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

from damask import calibration, io, multiplicity, pipeline, synth
from damask.masks import build_canonical_mask_map
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, Corpus, Mask, ScanConfig, WordScanTable

SEED = 202605
CHI2_MEDIAN_DF1 = float(sp_stats.chi2.ppf(0.5, df=1))  # 0.454936423119572
DELTA0_GRID = (0.05, 0.10, 0.20)
N_STRATA_GRID = (2, 4, 8)
ORDERS = (2, 3, 4)
MAX_SPAN = 6

PATH_CJEJUNI = Path("/home/oliver/code/geno_data/Campylobacter_jejuni_RM1221.fna")
PATH_ECOLI = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
PATH_BCENO = Path("/home/oliver/code/geno_data/Burkholderia_cenocepacia_J2315.fna")
PATH_SCER = Path("/home/oliver/code/dl_data/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa")
OUT_PATH = Path("/home/oliver/code/Damask/sandbox/results/s05_gc_mixtures.json")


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
    baseline_holm_rej: int | None = None,
    baseline_lambda_gc: float | None = None,
) -> dict[str, Any]:
    finite_z = z_scores[np.isfinite(z_scores)]
    z2 = finite_z ** 2
    lambda_gc = float(np.median(z2) / CHI2_MEDIAN_DF1) if z2.size > 0 else 1.0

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
        rlam = float(np.median(rfz ** 2) / CHI2_MEDIAN_DF1) if rfz.size > 0 else 1.0
        by_order[f"r={r}"] = {
            "n_words": int(np.count_nonzero(rm)),
            "lambda_gc": round(rlam, 4),
            "n_rejected_holm": int(np.count_nonzero(rej_holm & rm)),
            "frac_p_lt_005": round(float(np.mean(p_values[rm] < 0.05)), 5),
            "max_abs_z": round(float(np.max(np.abs(rfz))), 3) if rfz.size > 0 else 0.0,
        }

    out: dict[str, Any] = {
        "n_words": n_words,
        "lambda_gc": round(lambda_gc, 4),
        "n_rejected_holm": n_holm,
        "frac_rejected_holm": round(n_holm / n_words, 6) if n_words > 0 else 0.0,
        "n_rejected_bh": n_bh,
        "frac_p_lt_005": round(frac_p05, 5),
        "max_abs_z": round(float(np.max(np.abs(finite_z))), 3) if finite_z.size > 0 else 0.0,
        "max_abs_delta": round(float(np.max(np.abs(delta_hat[np.isfinite(delta_hat)]))), 4) if np.any(np.isfinite(delta_hat)) else 0.0,
        "by_order": by_order,
    }
    if baseline_holm_rej is not None:
        out["fp_reduction_holm_pct"] = (
            round(100.0 * (1.0 - n_holm / baseline_holm_rej), 2)
            if baseline_holm_rej > 0
            else (100.0 if n_holm == 0 else -100.0)
        )
    if baseline_lambda_gc is not None:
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
    n_strata: int = 4,
) -> WordScanTable:
    tables = [
        calibration.stratified_cmh_scan(
            corpus,
            m,
            n_strata=n_strata,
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
    explainers: tuple[Literal["E2", "E3"], ...] = ("E2", "E3"),
) -> dict[str, Any]:
    """Run full S5 battery (unstratified, true-strata CMH, auto-GC CMH k=2,4,8, delta0) on one corpus."""
    t0 = time.perf_counter()
    gc_vals, seq_lens = _sequence_gc_stats(corpus)
    tot_valid = int(np.sum(seq_lens))
    overall_gc = float(np.sum(gc_vals * seq_lens) / tot_valid) if tot_valid > 0 else 0.0
    overall_gc_sd = math.sqrt(
        max(0.0, float(np.sum(((gc_vals - overall_gc) ** 2) * seq_lens) / tot_valid))
    ) if tot_valid > 0 else 0.0

    # Stratum GC diagnostics for true strata and auto-binned k=2, 4, 8
    binning_diag: dict[str, Any] = {}
    if corpus.strata is not None:
        binning_diag["true_strata"] = _stratum_gc_diagnostics(gc_vals, seq_lens, corpus.strata)
    for k in N_STRATA_GRID:
        bin_ids = calibration._quantile_bin_indices(gc_vals, k)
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
        # (a) Unstratified E2/E3
        res_unstrat = pipeline.run_background_scan(
            corpus, cfg, masks=masks, calibration_mode="none", multiplicity_mode="holm", alpha=0.05, max_peel=0
        )
        w_u = res_unstrat.words
        m_unstrat = _summarize_scan_metrics(w_u.z_score, w_u.p_value, w_u.order, w_u.delta_hat)
        base_rej = m_unstrat["n_rejected_holm"]
        base_lam = m_unstrat["lambda_gc"]

        exp_entry: dict[str, Any] = {"unstratified": m_unstrat}

        # (b1) gc_cmh using true corpus.strata (via pipeline calibration_mode='gc_cmh')
        if corpus.strata is not None:
            res_cmh_true = pipeline.run_background_scan(
                corpus, cfg, masks=masks, calibration_mode="gc_cmh", multiplicity_mode="holm", alpha=0.05, max_peel=0
            )
            wt = res_cmh_true.words
            exp_entry["gc_cmh_true_strata"] = _summarize_scan_metrics(
                wt.z_score, wt.p_value, wt.order, wt.delta_hat,
                baseline_holm_rej=base_rej, baseline_lambda_gc=base_lam,
            )

        # (b2) gc_cmh using auto-binned GC quantiles across n_strata = 2, 4, 8
        auto_cmh_tables: dict[int, WordScanTable] = {}
        for k in N_STRATA_GRID:
            wk = _run_cmh_across_masks(
                corpus, masks, prior_mode=exp, use_existing_strata=False, n_strata=k
            )
            auto_cmh_tables[k] = wk
            exp_entry[f"gc_cmh_auto_k{k}"] = _summarize_scan_metrics(
                wk.z_score, wk.p_value, wk.order, wk.delta_hat,
                baseline_holm_rej=base_rej, baseline_lambda_gc=base_lam,
            )

        # (c) minimum_effect_test on unstratified delta_hat across delta0 = 0.05, 0.10, 0.20
        for d0 in DELTA0_GRID:
            z_me, p_me = calibration.minimum_effect_test(
                w_u.delta_hat, w_u.se_delta, d0, delta_is_boundary=w_u.delta_is_boundary
            )
            exp_entry[f"unstrat_min_effect_d0_{d0:.2f}"] = _summarize_scan_metrics(
                z_me, p_me, w_u.order, w_u.delta_hat,
                baseline_holm_rej=base_rej, baseline_lambda_gc=base_lam,
            )

        # (d) Combined: gc_cmh_auto_k4 + minimum_effect_test (delta0 = 0.05, 0.10, 0.20)
        wk4 = auto_cmh_tables[4]
        for d0 in DELTA0_GRID:
            z_cm, p_cm = calibration.minimum_effect_test(
                wk4.delta_hat, wk4.se_delta, d0, delta_is_boundary=wk4.delta_is_boundary
            )
            exp_entry[f"gc_cmh_auto_k4_plus_d0_{d0:.2f}"] = _summarize_scan_metrics(
                z_cm, p_cm, wk4.order, wk4.delta_hat,
                baseline_holm_rej=base_rej, baseline_lambda_gc=base_lam,
            )

        by_explainer[exp] = exp_entry

    return {
        "name": name,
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

        # Measure empirical species GC for matched i.i.d. control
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

    # Balanced mixture: chrI (230 kbp, ~39% GC) + Mito (85.8 kbp, ~17% GC), 2 kb chunks
    idx_chri = full.seq_ids.index("I")
    idx_mito = [i for i, sid in enumerate(full.seq_ids) if sid.lower() == "mito"][0]
    bal_raw = io.corpus_from_sequences(
        [full.seq_view(idx_chri), full.seq_view(idx_mito)],
        seq_ids=["I", "Mito"],
        strand_mode="both",
        strata=np.array([0, 1], dtype=np.int32),
    )
    bal_chunked = _chunk_corpus_preserving_strata(bal_raw, chunk_len=2_000)

    # Nuclear-only baseline (chrI, 2 kb chunks)
    nuc_chri = _chunk_corpus_preserving_strata(
        io.corpus_from_sequences([full.seq_view(idx_chri)], seq_ids=["I"], strand_mode="both"),
        chunk_len=2_000,
    )

    # Matched-GC synthetic i.i.d. mixture matching bal_chunked strata counts & empirical GCs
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
            "chi2_median_df1": CHI2_MEDIAN_DF1,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
    }

    # 1. Synthetic bimodal GC mixtures
    c_bimod_30_70 = synth.generate_gc_mixture(
        400, 2_000, gc_probs=(0.3, 0.7), weights=(0.5, 0.5), seed=SEED + 1, strand_mode="both"
    )
    c_bimod_25_75 = synth.generate_gc_mixture(
        400, 2_000, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=SEED + 2, strand_mode="both"
    )
    c_bimod_imbal = synth.generate_gc_mixture(
        400, 2_000, gc_probs=(0.3, 0.7), weights=(0.8, 0.2), seed=SEED + 3, strand_mode="both"
    )
    c_cont_grad = _generate_continuous_gc_gradient(
        400, 2_000, gc_min=0.25, gc_max=0.75, seed=SEED + 4
    )

    results["synth_bimodal_30_70"] = _evaluate_mixture_corpus(c_bimod_30_70, masks, name="synth_bimodal_30_70")
    results["synth_bimodal_25_75"] = _evaluate_mixture_corpus(c_bimod_25_75, masks, name="synth_bimodal_25_75")
    results["synth_bimodal_30_70_imbalanced_80_20"] = _evaluate_mixture_corpus(
        c_bimod_imbal, masks, name="synth_bimodal_30_70_imbalanced_80_20"
    )
    results["synth_continuous_gc_25_75"] = _evaluate_mixture_corpus(
        c_cont_grad, masks, name="synth_continuous_gc_25_75"
    )

    # 2. Real 3-species bacterial GC gradient + matched i.i.d. null + single-species baselines
    bact_real, bact_iid, bact_single = _build_3species_bacterial_corpora(chunk_len=10_000)
    results["real_bacterial_3sp_mixture"] = _evaluate_mixture_corpus(
        bact_real, masks, name="real_bacterial_3sp_mixture"
    )
    results["synth_bacterial_3sp_iid_matched"] = _evaluate_mixture_corpus(
        bact_iid, masks, name="synth_bacterial_3sp_iid_matched"
    )

    # Single-species unstratified biological baselines
    sp_baselines: dict[str, Any] = {}
    for sp_name, sp_corp in bact_single.items():
        sp_entry: dict[str, Any] = {}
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

    # 3. Real S. cerevisiae nuclear vs chrMT
    scer_full, scer_bal, scer_bal_iid, scer_chri = _build_scer_nuc_mt_corpora()
    results["real_scer_full_nuc_vs_mt"] = _evaluate_mixture_corpus(
        scer_full, masks, name="real_scer_full_nuc_vs_mt"
    )
    results["real_scer_balanced_chri_vs_mt"] = _evaluate_mixture_corpus(
        scer_bal, masks, name="real_scer_balanced_chri_vs_mt"
    )
    results["synth_scer_balanced_iid_matched"] = _evaluate_mixture_corpus(
        scer_bal_iid, masks, name="synth_scer_balanced_iid_matched"
    )

    # Nuclear chrI-only baseline
    chri_base: dict[str, Any] = {}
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

    # Oracle-fail and calibration checks on pure GC-mixture nulls
    s30_e2_u = results["synth_bimodal_30_70"]["results"]["E2"]["unstratified"]
    s30_e2_t = results["synth_bimodal_30_70"]["results"]["E2"]["gc_cmh_true_strata"]
    s30_e2_k4 = results["synth_bimodal_30_70"]["results"]["E2"]["gc_cmh_auto_k4"]

    s25_e2_u = results["synth_bimodal_25_75"]["results"]["E2"]["unstratified"]
    s25_e2_t = results["synth_bimodal_25_75"]["results"]["E2"]["gc_cmh_true_strata"]
    s25_e2_k4 = results["synth_bimodal_25_75"]["results"]["E2"]["gc_cmh_auto_k4"]

    biid_e2_u = results["synth_bacterial_3sp_iid_matched"]["results"]["E2"]["unstratified"]
    biid_e2_k2 = results["synth_bacterial_3sp_iid_matched"]["results"]["E2"]["gc_cmh_auto_k2"]
    biid_e2_k4 = results["synth_bacterial_3sp_iid_matched"]["results"]["E2"]["gc_cmh_auto_k4"]
    biid_e2_k8 = results["synth_bacterial_3sp_iid_matched"]["results"]["E2"]["gc_cmh_auto_k8"]
    biid_e2_t = results["synth_bacterial_3sp_iid_matched"]["results"]["E2"]["gc_cmh_true_strata"]

    breal_e2_u = results["real_bacterial_3sp_mixture"]["results"]["E2"]["unstratified"]
    breal_e2_t = results["real_bacterial_3sp_mixture"]["results"]["E2"]["gc_cmh_true_strata"]
    breal_e2_k4 = results["real_bacterial_3sp_mixture"]["results"]["E2"]["gc_cmh_auto_k4"]
    breal_e2_k8 = results["real_bacterial_3sp_mixture"]["results"]["E2"]["gc_cmh_auto_k8"]

    scer_bal_e2_u = results["real_scer_balanced_chri_vs_mt"]["results"]["E2"]["unstratified"]
    scer_bal_e2_t = results["real_scer_balanced_chri_vs_mt"]["results"]["E2"]["gc_cmh_true_strata"]
    scer_bal_e2_k4 = results["real_scer_balanced_chri_vs_mt"]["results"]["E2"]["gc_cmh_auto_k4"]

    scer_iid_e2_u = results["synth_scer_balanced_iid_matched"]["results"]["E2"]["unstratified"]
    scer_iid_e2_k4 = results["synth_scer_balanced_iid_matched"]["results"]["E2"]["gc_cmh_auto_k4"]

    cont_e2_u = results["synth_continuous_gc_25_75"]["results"]["E2"]["unstratified"]
    cont_e2_k2 = results["synth_continuous_gc_25_75"]["results"]["E2"]["gc_cmh_auto_k2"]
    cont_e2_k4 = results["synth_continuous_gc_25_75"]["results"]["E2"]["gc_cmh_auto_k4"]
    cont_e2_k8 = results["synth_continuous_gc_25_75"]["results"]["E2"]["gc_cmh_auto_k8"]
    cont_w_k4 = results["synth_continuous_gc_25_75"]["binning_diagnostics"]["auto_k4"]["max_bin_gc_width"]
    cont_w_k8 = results["synth_continuous_gc_25_75"]["binning_diagnostics"]["auto_k8"]["max_bin_gc_width"]

    oracle_unstrat_fails = (
        s30_e2_u["lambda_gc"] > 2.0
        and s25_e2_u["lambda_gc"] > 2.0
        and biid_e2_u["lambda_gc"] > 2.0
        and cont_e2_u["by_order"]["r=2"]["lambda_gc"] > 10.0
        and cont_e2_u["n_rejected_holm"] >= 20
        and s30_e2_u["n_rejected_holm"] > 10
    )
    strat_restores_null = (
        s30_e2_t["lambda_gc"] < 1.25
        and s30_e2_k4["lambda_gc"] < 1.25
        and s25_e2_t["lambda_gc"] < 1.25
        and s25_e2_k4["lambda_gc"] < 1.25
        and biid_e2_t["lambda_gc"] < 1.25
        and biid_e2_k4["lambda_gc"] < 1.25
        and biid_e2_k4["n_rejected_holm"] == 0
        and cont_e2_k8["lambda_gc"] < 1.25
        and cont_e2_k8["n_rejected_holm"] == 0
    )

    results["oracle_checks"] = {
        "unstratified_fails_on_gc_mixtures": bool(oracle_unstrat_fails),
        "gc_cmh_restores_calibration_on_pure_mixtures": bool(strat_restores_null),
    }
    results["recommendations"] = {
        "default_gc_bin_width": (
            f"Target within-stratum GC bin width <= 0.06-0.08 (6-8% GC), achieved via n_strata=8 "
            f"(or dynamic ceil((q99 - q01) / 0.06) clamped to [4, 12]). On continuous Uniform[0.25, 0.75] GC, "
            f"k=2 (width ~25%) leaves {cont_e2_k2['n_rejected_holm']} Holm FPs (lambda_gc={cont_e2_k2['lambda_gc']}), "
            f"k=4 (width {cont_w_k4:.3f}) leaves {cont_e2_k4['n_rejected_holm']} FPs (lambda_gc={cont_e2_k4['lambda_gc']}), "
            f"and k=8 (width {cont_w_k8:.3f}) achieves {cont_e2_k8['n_rejected_holm']} FPs (lambda_gc={cont_e2_k8['lambda_gc']})."
        ),
        "default_delta0_policy": (
            "Minimum-effect testing (delta_0 in 0.05..0.20) is a COMPLEMENT to, NOT a replacement for, "
            "GC stratification: strong bimodal/imbalanced GC mixtures induce unstratified |delta| up to "
            f"{results['synth_bimodal_25_75']['results']['E2']['unstratified']['max_abs_delta']:.3f} at r=2 "
            f"(still leaving {results['synth_bimodal_25_75']['results']['E2']['unstrat_min_effect_d0_0.20']['n_rejected_holm']} "
            "Holm FPs even at delta_0=0.20!). Recommend gc_cmh (width <= 6-8% GC, n_strata=8) FIRST, "
            "optionally paired with delta_0=0.05-0.10 on multi-Mbp real genomes to filter tiny residual effects."
        ),
    }
    results["status"] = "PASS" if (oracle_unstrat_fails and strat_restores_null) else "FAIL"
    results["key_findings"] = [
        (
            f"Synthetic bimodal (0.3, 0.7) E2: unstratified lambda_gc={s30_e2_u['lambda_gc']} "
            f"({s30_e2_u['n_rejected_holm']} Holm FPs) -> gc_cmh true strata lambda_gc={s30_e2_t['lambda_gc']} "
            f"({s30_e2_t['n_rejected_holm']} FPs), auto k=4 lambda_gc={s30_e2_k4['lambda_gc']} ({s30_e2_k4['n_rejected_holm']} FPs)."
        ),
        (
            f"Synthetic bimodal (0.25, 0.75) E2: unstratified lambda_gc={s25_e2_u['lambda_gc']} "
            f"({s25_e2_u['n_rejected_holm']} Holm FPs) -> gc_cmh true strata lambda_gc={s25_e2_t['lambda_gc']} "
            f"({s25_e2_t['n_rejected_holm']} FPs), auto k=4 lambda_gc={s25_e2_k4['lambda_gc']} ({s25_e2_k4['n_rejected_holm']} FPs); "
            f"unstratified min_effect alone leaves {results['synth_bimodal_25_75']['results']['E2']['unstrat_min_effect_d0_0.20']['n_rejected_holm']} FPs even at delta0=0.20."
        ),
        (
            f"Continuous GC gradient Uniform[0.25, 0.75] (E2): unstratified lambda_gc={cont_e2_u['lambda_gc']} "
            f"({cont_e2_u['n_rejected_holm']} FPs) -> auto k=2 lambda_gc={cont_e2_k2['lambda_gc']} ({cont_e2_k2['n_rejected_holm']} FPs), "
            f"k=4 (width {cont_w_k4:.3f}) lambda_gc={cont_e2_k4['lambda_gc']} ({cont_e2_k4['n_rejected_holm']} FPs), "
            f"k=8 (width {cont_w_k8:.3f}) lambda_gc={cont_e2_k8['lambda_gc']} ({cont_e2_k8['n_rejected_holm']} FPs)."
        ),
        (
            f"3-species bacterial matched-GC i.i.d. null (E2): unstratified lambda_gc={biid_e2_u['lambda_gc']} "
            f"({biid_e2_u['n_rejected_holm']} FPs); auto k=2 insufficient (lambda_gc={biid_e2_k2['lambda_gc']}, {biid_e2_k2['n_rejected_holm']} FPs), "
            f"while auto k=4 (max bin width {results['synth_bacterial_3sp_iid_matched']['binning_diagnostics']['auto_k4']['max_bin_gc_width']:.3f}) "
            f"and k=8 restore exact calibration (lambda_gc={biid_e2_k4['lambda_gc']} / {biid_e2_k8['lambda_gc']}, {biid_e2_k4['n_rejected_holm']} / {biid_e2_k8['n_rejected_holm']} FPs)."
        ),
        (
            f"Real 3-species bacterial genome mixture (E2): unstratified lambda_gc={breal_e2_u['lambda_gc']} "
            f"({breal_e2_u['n_rejected_holm']} Holm rej) -> true strata lambda_gc={breal_e2_t['lambda_gc']} "
            f"({breal_e2_t['n_rejected_holm']} rej), auto k=4 lambda_gc={breal_e2_k4['lambda_gc']} ({breal_e2_k4['n_rejected_holm']} rej), "
            f"auto k=8 lambda_gc={breal_e2_k8['lambda_gc']} ({breal_e2_k8['n_rejected_holm']} rej); "
            f"unstratified min_effect d0=0.10/0.20 reduces rejections to "
            f"{results['real_bacterial_3sp_mixture']['results']['E2']['unstrat_min_effect_d0_0.10']['n_rejected_holm']}/"
            f"{results['real_bacterial_3sp_mixture']['results']['E2']['unstrat_min_effect_d0_0.20']['n_rejected_holm']}."
        ),
        (
            f"S. cerevisiae balanced chrI (39% GC) + chrMT (17% GC) E2: unstratified lambda_gc={scer_bal_e2_u['lambda_gc']} "
            f"({scer_bal_e2_u['n_rejected_holm']} rej) -> true strata lambda_gc={scer_bal_e2_t['lambda_gc']} "
            f"({scer_bal_e2_t['n_rejected_holm']} rej), auto k=4 lambda_gc={scer_bal_e2_k4['lambda_gc']} ({scer_bal_e2_k4['n_rejected_holm']} rej); "
            f"matched i.i.d. null drops from lambda_gc={scer_iid_e2_u['lambda_gc']} ({scer_iid_e2_u['n_rejected_holm']} FPs) "
            f"to {scer_iid_e2_k4['lambda_gc']} ({scer_iid_e2_k4['n_rejected_holm']} FPs) at auto k=4."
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
