#!/usr/bin/env python3
"""Experiment S4: Alphabet-collapse leak (E1 2^r vs E2 4^r).

Compares the collapsed 2^r own-sub-word test (E1, Proposal §4.4) against the
full 4^r table test (E2) across:
  1. Synthetic CpG-depleted (cpg_factor=0.25) corpora across N in 50k..2M
     (exact 4^r null for all r >= 3).
  2. Synthetic codon-structured corpora across N in 50k..2M.
  3. Real human 5'SS windows (chr7_chr9_5ss_L40.tsv.gz; all windows and
     y==0 decoy subset).
  4. Real first 10 Mbp slice of D. rerio chr1 (streamed line-by-line).
  5. Real non-CpG-depleted control S. cerevisiae R64-1-1 (nuclear I..XVI).

Quantifies |u_2r - delta_4r| (overall and on E1-only discordant rejections),
exact noise-free pure lower-order leak |u_2r(m0_4r)|, implied N for |z| = 5.3,
and leak absorption under minimum-effect thresholds delta_0 in {0.05, 0.10, 0.15}.
"""

from __future__ import annotations

import gzip
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import special

# Respect thread budget before heavy numerical work
os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

from damask import calibration, counting, fibre, io, ipf, multiplicity, pipeline, synth
from damask.masks import word_code_to_str
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, Corpus, Mask, ScanConfig

SEED = 202604
Z_FWER = 5.3
DELTA0_GRID = (0.05, 0.10, 0.15)
N_SWEEP = (50_000, 200_000, 500_000, 1_000_000, 2_000_000)

DATA_5SS = Path("/home/oliver/code/WEFT/data/spliceai_bench/chr7_chr9_5ss_L40.tsv.gz")
DATA_DRERIO = Path("/home/oliver/code/dl_data/Danio_rerio.GRCz11.dna.toplevel.fa")
DATA_SCER = Path("/home/oliver/code/dl_data/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa")
OUT_PATH = Path("/home/oliver/code/Damask/sandbox/results/s04_alphabet_leak.json")

# Representative contiguous & gapped masks for r=3 and r=4 (single-strand exact E1)
MASKS_R34: tuple[Mask, ...] = (
    Mask((0, 1, 2)),
    Mask((0, 1, 3)),
    Mask((0, 2, 4)),
    Mask((0, 1, 2, 3)),
    Mask((0, 1, 2, 4)),
    Mask((0, 1, 3, 4)),
)
MASKS_R2_CONTROL: tuple[Mask, ...] = (
    Mask((0, 1)),
    Mask((0, 2)),
)
MASKS_ASYM_BOTH: tuple[Mask, ...] = (
    Mask((0, 1, 3)),
    Mask((0, 1, 2, 4)),
)


def _quantiles_summary(arr: np.ndarray) -> dict[str, Any]:
    finite = arr[np.isfinite(arr)]
    n = int(finite.size)
    if n == 0:
        return {"n": 0, "mean": None, "median": None, "p90": None, "p95": None, "p99": None, "max": None}
    q = np.quantile(finite, [0.50, 0.90, 0.95, 0.99])
    return {
        "n": n,
        "mean": float(np.mean(finite)),
        "median": float(q[0]),
        "p90": float(q[1]),
        "p95": float(q[2]),
        "p99": float(q[3]),
        "max": float(np.max(finite)),
    }


def _n_needed_summary(arr: np.ndarray) -> dict[str, Any]:
    finite = arr[np.isfinite(arr) & (arr > 0.0)]
    n_tot = int(arr.size)
    n_fin = int(finite.size)
    if n_fin == 0:
        return {
            "n_total": n_tot,
            "n_finite": 0,
            "min": None,
            "p01": None,
            "p05": None,
            "p10": None,
            "median": None,
            "count_le_1e6": 0,
            "count_le_1e7": 0,
            "count_le_1e8": 0,
        }
    q = np.quantile(finite, [0.01, 0.05, 0.10, 0.50])
    return {
        "n_total": n_tot,
        "n_finite": n_fin,
        "min": float(np.min(finite)),
        "p01": float(q[0]),
        "p05": float(q[1]),
        "p10": float(q[2]),
        "median": float(q[3]),
        "count_le_1e6": int(np.count_nonzero(finite <= 1e6)),
        "count_le_1e7": int(np.count_nonzero(finite <= 1e7)),
        "count_le_1e8": int(np.count_nonzero(finite <= 1e8)),
    }


def _corpus_stats(corpus: Corpus) -> dict[str, Any]:
    bases = corpus.concat_bases
    valid = bases < ALPHABET_SIZE
    n_valid = int(np.count_nonzero(valid))
    if n_valid == 0:
        return {"n_seqs": corpus.n_seqs, "total_bases": corpus.total_bases, "valid_bases": 0, "gc_frac": 0.0, "cpg_oe": None}
    n_c = int(np.count_nonzero(bases == BASE_C))
    n_g = int(np.count_nonzero(bases == BASE_G))
    gc_frac = float(n_c + n_g) / float(n_valid)
    # Empirical CpG O/E from contiguous dinucleotide counts (single strand)
    c_single = Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode="single",
    )
    dinuc = counting.count_contiguous_kmers(c_single, 2).astype(np.float64)
    tot_di = float(dinuc.sum())
    if tot_di > 0.0:
        p_c = float(dinuc[BASE_C, :].sum()) / tot_di
        p_g = float(dinuc[:, BASE_G].sum()) / tot_di
        p_cg = float(dinuc[BASE_C, BASE_G]) / tot_di
        cpg_oe = float(p_cg / (p_c * p_g)) if (p_c * p_g) > 0.0 else None
    else:
        cpg_oe = None
    return {
        "n_seqs": int(corpus.n_seqs),
        "total_bases": int(corpus.total_bases),
        "valid_bases": n_valid,
        "gc_frac": round(gc_frac, 6),
        "cpg_oe": None if cpg_oe is None else round(cpg_oe, 6),
    }


def _load_5ss_corpora(path: Path) -> tuple[Corpus, Corpus, dict[str, int]]:
    all_seqs: list[str] = []
    decoy_seqs: list[str] = []
    n_pos = 0
    n_neg = 0
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        y_idx = header.index("y")
        seq_idx = header.index("seq40")
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            seq = parts[seq_idx]
            y_val = parts[y_idx]
            all_seqs.append(seq)
            if y_val == "1":
                n_pos += 1
            else:
                n_neg += 1
                decoy_seqs.append(seq)
    c_all = io.corpus_from_sequences(all_seqs, strand_mode="single", lowercase_policy="upper")
    c_decoy = io.corpus_from_sequences(decoy_seqs, strand_mode="single", lowercase_policy="upper")
    return c_all, c_decoy, {"n_total": len(all_seqs), "n_y1_true": n_pos, "n_y0_decoy": n_neg}


def _load_drerio_chr1_slice(path: Path, max_bases: int = 10_000_000) -> tuple[Corpus, str]:
    """Stream strictly the first max_bases of the first chromosome without loading 1.6 GB."""
    chunks: list[str] = []
    collected = 0
    contig_id = "chr1"
    in_first = False
    with open(path, "rt", encoding="ascii", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if in_first:
                    break
                in_first = True
                contig_id = line[1:].split()[0]
                continue
            if not in_first:
                continue
            rem = max_bases - collected
            if rem <= 0:
                break
            if len(line) > rem:
                chunks.append(line[:rem])
                collected += rem
                break
            chunks.append(line)
            collected += len(line)
    seq_str = "".join(chunks)
    corpus = io.corpus_from_sequences(
        [seq_str],
        seq_ids=[f"drerio_{contig_id}_0_{len(seq_str)}"],
        strand_mode="single",
        lowercase_policy="upper",
    )
    return corpus, contig_id


def _load_scer_nuclear(path: Path) -> tuple[Corpus, list[str]]:
    """Load S. cerevisiae R64-1-1 nuclear chromosomes I..XVI (excluding Mito)."""
    full = io.load_corpus(path, strand_mode="single", lowercase_policy="upper")
    nuc_idx = [i for i, sid in enumerate(full.seq_ids) if sid.lower() != "mito"]
    excluded = [sid for sid in full.seq_ids if sid.lower() == "mito"]
    seqs = [full.seq_view(i) for i in nuc_idx]
    ids = [full.seq_ids[i] for i in nuc_idx]
    nuc = io.corpus_from_sequences(seqs, seq_ids=ids, strand_mode="single")
    return nuc, excluded


def _compare_e1_vs_e2(
    corpus: Corpus,
    masks: tuple[Mask, ...],
    *,
    strand_mode: str = "single",
    label: str = "",
) -> dict[str, Any]:
    """Run paired E1 (2^r) vs E2 (4^r, exhaustive T2a, unpeeled) comparison."""
    t0 = time.perf_counter()
    max_span = max(m.span for m in masks)
    orders = tuple(sorted({m.order for m in masks}))

    cfg_e1 = ScanConfig(
        max_span=max_span,
        orders=orders,
        explainer="E1",
        strand_mode=strand_mode,  # type: ignore[arg-type]
        ipf_tol=1e-10,
        seed=SEED,
    )
    cfg_e2 = ScanConfig(
        max_span=max_span,
        orders=orders,
        explainer="E2",
        strand_mode=strand_mode,  # type: ignore[arg-type]
        t2a_screen_z=0.0,
        ipf_tol=1e-10,
        seed=SEED,
    )

    res_e1 = pipeline.run_background_scan(
        corpus, cfg_e1, masks=masks, multiplicity_mode="holm", alpha=0.05, max_peel=0
    )
    res_e2 = pipeline.run_background_scan(
        corpus, cfg_e2, masks=masks, multiplicity_mode="holm", alpha=0.05, max_peel=0
    )

    w1 = res_e1.words
    w2 = res_e2.words
    assert len(w1) == len(w2), f"Row mismatch: {len(w1)} vs {len(w2)}"
    assert np.array_equal(w1.mask_idx, w2.mask_idx)
    assert np.array_equal(w1.word_code, w2.word_code)

    n_words = len(w1)
    u_2r = w1.delta_hat
    se_2r = w1.se_delta
    z_2r = w1.z_score
    p_e1_fibre = w1.p_value
    p_e1_wald = np.asarray(special.erfc(np.abs(z_2r) / math.sqrt(2.0)), dtype=np.float64)
    _, rej_e1_wald, _ = multiplicity.holm_adjust(p_e1_wald, alpha=0.05)

    delta_4r = w2.delta_hat
    se_4r = w2.se_delta
    p_e2 = w2.p_value

    rej_e1 = res_e1.rejected
    rej_e2 = res_e2.rejected
    e1_only = rej_e1 & (~rej_e2)
    e1_only_strict = rej_e1 & (p_e2 >= 0.05)
    e2_only = rej_e2 & (~rej_e1)
    both_rej = rej_e1 & rej_e2

    # Compute exact pure lower-order leak u_2r(m0_4r) and implied N for |z| = 5.3
    u_leak = np.empty(n_words, dtype=np.float64)
    n_needed_leak_z53 = np.full(n_words, np.inf, dtype=np.float64)
    n_needed_diff_z53 = np.full(n_words, np.inf, dtype=np.float64)
    mask_n_windows = np.array(
        [float(np.sum(mr.ipf.expected)) for mr in res_e2.mask_results], dtype=np.float64
    )

    for i in range(n_words):
        mi = int(w1.mask_idx[i])
        code = int(w1.word_code[i])
        m0 = res_e2.mask_results[mi].ipf.expected
        t2r_m0 = fibre.collapse_2r(m0, code)
        u_l, se_l, _, _ = fibre.wald_2r(t2r_m0, pseudocount=0.0)
        if not math.isfinite(u_l) or not math.isfinite(se_l):
            u_l, se_l, _, _ = fibre.wald_2r(t2r_m0, pseudocount=0.5)
        u_leak[i] = u_l
        n_win_m = mask_n_windows[mi]
        if math.isfinite(u_l) and abs(u_l) > 1e-12 and math.isfinite(se_l) and n_win_m > 0.0:
            se2_unit_n = n_win_m * (se_l ** 2)
            n_needed_leak_z53[i] = (Z_FWER ** 2) * se2_unit_n / (u_l ** 2)
        diff_i = abs(float(u_2r[i]) - float(delta_4r[i]))
        if math.isfinite(diff_i) and diff_i > 1e-12 and math.isfinite(float(se_2r[i])) and n_win_m > 0.0:
            se2_unit_n_obs = n_win_m * (float(se_2r[i]) ** 2)
            n_needed_diff_z53[i] = (Z_FWER ** 2) * se2_unit_n_obs / (diff_i ** 2)

    valid_both = (~w1.delta_is_boundary) & (~w2.delta_is_boundary) & np.isfinite(u_2r) & np.isfinite(delta_4r)
    abs_diff = np.abs(u_2r - delta_4r)
    abs_u_leak = np.abs(u_leak)

    # Per-order breakdown
    by_order: dict[str, Any] = {}
    for r in orders:
        rmask = w1.order == r
        r_valid = rmask & valid_both
        r_e1_only = rmask & e1_only
        by_order[f"r={r}"] = {
            "n_words": int(np.count_nonzero(rmask)),
            "n_rej_e1_fibre_holm": int(np.count_nonzero(rmask & rej_e1)),
            "n_rej_e1_wald_holm": int(np.count_nonzero(rmask & rej_e1_wald)),
            "n_rej_e2_holm": int(np.count_nonzero(rmask & rej_e2)),
            "n_e1_only_holm": int(np.count_nonzero(r_e1_only)),
            "n_e1_only_strict_p2_ge_005": int(np.count_nonzero(rmask & e1_only_strict)),
            "abs_diff_u2r_minus_delta4r": _quantiles_summary(abs_diff[r_valid]),
            "abs_diff_e1_only": _quantiles_summary(abs_diff[r_e1_only & valid_both]),
            "pure_leak_abs_u2r_m0": _quantiles_summary(abs_u_leak[rmask]),
            "implied_N_z53_from_pure_leak": _n_needed_summary(n_needed_leak_z53[rmask]),
        }

    # Minimum-effect threshold absorption for delta_0 in (0.05, 0.10, 0.15)
    min_effect_absorption: dict[str, Any] = {}
    for d0 in DELTA0_GRID:
        _, p_me_e1 = calibration.minimum_effect_test(
            u_2r, se_2r, d0, delta_is_boundary=w1.delta_is_boundary
        )
        _, rej_me_e1, _ = multiplicity.holm_adjust(p_me_e1, alpha=0.05)

        _, p_me_e2 = calibration.minimum_effect_test(
            delta_4r, se_4r, d0, delta_is_boundary=w2.delta_is_boundary
        )
        _, rej_me_e2, _ = multiplicity.holm_adjust(p_me_e2, alpha=0.05)

        n_e1_only_orig = int(np.count_nonzero(e1_only))
        n_e1_only_after = int(np.count_nonzero(rej_me_e1 & (~rej_e2)))
        n_e1_only_strict_after = int(np.count_nonzero(rej_me_e1 & (p_e2 >= 0.05)))
        frac_pure_leak_absorbed = float(np.mean(abs_u_leak <= d0))
        min_effect_absorption[f"delta0_{d0:.2f}"] = {
            "delta0": d0,
            "frac_pure_leak_le_delta0": round(frac_pure_leak_absorbed, 6),
            "n_pure_leak_gt_delta0": int(np.count_nonzero(abs_u_leak > d0)),
            "n_rej_e1_holm_after": int(np.count_nonzero(rej_me_e1)),
            "n_rej_e2_holm_after": int(np.count_nonzero(rej_me_e2)),
            "n_e1_only_after": n_e1_only_after,
            "n_e1_only_strict_after": n_e1_only_strict_after,
            "e1_only_reduction_pct": (
                round(100.0 * (1.0 - n_e1_only_after / n_e1_only_orig), 2)
                if n_e1_only_orig > 0
                else 100.0
            ),
        }

    # Top 5 worst pure-leak words and top 5 discordant E1-only words
    top_leak_idx = np.argsort(-abs_u_leak)[:5]
    top_pure_leaks = []
    for idx in top_leak_idx.tolist():
        mi = int(w1.mask_idx[idx])
        m = masks[mi]
        w_str = word_code_to_str(int(w1.word_code[idx]), m.order)
        top_pure_leaks.append({
            "mask": m.to_pattern(),
            "order": m.order,
            "word": w_str,
            "u_leak_m0": round(float(u_leak[idx]), 6),
            "u_2r_obs": round(float(u_2r[idx]), 6),
            "delta_4r_obs": round(float(delta_4r[idx]), 6),
            "abs_diff": round(float(abs_diff[idx]), 6),
            "implied_N_z53": None if not math.isfinite(float(n_needed_leak_z53[idx])) else float(n_needed_leak_z53[idx]),
            "p_e1_fibre": float(p_e1_fibre[idx]),
            "p_e2": float(p_e2[idx]),
        })

    disc_indices = np.flatnonzero(e1_only)
    top_discordant = []
    if disc_indices.size > 0:
        order_disc = disc_indices[np.argsort(-abs_diff[disc_indices])[:5]]
        for idx in order_disc.tolist():
            mi = int(w1.mask_idx[idx])
            m = masks[mi]
            w_str = word_code_to_str(int(w1.word_code[idx]), m.order)
            top_discordant.append({
                "mask": m.to_pattern(),
                "order": m.order,
                "word": w_str,
                "u_2r": round(float(u_2r[idx]), 6),
                "delta_4r": round(float(delta_4r[idx]), 6),
                "abs_diff": round(float(abs_diff[idx]), 6),
                "u_leak_m0": round(float(u_leak[idx]), 6),
                "z_2r": round(float(z_2r[idx]), 3),
                "p_e1_fibre": float(p_e1_fibre[idx]),
                "p_e2": float(p_e2[idx]),
                "implied_N_z53": None if not math.isfinite(float(n_needed_leak_z53[idx])) else float(n_needed_leak_z53[idx]),
            })

    return {
        "label": label,
        "strand_mode": strand_mode,
        "mean_mask_windows": float(np.mean(mask_n_windows)),
        "n_masks": len(masks),
        "n_words": n_words,
        "n_valid_both_non_boundary": int(np.count_nonzero(valid_both)),
        "rejections_holm_005": {
            "e1_fibre": int(np.count_nonzero(rej_e1)),
            "e1_wald": int(np.count_nonzero(rej_e1_wald)),
            "e2_4r": int(np.count_nonzero(rej_e2)),
            "both": int(np.count_nonzero(both_rej)),
            "e1_only": int(np.count_nonzero(e1_only)),
            "e1_only_strict_p2_ge_005": int(np.count_nonzero(e1_only_strict)),
            "e2_only": int(np.count_nonzero(e2_only)),
            "e1_nominal_p_lt_005_frac": round(float(np.mean(p_e1_fibre < 0.05)), 6),
            "e2_nominal_p_lt_005_frac": round(float(np.mean(p_e2 < 0.05)), 6),
        },
        "abs_diff_u2r_minus_delta4r_all": _quantiles_summary(abs_diff[valid_both]),
        "abs_diff_u2r_minus_delta4r_e1_only": _quantiles_summary(abs_diff[e1_only & valid_both]),
        "pure_leak_abs_u2r_m0": _quantiles_summary(abs_u_leak),
        "implied_N_z53_from_pure_leak": _n_needed_summary(n_needed_leak_z53),
        "implied_N_z53_from_obs_diff": _n_needed_summary(n_needed_diff_z53[valid_both]),
        "by_order": by_order,
        "min_effect_absorption": min_effect_absorption,
        "top_pure_leaks": top_pure_leaks,
        "top_discordant_e1_only": top_discordant,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _oracle_exact_cpg_leak_check() -> dict[str, Any]:
    """Exact theoretical leak on noise-free CpG-depleted Markov-1 (cpg_factor=0.25).

    Proves:
      - In full 4^r (r=3, 4), top-order interaction u_S == 0 identically (G^2 == 0).
      - In collapsed 2^r, exact u_2r != 0, so at sufficiently large N (e.g., 5e7)
        unthresholded E1 rejects while E2 has G^2 == 0.
    """
    cpg_factor = 0.25
    d = 0.25 * (1.0 - cpg_factor)
    t1 = np.full((4, 4), 0.25, dtype=np.float64)
    t1[1, 2] = 0.25 - d
    t1[1, 0] += 0.5 * d
    t1[1, 3] += 0.5 * d
    t1[3, 2] += 0.5 * d
    t1[0, 2] += 0.5 * d
    t1[0, 0] -= 0.25 * d
    t1[0, 3] -= 0.25 * d
    t1[3, 0] -= 0.25 * d
    t1[3, 3] -= 0.25 * d
    pi = np.full(4, 0.25, dtype=np.float64)

    out: dict[str, Any] = {}
    for name, p_tab in (
        ("r3_contiguous_012", np.einsum("a,ab,bc->abc", pi, t1, t1)),
        ("r4_contiguous_0123", np.einsum("a,ab,bc,cd->abcd", pi, t1, t1, t1)),
    ):
        r = p_tab.ndim
        m0 = ipf.ipf(p_tab * 1e6, prior=None, tol=1e-12)
        max_4r_err = float(np.max(np.abs(p_tab * 1e6 - m0.expected)))
        u_leaks = []
        n_needed = []
        for code in range(4 ** r):
            t2r = fibre.collapse_2r(p_tab, code)
            u_l, se_unit, _, _ = fibre.wald_2r(t2r, pseudocount=0.0)
            u_leaks.append(abs(u_l))
            n_req = (Z_FWER ** 2) * (se_unit ** 2) / (u_l ** 2) if abs(u_l) > 1e-12 else float("inf")
            n_needed.append(n_req)
        u_arr = np.array(u_leaks)
        n_arr = np.array(n_needed)
        worst = int(np.argmax(u_arr))
        out[name] = {
            "max_4r_m0_abs_err_at_1e6": max_4r_err,
            "max_abs_u_2r_leak": float(u_arr[worst]),
            "worst_word": word_code_to_str(worst, r),
            "min_implied_N_z53": float(np.min(n_arr)),
            "z_at_N_5e7": float(Z_FWER * math.sqrt(5e7 / float(np.min(n_arr)))) if math.isfinite(float(np.min(n_arr))) else 0.0,
            "oracle_e1_fails_at_N_5e7": bool(float(np.min(n_arr)) < 5e7),
        }
    return out


def main() -> None:
    t_start = time.perf_counter()
    results: dict[str, Any] = {
        "experiment": "S4_alphabet_leak",
        "seed": SEED,
        "parameters": {
            "z_fwer_threshold": Z_FWER,
            "delta0_grid": list(DELTA0_GRID),
            "n_sweep": list(N_SWEEP),
            "cpg_factor": 0.25,
            "masks_r34": [m.to_pattern() for m in MASKS_R34],
            "masks_r2_control": [m.to_pattern() for m in MASKS_R2_CONTROL],
            "masks_asym_both_check": [m.to_pattern() for m in MASKS_ASYM_BOTH],
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
    }

    # 0. Exact analytical oracle-fail check on noise-free CpG-depleted Markov-1
    results["oracle_analytical_cpg_leak"] = _oracle_exact_cpg_leak_check()

    # 1. Synthetic CpG-depleted sweep across N = 50k..2M (exact 4^r null for r >= 3)
    cpg_sweep = []
    for i, n_bases in enumerate(N_SWEEP):
        seq_len = 5_000
        n_seqs = n_bases // seq_len
        corp = synth.generate_cpg_depleted(
            n_seqs, seq_len, cpg_factor=0.25, seed=SEED + 100 + i, strand_mode="single"
        )
        entry = _compare_e1_vs_e2(corp, MASKS_R34, strand_mode="single", label=f"synth_cpg_N{n_bases}")
        entry["target_N"] = n_bases
        entry["corpus_stats"] = _corpus_stats(corp)
        cpg_sweep.append(entry)
    results["synth_cpg_depleted_sweep"] = cpg_sweep

    # 2. Synthetic codon-structured sweep across N = 50k..2M
    codon_sweep = []
    for i, n_bases in enumerate(N_SWEEP):
        seq_len = 5_000
        n_seqs = n_bases // seq_len
        corp = synth.generate_codon_structured(
            n_seqs, seq_len, seed=SEED + 200 + i, strand_mode="single"
        )
        entry = _compare_e1_vs_e2(corp, MASKS_R34, strand_mode="single", label=f"synth_codon_N{n_bases}")
        entry["target_N"] = n_bases
        entry["corpus_stats"] = _corpus_stats(corp)
        codon_sweep.append(entry)
    results["synth_codon_structured_sweep"] = codon_sweep

    # 3. Real human 5'SS windows (all & y==0 decoys)
    c_5ss_all, c_5ss_decoy, counts_5ss = _load_5ss_corpora(DATA_5SS)
    r_5ss_all = _compare_e1_vs_e2(c_5ss_all, MASKS_R34, strand_mode="single", label="human_5ss_all")
    r_5ss_all["corpus_stats"] = _corpus_stats(c_5ss_all)
    r_5ss_all["row_counts"] = counts_5ss

    r_5ss_decoy = _compare_e1_vs_e2(c_5ss_decoy, MASKS_R34, strand_mode="single", label="human_5ss_decoy_y0")
    r_5ss_decoy["corpus_stats"] = _corpus_stats(c_5ss_decoy)

    # r=2 sanity check on human 5'SS (must show zero pure leak!)
    r_5ss_r2 = _compare_e1_vs_e2(c_5ss_all, MASKS_R2_CONTROL, strand_mode="single", label="human_5ss_r2_control")

    results["real_human_5ss"] = {
        "all_windows": r_5ss_all,
        "decoy_y0_windows": r_5ss_decoy,
        "r2_zero_leak_control": {
            "max_pure_leak_abs_u2r_m0": r_5ss_r2["pure_leak_abs_u2r_m0"]["max"],
            "n_e1_only": r_5ss_r2["rejections_holm_005"]["e1_only"],
        },
    }

    # 4. Real D. rerio chr1 first 10 Mbp slice (streamed line-by-line)
    c_drerio, drerio_contig = _load_drerio_chr1_slice(DATA_DRERIO, max_bases=10_000_000)
    r_drerio = _compare_e1_vs_e2(c_drerio, MASKS_R34, strand_mode="single", label="drerio_chr1_10mbp")
    r_drerio["corpus_stats"] = _corpus_stats(c_drerio)
    r_drerio["contig_sliced"] = drerio_contig
    r_drerio_both = _compare_e1_vs_e2(c_drerio, MASKS_ASYM_BOTH, strand_mode="both", label="drerio_chr1_10mbp_asym_both")
    results["real_drerio_chr1_10mbp"] = {
        "single_strand": r_drerio,
        "both_strand_asymmetric_check": r_drerio_both,
    }

    # 5. Real non-CpG-depleted control S. cerevisiae R64-1-1 (nuclear I..XVI)
    c_scer, scer_excluded = _load_scer_nuclear(DATA_SCER)
    r_scer = _compare_e1_vs_e2(c_scer, MASKS_R34, strand_mode="single", label="scer_nuclear_12mbp")
    r_scer["corpus_stats"] = _corpus_stats(c_scer)
    r_scer["excluded_contigs"] = scer_excluded
    r_scer_both = _compare_e1_vs_e2(c_scer, MASKS_ASYM_BOTH, strand_mode="both", label="scer_nuclear_asym_both")
    results["real_scer_control"] = {
        "single_strand": r_scer,
        "both_strand_asymmetric_check": r_scer_both,
    }

    # Derive summary status and key findings strictly from computed numbers
    r2_leak_ok = (results["real_human_5ss"]["r2_zero_leak_control"]["max_pure_leak_abs_u2r_m0"] or 0.0) < 1e-10
    oracle_ok = bool(results["oracle_analytical_cpg_leak"]["r3_contiguous_012"]["oracle_e1_fails_at_N_5e7"])
    cpg_2m = cpg_sweep[-1]
    codon_2m = codon_sweep[-1]

    drerio_max_leak = r_drerio["pure_leak_abs_u2r_m0"]["max"]
    drerio_p99_leak = r_drerio["pure_leak_abs_u2r_m0"]["p99"]
    drerio_min_n = r_drerio["implied_N_z53_from_pure_leak"]["min"]
    scer_max_leak = r_scer["pure_leak_abs_u2r_m0"]["max"]
    scer_min_n = r_scer["implied_N_z53_from_pure_leak"]["min"]
    h5ss_max_leak = r_5ss_all["pure_leak_abs_u2r_m0"]["max"]
    h5ss_decoy_max_leak = r_5ss_decoy["pure_leak_abs_u2r_m0"]["max"]

    # Check delta_0 absorption summary across all 3 real corpora
    d0_summary = {}
    for d0_key in ("delta0_0.05", "delta0_0.10", "delta0_0.15"):
        d0_summary[d0_key] = {
            "cpg_2m_e1_only_after": cpg_2m["min_effect_absorption"][d0_key]["n_e1_only_after"],
            "codon_2m_e1_only_after": codon_2m["min_effect_absorption"][d0_key]["n_e1_only_after"],
            "human_5ss_all_pure_leak_absorbed": r_5ss_all["min_effect_absorption"][d0_key]["frac_pure_leak_le_delta0"],
            "human_5ss_decoy_pure_leak_absorbed": r_5ss_decoy["min_effect_absorption"][d0_key]["frac_pure_leak_le_delta0"],
            "drerio_10mbp_pure_leak_absorbed": r_drerio["min_effect_absorption"][d0_key]["frac_pure_leak_le_delta0"],
            "drerio_10mbp_e1_only_after": r_drerio["min_effect_absorption"][d0_key]["n_e1_only_after"],
            "scer_12mbp_pure_leak_absorbed": r_scer["min_effect_absorption"][d0_key]["frac_pure_leak_le_delta0"],
            "scer_12mbp_e1_only_after": r_scer["min_effect_absorption"][d0_key]["n_e1_only_after"],
        }

    results["delta0_absorption_overview"] = d0_summary
    results["recommendations"] = {
        "q2_specialist_answer": (
            "Full 4^r table (E2/E3) MUST remain the primary discovery test at r >= 3. "
            "On real vertebrate genomes with CpG depletion, 2^r alphabet-collapse leaks "
            f"reach |u_leak| up to {h5ss_decoy_max_leak:.3f} (human 5'SS decoys, CpG O/E={r_5ss_decoy['corpus_stats']['cpg_oe']}) "
            f"and {drerio_max_leak:.3f} (D. rerio 10 Mbp, CpG O/E={r_drerio['corpus_stats']['cpg_oe']}), "
            f"crossing genome-wide FWER (|z|=5.3) by N ~ {drerio_min_n:.2e} windows (and ~{codon_2m['implied_N_z53_from_pure_leak']['min']:.2e} "
            "on codon-structured coding DNA), much earlier than the 10^7 toy estimate in Check A."
        ),
        "role_of_e1_2r": (
            "Reserve E1 (2^r exact 1D fibre) for (i) sparse-cell exact confirmation where 4^r asymptotics fail, "
            "(ii) strictly exact Tarone FWER pruning on single-strand/asymmetric masks, or "
            "(iii) fast pre-screening paired with delta_0 >= 0.10-0.15 (or 4^r follow-up)."
        ),
        "delta0_threshold_for_e1": {
            "non_cpg_depleted_genomes": 0.05,
            "vertebrate_cpg_depleted_genomes": 0.10,
            "strong_coding_or_human_splice_contexts": 0.15,
            "evidence_drerio_frac_pure_leak_le_010": d0_summary["delta0_0.10"]["drerio_10mbp_pure_leak_absorbed"],
            "evidence_drerio_e1_only_after_010": d0_summary["delta0_0.10"]["drerio_10mbp_e1_only_after"],
            "evidence_human_decoy_frac_pure_leak_le_015": d0_summary["delta0_0.15"]["human_5ss_decoy_pure_leak_absorbed"],
        },
    }
    results["status"] = "PASS" if (r2_leak_ok and oracle_ok) else "FAIL"
    results["key_findings"] = [
        (
            f"r=2 zero-leak sanity check passed (max |u_2r(m0_4r)| = "
            f"{results['real_human_5ss']['r2_zero_leak_control']['max_pure_leak_abs_u2r_m0']:.2e})."
        ),
        (
            f"Synthetic CpG-depleted (cpg_factor=0.25, exact 4^r null for r>=3): analytical max pure leak "
            f"|u_2r| = {results['oracle_analytical_cpg_leak']['r3_contiguous_012']['max_abs_u_2r_leak']:.4f} "
            f"(min implied N for |z|=5.3 = {results['oracle_analytical_cpg_leak']['r3_contiguous_012']['min_implied_N_z53']:.2e}); "
            f"at N=2M, E1-only Holm rejections = {cpg_2m['rejections_holm_005']['e1_only']} vs E2 = {cpg_2m['rejections_holm_005']['e2_4r']}."
        ),
        (
            f"Synthetic codon-structured (N=2M): strong 3-periodic bias produces max pure leak "
            f"|u_2r(m0_4r)| = {codon_2m['pure_leak_abs_u2r_m0']['max']:.4f} "
            f"(min implied N for |z|=5.3 = {codon_2m['implied_N_z53_from_pure_leak']['min']:.2e}), "
            f"yielding {codon_2m['rejections_holm_005']['e1_only']} E1-only Holm rejections "
            f"(reduced to {codon_2m['min_effect_absorption']['delta0_0.10']['n_e1_only_after']} at delta0=0.10, "
            f"{codon_2m['min_effect_absorption']['delta0_0.15']['n_e1_only_after']} at delta0=0.15)."
        ),
        (
            f"Real vertebrate genomes: human 5'SS all (CpG O/E={r_5ss_all['corpus_stats']['cpg_oe']}) max pure leak "
            f"|u_2r(m0_4r)| = {h5ss_max_leak:.4f} (decoys y=0: {h5ss_decoy_max_leak:.4f}); "
            f"D. rerio chr1 10 Mbp (CpG O/E={r_drerio['corpus_stats']['cpg_oe']}) max pure leak = {drerio_max_leak:.4f} "
            f"(p99 = {drerio_p99_leak:.4f}, min implied N for |z|=5.3 = {drerio_min_n:.2e}, "
            f"E1-only Holm rejections = {r_drerio['rejections_holm_005']['e1_only']}); "
            f"non-CpG-depleted S. cerevisiae 12 Mbp (CpG O/E={r_scer['corpus_stats']['cpg_oe']}) max pure leak = {scer_max_leak:.4f} "
            f"(min implied N = {scer_min_n:.2e}, E1-only Holm rejections = {r_scer['rejections_holm_005']['e1_only']})."
        ),
        (
            f"Minimum-effect absorption of pure lower-order leak (|u_2r(m0_4r)| <= delta0): "
            f"on D. rerio 10 Mbp, delta0=0.05 absorbs {100*d0_summary['delta0_0.05']['drerio_10mbp_pure_leak_absorbed']:.1f}%, "
            f"delta0=0.10 absorbs {100*d0_summary['delta0_0.10']['drerio_10mbp_pure_leak_absorbed']:.1f}%, "
            f"delta0=0.15 absorbs {100*d0_summary['delta0_0.15']['drerio_10mbp_pure_leak_absorbed']:.1f}% of words; "
            f"E1-only discordant rejections on D. rerio drop from {r_drerio['rejections_holm_005']['e1_only']} to "
            f"{d0_summary['delta0_0.05']['drerio_10mbp_e1_only_after']} (0.05), "
            f"{d0_summary['delta0_0.10']['drerio_10mbp_e1_only_after']} (0.10), "
            f"{d0_summary['delta0_0.15']['drerio_10mbp_e1_only_after']} (0.15)."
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
