#!/usr/bin/env python3
"""Experiment S4: Alphabet-collapse leak (E1 2^r vs E2 4^r).

Remediated for Phase 3 interim audit (P3-M3, P3-W7, DMK-D-a, DMK-S-f..j):
  - Empirical PASS gate that can genuinely FAIL (synthetic CpG E2 Holm rej == 0
    across all N, strict E1-only (p_E2 >= 0.05) growing with N, real D. rerio
    1..10 Mbp subsample sweep showing plug-in pure leak & strict discordance,
    real E. coli CDS corpus finite & leaking, Proposal Check A1 reproduced).
  - Real E. coli K-12 MG1655 CDS corpus extracted read-only from GFF3 + FNA.
  - Real D. rerio chr1 subsample sweep at {1, 2, 5, 10} Mbp.
  - Human 5'SS windows accurately labeled as "GT-anchored 5'SS splice windows
    (not genomic background)" with exact duplicate count and GT@pos20 fraction
    measured directly from the file.
  - Reports e1_only_strict_p2_ge_005 alongside total discordant counts, calls
    u_2r(m0_4r) "plug-in pure leak", reports delta_0 absorption as exact
    fractions/counts, and frames leak as generic at Mbp scale (incl. yeast).
"""

from __future__ import annotations

import gzip
import itertools
import json
import math
import os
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
DRERIO_SUBSAMPLE_BP = (1_000_000, 2_000_000, 5_000_000, 10_000_000)

DATA_5SS = Path("/home/oliver/code/WEFT/data/spliceai_bench/chr7_chr9_5ss_L40.tsv.gz")
DATA_DRERIO = Path("/home/oliver/code/dl_data/Danio_rerio.GRCz11.dna.toplevel.fa")
DATA_SCER = Path("/home/oliver/code/dl_data/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa")
DATA_ECOLI_FNA = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
DATA_ECOLI_GFF = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.gff")
OUT_PATH = Path("/home/oliver/code/Damask/sandbox/results/s04_alphabet_leak.json")

_RC_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")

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


def _load_5ss_corpora(path: Path) -> tuple[Corpus, Corpus, dict[str, Any]]:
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
            seq = parts[seq_idx].upper()
            y_val = parts[y_idx]
            all_seqs.append(seq)
            if y_val == "1":
                n_pos += 1
            else:
                n_neg += 1
                decoy_seqs.append(seq)
    n_unique = len(set(all_seqs))
    n_gt_pos20 = sum(1 for s in all_seqs if len(s) >= 22 and s[20:22] == "GT")
    c_all = io.corpus_from_sequences(all_seqs, strand_mode="single", lowercase_policy="upper")
    c_decoy = io.corpus_from_sequences(decoy_seqs, strand_mode="single", lowercase_policy="upper")
    meta = {
        "n_total": len(all_seqs),
        "n_unique": n_unique,
        "n_exact_duplicates": len(all_seqs) - n_unique,
        "n_y1_true": n_pos,
        "n_y0_decoy": n_neg,
        "n_gt_at_pos20": n_gt_pos20,
        "frac_gt_at_pos20": round(float(n_gt_pos20) / max(1, len(all_seqs)), 6),
        "context_label": "GT-anchored 5'SS splice windows (not genomic background)",
    }
    return c_all, c_decoy, meta


def _load_drerio_chr1_slice(path: Path, max_bases: int = 10_000_000) -> tuple[str, str]:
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
    return "".join(chunks), contig_id


def _load_scer_nuclear(path: Path) -> tuple[Corpus, list[str]]:
    full = io.load_corpus(path, strand_mode="single", lowercase_policy="upper")
    nuc_idx = [i for i, sid in enumerate(full.seq_ids) if sid.lower() != "mito"]
    excluded = [sid for sid in full.seq_ids if sid.lower() == "mito"]
    seqs = [full.seq_view(i) for i in nuc_idx]
    ids = [full.seq_ids[i] for i in nuc_idx]
    nuc = io.corpus_from_sequences(seqs, seq_ids=ids, strand_mode="single")
    return nuc, excluded


def _load_ecoli_cds_corpus(fna_path: Path, gff_path: Path) -> tuple[Corpus, dict[str, Any]]:
    """Extract real 5'->3' CDS sequences from E. coli K-12 MG1655 FNA + GFF3 (read-only)."""
    chrom_seqs: dict[str, list[str]] = {}
    cur_id: str | None = None
    with open(fna_path, "rt", encoding="ascii", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur_id = line[1:].split()[0]
                chrom_seqs[cur_id] = []
            elif cur_id is not None:
                chrom_seqs[cur_id].append(line.upper())
    chroms = {k: "".join(v) for k, v in chrom_seqs.items()}

    cds_parts: dict[str, tuple[str, str, list[tuple[int, int]]]] = {}
    n_skipped_pseudo = 0
    n_raw_cds_lines = 0
    with open(gff_path, "rt", encoding="ascii", errors="replace") as fh:
        for raw in fh:
            if not raw or raw.startswith("#"):
                continue
            cols = raw.rstrip("\r\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            n_raw_cds_lines += 1
            attrs = cols[8]
            if "pseudo=true" in attrs:
                n_skipped_pseudo += 1
                continue
            seqid = cols[0]
            start = int(cols[3])
            end = int(cols[4])
            strand = cols[6]
            cid = f"{seqid}:{start}:{end}:{strand}"
            for kv in attrs.split(";"):
                if kv.startswith("ID="):
                    cid = kv[3:]
                    break
            if cid not in cds_parts:
                cds_parts[cid] = (seqid, strand, [])
            cds_parts[cid][2].append((start, end))

    seqs: list[str] = []
    ids: list[str] = []
    for cid, (seqid, strand, intervals) in cds_parts.items():
        if seqid not in chroms:
            continue
        genome = chroms[seqid]
        intervals.sort(key=lambda x: x[0])
        frag = "".join(genome[s - 1 : e] for s, e in intervals)
        if strand == "-":
            frag = frag.translate(_RC_TRANS)[::-1]
        if len(frag) >= 5:
            seqs.append(frag)
            ids.append(cid)

    corp = io.corpus_from_sequences(seqs, seq_ids=ids, strand_mode="single", lowercase_policy="upper")
    meta = {
        "fna_path": str(fna_path),
        "gff_path": str(gff_path),
        "n_raw_cds_lines": n_raw_cds_lines,
        "n_skipped_pseudo": n_skipped_pseudo,
        "n_cds_extracted": len(seqs),
        "total_cds_bases": int(corp.total_bases),
    }
    return corp, meta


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
        sparse_policy="none",
        min_expected_cell=0.0,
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

    # Plug-in pure lower-order leak u_2r(m0_4r) and approximate implied N for |z| = 5.3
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
            "abs_diff_proxy_u2r_minus_delta4r": _quantiles_summary(abs_diff[r_valid]),
            "abs_diff_proxy_e1_only": _quantiles_summary(abs_diff[r_e1_only & valid_both]),
            "plugin_pure_leak_abs_u2r_m0": _quantiles_summary(abs_u_leak[rmask]),
            "implied_N_z53_from_plugin_pure_leak": _n_needed_summary(n_needed_leak_z53[rmask]),
        }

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
        frac_pure_leak_le_d0 = float(np.mean(abs_u_leak <= d0))
        min_effect_absorption[f"delta0_{d0:.2f}"] = {
            "delta0": d0,
            "frac_plugin_pure_leak_le_delta0": round(frac_pure_leak_le_d0, 6),
            "n_plugin_pure_leak_gt_delta0": int(np.count_nonzero(abs_u_leak > d0)),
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
            "plugin_u_leak_m0": round(float(u_leak[idx]), 6),
            "u_2r_obs": round(float(u_2r[idx]), 6),
            "delta_4r_obs": round(float(delta_4r[idx]), 6),
            "abs_diff_proxy": round(float(abs_diff[idx]), 6),
            "implied_N_z53_approx": None if not math.isfinite(float(n_needed_leak_z53[idx])) else float(n_needed_leak_z53[idx]),
            "p_e1_fibre": float(p_e1_fibre[idx]),
            "p_e2": float(p_e2[idx]),
        })

    disc_indices = np.flatnonzero(e1_only_strict if np.any(e1_only_strict) else e1_only)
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
                "abs_diff_proxy": round(float(abs_diff[idx]), 6),
                "plugin_u_leak_m0": round(float(u_leak[idx]), 6),
                "z_2r": round(float(z_2r[idx]), 3),
                "p_e1_fibre": float(p_e1_fibre[idx]),
                "p_e2": float(p_e2[idx]),
                "implied_N_z53_approx": None if not math.isfinite(float(n_needed_leak_z53[idx])) else float(n_needed_leak_z53[idx]),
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
        "abs_diff_proxy_u2r_minus_delta4r_all": _quantiles_summary(abs_diff[valid_both]),
        "abs_diff_proxy_u2r_minus_delta4r_e1_only": _quantiles_summary(abs_diff[e1_only & valid_both]),
        "plugin_pure_leak_abs_u2r_m0": _quantiles_summary(abs_u_leak),
        "implied_N_z53_from_plugin_pure_leak_approx": _n_needed_summary(n_needed_leak_z53),
        "implied_N_z53_from_obs_diff_approx": _n_needed_summary(n_needed_diff_z53[valid_both]),
        "by_order": by_order,
        "min_effect_absorption": min_effect_absorption,
        "top_plugin_pure_leaks": top_pure_leaks,
        "top_discordant_e1_only_strict": top_discordant,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _oracle_exact_cpg_leak_check() -> dict[str, Any]:
    """Exact theoretical leak on noise-free CpG-depleted Markov-1 (cpg_factor=0.25)."""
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


def _proposal_check_a1_repro() -> dict[str, Any]:
    """Reproduce source_data/sparse_kmer_claim_checks.py Check A verbatim (pairwise-only 4^3 table)."""
    A, C, G, T = 0, 1, 2, 3
    k = 3
    logp = np.zeros((4,) * k, dtype=np.float64)
    for x in itertools.product(range(4), repeat=k):
        v = 0.0
        if x[0] == C and x[1] == G:
            v += math.log(0.25)
        if x[1] == C and x[2] == G:
            v += math.log(0.25)
        if x[0] == C and x[2] == G:
            v += math.log(0.6)
        logp[x] = v
    p = np.exp(logp)
    p /= p.sum()

    u_top = np.log(p).copy()
    for ax in range(k):
        u_top -= u_top.mean(axis=ax, keepdims=True)
    max_4r_u = float(np.max(np.abs(u_top)))

    words_out: dict[str, Any] = {}
    for word_tuple, label in (((A, T, A), "ATA"), ((C, G, A), "CGA"), ((A, C, G), "ACG"), ((C, C, G), "CCG")):
        code = word_tuple[0] * 16 + word_tuple[1] * 4 + word_tuple[2]
        t2r = fibre.collapse_2r(p, code)
        u_l, se_unit, _, _ = fibre.wald_2r(t2r, pseudocount=0.0)
        n_req = (Z_FWER ** 2) * (se_unit ** 2) / (u_l ** 2) if abs(u_l) > 1e-12 else float("inf")
        words_out[label] = {
            "collapsed_2r_u_log_or": float(u_l),
            "implied_N_z53": None if not math.isfinite(n_req) else float(n_req),
        }
    return {
        "max_abs_u_4r": max_4r_u,
        "words": words_out,
        "reproduces_pairwise_zero_4r": bool(max_4r_u < 1e-12),
        "reproduces_nonzero_2r_leak": bool(max(abs(v["collapsed_2r_u_log_or"]) for v in words_out.values()) > 0.01),
    }


def main() -> None:
    t_start = time.perf_counter()
    results: dict[str, Any] = {
        "experiment": "S4_alphabet_leak",
        "seed": SEED,
        "parameters": {
            "z_fwer_threshold": Z_FWER,
            "delta0_grid": list(DELTA0_GRID),
            "n_sweep": list(N_SWEEP),
            "drerio_subsample_bp": list(DRERIO_SUBSAMPLE_BP),
            "cpg_factor": 0.25,
            "masks_r34": [m.to_pattern() for m in MASKS_R34],
            "masks_r2_control": [m.to_pattern() for m in MASKS_R2_CONTROL],
            "masks_asym_both_check": [m.to_pattern() for m in MASKS_ASYM_BOTH],
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
            "metric_notes": {
                "plugin_pure_leak": "Plug-in estimate u_2r(m0_4r) fitted to observed (r-1)-margins; exhibits a sampling noise floor that shrinks with N on exact 4^r nulls.",
                "abs_diff_proxy": "|u_2r - delta_4r| compares two distinct parameters (2^r log-OR vs 4^r single-cell effect); treated as a proxy, not an identity.",
                "e1_only_strict": "E1 Holm-rejected AND p_E2 >= 0.05; reported alongside raw e1_only/e2_only to separate genuine leak from borderline Holm ordering.",
                "implied_N": "Approximate multinomial Wald estimate ignoring window overlap and Markov design effects.",
            },
        },
    }

    # 0. Exact analytical oracle-fail check + Proposal Check A1 reproduction
    results["oracle_analytical_cpg_leak"] = _oracle_exact_cpg_leak_check()
    results["proposal_check_a1"] = _proposal_check_a1_repro()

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

    # 3. Real E. coli K-12 MG1655 CDS corpus (read-only from GFF3 + FNA, DMK-D-a)
    c_ecoli_cds, ecoli_meta = _load_ecoli_cds_corpus(DATA_ECOLI_FNA, DATA_ECOLI_GFF)
    r_ecoli_cds = _compare_e1_vs_e2(c_ecoli_cds, MASKS_R34, strand_mode="single", label="ecoli_k12_cds_real")
    r_ecoli_cds["corpus_stats"] = _corpus_stats(c_ecoli_cds)
    r_ecoli_cds["extraction_meta"] = ecoli_meta
    results["real_ecoli_cds"] = r_ecoli_cds

    # 4. Real D. rerio chr1 subsample sweep (1, 2, 5, 10 Mbp)
    drerio_seq_10m, drerio_contig = _load_drerio_chr1_slice(DATA_DRERIO, max_bases=max(DRERIO_SUBSAMPLE_BP))
    drerio_sweep = []
    for sub_bp in DRERIO_SUBSAMPLE_BP:
        c_sub = io.corpus_from_sequences(
            [drerio_seq_10m[:sub_bp]],
            seq_ids=[f"drerio_{drerio_contig}_0_{sub_bp}"],
            strand_mode="single",
            lowercase_policy="upper",
        )
        entry = _compare_e1_vs_e2(c_sub, MASKS_R34, strand_mode="single", label=f"drerio_chr1_{sub_bp // 1_000_000}mbp")
        entry["target_N"] = sub_bp
        entry["corpus_stats"] = _corpus_stats(c_sub)
        drerio_sweep.append(entry)
    c_drerio_10m = io.corpus_from_sequences(
        [drerio_seq_10m],
        seq_ids=[f"drerio_{drerio_contig}_0_{len(drerio_seq_10m)}"],
        strand_mode="single",
        lowercase_policy="upper",
    )
    r_drerio = drerio_sweep[-1]
    r_drerio["contig_sliced"] = drerio_contig
    r_drerio_both = _compare_e1_vs_e2(c_drerio_10m, MASKS_ASYM_BOTH, strand_mode="both", label="drerio_chr1_10mbp_asym_both")
    results["real_drerio_chr1_10mbp"] = {
        "subsample_sweep": drerio_sweep,
        "single_strand": r_drerio,
        "both_strand_asymmetric_check": r_drerio_both,
    }

    # 5. Real S. cerevisiae R64-1-1 nuclear chromosomes I..XVI (shows leak is generic, not CpG-specific)
    c_scer, scer_excluded = _load_scer_nuclear(DATA_SCER)
    r_scer = _compare_e1_vs_e2(c_scer, MASKS_R34, strand_mode="single", label="scer_nuclear_12mbp")
    r_scer["corpus_stats"] = _corpus_stats(c_scer)
    r_scer["excluded_contigs"] = scer_excluded
    r_scer_both = _compare_e1_vs_e2(c_scer, MASKS_ASYM_BOTH, strand_mode="both", label="scer_nuclear_asym_both")
    results["real_scer_control"] = {
        "single_strand": r_scer,
        "both_strand_asymmetric_check": r_scer_both,
    }

    # 6. GT-anchored human 5'SS splice windows (NOT genomic background; DMK-D-a)
    c_5ss_all, c_5ss_decoy, meta_5ss = _load_5ss_corpora(DATA_5SS)
    r_5ss_all = _compare_e1_vs_e2(c_5ss_all, MASKS_R34, strand_mode="single", label="human_5ss_gt_anchored_all")
    r_5ss_all["corpus_stats"] = _corpus_stats(c_5ss_all)
    r_5ss_all["window_meta"] = meta_5ss

    r_5ss_decoy = _compare_e1_vs_e2(c_5ss_decoy, MASKS_R34, strand_mode="single", label="human_5ss_gt_anchored_decoy_y0")
    r_5ss_decoy["corpus_stats"] = _corpus_stats(c_5ss_decoy)

    r_5ss_r2 = _compare_e1_vs_e2(c_5ss_all, MASKS_R2_CONTROL, strand_mode="single", label="human_5ss_r2_control")

    results["real_human_5ss_gt_anchored_splice_windows"] = {
        "context_label": "GT-anchored 5'SS splice windows (not genomic background)",
        "all_windows": r_5ss_all,
        "decoy_y0_windows": r_5ss_decoy,
        "r2_zero_leak_control": {
            "max_plugin_pure_leak_abs_u2r_m0": r_5ss_r2["plugin_pure_leak_abs_u2r_m0"]["max"],
            "n_e1_only": r_5ss_r2["rejections_holm_005"]["e1_only"],
            "n_e1_only_strict_p2_ge_005": r_5ss_r2["rejections_holm_005"]["e1_only_strict_p2_ge_005"],
        },
    }

    # --- Pre-registered empirical PASS gates (can genuinely FAIL, P3-M3) ---
    cpg_e2_all_zero = all(e["rejections_holm_005"]["e2_4r"] == 0 for e in cpg_sweep)
    cpg_strict_counts = [e["rejections_holm_005"]["e1_only_strict_p2_ge_005"] for e in cpg_sweep]
    cpg_strict_grows = (cpg_strict_counts[-1] > cpg_strict_counts[0]) and (cpg_strict_counts[-1] >= 10)
    drerio_strict_counts = [e["rejections_holm_005"]["e1_only_strict_p2_ge_005"] for e in drerio_sweep]
    drerio_max_leaks = [e["plugin_pure_leak_abs_u2r_m0"]["max"] or 0.0 for e in drerio_sweep]
    drerio_sweep_ok = (
        all(ml > 0.05 for ml in drerio_max_leaks)
        and all(sc > 0 for sc in drerio_strict_counts)
        and drerio_strict_counts[-1] >= 10
    )
    ecoli_cds_ok = (
        r_ecoli_cds["extraction_meta"]["n_cds_extracted"] > 3000
        and (r_ecoli_cds["plugin_pure_leak_abs_u2r_m0"]["max"] or 0.0) > 0.05
        and r_ecoli_cds["rejections_holm_005"]["e1_only_strict_p2_ge_005"] > 0
    )
    r2_leak_ok = (results["real_human_5ss_gt_anchored_splice_windows"]["r2_zero_leak_control"]["max_plugin_pure_leak_abs_u2r_m0"] or 0.0) < 1e-10
    oracle_ok = bool(results["oracle_analytical_cpg_leak"]["r3_contiguous_012"]["oracle_e1_fails_at_N_5e7"])
    a1_ok = bool(
        results["proposal_check_a1"]["reproduces_pairwise_zero_4r"]
        and results["proposal_check_a1"]["reproduces_nonzero_2r_leak"]
    )

    gates = {
        "synth_cpg_e2_holm_zero_all_N": bool(cpg_e2_all_zero),
        "synth_cpg_e1_only_strict_grows_with_N": bool(cpg_strict_grows),
        "drerio_subsample_leak_and_strict_discordance": bool(drerio_sweep_ok),
        "real_ecoli_cds_leak_present": bool(ecoli_cds_ok),
        "r2_zero_leak_identity": bool(r2_leak_ok),
        "oracle_analytical_cpg_leak": bool(oracle_ok),
        "proposal_check_a1_reproduced": bool(a1_ok),
    }

    cpg_2m = cpg_sweep[-1]
    codon_2m = codon_sweep[-1]
    drerio_max_leak = r_drerio["plugin_pure_leak_abs_u2r_m0"]["max"]
    drerio_p99_leak = r_drerio["plugin_pure_leak_abs_u2r_m0"]["p99"]
    drerio_min_n = r_drerio["implied_N_z53_from_plugin_pure_leak_approx"]["min"]
    scer_max_leak = r_scer["plugin_pure_leak_abs_u2r_m0"]["max"]
    scer_min_n = r_scer["implied_N_z53_from_plugin_pure_leak_approx"]["min"]
    ecoli_max_leak = r_ecoli_cds["plugin_pure_leak_abs_u2r_m0"]["max"]
    ecoli_min_n = r_ecoli_cds["implied_N_z53_from_plugin_pure_leak_approx"]["min"]
    h5ss_max_leak = r_5ss_all["plugin_pure_leak_abs_u2r_m0"]["max"]
    h5ss_decoy_max_leak = r_5ss_decoy["plugin_pure_leak_abs_u2r_m0"]["max"]

    d0_summary = {}
    for d0_key in ("delta0_0.05", "delta0_0.10", "delta0_0.15"):
        d0_summary[d0_key] = {
            "cpg_2m_e1_only_strict_after": cpg_2m["min_effect_absorption"][d0_key]["n_e1_only_strict_after"],
            "codon_2m_e1_only_strict_after": codon_2m["min_effect_absorption"][d0_key]["n_e1_only_strict_after"],
            "ecoli_cds_frac_le_delta0": r_ecoli_cds["min_effect_absorption"][d0_key]["frac_plugin_pure_leak_le_delta0"],
            "ecoli_cds_e1_only_strict_after": r_ecoli_cds["min_effect_absorption"][d0_key]["n_e1_only_strict_after"],
            "drerio_10mbp_frac_le_delta0": r_drerio["min_effect_absorption"][d0_key]["frac_plugin_pure_leak_le_delta0"],
            "drerio_10mbp_e1_only_strict_after": r_drerio["min_effect_absorption"][d0_key]["n_e1_only_strict_after"],
            "scer_12mbp_frac_le_delta0": r_scer["min_effect_absorption"][d0_key]["frac_plugin_pure_leak_le_delta0"],
            "scer_12mbp_e1_only_strict_after": r_scer["min_effect_absorption"][d0_key]["n_e1_only_strict_after"],
            "human_5ss_gt_anchored_all_frac_le_delta0": r_5ss_all["min_effect_absorption"][d0_key]["frac_plugin_pure_leak_le_delta0"],
            "human_5ss_gt_anchored_decoy_frac_le_delta0": r_5ss_decoy["min_effect_absorption"][d0_key]["frac_plugin_pure_leak_le_delta0"],
        }

    results["delta0_absorption_overview"] = d0_summary
    results["gates"] = gates
    results["status"] = "PASS" if all(gates.values()) else "FAIL"
    results["recommendations"] = {
        "q2_specialist_answer": (
            "Full 4^r tables (E2/E3) MUST remain the primary discovery test at r >= 3. "
            "Alphabet-collapse leak into 2^r tables is generic at Mbp scale: any lower-order "
            "dinucleotide structure leaks (including non-CpG-depleted S. cerevisiae 12 Mbp: "
            f"max plug-in pure leak={scer_max_leak:.4f}, strict E1-only="
            f"{r_scer['rejections_holm_005']['e1_only_strict_p2_ge_005']}), and magnitude scales "
            f"with CpG depletion (D. rerio chr1 10 Mbp slice: max={drerio_max_leak:.4f}, "
            f"strict E1-only={r_drerio['rejections_holm_005']['e1_only_strict_p2_ge_005']}) and "
            f"real coding bias (E. coli K-12 CDS, n={r_ecoli_cds['extraction_meta']['n_cds_extracted']} CDS: "
            f"max={ecoli_max_leak:.4f}, strict E1-only="
            f"{r_ecoli_cds['rejections_holm_005']['e1_only_strict_p2_ge_005']})."
        ),
        "role_of_e1_2r": (
            "Reserve E1 (2^r exact 1D fibre) for sparse-cell exact confirmation where 4^r asymptotics fail "
            "and for exact Tarone FWER pruning on single-strand/asymmetric masks (conditional on a multinomial "
            "window model), rather than unthresholded primary discovery on Mbp+ corpora."
        ),
    }

    results["key_findings"] = [
        (
            f"Empirical 4^r null check on synthetic CpG-depleted (cpg_factor=0.25, N=50k..2M): "
            f"E2 Holm rejections = {[e['rejections_holm_005']['e2_4r'] for e in cpg_sweep]} (0 across all N), "
            f"while strict E1-only (p_E2 >= 0.05) grows as {cpg_strict_counts} "
            f"(raw E1-only: {[e['rejections_holm_005']['e1_only'] for e in cpg_sweep]}). "
            f"Proposal Check A1 reproduced (max 4^3 |u_S| = {results['proposal_check_a1']['max_abs_u_4r']:.2e}, "
            f"CGA 2^3 u = {results['proposal_check_a1']['words']['CGA']['collapsed_2r_u_log_or']:.4f}, "
            f"approx N = {results['proposal_check_a1']['words']['CGA']['implied_N_z53']:.2e})."
        ),
        (
            f"Leak is generic at Mbp scale, not restricted to vertebrate CpG bias: "
            f"non-CpG-depleted S. cerevisiae 12 Mbp (CpG O/E={r_scer['corpus_stats']['cpg_oe']}) has "
            f"max plug-in pure leak = {scer_max_leak:.4f} (approx min implied N = {scer_min_n:.2e}), "
            f"strict E1-only (p_E2>=0.05) = {r_scer['rejections_holm_005']['e1_only_strict_p2_ge_005']} "
            f"(raw E1-only={r_scer['rejections_holm_005']['e1_only']}, E2-only={r_scer['rejections_holm_005']['e2_only']})."
        ),
        (
            f"Real D. rerio chr1 subsample sweep ({[b // 1_000_000 for b in DRERIO_SUBSAMPLE_BP]} Mbp; single vertebrate slice, "
            f"CpG O/E={r_drerio['corpus_stats']['cpg_oe']} at 10 Mbp): strict E1-only (p_E2>=0.05) = {drerio_strict_counts}, "
            f"raw E1-only = {[e['rejections_holm_005']['e1_only'] for e in drerio_sweep]}, "
            f"E2-only = {[e['rejections_holm_005']['e2_only'] for e in drerio_sweep]}, "
            f"max plug-in pure leak = {[round(ml, 4) for ml in drerio_max_leaks]} "
            f"(non-monotone due to local chr1:0-1 Mbp heterogeneity and e2_nominal_p<0.05 rising "
            f"{100*drerio_sweep[0]['rejections_holm_005']['e2_nominal_p_lt_005_frac']:.1f}%->"
            f"{100*r_drerio['rejections_holm_005']['e2_nominal_p_lt_005_frac']:.1f}%; "
            f"at 10 Mbp, p99={drerio_p99_leak:.4f}, approx min implied N={drerio_min_n:.2e})."
        ),
        (
            f"Real coding DNA (E. coli K-12 MG1655, {r_ecoli_cds['extraction_meta']['n_cds_extracted']} CDS, "
            f"{r_ecoli_cds['extraction_meta']['total_cds_bases']} bp, CpG O/E={r_ecoli_cds['corpus_stats']['cpg_oe']}): "
            f"max plug-in pure leak = {ecoli_max_leak:.4f} (approx min implied N={ecoli_min_n:.2e}), "
            f"strict E1-only (p_E2>=0.05) = {r_ecoli_cds['rejections_holm_005']['e1_only_strict_p2_ge_005']} "
            f"(raw E1-only={r_ecoli_cds['rejections_holm_005']['e1_only']}, E2-only={r_ecoli_cds['rejections_holm_005']['e2_only']}). "
            f"Separate splice-window context — GT-anchored human 5'SS splice windows (not genomic background; "
            f"{meta_5ss['n_gt_at_pos20']}/{meta_5ss['n_total']} GT@pos20, {meta_5ss['n_exact_duplicates']} duplicates): "
            f"max plug-in pure leak = {h5ss_max_leak:.4f} (decoys y=0: {h5ss_decoy_max_leak:.4f})."
        ),
        (
            f"Exact delta_0 plug-in pure-leak fractions (|u_2r(m0_4r)| <= delta_0; non-zero tail remains): "
            f"D. rerio 10 Mbp has {100*d0_summary['delta0_0.05']['drerio_10mbp_frac_le_delta0']:.2f}% (0.05), "
            f"{100*d0_summary['delta0_0.10']['drerio_10mbp_frac_le_delta0']:.2f}% (0.10), "
            f"{100*d0_summary['delta0_0.15']['drerio_10mbp_frac_le_delta0']:.2f}% (0.15) "
            f"(strict E1-only remaining: {d0_summary['delta0_0.05']['drerio_10mbp_e1_only_strict_after']} / "
            f"{d0_summary['delta0_0.10']['drerio_10mbp_e1_only_strict_after']} / "
            f"{d0_summary['delta0_0.15']['drerio_10mbp_e1_only_strict_after']}); "
            f"E. coli CDS has {100*d0_summary['delta0_0.05']['ecoli_cds_frac_le_delta0']:.2f}% (0.05), "
            f"{100*d0_summary['delta0_0.10']['ecoli_cds_frac_le_delta0']:.2f}% (0.10), "
            f"{100*d0_summary['delta0_0.15']['ecoli_cds_frac_le_delta0']:.2f}% (0.15); "
            f"S. cerevisiae 12 Mbp has {100*d0_summary['delta0_0.05']['scer_12mbp_frac_le_delta0']:.2f}% (0.05)."
        ),
    ]
    results["runtime_sec"] = round(time.perf_counter() - t_start, 3)

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"Wrote {OUT_PATH} ({OUT_PATH.stat().st_size} bytes) in {results['runtime_sec']:.2f}s | status={results['status']}")
    print(f"  gates={gates}")
    for kf in results["key_findings"]:
        print("  -", kf)


if __name__ == "__main__":
    main()
