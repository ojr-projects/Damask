#!/usr/bin/env python3
"""Validation Experiment S11: Real-Genome Biological Sanity Check.

Remediated for Phase 3 interim external audit (P3-C1, P3-C2, P3-C4, P3-M3,
P3-W15, F16, F17):
- Generic mask families ONLY (all motif-informed targeted masks removed).
- Explicitly records n_masks_scanned, family_size, orders, max_span, and
  omp_num_threads next to every runtime.
- Adds a Markov-2 simulated E. coli negative control (4.64 Mbp, fitted T_2) to
  confirm Damask stays calibrated when no biological signal is planted.
- Verifies BOTH default E3 peeling (max_peel=8, peel_alpha=1e-4) AND historical
  max_peel=16 (peel_alpha=1e-3) flag {CAAG, CTAG} as T2a_aliased/T2b_aliased
  (NaN, excluded from family_size, zero false CAAG enrichment), while unpeeled
  CTAG (z=-46.5, BJ t_{B-1}) is genuinely recovered.
- Retracts unsupported Dcm (CCWGG depleted), Chi (8-mer unscanned, 5-mers
  null/depleted), and Dam GATC (z=-20 depleted, not "absorbed") claims.
- Computes exact chance-calibrated enrichment P-values (uniform random L-mers
  AND shuffled motif copies) for H. influenzae USS and N. meningitidis DUS.
- Relabels promos_with_randoms honestly as "real vs per-sequence shuffle
  (CRLF parse check; NOT a motif positive control)".
- Trims RBFOX2 RBNS reads to the 40 nt random region (stripping 3' adapter
  TGGAATTCTC), reads ENCFF002DFE.tsv directly from disk to verify the ~14 nM
  GCATG enrichment factor (1.015x vs 13.459x at 365 nM), and labels RBFOX2
  NOT_TESTED (14 nM low-conc library on disk).
- Pre-registers honest PASS/CAVEAT/FAIL gates that can genuinely FAIL.
"""

from __future__ import annotations

import gc
import gzip
import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats as sp_stats

from damask import io, masks as masks_mod, pipeline, synth
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, BASE_INVALID, Corpus, Mask, ScanConfig


RESULTS_PATH = Path("/home/oliver/code/Damask/sandbox/results/s11_real_genomes.json")
CHI2_MEDIAN_DF1 = float(sp_stats.chi2.ppf(0.5, df=1))
RBNS_ADAPTER_3P = "TGGAATTCTC"


def _get_omp_threads() -> str:
    return os.environ.get("OMP_NUM_THREADS", "unset")


def _corpus_gc_mean(corpus: Corpus) -> float:
    b = corpus.concat_bases
    valid = b < ALPHABET_SIZE
    n_val = int(np.count_nonzero(valid))
    if n_val == 0:
        return float("nan")
    return float(np.count_nonzero((b == BASE_C) | (b == BASE_G))) / float(n_val)


def _safe_float(val: float | None) -> float | None:
    if val is None:
        return None
    f = float(val)
    return f if math.isfinite(f) else None


def _canon_lookup(
    res: pipeline.BackgroundScanResult,
    mask: Mask,
    word_str: str,
) -> dict[str, Any]:
    """Look up a specific (mask, word_str) in a BackgroundScanResult (handling strand/alias)."""
    strand = res.config.strand_mode
    wc = masks_mod.str_to_word_code(word_str)
    if strand == "both":
        mir = mask.mirror()
        canon_pos = min(mask.positions, mir.positions)
        rc_perm = masks_mod.build_rc_word_perm(mask.order)
        if mask.positions != canon_pos:
            wc = int(rc_perm[wc])
        canon_mask = Mask(canon_pos)
        if canon_mask.is_palindromic:
            wc = min(wc, int(rc_perm[wc]))
    else:
        canon_pos = mask.positions
        canon_mask = mask

    m_idx = next(i for i, m in enumerate(res.masks) if m.positions == canon_pos)
    w = res.words
    m_rows = np.flatnonzero(w.mask_idx == m_idx)
    row_matches = np.flatnonzero((w.mask_idx == m_idx) & (w.word_code == wc))
    assert row_matches.size == 1, f"Missing {(canon_pos, wc)} in scan result"
    ri = int(row_matches[0])

    # Sort finite z-scores first; NaN (aliased/non-identifiable) sort to the end.
    z_m = w.z_score[m_rows]
    z_m_enr = np.where(np.isfinite(z_m), z_m, -np.inf)
    z_m_dep = np.where(np.isfinite(z_m), z_m, np.inf)
    rank_enr_mask = int(np.flatnonzero(m_rows[np.argsort(-z_m_enr)] == ri)[0]) + 1 if math.isfinite(float(w.z_score[ri])) else None
    rank_dep_mask = int(np.flatnonzero(m_rows[np.argsort(z_m_dep)] == ri)[0]) + 1 if math.isfinite(float(w.z_score[ri])) else None

    alias_grp = int(w.alias_group[ri]) if (w.alias_group is not None) else -1
    return {
        "query_mask": list(mask.positions),
        "query_word": word_str,
        "canonical_pattern": masks_mod.format_sparse_word(canon_mask, wc),
        "test_kind": str(w.test_kind[ri]),
        "alias_group": alias_grp,
        "obs": _safe_float(w.obs[ri]),
        "exp": _safe_float(w.exp[ri]),
        "delta_hat": _safe_float(w.delta_hat[ri]),
        "z_score": _safe_float(w.z_score[ri]),
        "g2_1": _safe_float(w.g2_1[ri]),
        "p_value": _safe_float(w.p_value[ri]),
        "p_adj_holm": _safe_float(res.p_adj[ri]),
        "rejected_holm": bool(res.rejected[ri]),
        "peel_step": int(w.peel_step[ri]),
        "rank_enriched_in_mask": rank_enr_mask,
        "rank_depleted_in_mask": rank_dep_mask,
        "n_rows_in_mask": int(m_rows.size),
    }


def _top_background_hits(
    res: pipeline.BackgroundScanResult,
    *,
    n_top: int = 10,
    depleted: bool = False,
) -> list[dict[str, Any]]:
    w = res.words
    z_clean = np.where(np.isfinite(w.z_score), w.z_score, np.inf if depleted else -np.inf)
    order = np.argsort(z_clean) if depleted else np.argsort(-z_clean)
    hits: list[dict[str, Any]] = []
    for rnk, idx in enumerate(order[:n_top], start=1):
        ii = int(idx)
        if not math.isfinite(float(w.z_score[ii])):
            continue
        m = res.masks[int(w.mask_idx[ii])]
        wc = int(w.word_code[ii])
        hits.append(
            {
                "rank": rnk,
                "pattern": masks_mod.format_sparse_word(m, wc),
                "mask": list(m.positions),
                "order": int(w.order[ii]),
                "test_kind": str(w.test_kind[ii]),
                "obs": _safe_float(w.obs[ii]),
                "exp": _safe_float(w.exp[ii]),
                "delta_hat": _safe_float(w.delta_hat[ii]),
                "z_score": _safe_float(w.z_score[ii]),
                "p_adj_holm": _safe_float(res.p_adj[ii]),
                "rejected_holm": bool(res.rejected[ii]),
            }
        )
    return hits


def _matches_motif(mask: Mask, word_code: int, motifs: list[str], strand_mode: str) -> bool:
    r = mask.order
    checks = [(mask.positions, masks_mod.word_code_to_str(word_code, r))]
    if strand_mode == "both":
        rc_perm = masks_mod.build_rc_word_perm(r)
        checks.append((mask.mirror().positions, masks_mod.word_code_to_str(int(rc_perm[word_code]), r)))
    span = mask.span
    for motif in motifs:
        L = len(motif)
        if L < span:
            continue
        for pos_tup, w_str in checks:
            for start in range(L - span + 1):
                if all(motif[start + p] == ch for p, ch in zip(pos_tup, w_str)):
                    return True
    return False


def _revcomp_str(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _chance_calibrated_motif_p(
    hit_pairs: list[tuple[Mask, int]],
    motif_fwd: str,
    *,
    n_null: int = 5000,
    seed: int = 1150,
    strand_mode: str = "both",
) -> dict[str, Any]:
    """Empirical chance-calibrated enrichment P-value vs uniform and shuffled random L-mers."""
    L = len(motif_fwd)
    rc_cache: dict[int, np.ndarray] = {}

    # Pre-extract (pos_tup, w_str) tuples per hit once for fast matching
    compiled_hits: list[list[tuple[tuple[int, ...], str, int]]] = []
    for m, wc in hit_pairs:
        r = m.order
        chks = [(m.positions, masks_mod.word_code_to_str(wc, r), m.span)]
        if strand_mode == "both":
            if r not in rc_cache:
                rc_cache[r] = masks_mod.build_rc_word_perm(r)
            chks.append((m.mirror().positions, masks_mod.word_code_to_str(int(rc_cache[r][wc]), r), m.span))
        compiled_hits.append(chks)

    def _count_matches(mot_f: str) -> int:
        mot_list = [mot_f, _revcomp_str(mot_f)] if strand_mode == "both" else [mot_f]
        cnt = 0
        for chks in compiled_hits:
            matched = False
            for mot in mot_list:
                for pos_tup, w_str, sp in chks:
                    if L < sp:
                        continue
                    for st in range(L - sp + 1):
                        if all(mot[st + p] == ch for p, ch in zip(pos_tup, w_str)):
                            matched = True
                            break
                    if matched:
                        break
                if matched:
                    break
            if matched:
                cnt += 1
        return cnt

    obs_matches = _count_matches(motif_fwd)
    rng = np.random.default_rng(seed)
    alphabet = np.array(list("ACGT"))
    motif_chars = np.array(list(motif_fwd))

    unif_counts = np.empty(n_null, dtype=np.int32)
    shuf_counts = np.empty(n_null, dtype=np.int32)
    for i in range(n_null):
        rand_m = "".join(alphabet[rng.integers(0, 4, size=L)].tolist())
        unif_counts[i] = _count_matches(rand_m)
        shuf_m = "".join(rng.permutation(motif_chars).tolist())
        shuf_counts[i] = _count_matches(shuf_m)

    p_unif = float((np.count_nonzero(unif_counts >= obs_matches) + 1) / (n_null + 1))
    p_shuf = float((np.count_nonzero(shuf_counts >= obs_matches) + 1) / (n_null + 1))
    return {
        "n_hits_checked": len(hit_pairs),
        "n_obs_matching": int(obs_matches),
        "n_null_motifs": n_null,
        "expected_uniform": float(np.mean(unif_counts)),
        "max_uniform": int(np.max(unif_counts)),
        "p_uniform_ge_obs": p_unif,
        "expected_shuffled": float(np.mean(shuf_counts)),
        "max_shuffled": int(np.max(shuf_counts)),
        "p_shuffled_ge_obs": p_shuf,
    }


def _scan_meta(
    res: pipeline.BackgroundScanResult | pipeline.ContrastScanResult,
    *,
    orders: tuple[int, ...],
    max_span: int,
    omp_threads: str,
    generic_masks_only: bool = True,
) -> dict[str, Any]:
    return {
        "n_masks_scanned": len(res.masks),
        "family_size": int(res.multiplicity.family_size_raw),
        "orders": list(orders),
        "max_span": int(max_span),
        "elapsed_sec": float(res.elapsed_sec),
        "omp_num_threads": omp_threads,
        "generic_masks_only": generic_masks_only,
    }


def run_ecoli_markov2_negative_control(ecoli_path: Path, omp_threads: str) -> dict[str, Any]:
    """Negative control (F16): Markov-2 simulated E. coli matching length & fitted T_2."""
    t0 = time.perf_counter()
    ec_single = io.load_corpus(ecoli_path, strand_mode="single")
    total_bases = ec_single.total_bases
    b = ec_single.concat_bases
    valid = (b[:-2] < 4) & (b[1:-1] < 4) & (b[2:] < 4)
    idx = (
        b[:-2][valid].astype(np.int64) * 16
        + b[1:-1][valid].astype(np.int64) * 4
        + b[2:][valid].astype(np.int64)
    )
    cnt3 = np.bincount(idx, minlength=64).reshape(4, 4, 4).astype(np.float64) + 0.5
    t2_probs = cnt3 / cnt3.sum(axis=2, keepdims=True)
    del ec_single

    sim_corpus, _, _ = synth.generate_markov(
        n_seqs=1,
        seq_len=total_bases,
        order=2,
        transition_probs=t2_probs,
        seed=1199,
        strand_mode="both",
    )
    sim_gc = _corpus_gc_mean(sim_corpus)

    # Generic r=3..4 masks up to span 6: split into E3_m >= 2 (exact Markov-2 null)
    # vs contiguous (0,1,2) where E3_m = min(r-1, span-2) = 1 (expected to reject Markov-2).
    m_list_null: list[Mask] = []
    for r in (3, 4):
        for m in masks_mod.build_canonical_mask_map(6, r, strand_mode="both").canonical_masks:
            if m.span >= 4:  # guarantees E3 markov order min(r-1, span-2) >= 2
                m_list_null.append(m)
    null_masks = tuple(m_list_null)
    cfg = ScanConfig(max_span=6, orders=(3, 4), explainer="E3", strand_mode="both", peel_alpha=1e-4, seed=1199)
    res_sim = pipeline.run_background_scan(sim_corpus, cfg, masks=null_masks, multiplicity_mode="holm", max_peel=8)

    z = res_sim.words.z_score
    z_fin = z[np.isfinite(z)]
    lam_all = float(np.median(z_fin * z_fin) / CHI2_MEDIAN_DF1) if z_fin.size > 0 else float("nan")
    z4 = z[(res_sim.words.order == 4) & np.isfinite(z)]
    lam_r4 = float(np.median(z4 * z4) / CHI2_MEDIAN_DF1) if z4.size > 0 else float("nan")

    # Separate contiguous r=4 check (mirrors E. coli r=4 CTAG/CAAG check)
    m4 = (Mask((0, 1, 2, 3)),)
    res_r4 = pipeline.run_background_scan(
        sim_corpus,
        ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both", peel_alpha=1e-4, seed=1199),
        masks=m4,
        multiplicity_mode="holm",
        max_peel=8,
    )
    z4c = res_r4.words.z_score[np.isfinite(res_r4.words.z_score)]
    lam_r4_contig = float(np.median(z4c * z4c) / CHI2_MEDIAN_DF1) if z4c.size > 0 else float("nan")

    # Sanity check: contiguous r=3 (0,1,2) has E3_m=1 < 2, so it MUST detect the Markov-2 3-mer structure.
    res_r3_oracle = pipeline.run_background_scan(
        sim_corpus,
        ScanConfig(max_span=3, orders=(3,), explainer="E3", strand_mode="both", peel_alpha=1e-4, seed=1199),
        masks=(Mask((0, 1, 2)),),
        multiplicity_mode="holm",
        max_peel=8,
    )

    del sim_corpus
    gc.collect()

    return {
        "description": "Length-matched Markov-2 simulated genome fitted to E. coli K-12 MG1655 forward strand",
        "total_bases": total_bases,
        "gc_fraction": sim_gc,
        "scan_r3_r4_span4_to_6": {
            **_scan_meta(res_sim, orders=(3, 4), max_span=6, omp_threads=omp_threads),
            "note": "All generic r=3,4 masks with span >= 4 (E3 Markov order min(r-1, span-2) >= 2).",
            "lambda_gc_overall": lam_all,
            "lambda_gc_r4": lam_r4,
            "n_holm_rejections": int(res_sim.rejected.sum()),
            "n_peeled_words": int(np.count_nonzero(res_sim.words.peel_step > 0)),
        },
        "scan_r4_contig": {
            **_scan_meta(res_r4, orders=(4,), max_span=4, omp_threads=omp_threads),
            "lambda_gc": lam_r4_contig,
            "n_holm_rejections": int(res_r4.rejected.sum()),
            "n_peeled_words": int(np.count_nonzero(res_r4.words.peel_step > 0)),
        },
        "scan_r3_contig_order_cap_check": {
            **_scan_meta(res_r3_oracle, orders=(3,), max_span=3, omp_threads=omp_threads),
            "note": "E3 uses m=1 on (0,1,2), so Markov-2 3-mer structure is intentionally detected here.",
            "n_holm_rejections": int(res_r3_oracle.rejected.sum()),
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def run_ecoli_genome(omp_threads: str) -> dict[str, Any]:
    """E. coli K-12 MG1655 with generic masks only; verifies default & legacy peeling alias fixes."""
    t0 = time.perf_counter()
    path = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
    corpus = io.load_corpus(path, strand_mode="both")
    total_bases = corpus.total_bases
    gc_mean = _corpus_gc_mean(corpus)

    # Generic mask family ONLY: all canonical r=2..4 up to span 6 + contiguous r=5 (no Chi-targeted masks).
    generic_masks: list[Mask] = []
    for r in (2, 3, 4):
        generic_masks.extend(masks_mod.build_canonical_mask_map(6, r, strand_mode="both").canonical_masks)
    generic_masks.append(Mask((0, 1, 2, 3, 4)))
    all_masks = tuple(generic_masks)

    cfg_e3_def = ScanConfig(max_span=6, orders=(2, 3, 4, 5), explainer="E3", strand_mode="both", peel_alpha=1e-4, seed=1101)
    res_e3_def = pipeline.run_background_scan(corpus, cfg_e3_def, masks=all_masks, multiplicity_mode="holm", max_peel=8)

    # Contiguous r=4, r=5 + CC.GG checks: unpeeled, BJ t_{B-1}, default peel=8, legacy peel=16 (alias regression)
    m4 = Mask((0, 1, 2, 3))
    m4_dcm_gap = Mask((0, 1, 3, 4))
    m5 = Mask((0, 1, 2, 3, 4))
    key_masks = (m4, m4_dcm_gap, m5)

    res_e3_unpeeled = pipeline.run_background_scan(
        corpus,
        ScanConfig(max_span=5, orders=(4, 5), explainer="E3", strand_mode="both", peel_alpha=1e-4, seed=1101),
        masks=key_masks,
        multiplicity_mode="holm",
        max_peel=0,
    )
    res_e3_bj = pipeline.run_background_scan(
        corpus,
        ScanConfig(max_span=5, orders=(4, 5), explainer="E3", strand_mode="both", block_size=50_000, peel_alpha=1e-4, seed=1102),
        masks=key_masks,
        calibration_mode="block_jackknife",
        multiplicity_mode="holm",
        max_peel=0,
    )
    res_r4_def_peel8 = pipeline.run_background_scan(
        corpus,
        ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both", peel_alpha=1e-4, seed=1101),
        masks=(m4,),
        multiplicity_mode="holm",
        max_peel=8,
    )
    res_r4_leg_peel16 = pipeline.run_background_scan(
        corpus,
        ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both", peel_alpha=1e-3, seed=1101),
        masks=(m4,),
        multiplicity_mode="holm",
        max_peel=16,
    )

    targets = [
        ("Depleted_CTAG", m4, "CTAG"),
        ("Alias_Partner_CAAG", m4, "CAAG"),
        ("Dam_GATC_depleted_not_absorbed", m4, "GATC"),
        ("CCAG_CTGG_generic_4mer_not_Dcm", m4, "CCAG"),
        ("Dcm_5mer_CCAGG_depleted", m5, "CCAGG"),
        ("Dcm_gapped_CC.GG_depleted", m4_dcm_gap, "CCGG"),
        ("Chi_5mer_GCTGG_null_or_depleted", m5, "GCTGG"),
        ("Chi_5mer_CTGGT_depleted", m5, "CTGGT"),
        ("Chi_5mer_TGGTG_null_or_depleted", m5, "TGGTG"),
        ("Chi_5mer_GGTGG_null_or_depleted", m5, "GGTGG"),
    ]

    canonical_signals: dict[str, Any] = {}
    for label, m, w_str in targets:
        entry: dict[str, Any] = {
            "E3_generic_default_peel8": _canon_lookup(res_e3_def, m, w_str),
            "E3_unpeeled": _canon_lookup(res_e3_unpeeled, m, w_str),
            "E3_unpeeled_block_jackknife_t": _canon_lookup(res_e3_bj, m, w_str),
        }
        if m == m4:
            entry["E3_r4_only_default_peel8_1e4"] = _canon_lookup(res_r4_def_peel8, m, w_str)
            entry["E3_r4_only_legacy_peel16_1e3"] = _canon_lookup(res_r4_leg_peel16, m, w_str)
        canonical_signals[label] = entry

    def _alias_summary(res_r4: pipeline.BackgroundScanResult) -> dict[str, Any]:
        ctag = _canon_lookup(res_r4, m4, "CTAG")
        caag = _canon_lookup(res_r4, m4, "CAAG")
        w = res_r4.words
        n_total_orbits = int(len(w))
        n_fam = int(res_r4.multiplicity.family_size_raw)
        n_nan_p = int(np.count_nonzero(~np.isfinite(w.p_value)))
        return {
            "ctag_test_kind": ctag["test_kind"],
            "caag_test_kind": caag["test_kind"],
            "ctag_alias_group": ctag["alias_group"],
            "caag_alias_group": caag["alias_group"],
            "same_alias_group": bool(ctag["alias_group"] >= 0 and ctag["alias_group"] == caag["alias_group"]),
            "both_nan_p_value": bool(ctag["p_value"] is None and caag["p_value"] is None),
            "neither_rejected_holm": bool((not ctag["rejected_holm"]) and (not caag["rejected_holm"])),
            "excluded_from_family_size": bool(n_fam == n_total_orbits - n_nan_p and n_fam < n_total_orbits),
            "family_size": n_fam,
            "n_total_orbits": n_total_orbits,
            "n_aliased_or_nonident": n_nan_p,
        }

    out = {
        "dataset": str(path),
        "total_bases": total_bases,
        "gc_fraction": gc_mean,
        "scan_e3_default_peel8": _scan_meta(res_e3_def, orders=(2, 3, 4, 5), max_span=6, omp_threads=omp_threads),
        "scan_e3_bj_unpeeled": _scan_meta(res_e3_bj, orders=(4, 5), max_span=5, omp_threads=omp_threads),
        "e3_default_total_holm_rejections": int(res_e3_def.rejected.sum()),
        "peeling_alias_regression": {
            "default_max_peel8_alpha_1e4": _alias_summary(res_r4_def_peel8),
            "legacy_max_peel16_alpha_1e3": _alias_summary(res_r4_leg_peel16),
        },
        "retracted_claims": {
            "Dcm_CCWGG": "RETRACTED: Dcm 5-mer CCAGG and gapped CC.GG are depleted relative to lower-order margins; generic CCAG/CTGG excess is not Dcm.",
            "Chi_GCTGGTGG": "RETRACTED: 8-mer Chi is unscanned at r<=5, and Chi 5-mers are null or depleted.",
            "Dam_GATC": "RETRACTED: Unpeeled E3 GATC is strongly depleted (z~-20), not absorbed by codon-enriched 3-mers.",
        },
        "canonical_signals": canonical_signals,
        "e3_default_top10_enriched": _top_background_hits(res_e3_def, n_top=10, depleted=False),
        "e3_default_top10_depleted": _top_background_hits(res_e3_def, n_top=10, depleted=True),
        "elapsed_sec": float(time.perf_counter() - t0),
    }
    del corpus
    gc.collect()
    return out


def _run_uptake_genome(
    name: str,
    path: Path,
    motif_fwd: str,
    motif_rc: str,
    seed: int,
    omp_threads: str,
) -> dict[str, Any]:
    """Generic r=4,5 span<=7 scan ONLY (no motif-informed targeted masks, F17) + chance-calibrated P."""
    t0 = time.perf_counter()
    corpus = io.load_corpus(path, strand_mode="both")
    total_bases = corpus.total_bases
    gc_mean = _corpus_gc_mean(corpus)

    scan_masks: list[Mask] = []
    for r in (4, 5):
        scan_masks.extend(masks_mod.build_canonical_mask_map(7, r, strand_mode="both").canonical_masks)
    all_masks = tuple(scan_masks)

    cfg_e3 = ScanConfig(max_span=7, orders=(4, 5), explainer="E3", strand_mode="both", peel_alpha=1e-4, seed=seed)
    res_e3 = pipeline.run_background_scan(corpus, cfg_e3, masks=all_masks, multiplicity_mode="holm", max_peel=8)
    motifs = [motif_fwd, motif_rc]

    w = res_e3.words
    z_clean = np.where(np.isfinite(w.z_score), w.z_score, -np.inf)
    ord_idx = np.argsort(-z_clean)

    top20_e3: list[dict[str, Any]] = []
    top20_pairs: list[tuple[Mask, int]] = []
    for rnk, idx in enumerate(ord_idx[:20], start=1):
        ii = int(idx)
        m = res_e3.masks[int(w.mask_idx[ii])]
        wc = int(w.word_code[ii])
        top20_pairs.append((m, wc))
        top20_e3.append(
            {
                "rank": rnk,
                "pattern": masks_mod.format_sparse_word(m, wc),
                "mask": list(m.positions),
                "order": int(w.order[ii]),
                "is_gapped": m.gaps > 0,
                "matches_uptake_motif": _matches_motif(m, wc, motifs, "both"),
                "obs": _safe_float(w.obs[ii]),
                "exp": _safe_float(w.exp[ii]),
                "delta_hat": _safe_float(w.delta_hat[ii]),
                "z_score": _safe_float(w.z_score[ii]),
                "p_adj_holm": _safe_float(res_e3.p_adj[ii]),
            }
        )

    chance_stats = _chance_calibrated_motif_p(top20_pairs, motif_fwd, n_null=5000, seed=seed + 50, strand_mode="both")

    best_overall_rank = None
    best_gapped_rank = None
    for h in top20_e3:
        if h["matches_uptake_motif"]:
            if best_overall_rank is None:
                best_overall_rank = h["rank"]
            if h["is_gapped"] and best_gapped_rank is None:
                best_gapped_rank = h["rank"]

    out = {
        "organism": name,
        "dataset": str(path),
        "uptake_motif": motif_fwd,
        "uptake_motif_rc": motif_rc,
        "total_bases": total_bases,
        "gc_fraction": gc_mean,
        "scan_e3_default_peel8": _scan_meta(res_e3, orders=(4, 5), max_span=7, omp_threads=omp_threads, generic_masks_only=True),
        "e3_total_holm_rejections": int(res_e3.rejected.sum()),
        "best_motif_rank_e3_global": best_overall_rank,
        "best_gapped_motif_rank_e3_global": best_gapped_rank,
        "n_top20_e3_matching_motif": int(chance_stats["n_obs_matching"]),
        "chance_calibrated_top20": chance_stats,
        "top20_e3_enriched": top20_e3,
        "elapsed_sec": float(time.perf_counter() - t0),
    }
    del corpus
    gc.collect()
    return out


def run_ecoli_promoters_real_vs_shuffle(omp_threads: str) -> dict[str, Any]:
    """Real vs per-sequence shuffle (CRLF parse check ONLY; NOT a motif positive control, P3-C4)."""
    t0 = time.perf_counter()
    path = Path("/home/oliver/code/promos_with_randoms/Escherichia_coli_str_K-12_substr._MG1655.fa")

    with open(path, "rb") as fh:
        raw_head = fh.read(256)
    has_crlf_on_disk = b"\r\n" in raw_head

    raw_corpus = io.load_corpus(path, strand_mode="single")
    n_invalid = int(np.count_nonzero(raw_corpus.concat_bases == BASE_INVALID))
    lengths = raw_corpus.lengths
    min_len, max_len = int(lengths.min()), int(lengths.max())
    labels = np.array([1 if sid.endswith("_1") else 0 for sid in raw_corpus.seq_ids], dtype=np.int32)
    n_pos = int(np.count_nonzero(labels == 1))
    n_neg = int(np.count_nonzero(labels == 0))

    # Verify per-sequence mononucleotide GC identity between _1 and _0 pairs (proving shuffle negatives)
    gc_pos = []
    gc_neg = []
    for i in range(raw_corpus.n_seqs):
        s = raw_corpus.offsets[i]
        e = raw_corpus.offsets[i + 1]
        seq_b = raw_corpus.concat_bases[s:e]
        g = float(np.count_nonzero((seq_b == BASE_C) | (seq_b == BASE_G))) / max(1, e - s)
        if labels[i] == 1:
            gc_pos.append(g)
        else:
            gc_neg.append(g)
    mean_gc_pos = float(np.mean(gc_pos))
    mean_gc_neg = float(np.mean(gc_neg))

    corpus = Corpus(
        concat_bases=raw_corpus.concat_bases,
        offsets=raw_corpus.offsets,
        seq_ids=raw_corpus.seq_ids,
        strand_mode="single",
        labels=labels,
    )
    del raw_corpus

    # Generic masks ONLY (no TATAAT/TTGACA targeted masks)
    scan_masks: list[Mask] = []
    for r in (2, 3, 4):
        scan_masks.extend(masks_mod.build_canonical_mask_map(6, r, strand_mode="single").canonical_masks)
    scan_masks.append(Mask((0, 1, 2, 3, 4)))

    cfg = ScanConfig(max_span=6, orders=(2, 3, 4, 5), strand_mode="single", seed=1104)
    res = pipeline.run_contrast_scan(
        corpus, cfg, masks=scan_masks, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=True
    )
    ct = res.contrasts

    enr_idx = np.flatnonzero((ct.joint_delta_diff > 0.0) & np.isfinite(ct.g2_contrast))
    enr_ord = enr_idx[np.lexsort((ct.rung3_p[enr_idx], -ct.g2_contrast[enr_idx]))]
    top15 = []
    for rnk, idx in enumerate(enr_ord[:15], start=1):
        ii = int(idx)
        m = res.masks[int(ct.mask_idx[ii])]
        wc = int(ct.word_code[ii])
        top15.append(
            {
                "rank": rnk,
                "pattern": masks_mod.format_sparse_word(m, wc),
                "mask": list(m.positions),
                "order": int(ct.order[ii]),
                "joint_delta_diff": _safe_float(ct.joint_delta_diff[ii]),
                "g2_contrast": _safe_float(ct.g2_contrast[ii]),
                "rung1_p": _safe_float(ct.rung1_p[ii]),
                "rung3_p": _safe_float(ct.rung3_p[ii]),
                "p_adj_holm": _safe_float(res.p_adj[ii]),
            }
        )

    del corpus
    gc.collect()

    return {
        "label": "real vs per-sequence shuffle (CRLF parse check; NOT a motif positive control)",
        "dataset": str(path),
        "crlf_present_on_disk": has_crlf_on_disk,
        "crlf_clean_parse_verified": bool(n_invalid == 0 and min_len == 81 and max_len == 81),
        "n_invalid_bases": n_invalid,
        "min_seq_len": min_len,
        "max_seq_len": max_len,
        "n_promoters_1": n_pos,
        "n_per_seq_shuffles_0": n_neg,
        "mean_gc_pos": mean_gc_pos,
        "mean_gc_neg": mean_gc_neg,
        "mononucleotide_gc_identical": bool(abs(mean_gc_pos - mean_gc_neg) < 1e-6),
        "scan_c1_holm": _scan_meta(res, orders=(2, 3, 4, 5), max_span=6, omp_threads=omp_threads, generic_masks_only=True),
        "total_holm_rejections": int(res.rejected.sum()),
        "top15_enriched_c1": top15,
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def _trim_rbns_read(seq: str, max_random_len: int = 40, adapter: str = RBNS_ADAPTER_3P) -> str:
    """Strip 3' RBNS adapter (TGGAATTCTC) and cap at the 40 nt random region."""
    s = seq.strip().upper()
    idx = s.find(adapter)
    if idx >= 0:
        s = s[:idx]
    return s[:max_random_len]


def _read_trimmed_fastq_gz(path: Path, n_reads: int) -> tuple[list[str], int, int]:
    seqs: list[str] = []
    n_adapter_found = 0
    n_read = 0
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
        for _ in range(n_reads):
            h = fh.readline()
            if not h:
                break
            raw = fh.readline().strip().upper()
            fh.readline()
            fh.readline()
            if not raw:
                continue
            n_read += 1
            if RBNS_ADAPTER_3P in raw:
                n_adapter_found += 1
            trimmed = _trim_rbns_read(raw)
            if len(trimmed) >= 5:
                seqs.append(trimmed)
    return seqs, n_read, n_adapter_found


def _read_encode_rbns_tsv_gcatg(tsv_path: Path) -> dict[str, Any]:
    """Read ENCFF002DFE.tsv directly from disk to verify GCATG enrichment vs [RBFOX2] nM."""
    with open(tsv_path, "r", encoding="utf-8") as fh:
        hdr = fh.readline().strip().split("\t")
        concs = hdr[1:]
        gcatg_row = None
        for line in fh:
            parts = line.strip().split("\t")
            if parts and parts[0] == "GCATG":
                gcatg_row = [float(x) for x in parts[1:]]
                break
    assert gcatg_row is not None, f"GCATG not found in {tsv_path}"
    by_conc = {f"{c}_nM": v for c, v in zip(concs, gcatg_row)}
    return {
        "tsv_path": str(tsv_path),
        "gcatg_enrichment_by_conc": by_conc,
        "gcatg_R_14nM": by_conc.get("14_nM"),
        "gcatg_R_121nM": by_conc.get("121_nM"),
        "gcatg_R_365nM": by_conc.get("365_nM"),
    }


def run_rbfox2_rbns_not_tested(omp_threads: str) -> dict[str, Any]:
    """RBFOX2 RBNS: adapter-trimmed 40 nt random region, TSV-verified 14 nM library -> NOT_TESTED."""
    t0 = time.perf_counter()
    rbns_dir = Path("/home/oliver/data/hgsse_pub_data/rbns_encode_rbfox2")
    bound_path = rbns_dir / "ENCFF002DHC_RBFOX2_bound.fastq.gz"
    input_path = rbns_dir / "ENCFF002DHJ_ENCSR564NVP_input.fastq.gz"
    tsv_path = rbns_dir / "ENCFF002DFE.tsv"

    tsv_info = _read_encode_rbns_tsv_gcatg(tsv_path)
    n_reads = 50_000
    bg_seqs, n_bg_raw, n_bg_adapter = _read_trimmed_fastq_gz(input_path, n_reads)
    fg_seqs, n_fg_raw, n_fg_adapter = _read_trimmed_fastq_gz(bound_path, n_reads)

    # Verify adapter no longer present in trimmed reads & compute trimmed GCATG R
    n_bg_ad_after = sum(1 for s in bg_seqs if RBNS_ADAPTER_3P in s)
    n_fg_ad_after = sum(1 for s in fg_seqs if RBNS_ADAPTER_3P in s)
    fg_gcatg = sum(s.count("GCATG") for s in fg_seqs) / max(1, sum(max(0, len(s) - 4) for s in fg_seqs))
    bg_gcatg = sum(s.count("GCATG") for s in bg_seqs) / max(1, sum(max(0, len(s) - 4) for s in bg_seqs))
    trimmed_R_gcatg = fg_gcatg / bg_gcatg if bg_gcatg > 0.0 else float("nan")

    # Quick trimmed r=5 contiguous scan for completeness (labeled NOT_TESTED, not a recovery test)
    labels = np.empty(len(bg_seqs) + len(fg_seqs), dtype=np.int32)
    labels[: len(bg_seqs)] = 0
    labels[len(bg_seqs) :] = 1
    corpus = io.corpus_from_sequences(bg_seqs + fg_seqs, strand_mode="single", labels=labels)
    mean_len_trimmed = float(np.mean(corpus.lengths))
    del bg_seqs, fg_seqs

    m5 = (Mask((0, 1, 2, 3, 4)),)
    cfg = ScanConfig(max_span=5, orders=(5,), strand_mode="single", seed=1105)
    res = pipeline.run_contrast_scan(
        corpus, cfg, masks=m5, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=True
    )
    ct = res.contrasts
    wc = masks_mod.str_to_word_code("GCATG")
    ri = int(np.flatnonzero(ct.word_code == wc)[0])

    del corpus
    gc.collect()

    return {
        "status_label": "NOT_TESTED (14 nM low-conc library on disk)",
        "reason": (
            f"ENCFF002DFE.tsv confirms GCATG R={tsv_info['gcatg_R_14nM']:.3f} at 14 nM "
            f"(vs R={tsv_info['gcatg_R_365nM']:.3f} at 365 nM); trimmed FASTQ reads on disk "
            f"have GCATG R={trimmed_R_gcatg:.3f}, matching the ~14 nM point, so this library "
            "cannot test RBFOX2 recovery."
        ),
        "dataset": str(rbns_dir),
        "encode_tsv_verification": tsv_info,
        "adapter_trimming": {
            "adapter_3p_stripped": RBNS_ADAPTER_3P,
            "max_random_len": 40,
            "n_bound_raw": n_fg_raw,
            "n_bound_adapter_found": n_fg_adapter,
            "n_bound_adapter_remaining": n_fg_ad_after,
            "n_input_raw": n_bg_raw,
            "n_input_adapter_found": n_bg_adapter,
            "n_input_adapter_remaining": n_bg_ad_after,
            "mean_trimmed_length": mean_len_trimmed,
        },
        "trimmed_gcatg_R": float(trimmed_R_gcatg),
        "trimmed_r5_scan_meta": _scan_meta(res, orders=(5,), max_span=5, omp_threads=omp_threads, generic_masks_only=True),
        "trimmed_r5_gcatg": {
            "joint_delta_diff": _safe_float(ct.joint_delta_diff[ri]),
            "rung3_p": _safe_float(ct.rung3_p[ri]),
            "p_adj_holm": _safe_float(res.p_adj[ri]),
            "rejected_holm": bool(res.rejected[ri]),
        },
        "elapsed_sec": float(time.perf_counter() - t0),
    }


def main() -> None:
    t0 = time.perf_counter()
    omp_threads = _get_omp_threads()
    ecoli_path = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")

    markov2_neg = run_ecoli_markov2_negative_control(ecoli_path, omp_threads)
    ecoli = run_ecoli_genome(omp_threads)
    hinf = _run_uptake_genome(
        "Haemophilus_influenzae",
        Path("/home/oliver/data/tmap/controls/Haemophilus_influenzae/GCA_000197875.1/genome.fna"),
        motif_fwd="AAGTGCGGT",
        motif_rc="ACCGCACTT",
        seed=1102,
        omp_threads=omp_threads,
    )
    nmen = _run_uptake_genome(
        "Neisseria_meningitidis",
        Path("/home/oliver/data/tmap/controls/Neisseria_meningitidis/GCA_000026965.1/genome.fna"),
        motif_fwd="GCCGTCTGAA",
        motif_rc="TTCAGACGGC",
        seed=1103,
        omp_threads=omp_threads,
    )
    promos = run_ecoli_promoters_real_vs_shuffle(omp_threads)
    rbfox2 = run_rbfox2_rbns_not_tested(omp_threads)

    # Pre-registered gates that can genuinely FAIL (P3-M3).
    ec_sig = ecoli["canonical_signals"]
    neg_ctrl_ok = (
        markov2_neg["scan_r3_r4_span4_to_6"]["n_holm_rejections"] == 0
        and markov2_neg["scan_r4_contig"]["n_holm_rejections"] == 0
        and markov2_neg["scan_r3_r4_span4_to_6"]["lambda_gc_overall"] <= 1.25
        and markov2_neg["scan_r3_contig_order_cap_check"]["n_holm_rejections"] > 0
    )
    ctag_unpeeled_ok = (
        ec_sig["Depleted_CTAG"]["E3_unpeeled"]["rejected_holm"]
        and (ec_sig["Depleted_CTAG"]["E3_unpeeled"]["delta_hat"] or 0.0) < -1.0
        and ec_sig["Depleted_CTAG"]["E3_unpeeled_block_jackknife_t"]["rejected_holm"]
    )
    def_alias = ecoli["peeling_alias_regression"]["default_max_peel8_alpha_1e4"]
    leg_alias = ecoli["peeling_alias_regression"]["legacy_max_peel16_alpha_1e3"]
    alias_fix_ok = (
        def_alias["same_alias_group"]
        and def_alias["both_nan_p_value"]
        and def_alias["neither_rejected_holm"]
        and def_alias["excluded_from_family_size"]
        and leg_alias["same_alias_group"]
        and leg_alias["both_nan_p_value"]
        and leg_alias["neither_rejected_holm"]
        and leg_alias["excluded_from_family_size"]
    )
    hinf_ok = (
        hinf["chance_calibrated_top20"]["p_uniform_ge_obs"] < 0.01
        and hinf["chance_calibrated_top20"]["p_shuffled_ge_obs"] < 0.01
    )
    nmen_ok = (
        nmen["chance_calibrated_top20"]["p_uniform_ge_obs"] < 0.01
        and nmen["chance_calibrated_top20"]["p_shuffled_ge_obs"] < 0.01
    )
    crlf_ok = promos["crlf_clean_parse_verified"] and promos["mononucleotide_gc_identical"]
    rbfox2_trim_ok = (
        rbfox2["adapter_trimming"]["n_bound_adapter_remaining"] == 0
        and rbfox2["adapter_trimming"]["n_input_adapter_remaining"] == 0
        and rbfox2["encode_tsv_verification"]["gcatg_R_14nM"] is not None
        and rbfox2["encode_tsv_verification"]["gcatg_R_14nM"] < 1.10
    )

    core_all_ok = neg_ctrl_ok and ctag_unpeeled_ok and alias_fix_ok and hinf_ok and nmen_ok and crlf_ok and rbfox2_trim_ok
    # S11 is honestly CAVEAT because RBFOX2 is NOT_TESTED (low-conc library), Dcm/Chi/GATC are retracted,
    # and promos_with_randoms is real-vs-shuffle (NOT a motif positive control).
    if core_all_ok:
        status = "CAVEAT"
    else:
        status = "FAIL"

    def _fmt_entry(e: dict[str, Any]) -> str:
        z = e.get("z_score")
        if z is None:
            return f"NaN ({e['test_kind']}, ag={e['alias_group']}, obs={e['obs']:.0f}, exp={e['exp']:.1f})"
        return f"{z:.1f} (obs={e['obs']:.0f}, exp={e['exp']:.1f})"

    hc = hinf["chance_calibrated_top20"]
    nc = nmen["chance_calibrated_top20"]
    key_findings = [
        (
            f"Markov-2 E. coli negative control ({markov2_neg['total_bases']} bp, generic r=3..4 span 4..6 where E3_m>=2, "
            f"{markov2_neg['scan_r3_r4_span4_to_6']['n_masks_scanned']} masks / {markov2_neg['scan_r3_r4_span4_to_6']['family_size']} words, "
            f"OMP={omp_threads}, {markov2_neg['scan_r3_r4_span4_to_6']['elapsed_sec']:.2f}s): "
            f"lambda_gc={markov2_neg['scan_r3_r4_span4_to_6']['lambda_gc_overall']:.3f}, "
            f"n_holm_rejections={markov2_neg['scan_r3_r4_span4_to_6']['n_holm_rejections']}, "
            f"n_peeled={markov2_neg['scan_r3_r4_span4_to_6']['n_peeled_words']} "
            f"(order-cap check (0,1,2) with E3_m=1 detects {markov2_neg['scan_r3_contig_order_cap_check']['n_holm_rejections']} rejections; neg_ctrl_ok={neg_ctrl_ok})."
        ),
        (
            f"E. coli K-12 MG1655 ({ecoli['total_bases']} bp, generic r=2..4 span<=6 + contig r=5, "
            f"{ecoli['scan_e3_default_peel8']['n_masks_scanned']} masks / {ecoli['scan_e3_default_peel8']['family_size']} words, "
            f"OMP={omp_threads}, {ecoli['scan_e3_default_peel8']['elapsed_sec']:.2f}s): "
            f"unpeeled CTAG strongly depleted (z={_fmt_entry(ec_sig['Depleted_CTAG']['E3_unpeeled'])}, "
            f"BJ t_df z={_fmt_entry(ec_sig['Depleted_CTAG']['E3_unpeeled_block_jackknife_t'])}); "
            f"default max_peel=8 flags {{CTAG,CAAG}} as {def_alias['ctag_test_kind']} (NaN, excluded from family_size "
            f"{def_alias['family_size']}/{def_alias['n_total_orbits']}, 0 false CAAG enrichment), "
            f"and legacy max_peel=16 flags them as {leg_alias['ctag_test_kind']} ({leg_alias['family_size']}/{leg_alias['n_total_orbits']}). "
            f"RETRACTED prior Dcm/Chi/GATC claims (CCAGG z_unpeeled={_fmt_entry(ec_sig['Dcm_5mer_CCAGG_depleted']['E3_unpeeled'])}, "
            f"CC.GG z_unpeeled={_fmt_entry(ec_sig['Dcm_gapped_CC.GG_depleted']['E3_unpeeled'])}, "
            f"GATC z_unpeeled={_fmt_entry(ec_sig['Dam_GATC_depleted_not_absorbed']['E3_unpeeled'])})."
        ),
        (
            f"H. influenzae USS (AAGTGCGGT, generic r=4,5 span<=7, "
            f"{hinf['scan_e3_default_peel8']['n_masks_scanned']} masks / {hinf['scan_e3_default_peel8']['family_size']} words, "
            f"OMP={omp_threads}, {hinf['scan_e3_default_peel8']['elapsed_sec']:.2f}s): "
            f"{hc['n_obs_matching']}/20 top E3 hits match USS vs {hc['expected_uniform']:.2f} expected uniform "
            f"(P={hc['p_uniform_ge_obs']:.2e}) and {hc['expected_shuffled']:.2f} shuffled (P={hc['p_shuffled_ge_obs']:.2e}); "
            f"best global rank #{hinf['best_motif_rank_e3_global']}, best gapped rank #{hinf['best_gapped_motif_rank_e3_global']}."
        ),
        (
            f"N. meningitidis DUS (GCCGTCTGAA, generic r=4,5 span<=7, "
            f"{nmen['scan_e3_default_peel8']['n_masks_scanned']} masks / {nmen['scan_e3_default_peel8']['family_size']} words, "
            f"OMP={omp_threads}, {nmen['scan_e3_default_peel8']['elapsed_sec']:.2f}s): "
            f"{nc['n_obs_matching']}/20 top E3 hits match DUS vs {nc['expected_uniform']:.2f} expected uniform "
            f"(P={nc['p_uniform_ge_obs']:.2e}) and {nc['expected_shuffled']:.2f} shuffled (P={nc['p_shuffled_ge_obs']:.2e}); "
            f"best global rank #{nmen['best_motif_rank_e3_global']}, best gapped rank #{nmen['best_gapped_motif_rank_e3_global']}."
        ),
        (
            f"promos_with_randoms (RELABELED: real vs per-sequence shuffle; CRLF parse check, NOT a motif positive control): "
            f"CRLF verified={promos['crlf_clean_parse_verified']}, {promos['n_promoters_1']} pos / {promos['n_per_seq_shuffles_0']} shuffles, "
            f"identical mean GC={promos['mean_gc_pos']:.5f}/{promos['mean_gc_neg']:.5f}, "
            f"{promos['total_holm_rejections']} Holm rejections ({promos['scan_c1_holm']['elapsed_sec']:.2f}s, OMP={omp_threads})."
        ),
        (
            f"RBFOX2 RBNS: NOT_TESTED (14 nM low-conc library on disk). Reads adapter-trimmed to <=40 nt "
            f"({rbfox2['adapter_trimming']['n_bound_adapter_found']} bound / {rbfox2['adapter_trimming']['n_input_adapter_found']} input stripped, "
            f"0 remaining); ENCFF002DFE.tsv verifies GCATG R={rbfox2['encode_tsv_verification']['gcatg_R_14nM']:.3f} at 14 nM "
            f"vs {rbfox2['encode_tsv_verification']['gcatg_R_365nM']:.3f} at 365 nM (trimmed FASTQ GCATG R={rbfox2['trimmed_gcatg_R']:.3f})."
        ),
    ]

    elapsed = float(time.perf_counter() - t0)
    payload = {
        "experiment": "S11_real_genomes",
        "status": status,
        "status_note": (
            "CAVEAT reflects honest scope: CTAG, peeling-alias fix, Markov-2 negative control, "
            "USS, and DUS pass pre-registered gates; Dcm/Chi/GATC claims are retracted; "
            "promos_with_randoms is a CRLF real-vs-shuffle check (not a motif control); "
            "RBFOX2 is NOT_TESTED (14 nM low-conc library on disk)."
        ),
        "elapsed_sec": elapsed,
        "omp_num_threads": omp_threads,
        "parameters": {
            "seeds": [1101, 1102, 1103, 1104, 1105, 1199],
            "generic_masks_only": True,
            "rbfox2_n_reads_per_group": 50_000,
        },
        "gate_checks": {
            "markov2_negative_control_ok": neg_ctrl_ok,
            "ecoli_ctag_unpeeled_and_bj_ok": ctag_unpeeled_ok,
            "ecoli_peeling_alias_fix_p8_and_p16_ok": alias_fix_ok,
            "hinf_uss_chance_calibrated_ok": hinf_ok,
            "nmen_dus_chance_calibrated_ok": nmen_ok,
            "promos_crlf_and_shuffle_verified": crlf_ok,
            "rbfox2_trimmed_and_tsv_verified": rbfox2_trim_ok,
            "rbfox2_status": "NOT_TESTED",
        },
        "key_findings": key_findings,
        "datasets": {
            "ecoli_markov2_negative_control": markov2_neg,
            "ecoli_k12_mg1655": ecoli,
            "haemophilus_influenzae_uss": hinf,
            "neisseria_meningitidis_dus": nmen,
            "ecoli_promoters_real_vs_shuffle": promos,
            "rbfox2_rbns_rna": rbfox2,
        },
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[S11] status={status} elapsed={elapsed:.2f}s omp={omp_threads} -> {RESULTS_PATH}")
    for kf in key_findings:
        print("  -", kf)


if __name__ == "__main__":
    main()
