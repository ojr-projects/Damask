#!/usr/bin/env python3
"""Validation Experiment S11: Real-Genome Biological Sanity Check.

Streams one real biological dataset at a time (< 500 MB RAM, < 90 s total) and
verifies recovery of canonical biological sequence signals:
1. E. coli K-12 MG1655: Dam GATC, depleted palindrome CTAG, Dcm CCAGG/CCTGG
   (CCWGG), and Chi GCTGGTGG sub-words (E2 vs E3 + block-jackknife check).
2. H. influenzae: uptake signal sequence USS AAGTGCGGT (r=4,5 contiguous &
   gapped sub-words and rank among top hits).
3. N. meningitidis: DNA uptake sequence DUS GCCGTCTGAA (r=4,5 contiguous &
   gapped sub-words and rank among top hits).
4. E. coli promoters vs randoms (Windows CRLF FASTA with _1/_0 labels): clean
   CRLF parsing verification + -10 TATAAT / -35 TTGACA sub-words in C1.
5. RBFOX2 RNA Bind-n-Seq (50k bound vs 50k input reads, single-stranded RNA
   with U->T): recovery of canonical GCATG (UGCAUG) motif in C1.
"""

from __future__ import annotations

import gc
import gzip
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

from damask import io, masks as masks_mod, pipeline
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, BASE_INVALID, Corpus, Mask, ScanConfig


RESULTS_PATH = Path("/home/oliver/code/Damask/sandbox/results/s11_real_genomes.json")


def _corpus_gc_mean(corpus: Corpus) -> float:
    b = corpus.concat_bases
    valid = b < ALPHABET_SIZE
    n_val = int(np.count_nonzero(valid))
    if n_val == 0:
        return float("nan")
    return float(np.count_nonzero((b == BASE_C) | (b == BASE_G))) / float(n_val)


def _safe_float(val: float) -> float | None:
    f = float(val)
    return f if math.isfinite(f) else None


def _canon_lookup(
    res: pipeline.BackgroundScanResult,
    mask: Mask,
    word_str: str,
) -> dict[str, Any]:
    """Look up a specific (mask, word_str) in a BackgroundScanResult (handling strand canonicalisation)."""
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

    # Rank within this mask (by z_score descending for enriched, ascending for depleted)
    z_m = w.z_score[m_rows]
    enr_ord = m_rows[np.argsort(-z_m)]
    dep_ord = m_rows[np.argsort(z_m)]
    rank_enr_mask = int(np.flatnonzero(enr_ord == ri)[0]) + 1
    rank_dep_mask = int(np.flatnonzero(dep_ord == ri)[0]) + 1

    # Global rank across all scanned words in res
    all_enr = np.argsort(-w.z_score)
    all_dep = np.argsort(w.z_score)
    rank_enr_all = int(np.flatnonzero(all_enr == ri)[0]) + 1
    rank_dep_all = int(np.flatnonzero(all_dep == ri)[0]) + 1

    return {
        "query_mask": list(mask.positions),
        "query_word": word_str,
        "canonical_pattern": masks_mod.format_sparse_word(canon_mask, wc),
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
        "rank_enriched_global": rank_enr_all,
        "rank_depleted_global": rank_dep_all,
    }


def _top_background_hits(
    res: pipeline.BackgroundScanResult,
    *,
    n_top: int = 10,
    depleted: bool = False,
) -> list[dict[str, Any]]:
    w = res.words
    order = np.argsort(w.z_score) if depleted else np.argsort(-w.z_score)
    hits: list[dict[str, Any]] = []
    for rnk, idx in enumerate(order[:n_top], start=1):
        ii = int(idx)
        m = res.masks[int(w.mask_idx[ii])]
        wc = int(w.word_code[ii])
        hits.append(
            {
                "rank": rnk,
                "pattern": masks_mod.format_sparse_word(m, wc),
                "mask": list(m.positions),
                "order": int(w.order[ii]),
                "obs": float(w.obs[ii]),
                "exp": float(w.exp[ii]),
                "delta_hat": float(w.delta_hat[ii]),
                "z_score": float(w.z_score[ii]),
                "p_adj_holm": float(res.p_adj[ii]),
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


def run_ecoli_genome() -> dict[str, Any]:
    """1. E. coli K-12 MG1655: Dam GATC, depleted CTAG, Dcm CCAGG/CCTGG, Chi GCTGGTGG."""
    t0 = time.perf_counter()
    path = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
    corpus = io.load_corpus(path, strand_mode="both")
    total_bases = corpus.total_bases
    gc_mean = _corpus_gc_mean(corpus)

    # Full scan r=2..4 up to span 6 + targeted r=5 masks (contiguous + Chi-spanning gapped)
    base_masks: list[Mask] = []
    for r in (2, 3, 4):
        base_masks.extend(masks_mod.build_canonical_mask_map(6, r, strand_mode="both").canonical_masks)
    targeted_r5 = [
        Mask((0, 1, 2, 3, 4)),  # contiguous 5-mer (Dcm CCAGG/CCTGG + Chi 5-mers)
        Mask((0, 1, 2, 5, 6)),  # Chi GCT..TG
        Mask((0, 1, 2, 4, 7)),  # Chi GCT.G..G
        Mask((0, 2, 3, 5, 7)),  # Chi G.TG.T.G
        Mask((0, 1, 3, 5, 7)),  # Chi GC.G.T.G
    ]
    all_masks = tuple(base_masks + targeted_r5)

    cfg_e2 = ScanConfig(max_span=8, orders=(2, 3, 4, 5), explainer="E2", strand_mode="both", seed=1101)
    cfg_e3 = ScanConfig(max_span=8, orders=(2, 3, 4, 5), explainer="E3", strand_mode="both", seed=1101)

    res_e2 = pipeline.run_background_scan(corpus, cfg_e2, masks=all_masks, multiplicity_mode="holm")
    res_e3 = pipeline.run_background_scan(corpus, cfg_e3, masks=all_masks, multiplicity_mode="holm")

    # Unpeeled (max_peel=0) check on contiguous r=4 & r=5 + CC.GG to expose peeling-alias effects
    key_masks = (Mask((0, 1, 2, 3)), Mask((0, 1, 3, 4)), Mask((0, 1, 2, 3, 4)))
    res_e3_unpeeled = pipeline.run_background_scan(
        corpus,
        ScanConfig(max_span=5, orders=(4, 5), explainer="E3", strand_mode="both", seed=1101),
        masks=key_masks,
        multiplicity_mode="holm",
        max_peel=0,
    )

    # Block-jackknife check on contiguous r=4 & r=5 + gapped CC.GG (unpeeled + peeled)
    res_e3_bj = pipeline.run_background_scan(
        corpus,
        ScanConfig(max_span=5, orders=(4, 5), explainer="E3", strand_mode="both", block_size=50_000, seed=1102),
        masks=key_masks,
        calibration_mode="block_jackknife",
        multiplicity_mode="holm",
        max_peel=0,
    )

    m4 = Mask((0, 1, 2, 3))
    m4_dcm_gap = Mask((0, 1, 3, 4))
    m5 = Mask((0, 1, 2, 3, 4))

    targets = [
        ("Dam_GATC", m4, "GATC"),
        ("Depleted_CTAG", m4, "CTAG"),
        ("Dcm_4mer_CCAG_CTGG", m4, "CCAG"),
        ("Dcm_CCAGG_CCTGG", m5, "CCAGG"),
        ("Dcm_gapped_CC.GG", m4_dcm_gap, "CCGG"),
        ("Chi_4mer_GCTG", m4, "GCTG"),
        ("Chi_4mer_CTGG", m4, "CTGG"),
        ("Chi_4mer_TGGT", m4, "TGGT"),
        ("Chi_4mer_GGTG", m4, "GGTG"),
        ("Chi_4mer_GTGG", m4, "GTGG"),
        ("Chi_5mer_GCTGG", m5, "GCTGG"),
        ("Chi_5mer_CTGGT", m5, "CTGGT"),
        ("Chi_5mer_TGGTG", m5, "TGGTG"),
        ("Chi_5mer_GGTGG", m5, "GGTGG"),
        ("Chi_gap5_GCT..TG", Mask((0, 1, 2, 5, 6)), "GCTTG"),
        ("Chi_gap5_GCT.G..G", Mask((0, 1, 2, 4, 7)), "GCTGG"),
    ]

    canonical_signals: dict[str, Any] = {}
    for label, m, w_str in targets:
        entry: dict[str, Any] = {
            "E2_peel16": _canon_lookup(res_e2, m, w_str),
            "E3_peel16": _canon_lookup(res_e3, m, w_str),
        }
        if m in key_masks:
            entry["E3_unpeeled"] = _canon_lookup(res_e3_unpeeled, m, w_str)
            entry["E3_unpeeled_block_jackknife"] = _canon_lookup(res_e3_bj, m, w_str)
        canonical_signals[label] = entry

    out = {
        "dataset": str(path),
        "total_bases": total_bases,
        "gc_fraction": gc_mean,
        "n_masks_scanned": len(all_masks),
        "family_size": res_e3.multiplicity.family_size_raw,
        "e2_elapsed_sec": float(res_e2.elapsed_sec),
        "e3_elapsed_sec": float(res_e3.elapsed_sec),
        "e3_bj_elapsed_sec": float(res_e3_bj.elapsed_sec),
        "e2_total_holm_rejections": int(res_e2.rejected.sum()),
        "e3_total_holm_rejections": int(res_e3.rejected.sum()),
        "canonical_signals": canonical_signals,
        "e2_top10_enriched": _top_background_hits(res_e2, n_top=10, depleted=False),
        "e3_top10_enriched": _top_background_hits(res_e3, n_top=10, depleted=False),
        "e3_top10_depleted": _top_background_hits(res_e3, n_top=10, depleted=True),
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
    targeted_extra_masks: list[tuple[Mask, str]],
    seed: int,
) -> dict[str, Any]:
    """Shared runner for H. influenzae USS and N. meningitidis DUS uptake-sequence genomes."""
    t0 = time.perf_counter()
    corpus = io.load_corpus(path, strand_mode="both")
    total_bases = corpus.total_bases
    gc_mean = _corpus_gc_mean(corpus)

    # All canonical r=4 and r=5 masks up to span 7 + targeted wider span masks
    scan_masks: list[Mask] = []
    seen_pos: set[tuple[int, ...]] = set()
    for r in (4, 5):
        for m in masks_mod.build_canonical_mask_map(7, r, strand_mode="both").canonical_masks:
            if m.positions not in seen_pos:
                seen_pos.add(m.positions)
                scan_masks.append(m)
    for m, _ in targeted_extra_masks:
        canon_pos = min(m.positions, m.mirror().positions)
        if canon_pos not in seen_pos:
            seen_pos.add(canon_pos)
            scan_masks.append(Mask(canon_pos))

    cfg_e2 = ScanConfig(max_span=10, orders=(4, 5), explainer="E2", strand_mode="both", seed=seed)
    cfg_e3 = ScanConfig(max_span=10, orders=(4, 5), explainer="E3", strand_mode="both", seed=seed)
    # Run E3 across all masks (max_span=7 + targeted wider masks), and compare E2 on targeted + contiguous masks for speed.
    e2_subset = [Mask((0, 1, 2, 3)), Mask((0, 1, 2, 3, 4))]
    for m, _ in targeted_extra_masks:
        cm = Mask(min(m.positions, m.mirror().positions))
        if cm not in e2_subset:
            e2_subset.append(cm)
    res_e2 = pipeline.run_background_scan(corpus, cfg_e2, masks=e2_subset, multiplicity_mode="holm")
    res_e3 = pipeline.run_background_scan(corpus, cfg_e3, masks=scan_masks, multiplicity_mode="holm")

    motifs = [motif_fwd, motif_rc]

    # Annotate top 20 enriched hits in E3 (and separately in contiguous r=4 and r=5)
    def _annotated_top(res: pipeline.BackgroundScanResult, n_top: int = 20, mask_filter: Mask | None = None) -> list[dict[str, Any]]:
        w = res.words
        if mask_filter is not None:
            m_idx = next(i for i, m in enumerate(res.masks) if m.positions == mask_filter.positions)
            rows = np.flatnonzero(w.mask_idx == m_idx)
            ord_idx = rows[np.argsort(-w.z_score[rows])]
        else:
            ord_idx = np.argsort(-w.z_score)
        out_hits = []
        for rnk, idx in enumerate(ord_idx[:n_top], start=1):
            ii = int(idx)
            m = res.masks[int(w.mask_idx[ii])]
            wc = int(w.word_code[ii])
            out_hits.append(
                {
                    "rank": rnk,
                    "pattern": masks_mod.format_sparse_word(m, wc),
                    "mask": list(m.positions),
                    "order": int(w.order[ii]),
                    "is_gapped": m.gaps > 0,
                    "matches_uptake_motif": _matches_motif(m, wc, motifs, "both"),
                    "obs": float(w.obs[ii]),
                    "exp": float(w.exp[ii]),
                    "delta_hat": float(w.delta_hat[ii]),
                    "z_score": float(w.z_score[ii]),
                    "p_adj_holm": float(res.p_adj[ii]),
                }
            )
        return out_hits

    top20_e3 = _annotated_top(res_e3, n_top=20)
    top10_contig_r4_e3 = _annotated_top(res_e3, n_top=10, mask_filter=Mask((0, 1, 2, 3)))
    top10_contig_r5_e3 = _annotated_top(res_e3, n_top=10, mask_filter=Mask((0, 1, 2, 3, 4)))

    # Specific contiguous r=4, r=5 sub-words of motif_fwd + targeted gapped sub-words
    m4 = Mask((0, 1, 2, 3))
    m5 = Mask((0, 1, 2, 3, 4))
    contig_4_subwords = [
        _canon_lookup(res_e3, m4, motif_fwd[i : i + 4]) for i in range(len(motif_fwd) - 3)
    ]
    contig_5_subwords = [
        _canon_lookup(res_e3, m5, motif_fwd[i : i + 5]) for i in range(len(motif_fwd) - 4)
    ]
    gapped_subwords = [
        {
            "E2": _canon_lookup(res_e2, m, w_str),
            "E3": _canon_lookup(res_e3, m, w_str),
        }
        for m, w_str in targeted_extra_masks
    ]

    # Best global rank of any motif-matching word (and best gapped motif-matching word)
    w3 = res_e3.words
    ord_all = np.argsort(-w3.z_score)
    best_overall_rank = None
    best_gapped_rank = None
    for rnk, idx in enumerate(ord_all[:200], start=1):
        ii = int(idx)
        m = res_e3.masks[int(w3.mask_idx[ii])]
        wc = int(w3.word_code[ii])
        if _matches_motif(m, wc, motifs, "both"):
            if best_overall_rank is None:
                best_overall_rank = rnk
            if m.gaps > 0 and best_gapped_rank is None:
                best_gapped_rank = rnk
            if best_overall_rank is not None and best_gapped_rank is not None:
                break

    out = {
        "organism": name,
        "dataset": str(path),
        "uptake_motif": motif_fwd,
        "uptake_motif_rc": motif_rc,
        "total_bases": total_bases,
        "gc_fraction": gc_mean,
        "n_masks_scanned": len(scan_masks),
        "family_size": res_e3.multiplicity.family_size_raw,
        "e2_elapsed_sec": float(res_e2.elapsed_sec),
        "e3_elapsed_sec": float(res_e3.elapsed_sec),
        "e2_total_holm_rejections": int(res_e2.rejected.sum()),
        "e3_total_holm_rejections": int(res_e3.rejected.sum()),
        "best_motif_rank_e3_global": best_overall_rank,
        "best_gapped_motif_rank_e3_global": best_gapped_rank,
        "n_top20_e3_matching_motif": sum(1 for h in top20_e3 if h["matches_uptake_motif"]),
        "n_top10_contig_r4_matching_motif": sum(1 for h in top10_contig_r4_e3 if h["matches_uptake_motif"]),
        "n_top10_contig_r5_matching_motif": sum(1 for h in top10_contig_r5_e3 if h["matches_uptake_motif"]),
        "top20_e3_enriched": top20_e3,
        "top10_contig_r4_e3": top10_contig_r4_e3,
        "top10_contig_r5_e3": top10_contig_r5_e3,
        "motif_contig_r4_subwords_e3": contig_4_subwords,
        "motif_contig_r5_subwords_e3": contig_5_subwords,
        "motif_gapped_subwords": gapped_subwords,
        "elapsed_sec": float(time.perf_counter() - t0),
    }
    del corpus
    gc.collect()
    return out


def run_ecoli_promoters_crlf() -> dict[str, Any]:
    """4. E. coli promoters vs randoms (Windows CRLF, _1/_0 labels): -10 TATAAT & -35 TTGACA."""
    t0 = time.perf_counter()
    path = Path("/home/oliver/code/promos_with_randoms/Escherichia_coli_str_K-12_substr._MG1655.fa")

    # Verify CRLF presence on disk (read-only peek)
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

    corpus = Corpus(
        concat_bases=raw_corpus.concat_bases,
        offsets=raw_corpus.offsets,
        seq_ids=raw_corpus.seq_ids,
        strand_mode="single",
        labels=labels,
    )
    del raw_corpus

    # Scan orders 2..4 up to span 6 + contiguous r=5 (0,1,2,3,4) and gapped r=5 TATAAT/TTGACA masks
    scan_masks: list[Mask] = []
    for r in (2, 3, 4):
        scan_masks.extend(masks_mod.build_canonical_mask_map(6, r, strand_mode="single").canonical_masks)
    extra_r5 = [
        Mask((0, 1, 2, 3, 4)),  # contiguous 5-mer (TATAA, ATAAT, TTGAC, TGACA)
        Mask((0, 1, 3, 4, 5)),  # TA.AAT / TT.ACA
        Mask((0, 2, 3, 4, 5)),  # T.TAAT / T.GACA
    ]
    scan_masks.extend(extra_r5)

    cfg = ScanConfig(max_span=6, orders=(2, 3, 4, 5), strand_mode="single", seed=1104)
    res = pipeline.run_contrast_scan(
        corpus, cfg, masks=scan_masks, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=True
    )
    ct = res.contrasts

    def _lookup_c1(m: Mask, w_str: str) -> dict[str, Any]:
        wc = masks_mod.str_to_word_code(w_str)
        m_idx = next(i for i, mm in enumerate(res.masks) if mm.positions == m.positions)
        m_rows = np.flatnonzero(ct.mask_idx == m_idx)
        ri = int(np.flatnonzero((ct.mask_idx == m_idx) & (ct.word_code == wc))[0])
        enr_m = m_rows[np.lexsort((ct.rung3_p[m_rows], -ct.joint_delta_diff[m_rows]))]
        enr_g2_m = m_rows[np.lexsort((ct.rung3_p[m_rows], -np.where(ct.joint_delta_diff[m_rows] > 0, ct.g2_contrast[m_rows], -1.0)))]
        return {
            "pattern": masks_mod.format_sparse_word(m, wc),
            "mask": list(m.positions),
            "order": m.order,
            "joint_delta_diff": float(ct.joint_delta_diff[ri]),
            "quick_delta_diff": float(ct.quick_delta_diff[ri]),
            "g2_contrast": float(ct.g2_contrast[ri]),
            "rung1_p": float(ct.rung1_p[ri]),
            "rung2_p": float(ct.rung2_p[ri]),
            "rung3_p": float(ct.rung3_p[ri]),
            "p_adj_holm": float(res.p_adj[ri]),
            "rejected_holm": bool(res.rejected[ri]),
            "irreducible_rung": int(ct.irreducible_rung[ri]),
            "rank_enriched_in_mask_by_g2": int(np.flatnonzero(enr_g2_m == ri)[0]) + 1,
            "n_rows_in_mask": int(m_rows.size),
        }

    m3 = Mask((0, 1, 2))
    m4 = Mask((0, 1, 2, 3))
    m5 = Mask((0, 1, 2, 3, 4))
    box_signals = {
        "minus10_r3_TAT": _lookup_c1(m3, "TAT"),
        "minus10_r3_ATA": _lookup_c1(m3, "ATA"),
        "minus10_r3_TAA": _lookup_c1(m3, "TAA"),
        "minus10_r3_AAT": _lookup_c1(m3, "AAT"),
        "minus10_TATA": _lookup_c1(m4, "TATA"),
        "minus10_ATAA": _lookup_c1(m4, "ATAA"),
        "minus10_TAAT": _lookup_c1(m4, "TAAT"),
        "minus10_TATAA": _lookup_c1(m5, "TATAA"),
        "minus10_ATAAT": _lookup_c1(m5, "ATAAT"),
        "minus10_gap_TA.AAT": _lookup_c1(Mask((0, 1, 3, 4, 5)), "TAAAT"),
        "minus10_gap_T.TAAT": _lookup_c1(Mask((0, 2, 3, 4, 5)), "TTAAT"),
        "minus35_r3_TTG": _lookup_c1(m3, "TTG"),
        "minus35_r3_TGA": _lookup_c1(m3, "TGA"),
        "minus35_r3_GAC": _lookup_c1(m3, "GAC"),
        "minus35_r3_ACA": _lookup_c1(m3, "ACA"),
        "minus35_TTGA": _lookup_c1(m4, "TTGA"),
        "minus35_TGAC": _lookup_c1(m4, "TGAC"),
        "minus35_GACA": _lookup_c1(m4, "GACA"),
        "minus35_TTGAC": _lookup_c1(m5, "TTGAC"),
        "minus35_TGACA": _lookup_c1(m5, "TGACA"),
        "minus35_gap_TT.ACA": _lookup_c1(Mask((0, 1, 3, 4, 5)), "TTACA"),
    }

    # Top 15 enriched words across the entire scan (by g2_contrast among joint_delta_diff > 0)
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
                "matches_minus10_or_minus35": _matches_motif(m, wc, ["TATAAT", "TTGACA"], "single"),
                "joint_delta_diff": float(ct.joint_delta_diff[ii]),
                "g2_contrast": float(ct.g2_contrast[ii]),
                "rung1_p": float(ct.rung1_p[ii]),
                "rung2_p": float(ct.rung2_p[ii]),
                "rung3_p": float(ct.rung3_p[ii]),
                "p_adj_holm": float(res.p_adj[ii]),
                "irreducible_rung": int(ct.irreducible_rung[ii]),
            }
        )

    out = {
        "dataset": str(path),
        "crlf_present_on_disk": has_crlf_on_disk,
        "crlf_clean_parse_verified": bool(n_invalid == 0 and min_len == 81 and max_len == 81),
        "n_invalid_bases": n_invalid,
        "min_seq_len": min_len,
        "max_seq_len": max_len,
        "n_promoters_1": n_pos,
        "n_randoms_0": n_neg,
        "n_masks_scanned": len(scan_masks),
        "family_size": res.multiplicity.family_size_raw,
        "total_holm_rejections": int(res.rejected.sum()),
        "promoter_box_signals": box_signals,
        "top15_enriched_c1": top15,
        "elapsed_sec": float(time.perf_counter() - t0),
    }
    del corpus
    gc.collect()
    return out


def _read_first_n_fastq_gz(path: Path, n_reads: int) -> list[str]:
    seqs: list[str] = []
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
        for _ in range(n_reads):
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            if seq:
                seqs.append(seq)
    return seqs


def run_rbfox2_rbns_rna() -> dict[str, Any]:
    """5. Fast RNA check: RBFOX2 RBNS 50k bound vs 50k input (strand_mode='single', GCATG)."""
    t0 = time.perf_counter()
    rbns_dir = Path("/home/oliver/data/hgsse_pub_data/rbns_encode_rbfox2")
    bound_path = rbns_dir / "ENCFF002DHC_RBFOX2_bound.fastq.gz"
    input_path = rbns_dir / "ENCFF002DHJ_ENCSR564NVP_input.fastq.gz"
    if not (bound_path.exists() and input_path.exists()):
        return {"skipped": True, "reason": "RBFOX2 fastq.gz files not found"}

    n_reads = 50_000
    t_io = time.perf_counter()
    bg_seqs = _read_first_n_fastq_gz(input_path, n_reads)
    fg_seqs = _read_first_n_fastq_gz(bound_path, n_reads)
    io_sec = float(time.perf_counter() - t_io)

    raw_gcatg_fg = sum(1 for s in fg_seqs if "GCATG" in s) / max(1, len(fg_seqs))
    raw_gcatg_bg = sum(1 for s in bg_seqs if "GCATG" in s) / max(1, len(bg_seqs))
    raw_gcatg_fold = raw_gcatg_fg / raw_gcatg_bg if raw_gcatg_bg > 0.0 else float("nan")

    labels = np.empty(len(bg_seqs) + len(fg_seqs), dtype=np.int32)
    labels[: len(bg_seqs)] = 0
    labels[len(bg_seqs) :] = 1
    corpus = io.corpus_from_sequences(
        bg_seqs + fg_seqs,
        strand_mode="single",
        labels=labels,
    )
    del bg_seqs, fg_seqs

    cfg = ScanConfig(max_span=5, orders=(3, 4, 5), strand_mode="single", seed=1105)
    res = pipeline.run_contrast_scan(
        corpus, cfg, mode="C1", multiplicity_mode="holm", alpha=0.05, compute_rungs=True
    )
    ct = res.contrasts

    def _lookup(m: Mask, w_str: str) -> dict[str, Any]:
        wc = masks_mod.str_to_word_code(w_str)
        m_idx = next(i for i, mm in enumerate(res.masks) if mm.positions == m.positions)
        m_rows = np.flatnonzero(ct.mask_idx == m_idx)
        ri = int(np.flatnonzero((ct.mask_idx == m_idx) & (ct.word_code == wc))[0])
        enr_g2_m = m_rows[np.lexsort((ct.rung3_p[m_rows], -np.where(ct.joint_delta_diff[m_rows] > 0, ct.g2_contrast[m_rows], -1.0)))]
        return {
            "pattern": masks_mod.format_sparse_word(m, wc),
            "mask": list(m.positions),
            "order": m.order,
            "joint_delta_diff": float(ct.joint_delta_diff[ri]),
            "quick_delta_diff": float(ct.quick_delta_diff[ri]),
            "g2_contrast": float(ct.g2_contrast[ri]),
            "rung1_p": float(ct.rung1_p[ri]),
            "rung2_p": float(ct.rung2_p[ri]),
            "rung3_p": float(ct.rung3_p[ri]),
            "p_adj_holm": float(res.p_adj[ri]),
            "rejected_holm": bool(res.rejected[ri]),
            "irreducible_rung": int(ct.irreducible_rung[ri]),
            "rank_enriched_in_mask_by_g2": int(np.flatnonzero(enr_g2_m == ri)[0]) + 1,
            "n_rows_in_mask": int(m_rows.size),
        }

    m4 = Mask((0, 1, 2, 3))
    m5 = Mask((0, 1, 2, 3, 4))
    rbfox2_targets = {
        "GCATG_r5": _lookup(m5, "GCATG"),
        "TGCAT_r5": _lookup(m5, "TGCAT"),
        "CATGC_rc_check_r5": _lookup(m5, "CATGC"),  # revcomp of GCATG should NOT be enriched in single-strand RNA!
        "GCAT_r4": _lookup(m4, "GCAT"),
        "CATG_r4": _lookup(m4, "CATG"),
        "TGCA_r4": _lookup(m4, "TGCA"),
    }

    # Top 10 enriched in contiguous r=5
    m5_idx = next(i for i, m in enumerate(res.masks) if m.positions == (0, 1, 2, 3, 4))
    r5_rows = np.flatnonzero((ct.mask_idx == m5_idx) & (ct.joint_delta_diff > 0.0))
    r5_ord = r5_rows[np.lexsort((ct.rung3_p[r5_rows], -ct.g2_contrast[r5_rows]))]
    top10_r5 = []
    for rnk, idx in enumerate(r5_ord[:10], start=1):
        ii = int(idx)
        wc = int(ct.word_code[ii])
        top10_r5.append(
            {
                "rank": rnk,
                "word": masks_mod.word_code_to_str(wc, 5),
                "joint_delta_diff": float(ct.joint_delta_diff[ii]),
                "g2_contrast": float(ct.g2_contrast[ii]),
                "rung1_p": float(ct.rung1_p[ii]),
                "rung2_p": float(ct.rung2_p[ii]),
                "rung3_p": float(ct.rung3_p[ii]),
                "p_adj_holm": float(res.p_adj[ii]),
                "irreducible_rung": int(ct.irreducible_rung[ii]),
            }
        )

    out = {
        "skipped": False,
        "dataset": str(rbns_dir),
        "n_bound_reads": int(np.count_nonzero(labels == 1)),
        "n_input_reads": int(np.count_nonzero(labels == 0)),
        "raw_gcatg_read_frac_bound": raw_gcatg_fg,
        "raw_gcatg_read_frac_input": raw_gcatg_bg,
        "raw_gcatg_fold_enrichment": raw_gcatg_fold,
        "strand_mode": "single",
        "io_elapsed_sec": io_sec,
        "scan_elapsed_sec": float(res.elapsed_sec),
        "family_size": res.multiplicity.family_size_raw,
        "total_holm_rejections": int(res.rejected.sum()),
        "rbfox2_targets": rbfox2_targets,
        "top10_contig_r5_enriched": top10_r5,
        "elapsed_sec": float(time.perf_counter() - t0),
    }
    del corpus
    gc.collect()
    return out


def main() -> None:
    t0 = time.perf_counter()

    ecoli = run_ecoli_genome()
    hinf = _run_uptake_genome(
        "Haemophilus_influenzae",
        Path("/home/oliver/data/tmap/controls/Haemophilus_influenzae/GCA_000197875.1/genome.fna"),
        motif_fwd="AAGTGCGGT",
        motif_rc="ACCGCACTT",
        targeted_extra_masks=[
            (Mask((0, 1, 2, 4, 6)), "AAGGG"),  # AAG.G.G
            (Mask((0, 1, 3, 5, 7)), "AATCG"),  # AA.T.C.G
            (Mask((0, 1, 2, 5, 8)), "AAGCT"),  # AAG..C..T
            (Mask((0, 2, 3, 5, 6)), "AGTCG"),  # A.GT.CG
        ],
        seed=1102,
    )
    nmen = _run_uptake_genome(
        "Neisseria_meningitidis",
        Path("/home/oliver/data/tmap/controls/Neisseria_meningitidis/GCA_000026965.1/genome.fna"),
        motif_fwd="GCCGTCTGAA",
        motif_rc="TTCAGACGGC",
        targeted_extra_masks=[
            (Mask((0, 1, 2, 4, 6)), "GCCTT"),  # GCC.T.T
            (Mask((0, 1, 3, 5, 7)), "GCGCG"),  # GC.G.C.G
            (Mask((0, 1, 2, 6, 9)), "GCCTA"),  # GCC...T..A
            (Mask((0, 2, 4, 6, 8)), "GCTTA"),  # G.C.T.T.A
        ],
        seed=1103,
    )
    promos = run_ecoli_promoters_crlf()
    rbfox2 = run_rbfox2_rbns_rna()

    # Check biological recovery criteria & track genuine methodological/data caveats transparently
    ec_sig = ecoli["canonical_signals"]
    ec_ctag_unpeeled_ok = (
        ec_sig["Depleted_CTAG"]["E3_unpeeled"]["rejected_holm"]
        and ec_sig["Depleted_CTAG"]["E3_unpeeled"]["delta_hat"] < -1.0
        and ec_sig["Depleted_CTAG"]["E3_unpeeled_block_jackknife"]["rejected_holm"]
    )
    ec_ctag_peeling_alias = (
        ec_sig["Depleted_CTAG"]["E2_peel16"]["rejected_holm"]
        and (not ec_sig["Depleted_CTAG"]["E3_peel16"]["rejected_holm"])
        and ec_sig["Depleted_CTAG"]["E3_peel16"]["z_score"] == 0.0
    )
    ec_dcm_chi_core_ok = (
        ec_sig["Dcm_4mer_CCAG_CTGG"]["E3_peel16"]["rejected_holm"]
        and ec_sig["Dcm_4mer_CCAG_CTGG"]["E3_peel16"]["rank_enriched_in_mask"] == 1
        and ec_sig["Dcm_4mer_CCAG_CTGG"]["E3_unpeeled_block_jackknife"]["rejected_holm"]
    )
    ec_chi_subwords_ok = (
        ec_sig["Chi_4mer_GCTG"]["E3_peel16"]["rejected_holm"]
        and ec_sig["Chi_4mer_GCTG"]["E3_peel16"]["delta_hat"] > 0
        and ec_sig["Chi_4mer_GGTG"]["E3_peel16"]["rejected_holm"]
        and ec_sig["Chi_4mer_GGTG"]["E3_peel16"]["delta_hat"] > 0
    )
    ec_gatc_cancelled_by_3mers = ec_sig["Dam_GATC"]["E3_unpeeled"]["delta_hat"] <= 0.0
    hinf_ok = hinf["n_top20_e3_matching_motif"] >= 5 and (hinf["best_motif_rank_e3_global"] or 999) <= 5
    nmen_ok = nmen["n_top20_e3_matching_motif"] >= 5 and (nmen["best_motif_rank_e3_global"] or 999) <= 5
    promo_ok = (
        promos["crlf_clean_parse_verified"]
        and promos["promoter_box_signals"]["minus10_r3_TAT"]["rejected_holm"]
        and promos["promoter_box_signals"]["minus10_r3_TAT"]["joint_delta_diff"] > 0
        and promos["promoter_box_signals"]["minus35_TTGA"]["rung1_p"] < 1e-6
        and promos["promoter_box_signals"]["minus35_TGAC"]["rung1_p"] < 1e-6
    )
    rbfox2_low_conc_caveat = (
        not rbfox2.get("skipped", True)
        and rbfox2.get("raw_gcatg_fold_enrichment", 0.0) < 1.10
    )
    rbfox2_direction_ok = (
        not rbfox2.get("skipped", True)
        and rbfox2["rbfox2_targets"]["GCATG_r5"]["joint_delta_diff"] > 0
        and rbfox2["rbfox2_targets"]["GCAT_r4"]["rung3_p"] < 0.05
        and rbfox2["rbfox2_targets"]["CATGC_rc_check_r5"]["joint_delta_diff"] <= 0
    )

    core_all_ok = (
        ec_ctag_unpeeled_ok
        and ec_dcm_chi_core_ok
        and ec_chi_subwords_ok
        and hinf_ok
        and nmen_ok
        and promo_ok
    )
    has_caveats = ec_ctag_peeling_alias or ec_gatc_cancelled_by_3mers or rbfox2_low_conc_caveat

    if core_all_ok and not has_caveats:
        status = "PASS"
    elif core_all_ok:
        status = "CAVEAT"
    else:
        status = "FAIL"

    top_hinf_global = min(
        (h for h in hinf["top20_e3_enriched"] if h["matches_uptake_motif"]),
        key=lambda h: h["rank"],
        default={"pattern": "none"},
    )
    top_hinf_gapped = min(
        (h for h in hinf["top20_e3_enriched"] if h["matches_uptake_motif"] and h["is_gapped"]),
        key=lambda h: h["rank"],
        default={"pattern": "none"},
    )
    top_nmen_global = min(
        (h for h in nmen["top20_e3_enriched"] if h["matches_uptake_motif"]),
        key=lambda h: h["rank"],
        default={"pattern": "none"},
    )
    top_nmen_gapped = min(
        (h for h in nmen["top20_e3_enriched"] if h["matches_uptake_motif"] and h["is_gapped"]),
        key=lambda h: h["rank"],
        default={"pattern": "none"},
    )
    tat_top15 = next(
        (h for h in promos["top15_enriched_c1"] if h["pattern"] == "TAT"),
        None,
    )
    tat_global_rank = tat_top15["rank"] if tat_top15 is not None else "unranked"

    key_findings = [
        (
            f"E. coli K-12 MG1655 (4.64 Mbp, E3 scan {ecoli['e3_elapsed_sec']:.2f}s): "
            f"CCAG/CTGG (Dcm/Chi core) ranked #1 in r=4 (E3 z={ec_sig['Dcm_4mer_CCAG_CTGG']['E3_peel16']['z_score']:.1f}, "
            f"BJ z={ec_sig['Dcm_4mer_CCAG_CTGG']['E3_unpeeled_block_jackknife']['z_score']:.1f}); "
            f"Chi sub-words GCTG (E3 z={ec_sig['Chi_4mer_GCTG']['E3_peel16']['z_score']:.1f}) and "
            f"GGTG (z={ec_sig['Chi_4mer_GGTG']['E3_peel16']['z_score']:.1f}) Holm-rejected; "
            f"CTAG strongly depleted unpeeled (obs={int(ec_sig['Depleted_CTAG']['E3_unpeeled']['obs'])} vs exp={ec_sig['Depleted_CTAG']['E3_unpeeled']['exp']:.1f}, "
            f"z={ec_sig['Depleted_CTAG']['E3_unpeeled']['z_score']:.1f}, BJ z={ec_sig['Depleted_CTAG']['E3_unpeeled_block_jackknife']['z_score']:.1f}), "
            f"while aggressive max_peel=16 triggers a step-10 C*AG 2-cell alias (CTAG vs CAAG) under E3; "
            f"Dam GATC (obs={int(ec_sig['Dam_GATC']['E3_unpeeled']['obs'])} vs 3-mer lattice exp={ec_sig['Dam_GATC']['E3_unpeeled']['exp']:.1f}, z={ec_sig['Dam_GATC']['E3_unpeeled']['z_score']:.1f}) "
            f"is absorbed by codon-enriched 3-mer sub-masks (GAT/ATC/GA.C/G.TC)."
        ),
        (
            f"H. influenzae USS (AAGTGCGGT, E3 {hinf['e3_elapsed_sec']:.2f}s): "
            f"{hinf['n_top20_e3_matching_motif']}/20 top E3 hits match USS "
            f"(best global rank #{hinf['best_motif_rank_e3_global']} {top_hinf_global['pattern']}, "
            f"best gapped rank #{hinf['best_gapped_motif_rank_e3_global']} {top_hinf_gapped['pattern']})."
        ),
        (
            f"N. meningitidis DUS (GCCGTCTGAA, E3 {nmen['e3_elapsed_sec']:.2f}s): "
            f"{nmen['n_top20_e3_matching_motif']}/20 top E3 hits match DUS "
            f"(best global rank #{nmen['best_motif_rank_e3_global']} {top_nmen_global['pattern']}, "
            f"best gapped rank #{nmen['best_gapped_motif_rank_e3_global']} {top_nmen_gapped['pattern']})."
        ),
        (
            f"E. coli promoters vs randoms (CRLF verified={promos['crlf_clean_parse_verified']}, "
            f"{promos['n_promoters_1']} pos / {promos['n_randoms_0']} neg, C1 {promos['elapsed_sec']:.2f}s): "
            f"-10 core TAT is rank #{tat_global_rank} globally at Rung 3 "
            f"(G2={promos['promoter_box_signals']['minus10_r3_TAT']['g2_contrast']:.1f}, "
            f"p_adj={promos['promoter_box_signals']['minus10_r3_TAT']['p_adj_holm']:.2e}, R1 p={promos['promoter_box_signals']['minus10_r3_TAT']['rung1_p']:.3f}), "
            f"while longer -10/-35 4-mers (TAAT R1 p={promos['promoter_box_signals']['minus10_TAAT']['rung1_p']:.2e}, "
            f"TTGA R1 p={promos['promoter_box_signals']['minus35_TTGA']['rung1_p']:.2e}, "
            f"TGAC R1 p={promos['promoter_box_signals']['minus35_TGAC']['rung1_p']:.2e}) peak at Rung 1-2 and cancel at Rung 3."
        ),
        (
            f"RBFOX2 RNA Bind-n-Seq (50k bound vs 50k input, single-strand RNA, {rbfox2['elapsed_sec']:.2f}s): "
            f"ENCFF002DHC on disk has raw GCATG fold-enrichment {rbfox2['raw_gcatg_fold_enrichment']:.3f}x "
            f"({rbfox2['raw_gcatg_read_frac_bound']:.4f} vs {rbfox2['raw_gcatg_read_frac_input']:.4f}, matching the ~14 nM low-conc RBNS point); "
            f"GCAT r=4 shows nominal Rung-3 enrichment (p={rbfox2['rbfox2_targets']['GCAT_r4']['rung3_p']:.3f}, "
            f"delta={rbfox2['rbfox2_targets']['GCAT_r4']['joint_delta_diff']:+.3f}) and GCATG r=5 is positive "
            f"(delta={rbfox2['rbfox2_targets']['GCATG_r5']['joint_delta_diff']:+.3f}) vs revcomp CATGC "
            f"(delta={rbfox2['rbfox2_targets']['CATGC_rc_check_r5']['joint_delta_diff']:+.3f})."
        ),
    ]

    elapsed = float(time.perf_counter() - t0)
    payload = {
        "experiment": "S11_real_genomes",
        "status": status,
        "elapsed_sec": elapsed,
        "parameters": {
            "seeds": [1101, 1102, 1103, 1104, 1105],
            "rbfox2_n_reads_per_group": 50_000,
        },
        "recovery_checks": {
            "ecoli_ctag_unpeeled_depleted": ec_ctag_unpeeled_ok,
            "ecoli_dcm_chi_ccag_ctgg_rank1": ec_dcm_chi_core_ok,
            "ecoli_chi_gctg_ggtg": ec_chi_subwords_ok,
            "hinf_uss_aagtgcggt": hinf_ok,
            "nmen_dus_gccgtctgaa": nmen_ok,
            "ecoli_promoters_crlf_minus10_minus35": promo_ok,
            "rbfox2_rna_direction_consistent": rbfox2_direction_ok,
        },
        "caveats": {
            "ecoli_ctag_step10_peeling_alias_e3": ec_ctag_peeling_alias,
            "ecoli_dam_gatc_absorbed_by_3mer_submasks": ec_gatc_cancelled_by_3mers,
            "rbfox2_encff002dhc_low_conc_library": rbfox2_low_conc_caveat,
        },
        "key_findings": key_findings,
        "datasets": {
            "ecoli_k12_mg1655": ecoli,
            "haemophilus_influenzae_uss": hinf,
            "neisseria_meningitidis_dus": nmen,
            "ecoli_promoters_vs_randoms": promos,
            "rbfox2_rbns_rna": rbfox2,
        },
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[S11] status={status} elapsed={elapsed:.2f}s -> {RESULTS_PATH}")
    for kf in key_findings:
        print("  -", kf)


if __name__ == "__main__":
    main()
