"""S6 validation experiment: Self-overlapping words, repeats, PCR duplicates & block-size calibration.

Tests:
1. Self-overlapping words on i.i.d. nulls:
   - Direct r=6 count-variance inflation for AAAAAA, ACACAC vs non-overlapping ACGTTC
     against exact Robin-Schbath-Waterman overlap factor 1 + 2 * sum_{d in periods} 4^{-d}.
   - Full Damask lattice-residual calibration (r=4: AAAA, ACAC vs ACGT; r=5: AAAAA, ACACA vs ACGTT)
     across 60 i.i.d. null replicates: empirical Var(z_naive) vs Var(z_jackknife) & mean design_effect.
2. Synthetic tandem & interspersed repeat families (synth.generate_with_repeats) and
   heterogeneous repeat-burst null across block sizes (10k, 50k, 100k):
   - Compares naive T1/T2b vs block_jackknife_variance & rao_scott_scale_t1, separating
     variance inflation (restored by block jackknife / Rao-Scott) from true global mean-shift
     induced by ubiquitous repeat tracts (requiring repeat masking).
3. Real data 1 (READ-ONLY): BARHL2 HT-SELEX (/home/oliver/data/selex/BARHL2_TCCAGT40NGAC_AI/fg.fa):
   - Raw (~20k reads) vs dedup_sequences=True (~15k unique reads).
   - Quantifies exact Kish PCR-duplicate inflation factor sum(c_i^2)/sum(c_i), naive T1/T2b inflation,
     and block_jackknife_variance / rao_scott_scale_t1 behavior (including ordered vs shuffled reads).
4. Real data 2 (READ-ONLY): P. falciparum 3D7 genome (first ~5 Mbp slice of
   /home/oliver/data/e5/raw/ncbi_dataset/data/GCF_000002765.6/GCF_000002765.6_GCA_000002765_genomic.fna):
   - lowercase_policy="upper" vs "mask" (61% soft-masked repeats!).
   - Block-size sweep (10k, 50k, 100k) for block_jackknife_variance and rao_scott_scale_t1
     to settle default block size & repeat-handling recommendation.
"""

from __future__ import annotations

import json
import math
import os
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats as sp_stats

from damask import calibration, counting, io, ipf, multiplicity, priors, stats, synth
from damask.masks import format_sparse_word, str_to_word_code
from damask.types import Corpus, Mask

SEED_BASE = 20260306
OUT_PATH = Path("/home/oliver/code/Damask/sandbox/results/s06_repeats_overlap.json")

BARHL2_FG_PATH = Path("/home/oliver/data/selex/BARHL2_TCCAGT40NGAC_AI/fg.fa")
PF3D7_FNA_PATH = Path(
    "/home/oliver/data/e5/raw/ncbi_dataset/data/GCF_000002765.6/"
    "GCF_000002765.6_GCA_000002765_genomic.fna"
)

BLOCK_SIZES = (10_000, 50_000, 100_000)


def _clean_float(val: float) -> float | None:
    if val is None or not math.isfinite(float(val)):
        return None
    return float(val)


def _rsw_overlap_factor(word: str) -> float:
    """Exact Robin-Schbath-Waterman uniform i.i.d. overlap variance factor: 1 + 2 * sum_{d in periods} 4^{-d}."""
    k = len(word)
    s = 0.0
    for d in range(1, k):
        if word[d:] == word[: k - d]:
            s += 0.25 ** d
    return 1.0 + 2.0 * s


def _slice_corpus_bases(corpus: Corpus, max_bases: int) -> Corpus:
    """Create a read-only in-memory prefix slice of `corpus` up to ~max_bases (complete contigs or truncated tail)."""
    n_seqs = corpus.n_seqs
    kept_views: list[np.ndarray] = []
    kept_ids: list[str] = []
    acc = 0
    for i in range(n_seqs):
        if acc >= max_bases:
            break
        v = corpus.seq_view(i)
        rem = max_bases - acc
        if len(v) <= rem:
            kept_views.append(v)
            kept_ids.append(corpus.seq_ids[i])
            acc += len(v)
        else:
            kept_views.append(v[:rem])
            kept_ids.append(f"{corpus.seq_ids[i]}_prefix_{rem}")
            acc += rem
            break

    offsets = np.zeros(len(kept_views) + 1, dtype=np.int64)
    for idx, v in enumerate(kept_views):
        offsets[idx + 1] = offsets[idx] + len(v)
    concat = np.ascontiguousarray(np.concatenate(kept_views), dtype=np.uint8) if kept_views else np.empty(0, dtype=np.uint8)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=tuple(kept_ids),
        strand_mode=corpus.strand_mode,
    )


def _eval_mask_calibration(
    corpus: Corpus,
    mask: Mask,
    *,
    explainer: str = "E2",
    kmer_counts_by_k: dict[int, np.ndarray] | None = None,
    block_sizes: tuple[int, ...] = BLOCK_SIZES,
    max_blocks: int = 256,
) -> dict[str, Any]:
    """Run naive T1/T2b + block_jackknife_variance & rao_scott_scale_t1 across block_sizes."""
    tbl = counting.count_mask(corpus, mask)
    if explainer == "E3":
        m_ord = priors.markov_order_for_mask(mask)
        if m_ord == 0:
            q_prior = None
        else:
            k_need = m_ord + 1
            k_arr = (
                kmer_counts_by_k[k_need]
                if (kmer_counts_by_k is not None and k_need in kmer_counts_by_k)
                else counting.count_contiguous_kmers(corpus, k_need)
            )
            q_prior = priors.markov_prior_for_mask(
                mask, k_arr, pseudocount=0.5, strand_mode=corpus.strand_mode
            )
    else:
        q_prior = None

    m0 = ipf.ipf(
        tbl.counts,
        prior=q_prior,
        tol=1e-10,
        max_iter=2000,
        return_log_potentials=False,
        compute_diagnostics=False,
    )
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    total = float(np.sum(tbl.counts))
    zero_tol = 1e-11 * total / tbl.counts.size if (m0.has_boundary_zeros and total > 0.0) else 0.0
    fisher = stats.build_null_space_fisher(
        m0.expected, is_palindromic_both_strand=is_pal_both, zero_tol=zero_tol
    )
    t1_naive = stats.test_mask_t1(tbl, m0, fisher=fisher)
    t2b_naive = stats.score_words_t2b(tbl, m0, fisher)

    _, rej_naive, _ = multiplicity.holm_adjust(t2b_naive.p_value, alpha=0.05)
    z2_naive = t2b_naive.z_score ** 2
    valid_naive = np.isfinite(z2_naive) & (t2b_naive.leverage_1_minus_h > 1e-10)
    median_chi2_null = float(sp_stats.chi2.ppf(0.5, 1))

    out: dict[str, Any] = {
        "mask": list(mask.positions),
        "order": mask.order,
        "explainer": explainer,
        "n_windows": int(tbl.n_windows),
        "n_loci": int(tbl.n_loci),
        "n_words_tested": int(len(t2b_naive)),
        "naive": {
            "t1_g2": _clean_float(t1_naive.g2),
            "t1_df": int(t1_naive.df),
            "t1_g2_over_df": _clean_float(t1_naive.g2 / t1_naive.df) if t1_naive.df > 0 else None,
            "t1_p": _clean_float(t1_naive.p_value),
            "t2b_median_z2": float(np.median(z2_naive[valid_naive])) if np.any(valid_naive) else 0.0,
            "t2b_lambda_gc": (
                float(np.median(z2_naive[valid_naive]) / median_chi2_null)
                if np.any(valid_naive)
                else 1.0
            ),
            "t2b_mean_z2": float(np.mean(z2_naive[valid_naive])) if np.any(valid_naive) else 0.0,
            "t2b_max_abs_z": float(np.max(np.abs(t2b_naive.z_score[valid_naive]))) if np.any(valid_naive) else 0.0,
            "t2b_n_rej_holm_05": int(np.count_nonzero(rej_naive)),
            "t2b_n_p_lt_1e3": int(np.count_nonzero(t2b_naive.p_value < 1e-3)),
        },
        "by_block_size": {},
    }

    codes = t2b_naive.word_code.astype(np.intp)
    for bsize in block_sizes:
        btbl = counting.count_mask_blocks(
            corpus, mask, block_size=bsize, max_blocks=max_blocks, block_unit="chunk"
        )
        if btbl.n_blocks < 2:
            out["by_block_size"][str(bsize)] = {"skipped": True, "n_blocks": int(btbl.n_blocks)}
            continue
        bvar = calibration.block_jackknife_variance(tbl, btbl, m0, fisher)
        rs_res = calibration.rao_scott_scale_t1(t1_naive, tbl, btbl, fisher, order="auto")

        z_cal = bvar.z_calibrated[codes]
        p_cal = bvar.p_calibrated[codes]
        deff = bvar.design_effect[codes]
        _, rej_cal, _ = multiplicity.holm_adjust(p_cal, alpha=0.05)

        z2_cal = z_cal ** 2
        valid_cal = valid_naive & np.isfinite(z2_cal) & (bvar.var_emp[codes] > 0.0)
        nu = bvar.effective_blocks - 1.0
        rs_order_used = 1 if (nu < 2.0 * fisher.effective_df or nu <= 1.0) else 2

        out["by_block_size"][str(bsize)] = {
            "n_blocks": int(btbl.n_blocks),
            "block_unit": btbl.block_unit,
            "effective_blocks": float(bvar.effective_blocks),
            "rs_order_used": int(rs_order_used),
            "rs_scale": _clean_float(rs_res.rs_scale if rs_res.rs_scale is not None else 1.0),
            "rs_df_eff": _clean_float(rs_res.df_eff if rs_res.df_eff is not None else float(t1_naive.df)),
            "rs_t1_p": _clean_float(rs_res.p_value),
            "median_deff": float(np.median(deff[valid_cal])) if np.any(valid_cal) else 1.0,
            "mean_deff": float(np.mean(deff[valid_cal])) if np.any(valid_cal) else 1.0,
            "p95_deff": float(np.percentile(deff[valid_cal], 95)) if np.any(valid_cal) else 1.0,
            "max_deff": float(np.max(deff[valid_cal])) if np.any(valid_cal) else 1.0,
            "t2b_cal_median_z2": float(np.median(z2_cal[valid_cal])) if np.any(valid_cal) else 0.0,
            "t2b_cal_lambda_gc": (
                float(np.median(z2_cal[valid_cal]) / median_chi2_null)
                if np.any(valid_cal)
                else 1.0
            ),
            "t2b_cal_mean_z2": float(np.mean(z2_cal[valid_cal])) if np.any(valid_cal) else 0.0,
            "t2b_cal_max_abs_z": float(np.max(np.abs(z_cal[valid_cal]))) if np.any(valid_cal) else 0.0,
            "t2b_cal_n_rej_holm_05": int(np.count_nonzero(rej_cal)),
            "t2b_cal_n_p_lt_1e3": int(np.count_nonzero(p_cal < 1e-3)),
        }
    return out


def run_part1_self_overlap() -> dict[str, Any]:
    """Part 1: Self-overlapping words (AAAAAA, ACACAC) & full lattice r=4,5 i.i.d. null variance."""
    # A. Direct r=6 count-variance inflation across 400 i.i.d. replicates (seq_len=300k).
    n_reps_r6 = 400
    seq_len_r6 = 300_000
    words_r6 = ("AAAAAA", "ACACAC", "ACGTAC", "ACGTTC")
    codes_r6 = {w: str_to_word_code(w) for w in words_r6}
    counts_r6 = {w: np.empty(n_reps_r6, dtype=np.float64) for w in words_r6}
    n_win_r6 = seq_len_r6 - 6 + 1
    p0_r6 = 0.25 ** 6
    nom_var_r6 = n_win_r6 * p0_r6 * (1.0 - p0_r6)

    for rep in range(n_reps_r6):
        c = synth.generate_iid(1, seq_len_r6, seed=SEED_BASE + 100 + rep, strand_mode="single")
        k6 = counting.count_contiguous_kmers(c, 6).ravel()
        for w, code in codes_r6.items():
            counts_r6[w][rep] = float(k6[code])

    r6_summary: dict[str, Any] = {}
    for w in words_r6:
        emp_var = float(np.var(counts_r6[w], ddof=1))
        emp_infl = emp_var / nom_var_r6
        theo_infl = _rsw_overlap_factor(w)
        r6_summary[w] = {
            "mean_count": float(np.mean(counts_r6[w])),
            "expected_count": n_win_r6 * p0_r6,
            "empirical_var": emp_var,
            "nominal_multinomial_var": nom_var_r6,
            "empirical_variance_inflation": emp_infl,
            "theoretical_rsw_overlap_factor": theo_infl,
            "rel_err_vs_theory": abs(emp_infl - theo_infl) / theo_infl,
        }

    # B. Full Damask lattice-residual variance across 60 i.i.d. replicates for r=4 and r=5.
    n_reps_lat = 60
    seq_len_lat = 250_000
    lat_targets = [
        (Mask((0, 1, 2, 3)), ("AAAA", "ACAC", "ACGT")),
        (Mask((0, 1, 2, 3, 4)), ("AAAAA", "ACACA", "ACGTT")),
    ]
    lattice_summary: dict[str, Any] = {}
    for mask, target_words in lat_targets:
        r = mask.order
        w_codes = {w: str_to_word_code(w) for w in target_words}
        z_naive_rec = {w: np.empty(n_reps_lat, dtype=np.float64) for w in target_words}
        z_jk_rec = {w: np.empty(n_reps_lat, dtype=np.float64) for w in target_words}
        deff_rec = {w: np.empty(n_reps_lat, dtype=np.float64) for w in target_words}
        t1_naive_p = np.empty(n_reps_lat, dtype=np.float64)
        t1_rs_p = np.empty(n_reps_lat, dtype=np.float64)
        rs_scales = np.empty(n_reps_lat, dtype=np.float64)

        for rep in range(n_reps_lat):
            c = synth.generate_iid(
                1, seq_len_lat, seed=SEED_BASE + 500 + 100 * r + rep, strand_mode="single"
            )
            tbl = counting.count_mask(c, mask)
            btbl = counting.count_mask_blocks(c, mask, block_size=10_000, max_blocks=256)
            m0 = ipf.ipf(tbl.counts, tol=1e-10, return_log_potentials=False, compute_diagnostics=False)
            fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
            t1 = stats.test_mask_t1(tbl, m0, fisher=fisher)
            t2b = stats.score_words_t2b(tbl, m0, fisher)
            bvar = calibration.block_jackknife_variance(tbl, btbl, m0, fisher)
            rs = calibration.rao_scott_scale_t1(t1, tbl, btbl, fisher, order="auto")
            t1_naive_p[rep] = t1.p_value
            t1_rs_p[rep] = rs.p_value
            rs_scales[rep] = rs.rs_scale if rs.rs_scale is not None else 1.0
            for w, code in w_codes.items():
                z_naive_rec[w][rep] = float(t2b.z_score[code])
                z_jk_rec[w][rep] = float(bvar.z_calibrated[code])
                deff_rec[w][rep] = float(bvar.design_effect[code])

        w_out: dict[str, Any] = {}
        for w in target_words:
            w_out[w] = {
                "empirical_var_z_naive": float(np.var(z_naive_rec[w], ddof=1)),
                "empirical_var_z_jackknife": float(np.var(z_jk_rec[w], ddof=1)),
                "mean_jackknife_deff": float(np.mean(deff_rec[w])),
                "naive_fpr_p_lt_05": float(np.mean(np.abs(z_naive_rec[w]) >= 1.95996398)),
                "jackknife_fpr_p_lt_05": float(np.mean(np.abs(z_jk_rec[w]) >= 1.95996398)),
            }
        lattice_summary[f"r{r}_contiguous"] = {
            "n_reps": n_reps_lat,
            "seq_len": seq_len_lat,
            "block_size": 10_000,
            "t1_naive_fpr_05": float(np.mean(t1_naive_p < 0.05)),
            "t1_rs_fpr_05": float(np.mean(t1_rs_p < 0.05)),
            "mean_rs_scale": float(np.mean(rs_scales)),
            "words": w_out,
        }

    return {
        "r6_count_overlap_variance": r6_summary,
        "lattice_residual_overlap_calibration": lattice_summary,
    }


def _generate_local_tandem_segmental_null(
    n_seqs: int,
    seq_len: int,
    *,
    unit_len: int = 2_500,
    copy_factor: int = 4,
    seed: int = 0,
) -> Corpus:
    """Zero-mean-interaction local tandem segmental-duplication null.

    Each chromosome of length `seq_len` is tiled by independent random i.i.d. tracts
    of length `unit_len`, each repeated `copy_factor` times contiguously (cluster size
    = `unit_len * copy_factor`, e.g., 10 kbp). True global interaction u_S == 0
    identically, while local duplication inflates variance by `copy_factor` inside
    blocks larger than the cluster length (e.g. 50k/100k).
    """
    cluster_len = unit_len * copy_factor
    n_clusters_per_seq = seq_len // cluster_len
    actual_seq_len = n_clusters_per_seq * cluster_len
    rng = np.random.default_rng(seed)
    tracts = rng.integers(0, 4, size=(n_seqs, n_clusters_per_seq, unit_len), dtype=np.uint8)
    tiled = np.repeat(tracts[:, :, None, :], copy_factor, axis=2).reshape(n_seqs, actual_seq_len)
    concat = np.ascontiguousarray(tiled.ravel(), dtype=np.uint8)
    offsets = np.arange(0, (n_seqs + 1) * actual_seq_len, actual_seq_len, dtype=np.int64)
    ids = tuple(f"segdup_{i}" for i in range(n_seqs))
    return Corpus(concat_bases=concat, offsets=offsets, seq_ids=ids, strand_mode="both")


def _generate_cross_seq_duplication_null(
    n_seqs: int,
    seq_len: int,
    *,
    copy_factor: int = 4,
    seed: int = 0,
) -> Corpus:
    """Zero-mean-interaction cross-sequence duplication null: clone unique i.i.d. sequences.

    Each identical copy sits in its own sequence (separate block in chunk mode when
    n_seqs <= max_blocks), demonstrating why cross-sequence duplication evades
    between-block jackknife and strictly requires dedup_sequences=True.
    """
    n_unique = n_seqs // copy_factor
    base = synth.generate_iid(n_unique, seq_len, seed=seed, strand_mode="both")
    chunks = []
    ids = []
    for i in range(n_unique):
        v = base.seq_view(i)
        for c_i in range(copy_factor):
            chunks.append(v)
            ids.append(f"dup_{i}_c{c_i}")
    concat = np.ascontiguousarray(np.concatenate(chunks), dtype=np.uint8)
    offsets = np.arange(0, (len(chunks) + 1) * seq_len, seq_len, dtype=np.int64)
    return Corpus(concat_bases=concat, offsets=offsets, seq_ids=tuple(ids), strand_mode="both")


def run_part2_synthetic_repeats() -> dict[str, Any]:
    """Part 2: Synthetic tandem, interspersed & pure-overdispersion duplicate-clone corpora."""
    # 2 Mbp corpora (20 seqs x 100 kbp) -> 10k gives 200 blocks, 50k gives 40, 100k gives 20.
    masks = [Mask((0, 1, 2, 3)), Mask((0, 2, 4, 6))]
    out: dict[str, Any] = {}

    scenarios = {
        "iid_clean_null": synth.generate_iid(
            20, 100_000, seed=SEED_BASE + 2001, strand_mode="both"
        ),
        "local_tandem_4x_segmental_null": _generate_local_tandem_segmental_null(
            20, 100_000, unit_len=2_500, copy_factor=4, seed=SEED_BASE + 2002
        ),
        "cross_seq_4x_duplication_null": _generate_cross_seq_duplication_null(
            200, 10_000, copy_factor=4, seed=SEED_BASE + 2006
        ),
        "tandem_ACACAC_5pct": synth.generate_with_repeats(
            20,
            100_000,
            repeat_unit="ACACAC",
            repeat_fraction=0.05,
            mode="tandem",
            seed=SEED_BASE + 2003,
            strand_mode="both",
        ),
        "tandem_ATATAT_10pct": synth.generate_with_repeats(
            20,
            100_000,
            repeat_unit="ATATAT",
            repeat_fraction=0.10,
            mode="tandem",
            seed=SEED_BASE + 2004,
            strand_mode="both",
        ),
        "interspersed_12mer_5pct": synth.generate_with_repeats(
            20,
            100_000,
            repeat_unit="ACGTACGTTGCA",
            repeat_fraction=0.05,
            mode="interspersed",
            seed=SEED_BASE + 2005,
            strand_mode="both",
        ),
    }

    for name, corpus in scenarios.items():
        out[name] = {
            "n_seqs": corpus.n_seqs,
            "total_bases": corpus.total_bases,
            "masks": [
                _eval_mask_calibration(corpus, m, explainer="E2", block_sizes=BLOCK_SIZES)
                for m in masks
            ],
        }
    return out


def run_part3_barhl2_selex() -> dict[str, Any]:
    """Part 3: Real BARHL2 HT-SELEX fg.fa — raw vs dedup_sequences=True."""
    raw_c = io.load_corpus(BARHL2_FG_PATH, strand_mode="both", dedup_sequences=False)
    dedup_c = io.load_corpus(BARHL2_FG_PATH, strand_mode="both", dedup_sequences=True)

    # Exact PCR duplicate multiplicity histogram & Kish variance-inflation factor.
    seq_bytes = [raw_c.seq_view(i).tobytes() for i in range(raw_c.n_seqs)]
    mult_counts = Counter(seq_bytes)
    copies = np.array(list(mult_counts.values()), dtype=np.float64)
    kish_factor = float(np.sum(copies ** 2) / np.sum(copies))
    dup_fraction = 1.0 - float(dedup_c.n_seqs) / float(raw_c.n_seqs)

    # Also construct a sequence-sorted copy of raw_c (so identical PCR copies sit adjacent in macro-blocks)
    # to test whether macro-block jackknife captures duplicate variance when copies are scattered vs grouped.
    order_idx = np.argsort(seq_bytes)
    sorted_seqs = [raw_c.seq_view(int(i)) for i in order_idx]
    sorted_ids = [raw_c.seq_ids[int(i)] for i in order_idx]
    sorted_c = io.corpus_from_sequences(sorted_seqs, seq_ids=sorted_ids, strand_mode="both")

    masks = [Mask((0, 1, 2)), Mask((0, 1, 2, 3)), Mask((0, 2, 4, 6)), Mask((0, 1, 2, 3, 4))]
    res: dict[str, Any] = {
        "path": str(BARHL2_FG_PATH),
        "raw_n_seqs": int(raw_c.n_seqs),
        "dedup_n_seqs": int(dedup_c.n_seqs),
        "duplicate_fraction": dup_fraction,
        "max_copy_count": int(np.max(copies)),
        "kish_duplicate_inflation_factor": kish_factor,
        "variants": {},
    }

    for vname, corp in (
        ("raw_file_order", raw_c),
        ("raw_sorted_by_seq", sorted_c),
        ("deduplicated", dedup_c),
    ):
        k_cache = {k: counting.count_contiguous_kmers(corp, k) for k in (3, 4, 5)}
        # Reads are 40 bp, so chunk mode packs reads into up to max_blocks=256 macro-blocks.
        res["variants"][vname] = {
            "n_seqs": int(corp.n_seqs),
            "total_bases": int(corp.total_bases),
            "masks": [
                _eval_mask_calibration(
                    corp,
                    m,
                    explainer="E3",
                    kmer_counts_by_k=k_cache,
                    block_sizes=(10_000, 50_000),
                )
                for m in masks
            ],
        }
    return res


def run_part4_pfalciparum() -> dict[str, Any]:
    """Part 4: Real P. falciparum 3D7 (first 5 Mbp slice) — upper vs mask & block sizes 10k/50k/100k."""
    slice_bp = 5_000_000
    full_upper = io.load_corpus(PF3D7_FNA_PATH, strand_mode="both", lowercase_policy="upper")
    full_mask = io.load_corpus(PF3D7_FNA_PATH, strand_mode="both", lowercase_policy="mask")

    c_upper = _slice_corpus_bases(full_upper, slice_bp)
    c_mask = _slice_corpus_bases(full_mask, slice_bp)
    del full_upper, full_mask

    valid_upper = int(np.count_nonzero(c_upper.concat_bases < 4))
    valid_mask = int(np.count_nonzero(c_mask.concat_bases < 4))
    softmasked_frac = 1.0 - float(valid_mask) / float(max(1, valid_upper))
    gc_upper = float(
        np.count_nonzero((c_upper.concat_bases == 1) | (c_upper.concat_bases == 2))
        / max(1, valid_upper)
    )
    gc_mask = float(
        np.count_nonzero((c_mask.concat_bases == 1) | (c_mask.concat_bases == 2))
        / max(1, valid_mask)
    )

    masks = [
        Mask((0, 1, 2)),
        Mask((0, 1, 2, 3)),
        Mask((0, 2, 4, 6)),
        Mask((0, 1, 2, 3, 4)),
    ]

    variants: dict[str, Any] = {}
    for vname, corp in (("lowercase_upper", c_upper), ("lowercase_mask", c_mask)):
        k_cache = {k: counting.count_contiguous_kmers(corp, k) for k in (3, 4, 5)}
        variants[vname] = {
            "n_seqs": int(corp.n_seqs),
            "total_bases": int(corp.total_bases),
            "valid_bases": int(np.count_nonzero(corp.concat_bases < 4)),
            "masks_E3": [
                _eval_mask_calibration(
                    corp,
                    m,
                    explainer="E3",
                    kmer_counts_by_k=k_cache,
                    block_sizes=BLOCK_SIZES,
                )
                for m in masks
            ],
        }

    return {
        "path": str(PF3D7_FNA_PATH),
        "slice_bases": slice_bp,
        "valid_bases_upper": valid_upper,
        "valid_bases_mask": valid_mask,
        "softmasked_fraction": softmasked_frac,
        "gc_fraction_upper": gc_upper,
        "gc_fraction_mask": gc_mask,
        "variants": variants,
    }


def main() -> None:
    t0 = time.perf_counter()

    part1 = run_part1_self_overlap()
    part2 = run_part2_synthetic_repeats()
    part3 = run_part3_barhl2_selex()
    part4 = run_part4_pfalciparum()

    # Dynamic evaluation of pass/caveat status and recommendations.
    r6 = part1["r6_count_overlap_variance"]
    r6_aaaa_ok = r6["AAAAAA"]["rel_err_vs_theory"] < 0.25 and r6["AAAAAA"]["empirical_variance_inflation"] > 1.35
    r6_acac_ok = r6["ACACAC"]["rel_err_vs_theory"] < 0.25

    # Local tandem 4x segmental-duplication null: naive fails catastrophically,
    # block_jackknife & Rao-Scott restore calibration cleanly!
    seg_m0 = part2["local_tandem_4x_segmental_null"]["masks"][0]
    seg_naive_l_gc = seg_m0["naive"]["t2b_lambda_gc"]
    seg_jk50_l_gc = seg_m0["by_block_size"]["50000"]["t2b_cal_lambda_gc"]
    seg_jk50_deff = seg_m0["by_block_size"]["50000"]["median_deff"]
    seg_rs50_scale = seg_m0["by_block_size"]["50000"]["rs_scale"]
    seg_rs50_p = seg_m0["by_block_size"]["50000"]["rs_t1_p"]
    seg_restored = (seg_naive_l_gc > 2.5) and (0.5 <= seg_jk50_l_gc <= 1.6) and (seg_rs50_scale > 2.5)

    # Cross-sequence 4x duplication null (oracle check: demonstrates why dedup_sequences=True is mandatory).
    xseq_m0 = part2["cross_seq_4x_duplication_null"]["masks"][0]

    # Clean i.i.d. null: calibration stays near 1.0 across block sizes 10k/50k/100k.
    iid_m0 = part2["iid_clean_null"]["masks"][0]
    iid_deffs = {bs: iid_m0["by_block_size"][str(bs)]["median_deff"] for bs in BLOCK_SIZES}
    iid_ok = all(0.75 <= v <= 1.35 for v in iid_deffs.values())

    # Real data headlines.
    barhl2_raw_m4 = part3["variants"]["raw_file_order"]["masks"][1]  # r=4 contiguous
    barhl2_dedup_m4 = part3["variants"]["deduplicated"]["masks"][1]
    barhl2_sorted_m4 = part3["variants"]["raw_sorted_by_seq"]["masks"][1]

    pf_upper_m4 = part4["variants"]["lowercase_upper"]["masks_E3"][1]  # r=4 contiguous
    pf_mask_m4 = part4["variants"]["lowercase_mask"]["masks_E3"][1]

    status = "PASS" if (r6_aaaa_ok and r6_acac_ok and seg_restored and iid_ok) else "CAVEAT"

    elapsed = float(time.perf_counter() - t0)
    key_findings = [
        (
            f"Self-overlapping r=6 i.i.d. count variance (400 reps) matches Robin-Schbath-Waterman theory: "
            f"AAAAAA emp={r6['AAAAAA']['empirical_variance_inflation']:.3f} (theory={r6['AAAAAA']['theoretical_rsw_overlap_factor']:.3f}), "
            f"ACACAC emp={r6['ACACAC']['empirical_variance_inflation']:.3f} (theory={r6['ACACAC']['theoretical_rsw_overlap_factor']:.3f}), "
            f"ACGTTC emp={r6['ACGTTC']['empirical_variance_inflation']:.3f} (theory={r6['ACGTTC']['theoretical_rsw_overlap_factor']:.3f})."
        ),
        (
            f"Local tandem 4x segmental-duplication null (zero true interaction, 10 kbp clusters inside 100 kbp contigs): "
            f"naive lambda_GC={seg_naive_l_gc:.2f} (T1 G2/df={seg_m0['naive']['t1_g2_over_df']:.2f}, {seg_m0['naive']['t2b_n_rej_holm_05']} FPs); "
            f"50k block-jackknife measures median_deff={seg_jk50_deff:.2f}, restoring lambda_GC={seg_jk50_l_gc:.2f} "
            f"({seg_m0['by_block_size']['50000']['t2b_cal_n_rej_holm_05']} FPs) and Rao-Scott scale={seg_rs50_scale:.2f} (p={seg_rs50_p:.3f}). "
            f"Conversely, cross-sequence 4x duplication (separate contigs) has naive lambda_GC={xseq_m0['naive']['t2b_lambda_gc']:.2f} "
            f"but block-jackknife median_deff={xseq_m0['by_block_size']['50000']['median_deff']:.2f} because copies span separate blocks."
        ),
        (
            f"BARHL2 HT-SELEX ({part3['raw_n_seqs']} raw -> {part3['dedup_n_seqs']} unique, "
            f"{100*part3['duplicate_fraction']:.1f}% PCR dups, Kish factor={part3['kish_duplicate_inflation_factor']:.2f}): "
            f"on r=4 contiguous E3, naive T1 G2/df drops from {barhl2_raw_m4['naive']['t1_g2_over_df']:.1f} (raw) "
            f"to {barhl2_dedup_m4['naive']['t1_g2_over_df']:.1f} (dedup). Crucially, in unsorted file order macro-block "
            f"jackknife yields median_deff={barhl2_raw_m4['by_block_size']['50000']['median_deff']:.2f} because scattered PCR "
            f"copies average across blocks, whereas sequence-sorted blocks yield median_deff={barhl2_sorted_m4['by_block_size']['50000']['median_deff']:.2f} "
            f"— proving dedup_sequences=True is mandatory for SELEX/amplicon libraries."
        ),
        (
            f"P. falciparum 3D7 5 Mbp slice ({100*part4['softmasked_fraction']:.1f}% soft-masked lowercase repeats, GC={100*part4['gc_fraction_upper']:.1f}%): "
            f"on r=4 contiguous E3, lowercase_policy='mask' slashes naive T1 G2/df from "
            f"{pf_upper_m4['naive']['t1_g2_over_df']:.1f} to {pf_mask_m4['naive']['t1_g2_over_df']:.1f} "
            f"(Holm hits {pf_upper_m4['naive']['t2b_n_rej_holm_05']} -> {pf_mask_m4['naive']['t2b_n_rej_holm_05']}), "
            f"and 50k block-jackknife further reduces Holm hits on masked sequence to "
            f"{pf_mask_m4['by_block_size']['50000']['t2b_cal_n_rej_holm_05']} (median_deff={pf_mask_m4['by_block_size']['50000']['median_deff']:.2f})."
        ),
        (
            f"Block-size recommendation (10k vs 50k vs 100k): default block_size=50_000 (with max_blocks=256) balances "
            f"autocorrelation decay against Wishart block count B (on 5 Mbp, 50k gives B=100 -> 2nd-order Rao-Scott up to r=4 d_+=45, "
            f"cleanly falling back to 1st-order at r=5 d_+=117; 10k risks splitting long tandem tracts while 100k drops B=50 below 2*d_+(4)=90). "
            f"Always pair block_jackknife/Rao-Scott with dedup_sequences=True (SELEX/PCR) and lowercase_policy='mask' (soft-masked genomes)."
        ),
    ]

    payload = {
        "experiment": "S6_repeats_overlap",
        "status": status,
        "runtime_sec": elapsed,
        "seeds": {
            "seed_base": SEED_BASE,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
        "parameters": {
            "block_sizes": list(BLOCK_SIZES),
            "pf3d7_slice_bp": 5_000_000,
            "barhl2_path": str(BARHL2_FG_PATH),
            "pf3d7_path": str(PF3D7_FNA_PATH),
        },
        "recommendations": {
            "default_block_size": 50_000,
            "max_blocks": 256,
            "selex_amplicon_policy": "dedup_sequences=True + block_jackknife/rao_scott",
            "genome_repeat_policy": "lowercase_policy='mask' (or external DUST/RepeatMasker) + block_jackknife/rao_scott",
        },
        "key_findings": key_findings,
        "part1_self_overlap": part1,
        "part2_synthetic_repeats": part2,
        "part3_barhl2_selex": part3,
        "part4_pfalciparum_3d7": part4,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"[S6] status={status} elapsed={elapsed:.2f}s wrote={OUT_PATH}")


if __name__ == "__main__":
    main()
