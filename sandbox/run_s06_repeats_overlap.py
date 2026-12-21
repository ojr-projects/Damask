"""S6 validation experiment: Self-overlapping words, repeats, PCR duplicates & block-size calibration.

Remediated for Phase 3 interim audit findings (P3-C1, P3-M3, P3-W10, P3-W11, P3-W12):
1. Self-overlapping words on i.i.d. nulls:
   - Direct r=6 count-variance inflation vs exact Robin-Schbath-Waterman overlap factor.
   - Full Damask lattice-residual calibration (r=4 contiguous, r=5 contiguous, and r=4
     gapped both-strand) across 300 i.i.d. null replicates, INCLUDED in the status gate
     using Student-t (t_{df_t}) block-jackknife p-values and exact Clopper-Pearson 95% CIs.
2. Replicated local tandem 4x segmental-duplication null (n_reps=40, 2 Mbp = 20 x 100 kbp,
   B=40 at 50k blocks):
   - Gates BOTH contiguous (0,1,2,3) AND gapped (0,2,4,6) using library t_{df_t} block-jackknife
     p-values (P3-C1), reporting Holm FWER + Clopper-Pearson 95% CI and tail FPR P(|z|>3.5)
     alongside an oracle-fail Normal-BJ row and naive row.
3. Non-grid-aligned tandem cluster sweep (7k and 15k clusters inside 100 kbp contigs) across
   block sizes (10k, 25k, 50k, 100k) to measure deff recovery, effective_blocks, df_t, and
   FWER empirically (zero hard-coded prose claims, P3-W11).
4. Cross-sequence 4x duplication null tested WITH dedup_sequences=True confirming dedup
   restores calibration (P3-W12).
5. Real data 1 (READ-ONLY): BARHL2 HT-SELEX — raw file order, MD5-hash-grouped order
   (duplicates adjacent, unique reads random — fixing lexicographic sorting bias),
   deduplicated file order, and deduplicated MD5-hash-grouped control.
6. Real data 2 (READ-ONLY): P. falciparum 3D7 (first 5 Mbp slice) — upper vs mask,
   block sizes 10k/25k/50k/100k, AND gc_cmh + block jackknife on soft-masked sequence,
   labelled honestly as descriptive (signal + residual structure; masking drops ~61% of
   bases and shifts GC from ~20% to ~30%, P3-W10).
7. Status gate includes a genuine FAIL branch (never routes failures to CAVEAT, P3-M3).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import time
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats as sp_stats

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

from damask import calibration, counting, io, ipf, multiplicity, priors, stats, synth
from damask.masks import str_to_word_code
from damask.types import Corpus, Mask

SEED_BASE = 20260306
OUT_PATH = Path("/home/oliver/code/Damask/sandbox/results/s06_repeats_overlap.json")

BARHL2_FG_PATH = Path("/home/oliver/data/selex/BARHL2_TCCAGT40NGAC_AI/fg.fa")
PF3D7_FNA_PATH = Path(
    "/home/oliver/data/e5/raw/ncbi_dataset/data/GCF_000002765.6/"
    "GCF_000002765.6_GCA_000002765_genomic.fna"
)

BLOCK_SIZES = (10_000, 25_000, 50_000, 100_000)
N_REPS_LAT = 300
N_REPS_SEGDUP = 40
SEGDUP_FWER_CP95_UPPER_GATE = 0.20  # At n=40, <=3/40 passes (upper 0.197); >=4/40 fails.
LAT_FPR_CP95_UPPER_GATE = 0.10      # At n=300, true FPR=0.05 has upper ~0.081.


def _clean_float(val: float) -> float | None:
    if val is None or not math.isfinite(float(val)):
        return None
    return float(val)


def _clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k <= 0 else float(sp_stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k >= n else float(sp_stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (lo, hi)


def _rsw_overlap_factor(word: str) -> float:
    """Exact Robin-Schbath-Waterman uniform i.i.d. overlap variance factor: 1 + 2 * sum_{d in periods} 4^{-d}."""
    k = len(word)
    s = 0.0
    for d in range(1, k):
        if word[d:] == word[: k - d]:
            s += 0.25 ** d
    return 1.0 + 2.0 * s


def _slice_corpus_bases(corpus: Corpus, max_bases: int) -> Corpus:
    kept_views: list[np.ndarray] = []
    kept_ids: list[str] = []
    acc = 0
    for i in range(corpus.n_seqs):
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
    concat = (
        np.ascontiguousarray(np.concatenate(kept_views), dtype=np.uint8)
        if kept_views
        else np.empty(0, dtype=np.uint8)
    )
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
    """Run naive T1/T2b + block_jackknife_variance (t_{df_t} and oracle-fail Normal) & Rao-Scott."""
    tbl = counting.count_mask(corpus, mask)
    if explainer == "E3":
        m_ord = priors.markov_order_for_mask(mask)
        if m_ord == 0:
            q_prior = None
        else:
            k_need = m_ord + 1
            corpus_single = (
                corpus
                if corpus.strand_mode == "single"
                else Corpus(
                    concat_bases=corpus.concat_bases,
                    offsets=corpus.offsets,
                    seq_ids=corpus.seq_ids,
                    strand_mode="single",
                )
            )
            k_arr = (
                kmer_counts_by_k[k_need]
                if (kmer_counts_by_k is not None and k_need in kmer_counts_by_k)
                else counting.count_contiguous_kmers(corpus_single, k_need)
            )
            q_prior = priors.markov_mixture_prior_for_mask(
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
        p_cal_t = bvar.p_calibrated[codes]
        p_cal_norm = np.where(np.isfinite(z_cal), 2.0 * sp_stats.norm.sf(np.abs(z_cal)), np.nan)
        deff = bvar.design_effect[codes]
        _, rej_cal_t, _ = multiplicity.holm_adjust(p_cal_t, alpha=0.05)
        _, rej_cal_norm, _ = multiplicity.holm_adjust(p_cal_norm, alpha=0.05)

        z2_cal = z_cal ** 2
        valid_cal = valid_naive & np.isfinite(z2_cal) & (bvar.var_emp[codes] > 0.0)
        nu = bvar.effective_blocks - 1.0
        rs_order_used = 1 if (nu < 2.0 * fisher.effective_df or nu <= 1.0) else 2

        out["by_block_size"][str(bsize)] = {
            "n_blocks": int(btbl.n_blocks),
            "block_unit": btbl.block_unit,
            "effective_blocks": float(bvar.effective_blocks),
            "df_t": float(bvar.df_t) if bvar.df_t is not None else float(nu),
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
            "t2b_cal_n_rej_holm_05_t": int(np.count_nonzero(rej_cal_t)),
            "t2b_cal_n_rej_holm_05_normal_oracle_fail": int(np.count_nonzero(rej_cal_norm)),
            "t2b_cal_n_p_lt_1e3_t": int(np.count_nonzero(p_cal_t[valid_cal] < 1e-3)),
        }
    return out


def run_part1_self_overlap() -> dict[str, Any]:
    """Part 1: Self-overlapping words & full lattice r=4,5 + gapped both-strand i.i.d. calibration (>=300 reps)."""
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

    # B. Full Damask lattice-residual variance across N_REPS_LAT=300 i.i.d. replicates.
    seq_len_lat = 250_000
    lat_targets = [
        ("r4_contiguous_single", Mask((0, 1, 2, 3)), "single", ("AAAA", "ACAC", "ACGT")),
        ("r5_contiguous_single", Mask((0, 1, 2, 3, 4)), "single", ("AAAAA", "ACACA", "ACGTT")),
        ("r4_gapped_both", Mask((0, 2, 4, 6)), "both", ("AAAA", "ACAC", "ACGT")),
    ]
    lattice_summary: dict[str, Any] = {}
    for label, mask, smode, target_words in lat_targets:
        r = mask.order
        is_pal_both = bool(mask.is_palindromic and smode == "both")
        w_codes = {w: str_to_word_code(w) for w in target_words}
        z_naive_rec = {w: np.empty(N_REPS_LAT, dtype=np.float64) for w in target_words}
        z_jk_rec = {w: np.empty(N_REPS_LAT, dtype=np.float64) for w in target_words}
        p_jk_t_rec = {w: np.empty(N_REPS_LAT, dtype=np.float64) for w in target_words}
        p_jk_norm_rec = {w: np.empty(N_REPS_LAT, dtype=np.float64) for w in target_words}
        deff_rec = {w: np.empty(N_REPS_LAT, dtype=np.float64) for w in target_words}
        t1_naive_p = np.empty(N_REPS_LAT, dtype=np.float64)
        t1_rs_p = np.empty(N_REPS_LAT, dtype=np.float64)
        rs_scales = np.empty(N_REPS_LAT, dtype=np.float64)
        df_t_vals = np.empty(N_REPS_LAT, dtype=np.float64)

        for rep in range(N_REPS_LAT):
            c = synth.generate_iid(
                1, seq_len_lat, seed=SEED_BASE + 500 + 1000 * r + (500 if smode == "both" else 0) + rep,
                strand_mode=smode,  # type: ignore[arg-type]
            )
            tbl = counting.count_mask(c, mask)
            btbl = counting.count_mask_blocks(c, mask, block_size=10_000, max_blocks=256)
            m0 = ipf.ipf(tbl.counts, tol=1e-10, return_log_potentials=False, compute_diagnostics=False)
            fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=is_pal_both)
            t1 = stats.test_mask_t1(tbl, m0, fisher=fisher)
            t2b = stats.score_words_t2b(tbl, m0, fisher)
            bvar = calibration.block_jackknife_variance(tbl, btbl, m0, fisher)
            rs = calibration.rao_scott_scale_t1(t1, tbl, btbl, fisher, order="auto")
            t1_naive_p[rep] = t1.p_value
            t1_rs_p[rep] = rs.p_value
            rs_scales[rep] = rs.rs_scale if rs.rs_scale is not None else 1.0
            df_t_vals[rep] = float(bvar.df_t) if bvar.df_t is not None else float(bvar.effective_blocks - 1.0)
            for w, code in w_codes.items():
                row_matches = np.flatnonzero(t2b.word_code == code)
                row_i = int(row_matches[0]) if row_matches.size == 1 else int(code)
                z_naive_rec[w][rep] = float(t2b.z_score[row_i])
                z_jk_rec[w][rep] = float(bvar.z_calibrated[code])
                p_jk_t_rec[w][rep] = float(bvar.p_calibrated[code])
                p_jk_norm_rec[w][rep] = float(2.0 * sp_stats.norm.sf(abs(bvar.z_calibrated[code])))
                deff_rec[w][rep] = float(bvar.design_effect[code])

        w_out: dict[str, Any] = {}
        for w in target_words:
            k_t = int(np.count_nonzero(p_jk_t_rec[w] < 0.05))
            k_n = int(np.count_nonzero(p_jk_norm_rec[w] < 0.05))
            lo_t, hi_t = _clopper_pearson_ci(k_t, N_REPS_LAT)
            w_out[w] = {
                "empirical_var_z_naive": round(float(np.var(z_naive_rec[w], ddof=1)), 4),
                "empirical_var_z_jackknife": round(float(np.var(z_jk_rec[w], ddof=1)), 4),
                "mean_jackknife_deff": round(float(np.mean(deff_rec[w])), 4),
                "naive_fpr_p_lt_05": round(float(np.mean(np.abs(z_naive_rec[w]) >= 1.95996398)), 4),
                "jackknife_t_fpr_p_lt_05": round(k_t / N_REPS_LAT, 4),
                "jackknife_t_fpr_cp95_ci": [round(lo_t, 4), round(hi_t, 4)],
                "jackknife_normal_oracle_fail_fpr_05": round(k_n / N_REPS_LAT, 4),
            }
        rs_k = int(np.count_nonzero(t1_rs_p < 0.05))
        rs_lo, rs_hi = _clopper_pearson_ci(rs_k, N_REPS_LAT)
        lattice_summary[label] = {
            "n_reps": N_REPS_LAT,
            "seq_len": seq_len_lat,
            "strand_mode": smode,
            "block_size": 10_000,
            "mean_df_t": round(float(np.mean(df_t_vals)), 2),
            "t1_naive_fpr_05": round(float(np.mean(t1_naive_p < 0.05)), 4),
            "t1_rs_fpr_05": round(rs_k / N_REPS_LAT, 4),
            "t1_rs_fpr_cp95_ci": [round(rs_lo, 4), round(rs_hi, 4)],
            "mean_rs_scale": round(float(np.mean(rs_scales)), 4),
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
    """Zero-mean-interaction local tandem segmental-duplication null."""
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
    dedup_sequences: bool = False,
) -> Corpus:
    """Zero-mean-interaction cross-sequence duplication null: clone unique i.i.d. sequences."""
    n_unique = n_seqs // copy_factor
    base = synth.generate_iid(n_unique, seq_len, seed=seed, strand_mode="both")
    chunks = []
    ids = []
    for i in range(n_unique):
        v = base.seq_view(i)
        for c_i in range(copy_factor):
            chunks.append(v)
            ids.append(f"dup_{i}_c{c_i}")
    return io.corpus_from_sequences(
        chunks, seq_ids=ids, strand_mode="both", dedup_sequences=dedup_sequences
    )


def run_part2_replicated_segdup_t_vs_normal() -> dict[str, Any]:
    """P3-C1: 40-rep tandem 4x segdup null (2 Mbp, B=40 at 50k) gating BOTH (0,1,2,3) and (0,2,4,6)."""
    masks = [Mask((0, 1, 2, 3)), Mask((0, 2, 4, 6))]
    out: dict[str, Any] = {
        "description": (
            "Replicated local tandem 4x segmental-duplication null (20 x 100 kbp = 2 Mbp, "
            "cluster=10 kbp, block_size=50 kbp -> B=40, df_t=39). Compares naive vs "
            "oracle-fail Normal-BJ vs library Student-t BJ (t_{df_t}, P3-C1) on BOTH masks."
        ),
        "n_reps": N_REPS_SEGDUP,
        "block_size": 50_000,
        "masks": {},
    }

    for mask in masks:
        mkey = str(list(mask.positions))
        naive_holm_any = 0
        norm_holm_any = 0
        t_holm_any = 0
        naive_lams: list[float] = []
        cal_lams: list[float] = []
        deffs: list[float] = []
        rs_scales: list[float] = []
        df_ts: list[float] = []
        total_words_tail = 0
        tail_gt_35_obs = 0
        tail_p_lt_norm_35 = 0
        tail_p_lt_t_35 = 0

        for rep in range(N_REPS_SEGDUP):
            corp = _generate_local_tandem_segmental_null(
                20, 100_000, unit_len=2_500, copy_factor=4, seed=SEED_BASE + 70_000 + rep
            )
            tbl = counting.count_mask(corp, mask)
            btbl = counting.count_mask_blocks(corp, mask, block_size=50_000, max_blocks=256, block_unit="chunk")
            m0 = ipf.ipf(tbl.counts, tol=1e-10, return_log_potentials=False, compute_diagnostics=False)
            fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=True)
            t1 = stats.test_mask_t1(tbl, m0, fisher=fisher)
            t2b = stats.score_words_t2b(tbl, m0, fisher)
            bvar = calibration.block_jackknife_variance(tbl, btbl, m0, fisher)
            rs = calibration.rao_scott_scale_t1(t1, tbl, btbl, fisher, order="auto")

            codes = t2b.word_code.astype(np.intp)
            z_cal = bvar.z_calibrated[codes]
            p_t = bvar.p_calibrated[codes]
            p_norm = 2.0 * sp_stats.norm.sf(np.abs(z_cal))
            valid = np.isfinite(z_cal) & (bvar.var_emp[codes] > 0.0)

            _, r_naive, _ = multiplicity.holm_adjust(t2b.p_value, alpha=0.05)
            _, r_norm, _ = multiplicity.holm_adjust(p_norm, alpha=0.05)
            _, r_t, _ = multiplicity.holm_adjust(p_t, alpha=0.05)

            if np.any(r_naive):
                naive_holm_any += 1
            if np.any(r_norm):
                norm_holm_any += 1
            if np.any(r_t):
                t_holm_any += 1

            chi2_med = float(sp_stats.chi2.ppf(0.5, 1))
            naive_lams.append(float(np.median(t2b.z_score[valid] ** 2) / chi2_med))
            cal_lams.append(float(np.median(z_cal[valid] ** 2) / chi2_med))
            deffs.append(float(np.median(bvar.design_effect[codes][valid])))
            rs_scales.append(float(rs.rs_scale if rs.rs_scale is not None else 1.0))
            df_t_rep = float(bvar.df_t) if bvar.df_t is not None else float(bvar.effective_blocks - 1.0)
            df_ts.append(df_t_rep)

            total_words_tail += int(np.count_nonzero(valid))
            tail_gt_35_obs += int(np.count_nonzero(np.abs(z_cal[valid]) > 3.5))
            tail_p_lt_norm_35 += int(np.count_nonzero(p_norm[valid] < 2.0 * sp_stats.norm.sf(3.5)))
            tail_p_lt_t_35 += int(np.count_nonzero(p_t[valid] < 2.0 * sp_stats.norm.sf(3.5)))

        n_lo, n_hi = _clopper_pearson_ci(naive_holm_any, N_REPS_SEGDUP)
        no_lo, no_hi = _clopper_pearson_ci(norm_holm_any, N_REPS_SEGDUP)
        t_lo, t_hi = _clopper_pearson_ci(t_holm_any, N_REPS_SEGDUP)
        mean_df_t = float(np.mean(df_ts))

        out["masks"][mkey] = {
            "median_naive_lambda_gc": round(float(np.median(naive_lams)), 4),
            "median_bj_lambda_gc": round(float(np.median(cal_lams)), 4),
            "median_deff": round(float(np.median(deffs)), 4),
            "median_rs_scale": round(float(np.median(rs_scales)), 4),
            "mean_df_t": round(mean_df_t, 2),
            "naive_holm_fwer": round(naive_holm_any / N_REPS_SEGDUP, 4),
            "naive_holm_n_rej": naive_holm_any,
            "naive_holm_cp95_ci": [round(n_lo, 4), round(n_hi, 4)],
            "bj_normal_oracle_fail_holm_fwer": round(norm_holm_any / N_REPS_SEGDUP, 4),
            "bj_normal_oracle_fail_n_rej": norm_holm_any,
            "bj_normal_oracle_fail_cp95_ci": [round(no_lo, 4), round(no_hi, 4)],
            "bj_t_df_holm_fwer": round(t_holm_any / N_REPS_SEGDUP, 4),
            "bj_t_df_n_rej": t_holm_any,
            "bj_t_df_cp95_ci": [round(t_lo, 4), round(t_hi, 4)],
            "tail_abs_z_gt_3_5": {
                "n_word_obs": total_words_tail,
                "observed_rate": round(tail_gt_35_obs / max(1, total_words_tail), 6),
                "expected_normal_rate": round(float(2.0 * sp_stats.norm.sf(3.5)), 6),
                "expected_t_df_rate": round(float(2.0 * sp_stats.t.sf(3.5, df=mean_df_t)), 6),
            },
            "tail_p_lt_norm35_rate": {
                "bj_normal_oracle_fail": round(tail_p_lt_norm_35 / max(1, total_words_tail), 6),
                "bj_t_df": round(tail_p_lt_t_35 / max(1, total_words_tail), 6),
            },
        }
    return out


def run_part2_synthetic_repeats() -> dict[str, Any]:
    """Part 2: Synthetic i.i.d., grid-aligned & non-grid-aligned segdup (7k, 15k), cross-seq dedup, repeats."""
    masks = [Mask((0, 1, 2, 3)), Mask((0, 2, 4, 6))]
    out: dict[str, Any] = {}

    scenarios = {
        "iid_clean_null": synth.generate_iid(
            20, 100_000, seed=SEED_BASE + 2001, strand_mode="both"
        ),
        "local_tandem_4x_segdup_10k_aligned": _generate_local_tandem_segmental_null(
            20, 100_000, unit_len=2_500, copy_factor=4, seed=SEED_BASE + 2002
        ),
        "local_tandem_4x_segdup_7k_nonaligned": _generate_local_tandem_segmental_null(
            20, 100_000, unit_len=1_750, copy_factor=4, seed=SEED_BASE + 2007
        ),
        "local_tandem_4x_segdup_15k_nonaligned": _generate_local_tandem_segmental_null(
            20, 100_000, unit_len=3_750, copy_factor=4, seed=SEED_BASE + 2008
        ),
        "cross_seq_4x_duplication_null_raw": _generate_cross_seq_duplication_null(
            200, 10_000, copy_factor=4, seed=SEED_BASE + 2006, dedup_sequences=False
        ),
        "cross_seq_4x_duplication_null_dedup": _generate_cross_seq_duplication_null(
            200, 10_000, copy_factor=4, seed=SEED_BASE + 2006, dedup_sequences=True
        ),
        "tandem_ACACAC_5pct": synth.generate_with_repeats(
            20, 100_000, repeat_unit="ACACAC", repeat_fraction=0.05, mode="tandem",
            seed=SEED_BASE + 2003, strand_mode="both",
        ),
        "tandem_ATATAT_10pct": synth.generate_with_repeats(
            20, 100_000, repeat_unit="ATATAT", repeat_fraction=0.10, mode="tandem",
            seed=SEED_BASE + 2004, strand_mode="both",
        ),
        "interspersed_12mer_5pct": synth.generate_with_repeats(
            20, 100_000, repeat_unit="ACGTACGTTGCA", repeat_fraction=0.05, mode="interspersed",
            seed=SEED_BASE + 2005, strand_mode="both",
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


def _md5_group_corpus(corpus: Corpus) -> Corpus:
    """Order sequences by MD5 hash of sequence bytes (identical reads adjacent, unique reads random)."""
    digests = [hashlib.md5(corpus.seq_view(i).tobytes()).digest() for i in range(corpus.n_seqs)]
    order_idx = sorted(range(corpus.n_seqs), key=lambda i: digests[i])
    seqs = [corpus.seq_view(i) for i in order_idx]
    ids = [corpus.seq_ids[i] for i in order_idx]
    return io.corpus_from_sequences(seqs, seq_ids=ids, strand_mode=corpus.strand_mode)


def run_part3_barhl2_selex() -> dict[str, Any]:
    """Part 3: Real BARHL2 HT-SELEX fg.fa — file order, MD5-hash-grouped, dedup, dedup+MD5."""
    raw_c = io.load_corpus(BARHL2_FG_PATH, strand_mode="both", dedup_sequences=False)
    dedup_c = io.load_corpus(BARHL2_FG_PATH, strand_mode="both", dedup_sequences=True)

    seq_bytes = [raw_c.seq_view(i).tobytes() for i in range(raw_c.n_seqs)]
    mult_counts = Counter(seq_bytes)
    copies = np.array(list(mult_counts.values()), dtype=np.float64)
    kish_factor = float(np.sum(copies ** 2) / np.sum(copies))
    dup_fraction = 1.0 - float(dedup_c.n_seqs) / float(raw_c.n_seqs)

    # Group duplicates by MD5 hash (NOT lexicographic sort, which biases deff upward even with no dups!)
    raw_md5_c = _md5_group_corpus(raw_c)
    dedup_md5_c = _md5_group_corpus(dedup_c)

    masks = [Mask((0, 1, 2)), Mask((0, 1, 2, 3)), Mask((0, 2, 4, 6)), Mask((0, 1, 2, 3, 4))]
    res: dict[str, Any] = {
        "path": str(BARHL2_FG_PATH),
        "role": "descriptive (real SELEX signal + PCR duplicate structure)",
        "raw_n_seqs": int(raw_c.n_seqs),
        "dedup_n_seqs": int(dedup_c.n_seqs),
        "duplicate_fraction": dup_fraction,
        "max_copy_count": int(np.max(copies)),
        "kish_duplicate_inflation_factor": kish_factor,
        "variants": {},
    }

    for vname, corp in (
        ("raw_file_order", raw_c),
        ("raw_md5_hash_grouped", raw_md5_c),
        ("deduplicated_file_order", dedup_c),
        ("deduplicated_md5_hash_grouped", dedup_md5_c),
    ):
        c_single = Corpus(
            concat_bases=corp.concat_bases,
            offsets=corp.offsets,
            seq_ids=corp.seq_ids,
            strand_mode="single",
        )
        k_cache = {k: counting.count_contiguous_kmers(c_single, k) for k in (3, 4, 5)}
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


def _eval_gc_cmh_plus_bj(corpus: Corpus, mask: Mask, *, n_strata: int = 8, gc_window_bp: int = 5_000) -> dict[str, Any]:
    """Run gc_cmh (stratified E3) and apply block-jackknife variance inflation factor per word."""
    w_cmh = calibration.stratified_cmh_scan(
        corpus, mask, n_strata=n_strata, gc_window_bp=gc_window_bp,
        use_existing_strata=False, prior_mode="E3", pseudocount=0.5, mask_idx=0,
    )
    # Estimate per-word block-jackknife design effect on the unstratified E3 fit at 50k blocks
    tbl = counting.count_mask(corpus, mask)
    btbl = counting.count_mask_blocks(corpus, mask, block_size=50_000, max_blocks=256, block_unit="chunk")
    m_ord = priors.markov_order_for_mask(mask)
    if m_ord >= 1:
        c_single = Corpus(
            concat_bases=corpus.concat_bases,
            offsets=corpus.offsets,
            seq_ids=corpus.seq_ids,
            strand_mode="single",
        )
        k_arr = counting.count_contiguous_kmers(c_single, m_ord + 1)
        q_prior = priors.markov_mixture_prior_for_mask(mask, k_arr, pseudocount=0.5, strand_mode=corpus.strand_mode)
    else:
        q_prior = None
    m0 = ipf.ipf(tbl.counts, prior=q_prior, tol=1e-10, max_iter=2000, return_log_potentials=False, compute_diagnostics=False)
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    total = float(np.sum(tbl.counts))
    zero_tol = 1e-11 * total / tbl.counts.size if (m0.has_boundary_zeros and total > 0.0) else 0.0
    fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=is_pal_both, zero_tol=zero_tol)
    bvar = calibration.block_jackknife_variance(tbl, btbl, m0, fisher)
    codes = w_cmh.word_code.astype(np.intp)
    deff = np.maximum(bvar.design_effect[codes], 1e-12)
    z_cmh = w_cmh.z_score
    z_cmh_bj = z_cmh / np.sqrt(deff)
    df_t = float(bvar.df_t) if bvar.df_t is not None else max(float(bvar.effective_blocks) - 1.0, 1.0)
    p_cmh_bj = 2.0 * sp_stats.t.sf(np.abs(z_cmh_bj), df=df_t)

    valid_cmh = np.isfinite(z_cmh)
    valid_both = valid_cmh & np.isfinite(z_cmh_bj) & (bvar.var_emp[codes] > 0.0)
    chi2_med = float(sp_stats.chi2.ppf(0.5, 1))
    _, rej_cmh, _ = multiplicity.holm_adjust(w_cmh.p_value, alpha=0.05)
    _, rej_cmh_bj, _ = multiplicity.holm_adjust(p_cmh_bj, alpha=0.05)

    return {
        "mask": list(mask.positions),
        "order": mask.order,
        "n_strata": n_strata,
        "gc_window_bp": gc_window_bp,
        "df_t": round(df_t, 2),
        "median_deff": round(float(np.median(deff[valid_both])), 4) if np.any(valid_both) else 1.0,
        "gc_cmh_lambda_gc": round(float(np.median(z_cmh[valid_cmh] ** 2) / chi2_med), 4) if np.any(valid_cmh) else 1.0,
        "gc_cmh_n_rej_holm_05": int(np.count_nonzero(rej_cmh)),
        "gc_cmh_plus_bj_t_lambda_gc": round(float(np.median(z_cmh_bj[valid_both] ** 2) / chi2_med), 4) if np.any(valid_both) else 1.0,
        "gc_cmh_plus_bj_t_n_rej_holm_05": int(np.count_nonzero(rej_cmh_bj)),
    }


def run_part4_pfalciparum() -> dict[str, Any]:
    """Part 4: Real P. falciparum 3D7 (first 5 Mbp) — upper vs mask, block sweep, gc_cmh + BJ."""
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
        c_single = Corpus(
            concat_bases=corp.concat_bases,
            offsets=corp.offsets,
            seq_ids=corp.seq_ids,
            strand_mode="single",
        )
        k_cache = {k: counting.count_contiguous_kmers(c_single, k) for k in (3, 4, 5)}
        variants[vname] = {
            "n_seqs": int(corp.n_seqs),
            "total_bases": int(corp.total_bases),
            "valid_bases": int(np.count_nonzero(corp.concat_bases < 4)),
            "masks_E3": [
                _eval_mask_calibration(
                    corp, m, explainer="E3", kmer_counts_by_k=k_cache, block_sizes=BLOCK_SIZES
                )
                for m in masks
            ],
            "masks_E3_gc_cmh_plus_bj50k": [
                _eval_gc_cmh_plus_bj(corp, m, n_strata=8, gc_window_bp=5_000)
                for m in masks
            ],
        }

    return {
        "path": str(PF3D7_FNA_PATH),
        "role": (
            f"descriptive (signal + residual structure; NOT null calibration — "
            f"masking drops {100*softmasked_frac:.1f}% of bases and shifts GC "
            f"{100*gc_upper:.1f}% -> {100*gc_mask:.1f}%)"
        ),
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
    part2_rep = run_part2_replicated_segdup_t_vs_normal()
    part2 = run_part2_synthetic_repeats()
    part3 = run_part3_barhl2_selex()
    part4 = run_part4_pfalciparum()

    # Pre-registered status gate with genuine FAIL branch (P3-M3)
    r6 = part1["r6_count_overlap_variance"]
    r6_aaaa_ok = r6["AAAAAA"]["rel_err_vs_theory"] < 0.25 and r6["AAAAAA"]["empirical_variance_inflation"] > 1.35
    r6_acac_ok = r6["ACACAC"]["rel_err_vs_theory"] < 0.25

    # Part 1B self-overlap lattice null gate (300 reps across r4 contig, r5 contig, r4 gapped both)
    lat_gate_details: dict[str, bool] = {}
    for label, entry in part1["lattice_residual_overlap_calibration"].items():
        all_words_ok = all(
            w["jackknife_t_fpr_cp95_ci"][1] <= LAT_FPR_CP95_UPPER_GATE
            for w in entry["words"].values()
        )
        rs_ok = entry["t1_rs_fpr_cp95_ci"][1] <= LAT_FPR_CP95_UPPER_GATE
        lat_gate_details[label] = bool(all_words_ok and rs_ok)
    part1b_ok = all(lat_gate_details.values())

    # Part 2 replicated segdup 4x null: gate BOTH masks [0,1,2,3] and [0,2,4,6] on BJ t_{df_t} Holm FWER
    seg_m0_rep = part2_rep["masks"]["[0, 1, 2, 3]"]
    seg_m1_rep = part2_rep["masks"]["[0, 2, 4, 6]"]
    seg_m0_ok = (
        seg_m0_rep["median_naive_lambda_gc"] > 2.5
        and seg_m0_rep["median_rs_scale"] > 2.5
        and seg_m0_rep["bj_t_df_cp95_ci"][1] <= SEGDUP_FWER_CP95_UPPER_GATE
    )
    seg_m1_ok = (
        seg_m1_rep["median_naive_lambda_gc"] > 2.5
        and seg_m1_rep["median_rs_scale"] > 2.5
        and seg_m1_rep["bj_t_df_cp95_ci"][1] <= SEGDUP_FWER_CP95_UPPER_GATE
    )

    # Cross-sequence 4x duplication null: raw fails, dedup_sequences=True restores calibration (P3-W12)
    xseq_raw = part2["cross_seq_4x_duplication_null_raw"]["masks"][0]
    xseq_dedup = part2["cross_seq_4x_duplication_null_dedup"]["masks"][0]
    xseq_dedup_ok = (
        xseq_raw["naive"]["t2b_n_rej_holm_05"] > 5
        and xseq_dedup["naive"]["t2b_n_rej_holm_05"] == 0
        and 0.5 <= xseq_dedup["naive"]["t2b_lambda_gc"] <= 1.6
    )

    # Clean i.i.d. null: deff stays near 1.0 across block sizes
    iid_m0 = part2["iid_clean_null"]["masks"][0]
    iid_deffs = {bs: iid_m0["by_block_size"][str(bs)]["median_deff"] for bs in BLOCK_SIZES}
    iid_ok = all(0.75 <= v <= 1.35 for v in iid_deffs.values())

    # Genuine FAIL branch!
    all_gates_pass = (
        r6_aaaa_ok
        and r6_acac_ok
        and part1b_ok
        and seg_m0_ok
        and seg_m1_ok
        and xseq_dedup_ok
        and iid_ok
    )
    status = "PASS" if all_gates_pass else "FAIL"

    # Non-grid-aligned tandem cluster sweep summary (computed dynamically, ZERO hard-coded prose!)
    s7k_m0 = part2["local_tandem_4x_segdup_7k_nonaligned"]["masks"][0]["by_block_size"]
    s15k_m0 = part2["local_tandem_4x_segdup_15k_nonaligned"]["masks"][0]["by_block_size"]
    sweep_7k_str = ", ".join(
        f"{bs//1000}k: deff={s7k_m0[str(bs)]['median_deff']:.2f}/lam={s7k_m0[str(bs)]['t2b_cal_lambda_gc']:.2f}/fp_t={s7k_m0[str(bs)]['t2b_cal_n_rej_holm_05_t']}"
        for bs in BLOCK_SIZES
    )
    sweep_15k_str = ", ".join(
        f"{bs//1000}k: deff={s15k_m0[str(bs)]['median_deff']:.2f}/lam={s15k_m0[str(bs)]['t2b_cal_lambda_gc']:.2f}/fp_t={s15k_m0[str(bs)]['t2b_cal_n_rej_holm_05_t']}"
        for bs in BLOCK_SIZES
    )

    barhl2_raw_m4 = part3["variants"]["raw_file_order"]["masks"][1]
    barhl2_md5_m4 = part3["variants"]["raw_md5_hash_grouped"]["masks"][1]
    barhl2_dedup_m4 = part3["variants"]["deduplicated_file_order"]["masks"][1]
    barhl2_dedup_md5_m4 = part3["variants"]["deduplicated_md5_hash_grouped"]["masks"][1]

    pf_upper_m4 = part4["variants"]["lowercase_upper"]["masks_E3"][1]
    pf_mask_m4 = part4["variants"]["lowercase_mask"]["masks_E3"][1]
    pf_mask_cmh_m4 = part4["variants"]["lowercase_mask"]["masks_E3_gc_cmh_plus_bj50k"][1]

    elapsed = float(time.perf_counter() - t0)
    key_findings = [
        (
            f"Self-overlapping r=6 count variance (400 reps) matches RSW theory: "
            f"AAAAAA emp={r6['AAAAAA']['empirical_variance_inflation']:.3f} (theory={r6['AAAAAA']['theoretical_rsw_overlap_factor']:.3f}), "
            f"ACACAC emp={r6['ACACAC']['empirical_variance_inflation']:.3f} (theory={r6['ACACAC']['theoretical_rsw_overlap_factor']:.3f}). "
            f"Part 1B lattice null ({N_REPS_LAT} reps, r4 contig/r5 contig/r4 gapped both) gated={part1b_ok}: {lat_gate_details}."
        ),
        (
            f"Replicated tandem 4x segdup null ({N_REPS_SEGDUP} reps, 2 Mbp, B=40, df_t={seg_m0_rep['mean_df_t']:.1f}): "
            f"mask [0,1,2,3] naive FWER={seg_m0_rep['naive_holm_fwer']:.3f}, oracle-fail Normal-BJ FWER={seg_m0_rep['bj_normal_oracle_fail_holm_fwer']:.3f} "
            f"(CP95 {seg_m0_rep['bj_normal_oracle_fail_cp95_ci']}), t_df BJ FWER={seg_m0_rep['bj_t_df_holm_fwer']:.3f} "
            f"(CP95 {seg_m0_rep['bj_t_df_cp95_ci']}); "
            f"gapped [0,2,4,6] naive FWER={seg_m1_rep['naive_holm_fwer']:.3f}, oracle-fail Normal-BJ FWER={seg_m1_rep['bj_normal_oracle_fail_holm_fwer']:.3f} "
            f"(CP95 {seg_m1_rep['bj_normal_oracle_fail_cp95_ci']}), t_df BJ FWER={seg_m1_rep['bj_t_df_holm_fwer']:.3f} "
            f"(CP95 {seg_m1_rep['bj_t_df_cp95_ci']})."
        ),
        (
            f"Cross-sequence 4x duplication null (P3-W12): raw naive lambda_GC={xseq_raw['naive']['t2b_lambda_gc']:.2f} "
            f"({xseq_raw['naive']['t2b_n_rej_holm_05']} FPs, 50k BJ deff={xseq_raw['by_block_size']['50000']['median_deff']:.2f}), "
            f"while dedup_sequences=True restores naive lambda_GC={xseq_dedup['naive']['t2b_lambda_gc']:.2f} "
            f"({xseq_dedup['naive']['t2b_n_rej_holm_05']} FPs)."
        ),
        (
            f"BARHL2 HT-SELEX ({part3['raw_n_seqs']} raw -> {part3['dedup_n_seqs']} unique, "
            f"{100*part3['duplicate_fraction']:.1f}% PCR dups, Kish={part3['kish_duplicate_inflation_factor']:.2f}): "
            f"r=4 contig E3 50k-macroblock median_deff is {barhl2_raw_m4['by_block_size']['50000']['median_deff']:.2f} (raw file order), "
            f"{barhl2_md5_m4['by_block_size']['50000']['median_deff']:.2f} (raw MD5-hash grouped), "
            f"{barhl2_dedup_m4['by_block_size']['50000']['median_deff']:.2f} (dedup file order), and "
            f"{barhl2_dedup_md5_m4['by_block_size']['50000']['median_deff']:.2f} (dedup MD5-hash grouped control)."
        ),
        (
            f"P. falciparum 3D7 5 Mbp (descriptive, signal + residual structure; masking drops "
            f"{100*part4['softmasked_fraction']:.1f}% bases, GC {100*part4['gc_fraction_upper']:.1f}%->{100*part4['gc_fraction_mask']:.1f}%): "
            f"r=4 contig E3 naive lambda_GC {pf_upper_m4['naive']['t2b_lambda_gc']:.1f} (upper) -> "
            f"{pf_mask_m4['naive']['t2b_lambda_gc']:.1f} (mask); 50k BJ lambda_GC={pf_mask_m4['by_block_size']['50000']['t2b_cal_lambda_gc']:.2f} "
            f"({pf_mask_m4['by_block_size']['50000']['t2b_cal_n_rej_holm_05_t']} Holm); "
            f"gc_cmh (k=8, 5k window) lambda_GC={pf_mask_cmh_m4['gc_cmh_lambda_gc']:.2f} ({pf_mask_cmh_m4['gc_cmh_n_rej_holm_05']} Holm) -> "
            f"gc_cmh+BJ50k t_df lambda_GC={pf_mask_cmh_m4['gc_cmh_plus_bj_t_lambda_gc']:.2f} ({pf_mask_cmh_m4['gc_cmh_plus_bj_t_n_rej_holm_05']} Holm)."
        ),
        (
            f"Non-grid-aligned tandem cluster block-size sweep (r=4 contig, 2 Mbp): "
            f"7k clusters [{sweep_7k_str}]; 15k clusters [{sweep_15k_str}]."
        ),
    ]

    payload = {
        "experiment": "S6_repeats_overlap",
        "status": status,
        "runtime_sec": round(elapsed, 3),
        "seeds": {
            "seed_base": SEED_BASE,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
        "parameters": {
            "block_sizes": list(BLOCK_SIZES),
            "n_reps_lattice_null": N_REPS_LAT,
            "n_reps_segdup": N_REPS_SEGDUP,
            "segdup_fwer_cp95_upper_gate": SEGDUP_FWER_CP95_UPPER_GATE,
            "lat_fpr_cp95_upper_gate": LAT_FPR_CP95_UPPER_GATE,
            "pf3d7_slice_bp": 5_000_000,
            "barhl2_path": str(BARHL2_FG_PATH),
            "pf3d7_path": str(PF3D7_FNA_PATH),
        },
        "gates": {
            "r6_aaaa_ok": bool(r6_aaaa_ok),
            "r6_acac_ok": bool(r6_acac_ok),
            "part1b_lattice_300reps_ok": bool(part1b_ok),
            "part1b_by_mask": lat_gate_details,
            "segdup_40rep_m0_0123_t_bj_ok": bool(seg_m0_ok),
            "segdup_40rep_m1_0246_t_bj_ok": bool(seg_m1_ok),
            "cross_seq_dedup_restores_ok": bool(xseq_dedup_ok),
            "iid_deff_ok": bool(iid_ok),
        },
        "recommendations": {
            "default_block_size": 50_000,
            "max_blocks": 256,
            "block_reference": "Student-t_{df_t} (df_t = max(effective_blocks - 1, 1)); warn when effective_blocks < 20 (P3-C1)",
            "selex_amplicon_policy": "dedup_sequences=True + block_jackknife/rao_scott",
            "genome_repeat_policy": "lowercase_policy='mask' (if appropriate for scope; shifts GC) + gc_cmh + block_jackknife/rao_scott",
        },
        "key_findings": key_findings,
        "part1_self_overlap": part1,
        "part2_replicated_segdup_t_vs_normal": part2_rep,
        "part2_synthetic_repeats": part2,
        "part3_barhl2_selex": part3,
        "part4_pfalciparum_3d7": part4,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"[S6] status={status} elapsed={elapsed:.2f}s wrote={OUT_PATH}")
    for kf in key_findings:
        print("  -", kf)


if __name__ == "__main__":
    main()
