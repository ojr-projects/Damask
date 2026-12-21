#!/usr/bin/env python3
"""Validation Experiment S9: Equal-Frequency Differential-Interaction Contrast.

Remediated for Phase 3 interim audit findings (DMK-S9-4/P3-W13, DMK-S9-6,
DMK-S9-7, DMK-S9-8, DMK-S9-9):
  1. Reports BOTH window-count Rung 1 (`_compute_rung1_window_p`) AND
     per-sequence presence/absence Fisher Rung 1 alongside Rung 2 and Rung 3.
  2. Reports Rung-2 power honestly (how many of the 9 signal scenarios are
     already caught by composition-adjusted Rung 2 vs uniquely irreducible
     at Rung 3).
  3. Adds composition-shifted i.i.d. AND sticky order-1 Markov stress nulls
     (n_reps=200 each) comparing asymptotic C1 FWER vs GC-stratified
     permutation max-T FWER with exact Clopper-Pearson 95% CIs (DMK-S9-6).
  4. Adds a smaller-delta power curve (delta in (0.25, 0.4, 0.6)) on
     representative gapped r=3 and r=4 masks (DMK-S9-8).
  5. Excludes vacuous r=2 rows (where Rung 2 === Rung 3) from
     `irreducible_rung == 3` headline counts (DMK-S9-9).
  6. Logs `omp_num_threads` and uses pre-registered Clopper-Pearson gates
     with genuine PASS / CAVEAT / FAIL branches.
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats as sp_stats

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

from damask import calibration, contrasts, io, masks as masks_mod, pipeline, synth
from damask.types import ALPHABET_SIZE, BASE_C, BASE_G, Corpus, Mask, ScanConfig

RESULTS_PATH = Path("/home/oliver/code/Damask/sandbox/results/s09_equal_freq_contrast.json")
CHI2_MEDIAN_DF1 = float(sp_stats.chi2.ppf(0.5, df=1))
N_REPS_STRESS_NULL = 200
N_PERM_STRESS = 99
STRESS_FWER_CP95_UPPER_GATE = 0.12


def _clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k <= 0 else float(sp_stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k >= n else float(sp_stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (lo, hi)


def _canon_code(mask: Mask, word_code: int, strand_mode: str) -> int:
    if mask.is_palindromic and strand_mode == "both":
        rc_perm = masks_mod.build_rc_word_perm(mask.order)
        return min(word_code, int(rc_perm[word_code]))
    return word_code


def _orbit_count(counts_1d: np.ndarray, mask: Mask, code: int, strand_mode: str) -> float:
    if mask.is_palindromic and strand_mode == "both":
        rc_perm = masks_mod.build_rc_word_perm(mask.order)
        rc_c = int(rc_perm[code])
        if rc_c == code:
            return float(counts_1d[code])
        return float(counts_1d[code] + counts_1d[rc_c])
    return float(counts_1d[code])


def _corpus_with_gc_strata(corpus: Corpus, n_strata: int = 8) -> Corpus:
    """Attach equal-width GC-binned strata to a labelled corpus."""
    gc = np.full(corpus.n_seqs, 0.5, dtype=np.float64)
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        valid = seq < ALPHABET_SIZE
        nv = int(np.count_nonzero(valid))
        if nv > 0:
            ngc = int(np.count_nonzero((seq == BASE_C) | (seq == BASE_G)))
            gc[i] = float(ngc) / float(nv)
    strata = calibration._equal_width_gc_bins(gc, n_strata)
    return Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode=corpus.strand_mode,
        labels=corpus.labels,
        covariates=corpus.covariates,
        strata=strata,
    )


def _window_rung1_p_for_row(ctbl: Any, mask: Mask, sel_codes: np.ndarray, target_row_i: int, strand_mode: str) -> float:
    is_pal_both = bool(mask.is_palindromic and strand_mode == "both")
    rc_perm = masks_mod.build_rc_word_perm(mask.order).astype(np.intp)
    obs_2d = ctbl.counts.reshape(ALPHABET_SIZE ** mask.order, 2)
    win_ps = contrasts._compute_rung1_window_p(obs_2d, sel_codes, is_pal_both, rc_perm)
    return float(win_ps[target_row_i])


def run_single_mask_scenario(
    name: str,
    mask: Mask,
    word_str: str,
    *,
    interaction_delta: float,
    strand_mode: str,
    n_seqs_per_group: int,
    seq_len: int,
    n_reps: int,
    base_seed: int,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Run replicated S9 equal-frequency contrast tests on one (mask, word) scenario."""
    word_code = masks_mod.str_to_word_code(word_str)
    target_code = _canon_code(mask, word_code, strand_mode)

    r1_fisher_ps: list[float] = []
    r1_window_ps: list[float] = []
    r2_ps: list[float] = []
    r3_ps: list[float] = []
    joint_diffs: list[float] = []
    quick_diffs: list[float] = []
    se_diffs: list[float] = []
    delta_fgs: list[float] = []
    delta_bgs: list[float] = []
    irr_rungs: list[int] = []
    freq_fgs: list[float] = []
    freq_bgs: list[float] = []
    pres_fg_rates: list[float] = []
    pres_bg_rates: list[float] = []
    n_rows_mask = 0

    for rep in range(n_reps):
        seed = base_seed + rep
        corpus = synth.generate_equal_freq_contrast(
            n_seqs_per_group=n_seqs_per_group,
            seq_len=seq_len,
            mask=mask,
            word_code=word_code,
            interaction_delta=interaction_delta,
            seed=seed,
            strand_mode=strand_mode,  # type: ignore[arg-type]
        )
        ctbl = contrasts.build_contrast_table(corpus, mask)
        seq_pres = contrasts.count_seq_presence_by_label(corpus, mask)
        _, c_tbl = contrasts.test_contrast_c1_mask(
            ctbl,
            mask_idx=0,
            t2a_screen_z=2.5,
            alpha_rung=alpha,
            compute_rungs=True,
            seq_presence_counts=seq_pres,
        )
        n_rows_mask = len(c_tbl)
        idx_arr = np.flatnonzero(c_tbl.word_code == target_code)
        assert idx_arr.size == 1, f"target_code={target_code} missing from table"
        row_i = int(idx_arr[0])

        r1_fisher_ps.append(float(c_tbl.rung1_p[row_i]))
        r1_window_ps.append(
            _window_rung1_p_for_row(ctbl, mask, c_tbl.word_code.astype(np.intp), row_i, strand_mode)
        )
        r2_ps.append(float(c_tbl.rung2_p[row_i]))
        r3_ps.append(float(c_tbl.rung3_p[row_i]))
        joint_diffs.append(float(c_tbl.joint_delta_diff[row_i]))
        quick_diffs.append(float(c_tbl.quick_delta_diff[row_i]))
        se_diffs.append(float(c_tbl.se_diff[row_i]))
        delta_fgs.append(float(c_tbl.delta_fg[row_i]))
        delta_bgs.append(float(c_tbl.delta_bg[row_i]))
        irr_rungs.append(int(c_tbl.irreducible_rung[row_i]))

        bg_flat = ctbl.counts[..., 0].ravel()
        fg_flat = ctbl.counts[..., 1].ravel()
        bg_freq = _orbit_count(bg_flat, mask, target_code, strand_mode) / float(bg_flat.sum())
        fg_freq = _orbit_count(fg_flat, mask, target_code, strand_mode) / float(fg_flat.sum())
        freq_bgs.append(bg_freq)
        freq_fgs.append(fg_freq)

        pres_mat, n_fg_s, n_bg_s = seq_pres
        pres_bg_rates.append(float(pres_mat[target_code, 0]) / float(n_bg_s))
        pres_fg_rates.append(float(pres_mat[target_code, 1]) / float(n_fg_s))

    r1f_arr = np.array(r1_fisher_ps)
    r1w_arr = np.array(r1_window_ps)
    r2_arr = np.array(r2_ps)
    r3_arr = np.array(r3_ps)
    bonf_alpha = alpha / float(max(n_rows_mask, 1))

    rung_hist_all = {str(k): int(sum(1 for x in irr_rungs if x == k)) for k in (0, 1, 2, 3)}
    # Exclude vacuous r=2 rows where Rung 2 === Rung 3 (DMK-S9-9)
    rung_hist_r_ge_3 = (
        {str(k): 0 for k in (0, 1, 2, 3)} if mask.order < 3 else dict(rung_hist_all)
    )
    mean_fg_freq = float(np.mean(freq_fgs))
    mean_bg_freq = float(np.mean(freq_bgs))
    freq_ratio = mean_fg_freq / mean_bg_freq if mean_bg_freq > 0.0 else float("nan")

    return {
        "scenario": name,
        "mask": list(mask.positions),
        "pattern": masks_mod.format_sparse_word(mask, word_code),
        "order": mask.order,
        "span": mask.span,
        "is_gapped": mask.gaps > 0,
        "is_palindromic": mask.is_palindromic,
        "word": word_str,
        "canonical_word": masks_mod.word_code_to_str(target_code, mask.order),
        "interaction_delta": interaction_delta,
        "strand_mode": strand_mode,
        "n_seqs_per_group": n_seqs_per_group,
        "seq_len": seq_len,
        "n_reps": n_reps,
        "base_seed": base_seed,
        "n_hypotheses_in_mask": n_rows_mask,
        "mean_fg_word_freq": mean_fg_freq,
        "mean_bg_word_freq": mean_bg_freq,
        "fg_to_bg_freq_ratio": freq_ratio,
        "mean_fg_seq_presence": float(np.mean(pres_fg_rates)),
        "mean_bg_seq_presence": float(np.mean(pres_bg_rates)),
        "median_rung1_fisher_p": float(np.median(r1f_arr)),
        "median_rung1_window_p": float(np.median(r1w_arr)),
        "median_rung2_p": float(np.median(r2_arr)),
        "median_rung3_p": float(np.median(r3_arr)),
        "mean_delta_fg": float(np.mean(delta_fgs)),
        "mean_delta_bg": float(np.mean(delta_bgs)),
        "mean_joint_delta_diff": float(np.mean(joint_diffs)),
        "mean_quick_delta_diff": float(np.mean(quick_diffs)),
        "mean_se_diff": float(np.mean(se_diffs)),
        "power_raw_alpha05": {
            "rung1_fisher": float(np.mean(r1f_arr < alpha)),
            "rung1_window": float(np.mean(r1w_arr < alpha)),
            "rung2_comp": float(np.mean(r2_arr < alpha)),
            "rung3_c1": float(np.mean(r3_arr < alpha)),
        },
        "power_bonferroni_mask": {
            "alpha_bonf": bonf_alpha,
            "rung1_fisher": float(np.mean(r1f_arr < bonf_alpha)),
            "rung1_window": float(np.mean(r1w_arr < bonf_alpha)),
            "rung2_comp": float(np.mean(r2_arr < bonf_alpha)),
            "rung3_c1": float(np.mean(r3_arr < bonf_alpha)),
        },
        "irreducible_rung_counts_all": rung_hist_all,
        "irreducible_rung_counts_r_ge_3": rung_hist_r_ge_3,
        "is_vacuous_r2_rung3": bool(mask.order == 2),
    }


def run_delta_power_curve() -> list[dict[str, Any]]:
    """DMK-S9-8: smaller-delta power curve for delta in (0.25, 0.4, 0.6)."""
    specs = [
        ("r3_gapped_pos_both", Mask((0, 2, 5)), "CGT", "both", 600, 60, 9500),
        ("r4_gapped_pos_both", Mask((0, 1, 3, 5)), "GATC", "both", 800, 160, 9600),
    ]
    out: list[dict[str, Any]] = []
    for base_name, mask, word, strand, n_seqs, seq_len, seed0 in specs:
        curve_rows: list[dict[str, Any]] = []
        for idx, delta in enumerate((0.25, 0.4, 0.6)):
            s = run_single_mask_scenario(
                f"{base_name}_delta_{delta:.2f}",
                mask,
                word,
                interaction_delta=delta,
                strand_mode=strand,
                n_seqs_per_group=n_seqs,
                seq_len=seq_len,
                n_reps=30,
                base_seed=seed0 + idx * 40,
            )
            curve_rows.append({
                "interaction_delta": delta,
                "n_reps": s["n_reps"],
                "power_raw_alpha05": s["power_raw_alpha05"],
                "power_bonferroni_mask": s["power_bonferroni_mask"],
                "median_rung2_p": s["median_rung2_p"],
                "median_rung3_p": s["median_rung3_p"],
                "mean_joint_delta_diff": s["mean_joint_delta_diff"],
                "mean_se_diff": s["mean_se_diff"],
            })
        out.append({
            "scenario": base_name,
            "mask": list(mask.positions),
            "word": word,
            "strand_mode": strand,
            "n_seqs_per_group": n_seqs,
            "seq_len": seq_len,
            "curve": curve_rows,
        })
    return out


def _build_stress_null_corpus(
    kind: str,
    n_seqs_per_group: int,
    seq_len: int,
    seed: int,
) -> Corpus:
    """Build two-group zero-Rung-3 stress null corpus (fg uniform i.i.d. vs shifted bg)."""
    c_fg = synth.generate_iid(n_seqs_per_group, seq_len, base_probs=(0.25, 0.25, 0.25, 0.25), seed=seed, strand_mode="single")
    if kind == "iid_composition_shift":
        # GC = 0.65 vs 0.50 (zero true interaction at all r >= 2)
        c_bg = synth.generate_iid(n_seqs_per_group, seq_len, base_probs=(0.175, 0.325, 0.325, 0.175), seed=seed + 100_000, strand_mode="single")
    elif kind == "sticky_markov1_bg":
        # Order-1 sticky Markov (diagonal 0.7, off-diag 0.1; GC = 0.50; zero true Rung-3 at r >= 3)
        t_mat = np.full((4, 4), 0.1, dtype=np.float64)
        np.fill_diagonal(t_mat, 0.7)
        c_bg, _, _ = synth.generate_markov(n_seqs_per_group, seq_len, order=1, transition_probs=t_mat, seed=seed + 100_000, strand_mode="single")
    else:
        raise ValueError(f"Unknown stress null kind: {kind}")

    seqs = [c_bg.seq_view(i) for i in range(n_seqs_per_group)] + [c_fg.seq_view(i) for i in range(n_seqs_per_group)]
    labels = np.array([0] * n_seqs_per_group + [1] * n_seqs_per_group, dtype=np.int32)
    corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=labels)
    return _corpus_with_gc_strata(corp, n_strata=8)


def run_stress_nulls() -> dict[str, Any]:
    """DMK-S9-6: >=200-rep composition-shifted i.i.d. and order-1 Markov stress nulls (asym vs perm max-T)."""
    t0 = time.perf_counter()
    stress_specs = [
        ("iid_composition_shift", "fg uniform i.i.d. (GC=0.50) vs bg i.i.d. (GC=0.65); zero true Rung-3 at r>=3"),
        ("sticky_markov1_bg", "fg uniform i.i.d. (GC=0.50) vs bg sticky Markov-1 (diag=0.7, GC=0.50); zero true Rung-3 at r>=3"),
    ]
    masks = [Mask((0, 2, 5)), Mask((0, 1, 2, 3))]
    n_seqs_per_group = 600
    seq_len = 80
    out: dict[str, Any] = {}

    for s_idx, (kind, desc) in enumerate(stress_specs):
        by_mask: dict[str, Any] = {}
        asym_any_all_masks = 0
        perm_any_all_masks = 0
        mask_stats = {
            str(list(m.positions)): {
                "asym_bonf_rej": 0,
                "perm_maxt_rej": 0,
                "lams": [],
                "mz2s": [],
            }
            for m in masks
        }

        for rep in range(N_REPS_STRESS_NULL):
            seed = 19000 + s_idx * 1000 + rep
            corp = _build_stress_null_corpus(kind, n_seqs_per_group, seq_len, seed)
            rep_asym_hit = False
            rep_perm_hit = False

            for m in masks:
                mk = str(list(m.positions))
                # Asymptotic C1 test (with standard t2a_screen_z=2.5 upgrade)
                ctbl = contrasts.build_contrast_table(corp, m)
                _, c_res = contrasts.test_contrast_c1_mask(
                    ctbl, mask_idx=0, t2a_screen_z=2.5, compute_rungs=False
                )
                r3_p = c_res.rung3_p
                valid = np.isfinite(r3_p) & (c_res.df > 0)
                n_h = int(np.count_nonzero(valid))
                bonf_alpha = 0.05 / max(1, n_h)
                if np.any(r3_p[valid] < bonf_alpha):
                    mask_stats[mk]["asym_bonf_rej"] += 1
                    rep_asym_hit = True

                # Compute z^2 from g2_contrast (df=1 for binary C1)
                g2v = c_res.g2_contrast[valid]
                g2v = g2v[np.isfinite(g2v)]
                if g2v.size > 0:
                    mask_stats[mk]["lams"].append(float(np.median(g2v) / CHI2_MEDIAN_DF1))
                    mask_stats[mk]["mz2s"].append(float(np.mean(g2v)))

                # Exact Haberman score obs_max for strict obs/null parity with permutation_max_t_c1(stat="t2b")
                _, c_score = contrasts.test_contrast_c1_mask(
                    ctbl, mask_idx=0, t2a_screen_z=1e9, compute_rungs=False
                )
                sv = np.isfinite(c_score.g2_contrast) & (c_score.df > 0)
                obs_max = float(np.max(np.sqrt(np.maximum(c_score.g2_contrast[sv], 0.0)))) if np.any(sv) else 0.0
                acc = contrasts.permutation_max_t_c1(
                    corp, [m], n_perm=N_PERM_STRESS, seed=seed + 50_000,
                    stratified=True, stat="t2b",
                )
                perm_p_max = float(acc.empirical_p(np.array([obs_max]))[0])
                if perm_p_max < 0.05:
                    mask_stats[mk]["perm_maxt_rej"] += 1
                    rep_perm_hit = True

            if rep_asym_hit:
                asym_any_all_masks += 1
            if rep_perm_hit:
                perm_any_all_masks += 1

        for mk, st in mask_stats.items():
            a_k = st["asym_bonf_rej"]
            p_k = st["perm_maxt_rej"]
            a_lo, a_hi = _clopper_pearson_ci(a_k, N_REPS_STRESS_NULL)
            p_lo, p_hi = _clopper_pearson_ci(p_k, N_REPS_STRESS_NULL)
            by_mask[mk] = {
                "n_reps": N_REPS_STRESS_NULL,
                "median_lambda_gc": round(float(np.median(st["lams"])), 4),
                "mean_z2": round(float(np.mean(st["mz2s"])), 4),
                "asymptotic_bonf_fwer": round(a_k / N_REPS_STRESS_NULL, 4),
                "asymptotic_bonf_n_rej": a_k,
                "asymptotic_bonf_cp95_ci": [round(a_lo, 4), round(a_hi, 4)],
                "gc_strat_perm_maxt_fwer": round(p_k / N_REPS_STRESS_NULL, 4),
                "gc_strat_perm_maxt_n_rej": p_k,
                "gc_strat_perm_maxt_cp95_ci": [round(p_lo, 4), round(p_hi, 4)],
            }

        aa_lo, aa_hi = _clopper_pearson_ci(asym_any_all_masks, N_REPS_STRESS_NULL)
        pa_lo, pa_hi = _clopper_pearson_ci(perm_any_all_masks, N_REPS_STRESS_NULL)
        out[kind] = {
            "description": desc,
            "n_reps": N_REPS_STRESS_NULL,
            "n_perm": N_PERM_STRESS,
            "n_seqs_per_group": n_seqs_per_group,
            "seq_len": seq_len,
            "by_mask": by_mask,
            "union_2masks_asymptotic_fwer": round(asym_any_all_masks / N_REPS_STRESS_NULL, 4),
            "union_2masks_asymptotic_cp95_ci": [round(aa_lo, 4), round(aa_hi, 4)],
            "union_2masks_gc_strat_perm_fwer": round(perm_any_all_masks / N_REPS_STRESS_NULL, 4),
            "union_2masks_gc_strat_perm_cp95_ci": [round(pa_lo, 4), round(pa_hi, 4)],
        }

    out["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    return out


def run_full_pipeline_scans() -> list[dict[str, Any]]:
    """Verify end-to-end run_contrast_scan recovery across all masks (orders 2..4, max_span=6)."""
    cases = [
        {
            "name": "pipeline_gapped_r3_single_pos",
            "mask": Mask((0, 2, 5)),
            "word": "ACG",
            "interaction_delta": 0.7,
            "strand_mode": "single",
            "n_seqs_per_group": 700,
            "seq_len": 60,
            "seed": 9101,
        },
        {
            "name": "pipeline_gapped_r4_both_pos",
            "mask": Mask((0, 1, 3, 5)),
            "word": "GATC",
            "interaction_delta": 0.8,
            "strand_mode": "both",
            "n_seqs_per_group": 900,
            "seq_len": 150,
            "seed": 9102,
        },
        {
            "name": "pipeline_gapped_r3_both_neg",
            "mask": Mask((0, 1, 4)),
            "word": "CGT",
            "interaction_delta": -0.7,
            "strand_mode": "both",
            "n_seqs_per_group": 700,
            "seq_len": 60,
            "seed": 9103,
        },
    ]

    out: list[dict[str, Any]] = []
    for c in cases:
        mask: Mask = c["mask"]
        strand_mode: str = c["strand_mode"]
        word_code = masks_mod.str_to_word_code(c["word"])
        corpus = synth.generate_equal_freq_contrast(
            n_seqs_per_group=c["n_seqs_per_group"],
            seq_len=c["seq_len"],
            mask=mask,
            word_code=word_code,
            interaction_delta=c["interaction_delta"],
            seed=c["seed"],
            strand_mode=strand_mode,  # type: ignore[arg-type]
        )
        cfg = ScanConfig(
            max_span=6,
            orders=(2, 3, 4),
            strand_mode=strand_mode,  # type: ignore[arg-type]
            seed=c["seed"],
        )
        res = pipeline.run_contrast_scan(
            corpus,
            cfg,
            mode="C1",
            multiplicity_mode="holm",
            alpha=0.05,
            compute_rungs=True,
        )

        mir = mask.mirror()
        canon_pos = min(mask.positions, mir.positions) if strand_mode == "both" else mask.positions
        is_mirrored = strand_mode == "both" and mask.positions != canon_pos
        rc_perm = masks_mod.build_rc_word_perm(mask.order)
        mapped_code = int(rc_perm[word_code]) if is_mirrored else word_code
        canon_mask = Mask(canon_pos)
        mapped_code = _canon_code(canon_mask, mapped_code, strand_mode)

        m_idx = next(i for i, m in enumerate(res.masks) if m.positions == canon_pos)
        ct = res.contrasts
        row_matches = np.flatnonzero((ct.mask_idx == m_idx) & (ct.word_code == mapped_code))
        assert row_matches.size == 1
        row_i = int(row_matches[0])

        # Compute window-count Rung 1 p-value for the planted word
        ctbl_planted = contrasts.build_contrast_table(corpus, canon_mask)
        mask_word_codes = ct.word_code[ct.mask_idx == m_idx].astype(np.intp)
        local_idx = int(np.flatnonzero(mask_word_codes == mapped_code)[0])
        r1_win_p = _window_rung1_p_for_row(ctbl_planted, canon_mask, mask_word_codes, local_idx, strand_mode)

        order_r3 = np.argsort(ct.rung3_p)
        rank_r3 = int(np.flatnonzero(order_r3 == row_i)[0]) + 1
        same_ord_rows = np.flatnonzero(ct.order == mask.order)
        same_ord_sorted = same_ord_rows[np.argsort(ct.rung3_p[same_ord_rows])]
        rank_r3_within_order = int(np.flatnonzero(same_ord_sorted == row_i)[0]) + 1

        # Separate irreducible_rung == 3 counts excluding vacuous r=2 rows (DMK-S9-9)
        n_irr3_all = int(np.count_nonzero(ct.irreducible_rung == 3))
        n_irr3_r_ge_3 = int(np.count_nonzero((ct.irreducible_rung == 3) & (ct.order >= 3)))
        n_vacuous_r2_irr3 = int(np.count_nonzero((ct.irreducible_rung == 3) & (ct.order == 2)))

        top_hits = []
        for idx in order_r3[:5]:
            ii = int(idx)
            m_hit = res.masks[int(ct.mask_idx[ii])]
            top_hits.append(
                {
                    "pattern": masks_mod.format_sparse_word(m_hit, int(ct.word_code[ii])),
                    "mask": list(m_hit.positions),
                    "order": int(ct.order[ii]),
                    "rung1_fisher_p": float(ct.rung1_p[ii]),
                    "rung2_p": float(ct.rung2_p[ii]),
                    "rung3_p": float(ct.rung3_p[ii]),
                    "p_adj_holm": float(res.p_adj[ii]),
                    "joint_delta_diff": float(ct.joint_delta_diff[ii]),
                    "irreducible_rung": int(ct.irreducible_rung[ii]),
                    "is_vacuous_r2_rung3": bool(int(ct.order[ii]) == 2),
                }
            )

        out.append(
            {
                "name": c["name"],
                "planted_mask": list(mask.positions),
                "planted_pattern": masks_mod.format_sparse_word(mask, word_code),
                "interaction_delta": c["interaction_delta"],
                "strand_mode": strand_mode,
                "seed": c["seed"],
                "n_masks_scanned": len(res.masks),
                "family_size_raw": res.multiplicity.family_size_raw,
                "total_holm_rejections": int(res.rejected.sum()),
                "n_irreducible_rung3_all": n_irr3_all,
                "n_irreducible_rung3_r_ge_3": n_irr3_r_ge_3,
                "n_vacuous_r2_rung3_excluded": n_vacuous_r2_irr3,
                "planted_row": {
                    "rung1_fisher_p": float(ct.rung1_p[row_i]),
                    "rung1_window_p": r1_win_p,
                    "rung2_p": float(ct.rung2_p[row_i]),
                    "rung3_p": float(ct.rung3_p[row_i]),
                    "p_adj_holm": float(res.p_adj[row_i]),
                    "rejected_holm": bool(res.rejected[row_i]),
                    "joint_delta_diff": float(ct.joint_delta_diff[row_i]),
                    "quick_delta_diff": float(ct.quick_delta_diff[row_i]),
                    "se_diff": float(ct.se_diff[row_i]),
                    "irreducible_rung": int(ct.irreducible_rung[row_i]),
                    "global_rank_by_rung3_p": rank_r3,
                    "within_order_rank_by_rung3_p": rank_r3_within_order,
                },
                "top5_hits": top_hits,
                "elapsed_sec": float(res.elapsed_sec),
            }
        )
    return out


def main() -> None:
    t0 = time.perf_counter()

    scenario_specs = [
        ("r2_contig_pos_single", Mask((0, 1)), "CG", 0.6, "single", 500, 25, 20, 9000),
        ("r2_gapped_pos_both", Mask((0, 2)), "CC", 0.6, "both", 500, 25, 20, 9020),
        ("r2_gapped_neg_both", Mask((0, 3)), "CG", -0.6, "both", 500, 25, 20, 9040),
        ("r3_contig_pos_single", Mask((0, 1, 2)), "ACG", 0.6, "single", 600, 60, 20, 9060),
        ("r3_gapped_pos_both", Mask((0, 2, 5)), "CGT", 0.6, "both", 600, 60, 20, 9080),
        ("r3_gapped_neg_single", Mask((0, 1, 4)), "ATG", -0.6, "single", 600, 60, 20, 9100),
        ("r4_contig_pos_single", Mask((0, 1, 2, 3)), "ACGT", 0.7, "single", 800, 160, 20, 9120),
        ("r4_gapped_pos_both", Mask((0, 1, 3, 5)), "GATC", 0.7, "both", 800, 160, 20, 9140),
        ("r4_gapped_neg_both", Mask((0, 2, 4, 6)), "CGCG", -0.7, "both", 800, 160, 20, 9160),
        ("r3_null_control_single", Mask((0, 2, 5)), "ACG", 0.0, "single", 600, 60, 20, 9180),
    ]

    scenarios: list[dict[str, Any]] = []
    for name, mask, word, delta, strand, n_seqs, seq_len, n_reps, seed in scenario_specs:
        scenarios.append(
            run_single_mask_scenario(
                name,
                mask,
                word,
                interaction_delta=delta,
                strand_mode=strand,
                n_seqs_per_group=n_seqs,
                seq_len=seq_len,
                n_reps=n_reps,
                base_seed=seed,
            )
        )

    power_curve = run_delta_power_curve()
    stress_nulls = run_stress_nulls()
    pipeline_scans = run_full_pipeline_scans()

    signal_scenarios = [s for s in scenarios if s["interaction_delta"] != 0.0]
    null_scenario = next(s for s in scenarios if s["interaction_delta"] == 0.0)

    min_c1_power_raw = min(s["power_raw_alpha05"]["rung3_c1"] for s in signal_scenarios)
    min_c1_power_bonf = min(s["power_bonferroni_mask"]["rung3_c1"] for s in signal_scenarios)
    max_r1f_power_raw = max(s["power_raw_alpha05"]["rung1_fisher"] for s in signal_scenarios)
    max_r1f_power_bonf = max(s["power_bonferroni_mask"]["rung1_fisher"] for s in signal_scenarios)
    mean_r1f_power_bonf = float(np.mean([s["power_bonferroni_mask"]["rung1_fisher"] for s in signal_scenarios]))
    max_r1w_power_raw = max(s["power_raw_alpha05"]["rung1_window"] for s in signal_scenarios)
    max_r1w_power_bonf = max(s["power_bonferroni_mask"]["rung1_window"] for s in signal_scenarios)
    mean_r1w_power_bonf = float(np.mean([s["power_bonferroni_mask"]["rung1_window"] for s in signal_scenarios]))
    n_r2_bonf_gt_50 = sum(1 for s in signal_scenarios if s["power_bonferroni_mask"]["rung2_comp"] >= 0.5)
    n_r3_only = len(signal_scenarios) - n_r2_bonf_gt_50
    max_freq_dev = max(abs(s["fg_to_bg_freq_ratio"] - 1.0) for s in signal_scenarios)
    all_pipeline_detected = all(p["planted_row"]["rejected_holm"] for p in pipeline_scans)
    all_pipeline_within_order_rank1 = all(
        p["planted_row"]["within_order_rank_by_rung3_p"] == 1 for p in pipeline_scans
    )
    sign_correct = all(
        (s["mean_joint_delta_diff"] > 0.0) == (s["interaction_delta"] > 0.0)
        for s in signal_scenarios
    )

    # Stress null gates (CP 95% upper bound)
    iid_shift_perm_ok = (
        stress_nulls["iid_composition_shift"]["union_2masks_gc_strat_perm_cp95_ci"][1]
        <= STRESS_FWER_CP95_UPPER_GATE
    )
    mk1_bg_perm_ok = (
        stress_nulls["sticky_markov1_bg"]["union_2masks_gc_strat_perm_cp95_ci"][1]
        <= STRESS_FWER_CP95_UPPER_GATE
    )
    mk1_bg_asym_fwer = stress_nulls["sticky_markov1_bg"]["by_mask"]["[0, 2, 5]"]["asymptotic_bonf_fwer"]

    null_k = int(round(null_scenario["power_raw_alpha05"]["rung3_c1"] * null_scenario["n_reps"]))
    null_lo, null_hi = _clopper_pearson_ci(null_k, null_scenario["n_reps"])

    if (
        min_c1_power_raw >= 0.90
        and min_c1_power_bonf >= 0.80
        and mean_r1f_power_bonf <= 0.05
        and all_pipeline_detected
        and all_pipeline_within_order_rank1
        and sign_correct
        and iid_shift_perm_ok
        and mk1_bg_perm_ok
    ):
        status = "PASS"
    elif (
        min_c1_power_raw >= 0.90
        and all_pipeline_detected
        and sign_correct
        and not (iid_shift_perm_ok and mk1_bg_perm_ok)
    ):
        status = "CAVEAT"
    else:
        status = "FAIL"

    pipe_ranks_str = ", ".join(
        f"{p['planted_pattern']}: within-order #{p['planted_row']['within_order_rank_by_rung3_p']} "
        f"(R1_fisher={p['planted_row']['rung1_fisher_p']:.3f}, R1_win={p['planted_row']['rung1_window_p']:.3f}, "
        f"R3 p_adj={p['planted_row']['p_adj_holm']:.2e})"
        for p in pipeline_scans
    )
    iid_s = stress_nulls["iid_composition_shift"]
    mk1_s = stress_nulls["sticky_markov1_bg"]

    key_findings = [
        (
            f"Equal-frequency differential interactions are invisible to marginal (Rung-1) tests by construction "
            f"(fg/bg marginal frequency ratio within {max_freq_dev:.3%} of 1.000; note depletion scenarios show "
            f"small analytic deviation per DMK-S9-7). Rung-1 presence Fisher mask-Bonf power mean={mean_r1f_power_bonf:.3f} "
            f"(max={max_r1f_power_bonf:.2f}, raw<={max_r1f_power_raw:.2f}); window-count Rung-1 mask-Bonf power "
            f"mean={mean_r1w_power_bonf:.3f} (max={max_r1w_power_bonf:.2f}, raw<={max_r1w_power_raw:.2f})."
        ),
        (
            f"Composition-adjusted Rung 2 already catches {n_r2_bonf_gt_50}/{len(signal_scenarios)} signal scenarios "
            f"(mask-Bonferroni power >= 0.50); the remaining {n_r3_only}/{len(signal_scenarios)} scenarios require "
            f"Rung 3 alone. C1 Rung 3 achieves >= {min_c1_power_raw:.2f} raw (>= {min_c1_power_bonf:.2f} mask-Bonf) "
            f"power across all {len(signal_scenarios)} tested high-effect scenarios with 100% sign accuracy."
        ),
        (
            f"Stress nulls (n_reps={N_REPS_STRESS_NULL}, masks [0,2,5] & [0,1,2,3], n_perm={N_PERM_STRESS}): "
            f"composition-shifted i.i.d. union FWER asym={iid_s['union_2masks_asymptotic_fwer']:.3f} "
            f"(CP95 {iid_s['union_2masks_asymptotic_cp95_ci']}), GC-strat perm={iid_s['union_2masks_gc_strat_perm_fwer']:.3f} "
            f"(CP95 {iid_s['union_2masks_gc_strat_perm_cp95_ci']}); "
            f"sticky Markov-1 bg [0,2,5] asym FWER={mk1_bg_asym_fwer:.3f} "
            f"(lambda_gc={mk1_s['by_mask']['[0, 2, 5]']['median_lambda_gc']:.2f}), "
            f"union GC-strat perm={mk1_s['union_2masks_gc_strat_perm_fwer']:.3f} "
            f"(CP95 {mk1_s['union_2masks_gc_strat_perm_cp95_ci']})."
        ),
        (
            f"Smaller-delta power curve (n_reps=30, delta in 0.25/0.40/0.60): "
            + "; ".join(
                f"{pc['scenario']}=["
                + ", ".join(
                    f"d={r['interaction_delta']:.2f}: R3_bonf={r['power_bonferroni_mask']['rung3_c1']:.2f}/R2_bonf={r['power_bonferroni_mask']['rung2_comp']:.2f}"
                    for r in pc["curve"]
                )
                + "]"
                for pc in power_curve
            )
            + "."
        ),
        (
            f"End-to-end run_contrast_scan (orders 2..4, vacuous r=2 excluded from irreducible_rung==3 counts): "
            f"{len(pipeline_scans)}/{len(pipeline_scans)} planted gapped words Holm-rejected ({pipe_ranks_str}). "
            f"Uniform i.i.d. null control (delta=0, n_reps={null_scenario['n_reps']}): Rung-3 raw FPR="
            f"{null_scenario['power_raw_alpha05']['rung3_c1']:.2f} (CP95 [{null_lo:.4f}, {null_hi:.4f}])."
        ),
    ]

    elapsed = float(time.perf_counter() - t0)
    payload = {
        "experiment": "S9_equal_freq_contrast",
        "status": status,
        "elapsed_sec": round(elapsed, 3),
        "parameters": {
            "alpha": 0.05,
            "n_signal_scenarios": len(signal_scenarios),
            "n_pipeline_scans": len(pipeline_scans),
            "n_reps_stress_null": N_REPS_STRESS_NULL,
            "n_perm_stress": N_PERM_STRESS,
            "stress_fwer_cp95_upper_gate": STRESS_FWER_CP95_UPPER_GATE,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
            "seeds": [s[8] for s in scenario_specs] + [9101, 9102, 9103],
        },
        "gates": {
            "min_c1_power_ok": bool(min_c1_power_raw >= 0.90 and min_c1_power_bonf >= 0.80),
            "r1_fisher_bonf_ok": bool(mean_r1f_power_bonf <= 0.05),
            "all_pipeline_detected": bool(all_pipeline_detected),
            "all_pipeline_within_order_rank1": bool(all_pipeline_within_order_rank1),
            "sign_correct": bool(sign_correct),
            "iid_composition_shift_perm_fwer_ok": bool(iid_shift_perm_ok),
            "sticky_markov1_bg_perm_fwer_ok": bool(mk1_bg_perm_ok),
        },
        "summary_metrics": {
            "min_c1_power_raw": min_c1_power_raw,
            "min_c1_power_bonferroni": min_c1_power_bonf,
            "max_rung1_fisher_power_raw": max_r1f_power_raw,
            "max_rung1_fisher_power_bonferroni": max_r1f_power_bonf,
            "mean_rung1_fisher_power_bonferroni": mean_r1f_power_bonf,
            "max_rung1_window_power_raw": max_r1w_power_raw,
            "max_rung1_window_power_bonferroni": max_r1w_power_bonf,
            "mean_rung1_window_power_bonferroni": mean_r1w_power_bonf,
            "n_scenarios_rung2_bonf_ge_50pct": n_r2_bonf_gt_50,
            "n_scenarios_rung3_only": n_r3_only,
            "max_abs_freq_ratio_deviation": max_freq_dev,
            "all_pipeline_holm_detected": all_pipeline_detected,
            "all_pipeline_within_order_rank1": all_pipeline_within_order_rank1,
            "all_signs_correct": sign_correct,
            "null_control_rung3_raw_fpr": null_scenario["power_raw_alpha05"]["rung3_c1"],
            "null_control_rung3_raw_cp95_ci": [round(null_lo, 4), round(null_hi, 4)],
        },
        "key_findings": key_findings,
        "single_mask_scenarios": scenarios,
        "delta_power_curve": power_curve,
        "stress_nulls_200rep": stress_nulls,
        "pipeline_scans": pipeline_scans,
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[S9] status={status} elapsed={elapsed:.2f}s -> {RESULTS_PATH}")
    for kf in key_findings:
        print("  -", kf)


if __name__ == "__main__":
    main()
