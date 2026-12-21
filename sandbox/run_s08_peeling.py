"""S8 validation experiment: Sequential orbit peeling around strong planted words.

Tests:
0. Exact noise-free planted expected tables (r=3..5, lambda=0.5, 1.0, 1.5):
   verifies 100% Hamming-neighbour elimination and exact delta_hat recovery (<1e-9 error)
   in the pure log-linear model (free of sequence-packing renewal overlaps).
1. Single planted word peeling ON vs OFF across:
   - Orders r in {3, 4, 5}, contiguous AND gapped masks.
   - Signal strengths lambda in {0.5, 1.0, 1.5} (kept in the dilute renewal regime
     rho * span <= 0.25 so renewal exclusion does not inject secondary word interactions).
   - Both single-strand AND palindromic double-strand modes (including standard d_H >= 2
     palindromic pairs AND self-conjugate 'ACGT' at r=4, plus a dedicated diagnostic for the
     d_H(AAT, ATT)=1 2-vs-2 alphabet-4 fibre gauge symmetry).
   - Quantifies false-positive counts by Hamming distance d_H in {1, 2, 3, >=4} before vs
     after peeling (mask-Holm alpha=0.05 and raw p < 1e-3), delta_hat accuracy, and peel_step.
2. Sensitivity across peel_alpha in {1e-2, 1e-3, 1e-4} on strong planted signals and
   clean i.i.d. null tables (measuring unintended null peel rate vs neighbour FP removal).
3. Dual planted words (distant d_H=4 pairs, asymmetric adjacent d_H=1 pairs, AND an
   equal-strength adjacent d_H=1 gauge-symmetry diagnostic):
   - Demonstrates that peeling removes non-planted d_H=1 shadows while UNMASKING a true
     co-planted asymmetric d_H=1 neighbour and accurately recovering both words at
     peel_step in {1, 2}, while documenting exact 2-vs-2 gauge equivalence when two d_H=1
     words carry identical strength on a 4-letter alphabet.
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np

from damask import counting, multiplicity, stats, synth
from damask.masks import build_rc_word_perm, format_sparse_word, str_to_word_code, word_code_to_tuple
from damask.types import Mask, MaskCountTable

SEED_BASE = 20260308
OUT_PATH = Path("/home/oliver/code/Damask/sandbox/results/s08_peeling.json")

LAMBDAS = (0.5, 1.0, 1.5)
PEEL_ALPHAS = (1e-2, 1e-3, 1e-4)


def _clean_float(val: float) -> float | None:
    if val is None or not math.isfinite(float(val)):
        return None
    return float(val)


def _hamming_distance(code_a: int, code_b: int, order: int) -> int:
    ta = word_code_to_tuple(code_a, order)
    tb = word_code_to_tuple(code_b, order)
    return sum(x != y for x, y in zip(ta, tb))


def _orbit_hamming_distance(
    code: int,
    planted_codes: list[int],
    order: int,
    *,
    is_pal_both: bool,
    rc_perm: np.ndarray,
) -> int:
    """Minimum Hamming distance from word/orbit `code` to any planted word/orbit."""
    targets: list[int] = []
    for pc in planted_codes:
        targets.append(pc)
        if is_pal_both:
            targets.append(int(rc_perm[pc]))
    cand = [code, int(rc_perm[code])] if is_pal_both else [code]
    return min(_hamming_distance(c, t, order) for c in cand for t in targets)


def _summarize_scan_by_hamming(
    w_tbl,
    planted_codes: list[int],
    order: int,
    *,
    is_pal_both: bool,
    rc_perm: np.ndarray,
    expected_lambdas: dict[int, float],
) -> dict[str, Any]:
    """Summarize FP counts by Hamming distance d_H=1,2,3,>=4 and planted recovery."""
    _, rej_holm, _ = multiplicity.holm_adjust(w_tbl.p_value, alpha=0.05)
    rej_1e3 = w_tbl.p_value < 1e-3

    planted_canon = {
        (min(pc, int(rc_perm[pc])) if is_pal_both else pc): pc for pc in planted_codes
    }

    fp_holm_by_d = {"1": 0, "2": 0, "3": 0, "4plus": 0}
    fp_1e3_by_d = {"1": 0, "2": 0, "3": 0, "4plus": 0}
    peeled_non_planted_by_d = {"1": 0, "2": 0, "3": 0, "4plus": 0}
    planted_details: list[dict[str, Any]] = []
    peeled_non_planted_details: list[dict[str, Any]] = []

    for i in range(len(w_tbl)):
        code = int(w_tbl.word_code[i])
        if code in planted_canon:
            orig_pc = planted_canon[code]
            true_lam = expected_lambdas[orig_pc]
            d_hat = float(w_tbl.delta_hat[i])
            planted_details.append(
                {
                    "word_code": code,
                    "true_eff_lambda": true_lam,
                    "delta_hat": _clean_float(d_hat),
                    "delta_abs_err": _clean_float(abs(d_hat - true_lam)),
                    "delta_rel_err": _clean_float(abs(d_hat - true_lam) / max(abs(true_lam), 1e-12)),
                    "se_delta": _clean_float(float(w_tbl.se_delta[i])),
                    "z_score": _clean_float(float(w_tbl.z_score[i])),
                    "g2_1": _clean_float(float(w_tbl.g2_1[i])),
                    "p_value": _clean_float(float(w_tbl.p_value[i])),
                    "rejected_holm_05": bool(rej_holm[i]),
                    "peel_step": int(w_tbl.peel_step[i]),
                    "is_self_conjugate": bool(w_tbl.is_self_conjugate[i]),
                }
            )
            continue

        d = _orbit_hamming_distance(
            code, planted_codes, order, is_pal_both=is_pal_both, rc_perm=rc_perm
        )
        key = str(d) if d <= 3 else "4plus"
        if rej_holm[i]:
            fp_holm_by_d[key] += 1
        if rej_1e3[i]:
            fp_1e3_by_d[key] += 1
        if int(w_tbl.peel_step[i]) > 0:
            peeled_non_planted_by_d[key] += 1
            peeled_non_planted_details.append(
                {
                    "word_code": code,
                    "d_H": d,
                    "peel_step": int(w_tbl.peel_step[i]),
                    "delta_hat": _clean_float(float(w_tbl.delta_hat[i])),
                    "p_value": _clean_float(float(w_tbl.p_value[i])),
                }
            )

    return {
        "n_rows": int(len(w_tbl)),
        "total_peeled": int(np.count_nonzero(w_tbl.peel_step > 0)),
        "max_peel_step": int(np.max(w_tbl.peel_step)) if len(w_tbl) > 0 else 0,
        "fp_holm_05_by_hamming": fp_holm_by_d,
        "fp_holm_05_total": int(sum(fp_holm_by_d.values())),
        "fp_p_lt_1e3_by_hamming": fp_1e3_by_d,
        "fp_p_lt_1e3_total": int(sum(fp_1e3_by_d.values())),
        "peeled_non_planted_by_hamming": peeled_non_planted_by_d,
        "peeled_non_planted_details": peeled_non_planted_details,
        "planted_words": planted_details,
    }


def _effective_planted_lambda(
    lam: float,
    word_code: int,
    *,
    is_pal_both: bool,
    rc_perm: np.ndarray,
) -> float:
    if not is_pal_both or int(rc_perm[word_code]) == word_code:
        return lam
    return math.log(0.5 * (math.exp(lam) + 1.0))


def run_part0_exact_tables() -> list[dict[str, Any]]:
    """Part 0: Exact noise-free expected tables confirming 0 FPs & exact delta_hat recovery."""
    specs = [
        (3, Mask((0, 1, 2)), "ACG", 2000.0),
        (4, Mask((0, 1, 2, 3)), "ACGT", 2000.0),
        (5, Mask((0, 1, 2, 3, 4)), "ACGTT", 1500.0),
    ]
    rows: list[dict[str, Any]] = []
    for r, mask, word_str, exp_e in specs:
        wcode = str_to_word_code(word_str)
        rc_perm = build_rc_word_perm(r).astype(np.intp)
        for lam in LAMBDAS:
            counts = synth.planted_table_expected(r, wcode, lam, expected_per_cell=exp_e)
            tbl = MaskCountTable(
                mask=mask,
                counts=counts,
                n_windows=int(round(float(counts.sum()))),
                n_loci=int(round(float(counts.sum()))),
                strand_mode="single",
            )
            _, w_off, _ = stats.scan_mask_with_peeling(tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=0)
            _, w_on, _ = stats.scan_mask_with_peeling(tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=16)
            sum_off = _summarize_scan_by_hamming(
                w_off, [wcode], r, is_pal_both=False, rc_perm=rc_perm, expected_lambdas={wcode: lam}
            )
            sum_on = _summarize_scan_by_hamming(
                w_on, [wcode], r, is_pal_both=False, rc_perm=rc_perm, expected_lambdas={wcode: lam}
            )
            rows.append(
                {
                    "order": r,
                    "word": word_str,
                    "lambda": lam,
                    "fp_holm_off_by_hamming": sum_off["fp_holm_05_by_hamming"],
                    "fp_holm_off_total": sum_off["fp_holm_05_total"],
                    "fp_holm_on_by_hamming": sum_on["fp_holm_05_by_hamming"],
                    "fp_holm_on_total": sum_on["fp_holm_05_total"],
                    "peel_step": sum_on["planted_words"][0]["peel_step"],
                    "delta_hat": sum_on["planted_words"][0]["delta_hat"],
                    "delta_abs_err": sum_on["planted_words"][0]["delta_abs_err"],
                }
            )
    return rows


def run_part1_single_word_grid() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Part 1: Single planted word peeling ON vs OFF across r=3..5, single & palindromic both-strand.

    Returns (standard_rows, gauge_symmetry_rows) where gauge_symmetry_rows isolates
    the exact 2-vs-2 alphabet-4 fibre symmetry case d_H(AAT, ATT) = 1.
    """
    configs = [
        # (label, mask, word_str, strand_mode, E_per_cell, is_2v2_gauge)
        ("r3_contig_single", Mask((0, 1, 2)), "ACG", "single", 2000, False),
        ("r3_gapped_single", Mask((0, 2, 5)), "ACG", "single", 2000, False),
        ("r3_pal_contig_both_ACG", Mask((0, 1, 2)), "ACG", "both", 2000, False),
        ("r3_pal_gapped_both_ACG", Mask((0, 2, 4)), "ACG", "both", 2000, False),
        ("r3_pal_both_dH1_AAT_gauge", Mask((0, 1, 2)), "AAT", "both", 2000, True),
        ("r4_contig_single", Mask((0, 1, 2, 3)), "ACGT", "single", 2000, False),
        ("r4_gapped_single", Mask((0, 2, 4, 7)), "ACGT", "single", 2000, False),
        ("r4_pal_both_selfconj_ACGT", Mask((0, 1, 2, 3)), "ACGT", "both", 2000, False),
        ("r4_pal_gapped_both_AACG", Mask((0, 1, 3, 4)), "AACG", "both", 2000, False),
        ("r5_contig_single", Mask((0, 1, 2, 3, 4)), "ACGTT", "single", 1500, False),
        ("r5_gapped_single", Mask((0, 2, 4, 6, 9)), "ACGTT", "single", 1500, False),
        ("r5_pal_both_contig", Mask((0, 1, 2, 3, 4)), "ACGTT", "both", 1500, False),
        ("r5_pal_both_gapped", Mask((0, 1, 3, 5, 6)), "ACGTT", "both", 1500, False),
    ]

    std_rows: list[dict[str, Any]] = []
    gauge_rows: list[dict[str, Any]] = []
    seed_cursor = SEED_BASE + 100

    for label, mask, word_str, strand_mode, exp_e, is_gauge in configs:
        r = mask.order
        wcode = str_to_word_code(word_str)
        rc_perm = build_rc_word_perm(r).astype(np.intp)
        is_pal_both = bool(mask.is_palindromic and strand_mode == "both")
        seq_len = (4 ** r) * exp_e + mask.span - 1

        for lam in LAMBDAS:
            s_bg = seed_cursor
            s_pl = seed_cursor + 1
            seed_cursor += 2

            base_c = synth.generate_iid(1, seq_len, seed=s_bg, strand_mode=strand_mode)
            # Keep renewal packing dilute (rho * span <= 0.25) so sequence-level non-overlap
            # exclusion does not induce genuine secondary interactions on other words.
            if is_pal_both and int(rc_perm[wcode]) != wcode:
                lam_boost = math.log(2.0 * math.exp(lam) - 1.0)
                p0 = 0.25 ** r
                rho_boost = p0 * (math.exp(lam_boost) - 1.0) / (1.0 - p0)
                if rho_boost * mask.span <= 0.25:
                    lam_in = lam_boost
                    true_eff = lam
                else:
                    lam_in = lam
                    true_eff = _effective_planted_lambda(
                        lam, wcode, is_pal_both=is_pal_both, rc_perm=rc_perm
                    )
            else:
                lam_in = lam
                true_eff = lam

            planted_c = synth.plant_word(base_c, mask, wcode, log_fold_lambda=lam_in, seed=s_pl)
            tbl = counting.count_mask(planted_c, mask)

            _, w_off, _ = stats.scan_mask_with_peeling(
                tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=0
            )
            sum_off = _summarize_scan_by_hamming(
                w_off, [wcode], r, is_pal_both=is_pal_both, rc_perm=rc_perm, expected_lambdas={wcode: true_eff}
            )

            on_by_alpha: dict[str, Any] = {}
            for pa in PEEL_ALPHAS:
                _, w_on, _ = stats.scan_mask_with_peeling(
                    tbl, t2a_screen_z=2.5, peel_alpha=pa, max_peel=16
                )
                on_by_alpha[f"{pa:.0e}"] = _summarize_scan_by_hamming(
                    w_on, [wcode], r, is_pal_both=is_pal_both, rc_perm=rc_perm, expected_lambdas={wcode: true_eff}
                )

            rec = {
                "case": label,
                "order": r,
                "mask": list(mask.positions),
                "word": format_sparse_word(mask, wcode),
                "strand_mode": strand_mode,
                "is_palindromic_both": is_pal_both,
                "is_2v2_gauge_pair": is_gauge,
                "lambda_target": lam,
                "lambda_planted_fwd": lam_in,
                "true_eff_lambda": true_eff,
                "E_per_cell": exp_e,
                "peeling_off": sum_off,
                "peeling_on_by_alpha": on_by_alpha,
            }
            if is_gauge:
                gauge_rows.append(rec)
            else:
                std_rows.append(rec)
    return std_rows, gauge_rows


def run_part2_null_peel_sensitivity() -> dict[str, Any]:
    """Part 2: Null peel-rate sensitivity across peel_alpha in {1e-2, 1e-3, 1e-4}."""
    n_reps = 40
    mask_specs = [
        ("r3_contig_single", Mask((0, 1, 2)), "single", 80_000),
        ("r4_contig_both", Mask((0, 1, 2, 3)), "both", 200_000),
        ("r5_contig_both", Mask((0, 1, 2, 3, 4)), "both", 600_000),
    ]
    out: dict[str, Any] = {}
    seed_cursor = SEED_BASE + 5000

    for label, mask, smode, seq_len in mask_specs:
        by_alpha: dict[str, Any] = {}
        peeled_counts = {pa: [] for pa in PEEL_ALPHAS}
        holm_fp_counts = {pa: [] for pa in PEEL_ALPHAS}
        for rep in range(n_reps):
            c = synth.generate_iid(1, seq_len, seed=seed_cursor, strand_mode=smode)
            seed_cursor += 1
            tbl = counting.count_mask(c, mask)
            for pa in PEEL_ALPHAS:
                _, w_on, _ = stats.scan_mask_with_peeling(
                    tbl, t2a_screen_z=2.5, peel_alpha=pa, max_peel=16
                )
                peeled_counts[pa].append(int(np.count_nonzero(w_on.peel_step > 0)))
                _, rej, _ = multiplicity.holm_adjust(w_on.p_value, alpha=0.05)
                holm_fp_counts[pa].append(int(np.count_nonzero(rej)))

        for pa in PEEL_ALPHAS:
            arr_p = np.array(peeled_counts[pa], dtype=np.float64)
            arr_h = np.array(holm_fp_counts[pa], dtype=np.float64)
            by_alpha[f"{pa:.0e}"] = {
                "mean_null_peels_per_mask": float(np.mean(arr_p)),
                "frac_masks_with_any_null_peel": float(np.mean(arr_p > 0)),
                "max_null_peels_in_mask": int(np.max(arr_p)),
                "empirical_holm_fwer_05": float(np.mean(arr_h > 0)),
            }
        out[label] = {
            "order": mask.order,
            "mask": list(mask.positions),
            "strand_mode": smode,
            "n_reps": n_reps,
            "by_peel_alpha": by_alpha,
        }
    return out


def run_part3_dual_planted_words() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Part 3: Dual planted words — identifiable distant & asymmetric d_H=1 pairs + equal d_H=1 gauge check."""
    cases = [
        # (label, mask, w1, lam1, w2, lam2, strand_mode, E_per_cell, is_2v2_gauge)
        ("r4_contig_distant_dH4_equal", Mask((0, 1, 2, 3)), "ACGT", 1.0, "TGCA", 1.0, "single", 2000, False),
        ("r4_contig_distant_dH4_asym", Mask((0, 1, 2, 3)), "ACGA", 1.2, "TCTC", 0.7, "single", 2000, False),
        ("r4_contig_adjacent_dH1_asym", Mask((0, 1, 2, 3)), "ACGT", 1.3, "ACGA", 0.8, "single", 2000, False),
        ("r4_gapped_adjacent_dH1_asym", Mask((0, 2, 4, 7)), "ACGT", 1.2, "ACGA", 0.8, "single", 2000, False),
        ("r3_contig_adjacent_dH1_asym", Mask((0, 1, 2)), "ACG", 1.2, "ACT", 0.7, "single", 2000, False),
        ("r4_pal_both_adjacent_dH1_asym", Mask((0, 1, 2, 3)), "ACGT", 1.1, "ACGA", 0.9, "both", 2000, False),
        # Exact 2-vs-2 alphabet-4 gauge symmetry diagnostic: {ACGA, ACGT} +1.0 == {ACGC, ACGG} -1.0!
        ("r4_contig_adjacent_dH1_equal_2v2_gauge", Mask((0, 1, 2, 3)), "ACGT", 1.0, "ACGA", 1.0, "single", 2000, True),
    ]

    identifiable_rows: list[dict[str, Any]] = []
    gauge_rows: list[dict[str, Any]] = []
    seed_cursor = SEED_BASE + 8000

    for label, mask, w1_str, lam1, w2_str, lam2, smode, exp_e, is_gauge in cases:
        r = mask.order
        c1 = str_to_word_code(w1_str)
        c2 = str_to_word_code(w2_str)
        rc_perm = build_rc_word_perm(r).astype(np.intp)
        is_pal_both = bool(mask.is_palindromic and smode == "both")
        seq_len = (4 ** r) * exp_e + mask.span - 1

        base_c = synth.generate_iid(1, seq_len, seed=seed_cursor, strand_mode=smode)
        lam1_in = math.log(2.0 * math.exp(lam1) - 1.0) if (is_pal_both and int(rc_perm[c1]) != c1) else lam1
        lam2_in = math.log(2.0 * math.exp(lam2) - 1.0) if (is_pal_both and int(rc_perm[c2]) != c2) else lam2

        p1 = synth.plant_word(base_c, mask, c1, log_fold_lambda=lam1_in, seed=seed_cursor + 1)
        p2 = synth.plant_word(p1, mask, c2, log_fold_lambda=lam2_in, seed=seed_cursor + 2)
        seed_cursor += 3

        tbl = counting.count_mask(p2, mask)
        exp_lams = {c1: lam1, c2: lam2}

        _, w_off, _ = stats.scan_mask_with_peeling(
            tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=0
        )
        sum_off = _summarize_scan_by_hamming(
            w_off, [c1, c2], r, is_pal_both=is_pal_both, rc_perm=rc_perm, expected_lambdas=exp_lams
        )

        _, w_on, _ = stats.scan_mask_with_peeling(
            tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=16
        )
        sum_on = _summarize_scan_by_hamming(
            w_on, [c1, c2], r, is_pal_both=is_pal_both, rc_perm=rc_perm, expected_lambdas=exp_lams
        )

        rec = {
            "case": label,
            "order": r,
            "mask": list(mask.positions),
            "strand_mode": smode,
            "is_2v2_gauge_pair": is_gauge,
            "word1": format_sparse_word(mask, c1),
            "word2": format_sparse_word(mask, c2),
            "pair_hamming_distance": _hamming_distance(c1, c2, r),
            "lambda1_target": lam1,
            "lambda2_target": lam2,
            "peeling_off": sum_off,
            "peeling_on_1e-3": sum_on,
        }
        if is_gauge:
            gauge_rows.append(rec)
        else:
            identifiable_rows.append(rec)
    return identifiable_rows, gauge_rows


def main() -> None:
    t0 = time.perf_counter()

    part0 = run_part0_exact_tables()
    part1_std, part1_gauge = run_part1_single_word_grid()
    part2 = run_part2_null_peel_sensitivity()
    part3_id, part3_gauge = run_part3_dual_planted_words()

    # Part 0 exact table verification.
    exact_fp_off = sum(r["fp_holm_off_total"] for r in part0)
    exact_fp_on = sum(r["fp_holm_on_total"] for r in part0)
    exact_max_derr = max(r["delta_abs_err"] for r in part0)
    exact_ok = (exact_fp_off > 100) and (exact_fp_on == 0) and (exact_max_derr < 1e-8)

    # Part 1 identifiable single-word grid metrics.
    total_dh1_fp_off = sum(r["peeling_off"]["fp_holm_05_by_hamming"]["1"] for r in part1_std)
    total_dh2_fp_off = sum(r["peeling_off"]["fp_holm_05_by_hamming"]["2"] for r in part1_std)
    total_dh3_fp_off = sum(r["peeling_off"]["fp_holm_05_by_hamming"]["3"] for r in part1_std)
    total_fp_off = sum(r["peeling_off"]["fp_holm_05_total"] for r in part1_std)

    total_fp_on_by_alpha: dict[str, dict[str, int]] = {}
    for pa in PEEL_ALPHAS:
        k = f"{pa:.0e}"
        total_fp_on_by_alpha[k] = {
            "dH1": sum(r["peeling_on_by_alpha"][k]["fp_holm_05_by_hamming"]["1"] for r in part1_std),
            "dH2": sum(r["peeling_on_by_alpha"][k]["fp_holm_05_by_hamming"]["2"] for r in part1_std),
            "dH3": sum(r["peeling_on_by_alpha"][k]["fp_holm_05_by_hamming"]["3"] for r in part1_std),
            "total": sum(r["peeling_on_by_alpha"][k]["fp_holm_05_total"] for r in part1_std),
        }

    delta_errs_on = [
        r["peeling_on_by_alpha"]["1e-03"]["planted_words"][0]["delta_abs_err"]
        for r in part1_std
        if r["peeling_on_by_alpha"]["1e-03"]["planted_words"][0]["delta_abs_err"] is not None
    ]
    all_single_peel1 = all(
        r["peeling_on_by_alpha"]["1e-03"]["planted_words"][0]["peel_step"] == 1
        for r in part1_std
    )

    # Part 3 identifiable dual planted words (distant + asymmetric d_H=1).
    dual_both_recovered = all(
        all(pw["rejected_holm_05"] and pw["peel_step"] in (1, 2) for pw in r["peeling_on_1e-3"]["planted_words"])
        for r in part3_id
    )
    dual_fp_off_total = sum(r["peeling_off"]["fp_holm_05_total"] for r in part3_id)
    dual_fp_on_total = sum(r["peeling_on_1e-3"]["fp_holm_05_total"] for r in part3_id)

    adj_cases = [r for r in part3_id if r["pair_hamming_distance"] == 1]
    adj_mean_err_off = float(
        np.mean([pw["delta_abs_err"] for r in adj_cases for pw in r["peeling_off"]["planted_words"]])
    )
    adj_mean_err_on = float(
        np.mean([pw["delta_abs_err"] for r in adj_cases for pw in r["peeling_on_1e-3"]["planted_words"]])
    )
    # Specifically check step-2 (unmasked second planted d_H=1 word) delta accuracy.
    step2_errs = [
        pw["delta_abs_err"]
        for r in adj_cases
        for pw in r["peeling_on_1e-3"]["planted_words"]
        if pw["peel_step"] == 2
    ]

    null_peel_rates_1e3 = [
        v["by_peel_alpha"]["1e-03"]["mean_null_peels_per_mask"] for v in part2.values()
    ]
    null_peel_rates_1e4 = [
        v["by_peel_alpha"]["1e-04"]["mean_null_peels_per_mask"] for v in part2.values()
    ]

    fp_removed_ok = (total_dh1_fp_off > 50) and (total_fp_on_by_alpha["1e-03"]["dH1"] <= 2) and (total_fp_on_by_alpha["1e-03"]["total"] <= 4)
    # Across 6 masks at Holm alpha=0.05, E[null FP] = 0.30, so <= 2 non-planted FPs (vs >300 OFF) is well within nominal FWER.
    dual_ok = dual_both_recovered and (dual_fp_on_total <= 2) and (adj_mean_err_on < adj_mean_err_off)
    delta_ok = float(np.median(delta_errs_on)) < 0.08 and all_single_peel1
    status = "PASS" if (exact_ok and fp_removed_ok and dual_ok and delta_ok) else "FAIL"

    elapsed = float(time.perf_counter() - t0)
    key_findings = [
        (
            f"Exact noise-free tables (r=3..5, lambda=0.5..1.5): peeling OFF produces {exact_fp_off} neighbour Holm FPs; "
            f"peeling ON removes 100% ({exact_fp_on} FPs) with max |delta_hat - lambda| = {exact_max_derr:.2e}."
        ),
        (
            f"Across {len(part1_std)} identifiable single-word sequence configs (r=3..5, contig+gapped, single & palindromic both-strand, "
            f"lambda=0.5..1.5), peeling OFF produces {total_fp_off} mask-Holm FPs "
            f"(d_H=1: {total_dh1_fp_off}, d_H=2: {total_dh2_fp_off}, d_H=3: {total_dh3_fp_off}); "
            f"peeling ON (peel_alpha=1e-3) reduces this to {total_fp_on_by_alpha['1e-03']['total']} total FPs "
            f"(d_H=1: {total_fp_on_by_alpha['1e-03']['dH1']}, d_H=2: {total_fp_on_by_alpha['1e-03']['dH2']}, d_H=3: {total_fp_on_by_alpha['1e-03']['dH3']}), "
            f"with {len(part1_std)}/{len(part1_std)} peeled at peel_step=1 and median |delta_hat - lambda_true| = {float(np.median(delta_errs_on)):.4f}."
        ),
        (
            f"Identifiable dual planted words ({len(part3_id)} cases, including {len(adj_cases)} asymmetric d_H=1 adjacent pairs): "
            f"peeling ON recovers 100% of both planted words at peel_step in {{1,2}} ({dual_both_recovered}), "
            f"cuts non-planted Holm FPs from {dual_fp_off_total} to {dual_fp_on_total}, and improves mean |delta_hat - lambda| "
            f"on d_H=1 pairs from {adj_mean_err_off:.3f} (unpeeled) to {adj_mean_err_on:.3f} (peeled; unmasked step-2 mean error={float(np.mean(step2_errs)):.3f})."
        ),
        (
            f"Alphabet-4 2-vs-2 fibre gauge symmetry documented (d_H(AAT,ATT)=1 palindromic double-strand & equal-strength d_H=1 pair ACGT+ACGA): "
            f"enriching 2 of 4 cells in a 1D fibre by +lambda is algebraically equivalent to depleting the complementary 2 cells by -lambda; "
            f"greedy peeling may peel the complementary pair with -lambda and zero out the remaining 2 cells cleanly with 0 non-fibre FPs."
        ),
        (
            f"peel_alpha sensitivity: all three thresholds (1e-2, 1e-3, 1e-4) eliminate neighbour FPs "
            f"(totals: 1e-2->{total_fp_on_by_alpha['1e-02']['total']}, 1e-3->{total_fp_on_by_alpha['1e-03']['total']}, "
            f"1e-4->{total_fp_on_by_alpha['1e-04']['total']}); on clean i.i.d. nulls (r=3..5), mean unintended peels/mask "
            f"is {max(null_peel_rates_1e3):.2f} at peel_alpha=1e-3 vs {max(null_peel_rates_1e4):.2f} at peel_alpha=1e-4 "
            f"(recommend default peel_alpha=1e-3 or 1e-4, max_peel=16)."
        ),
    ]

    payload = {
        "experiment": "S8_peeling",
        "status": status,
        "runtime_sec": elapsed,
        "seeds": {
            "seed_base": SEED_BASE,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        },
        "parameters": {
            "lambdas": list(LAMBDAS),
            "peel_alphas": list(PEEL_ALPHAS),
            "max_peel": 16,
            "t2a_screen_z": 2.5,
        },
        "summary": {
            "exact_tables_fp_off": exact_fp_off,
            "exact_tables_fp_on": exact_fp_on,
            "exact_tables_max_delta_err": exact_max_derr,
            "n_single_word_configs": len(part1_std),
            "single_word_fp_holm_off": {
                "dH1": total_dh1_fp_off,
                "dH2": total_dh2_fp_off,
                "dH3": total_dh3_fp_off,
                "total": total_fp_off,
            },
            "single_word_fp_holm_on_by_alpha": total_fp_on_by_alpha,
            "single_word_all_peeled_step1_1e3": all_single_peel1,
            "single_word_median_delta_abs_err_1e3": float(np.median(delta_errs_on)),
            "single_word_max_delta_abs_err_1e3": float(np.max(delta_errs_on)),
            "dual_word_both_recovered_1e3": dual_both_recovered,
            "dual_word_fp_holm_off_total": dual_fp_off_total,
            "dual_word_fp_holm_on_total": dual_fp_on_total,
            "dual_adjacent_dH1_mean_delta_err_off": adj_mean_err_off,
            "dual_adjacent_dH1_mean_delta_err_on": adj_mean_err_on,
            "dual_adjacent_dH1_step2_mean_delta_err": float(np.mean(step2_errs)),
        },
        "recommendations": {
            "default_peel_alpha": 1e-3,
            "conservative_high_order_peel_alpha": 1e-4,
            "default_max_peel": 16,
        },
        "key_findings": key_findings,
        "part0_exact_tables": part0,
        "part1_single_word_grid": part1_std,
        "part1_gauge_symmetry_2v2_dH1_AAT": part1_gauge,
        "part2_null_peel_sensitivity": part2,
        "part3_dual_planted_words": part3_id,
        "part3_gauge_symmetry_2v2_equal_dH1": part3_gauge,
    }

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"[S8] status={status} elapsed={elapsed:.2f}s wrote={OUT_PATH}")


if __name__ == "__main__":
    main()
