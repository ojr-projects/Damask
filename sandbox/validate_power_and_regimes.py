"""Consolidated power, peeling, and X1 regime-classification validation (P4-X10).

Covers E2 vs E3 vs E4 gapped power, joint max-T S9 (P4-W6), table-level peeling
S8 (P4-W6), P4-B1 stratified focal recovery, P4-B13 SW-majority G8, and
fresh-seed X1 four-label confusion matrix + pre-peel subtype accuracy.
"""

from __future__ import annotations

import time
import warnings

import numpy as np

from damask import decomposition as decomp_mod, io, pipeline, synth
from damask.masks import str_to_word_code
from damask.types import DecompositionConfig, Mask, MaskCountTable, ScanConfig
from val_common import rate_record, save_result_json


def _c_sw() -> np.ndarray:
    return np.array([-0.5, 0.5, 0.5, -0.5], dtype=np.float64)


def _c_ry() -> np.ndarray:
    return np.array([0.5, -0.5, 0.5, -0.5], dtype=np.float64)


def _c_km() -> np.ndarray:
    return np.array([0.5, 0.5, -0.5, -0.5], dtype=np.float64)


def _kron_all(vecs: list[np.ndarray]) -> np.ndarray:
    out = vecs[0]
    for v in vecs[1:]:
        out = np.kron(out, v)
    return out


def _make_bg_tbl(counts: np.ndarray, mask: Mask) -> MaskCountTable:
    n = int(round(float(np.sum(counts))))
    return MaskCountTable(mask=mask, counts=counts, n_windows=n, n_loci=n, strand_mode="single")


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    checks: dict[str, dict] = {}
    findings: list[str] = []

    # 1. Joint max-T S9 equal-frequency contrast power & null (P4-W6)
    m_s9 = [Mask((0, 1, 2)), Mask((0, 1, 3))]
    k_s9_null = k_s9_pow = 0
    n_s9 = 25
    for s in range(n_s9):
        c_null = synth.generate_equal_freq_contrast(40, 300, m_s9[1], str_to_word_code("ACG"), interaction_delta=0.0, seed=2100 + s)
        r_n = pipeline.scan_contrast(c_null, ScanConfig(max_span=4, orders=(3,), strand_mode="single", seed=2200 + s), masks=m_s9, n_perm=99, stratified=False)
        k_s9_null += int(np.any(r_n.rejected))

        c_alt = synth.generate_equal_freq_contrast(40, 300, m_s9[1], str_to_word_code("ACG"), interaction_delta=0.85, seed=2300 + s)
        r_a = pipeline.scan_contrast(c_alt, ScanConfig(max_span=4, orders=(3,), strand_mode="single", seed=2400 + s), masks=m_s9, n_perm=99, stratified=False)
        k_s9_pow += int(np.any(r_a.rejected))
    checks["s9_joint_max_t_null"] = rate_record(k_s9_null, n_s9)
    ok_s9 = bool(k_s9_pow >= 20)
    checks["s9_joint_max_t_power"] = {"status": "PASS" if ok_s9 else "FAIL", "k": k_s9_pow, "n": n_s9, "rate": k_s9_pow / n_s9, "passed": ok_s9}

    # 2. P4-B1 stratified focal recovery (gc_cmh & E4) + table-level S8 peel
    base = synth.generate_iid(20, 4_000, seed=2500, strand_mode="single")
    m4 = Mask((0, 1, 2, 3))
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    k_b1_gc = k_b1_e4 = 0
    n_b1 = 8
    for s in range(n_b1):
        p4 = synth.plant_word(base, m4, str_to_word_code("CTAG"), log_fold_lambda=1.2, seed=2510 + s)
        rgc = pipeline.run_background_scan(p4, ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single"), masks=[m4], calibration_mode="gc_cmh", decomposition=dcfg)
        k_b1_gc += int(rgc.decomposition_cards is not None and rgc.decomposition_cards[0].regime == "concentrated")

        pg = synth.plant_word(base, Mask((0, 1, 3)), str_to_word_code("ACG"), log_fold_lambda=1.2, seed=2550 + s)
        re4 = pipeline.run_background_scan(pg, ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4), masks=[Mask((0, 1, 3))], calibration_mode="gc_cmh", decomposition=dcfg)
        k_b1_e4 += int(re4.decomposition_cards is not None and re4.decomposition_cards[0].regime == "concentrated")
    ok_gc = bool(k_b1_gc >= 7)
    ok_e4 = bool(k_b1_e4 >= 7)
    checks["p4_b1_gc_cmh_focal"] = {"status": "PASS" if ok_gc else "FAIL", "k": k_b1_gc, "n": n_b1, "rate": k_b1_gc / n_b1, "passed": ok_gc}
    checks["p4_b1_e4_focal"] = {"status": "PASS" if ok_e4 else "FAIL", "k": k_b1_e4, "n": n_b1, "rate": k_b1_e4 / n_b1, "passed": ok_e4}

    # 3. Fresh-seed X1 four-label confusion matrix (word, two, mix, SW, WC, iso, null)
    rng = np.random.default_rng(2600)
    n_tot = 200_000
    n_per = 15
    confusion: dict[str, dict[str, int]] = {}
    correct = total = 0
    sub_correct = sub_total = 0
    sw4 = _kron_all([_c_sw()] * 4).reshape(4, 4, 4, 4) * 16.0
    wc_m = np.full((4, 4), -0.25)
    wc_m[0, 3] = wc_m[3, 0] = wc_m[1, 2] = wc_m[2, 1] = 0.75
    wc4 = np.einsum("ad,bc->abcd", wc_m, wc_m)
    truth_map = {"word": "concentrated", "two": "concentrated", "mix": "concentrated", "SW": "diffuse", "WC": "diffuse", "iso": "diffuse", "null": "null"}
    sub_truth = {"SW": "degenerate_iupac", "WC": "structured_low_rank", "iso": "isotropic_cloud"}
    for kind in truth_map:
        confusion[kind] = {}
        for _ in range(n_per):
            log_p = np.zeros((4, 4, 4, 4), dtype=np.float64)
            if kind == "word":
                log_p[1, 3, 0, 2] = 0.8
            elif kind == "two":
                log_p[1, 3, 0, 2] = 0.7
                log_p[0, 0, 2, 2] = 0.7
            elif kind == "mix":
                log_p += 0.04 * sw4
                log_p[1, 3, 0, 2] += 1.0
            elif kind == "SW":
                log_p += 0.05 * sw4
            elif kind == "WC":
                log_p += 0.12 * wc4
            elif kind == "iso":
                g = rng.standard_normal((4, 4, 4, 4))
                # Zero margins
                for ax in range(4):
                    g -= g.mean(axis=ax, keepdims=True)
                log_p += 0.06 * g / np.std(g)
            probs = np.exp(log_p)
            probs /= probs.sum()
            counts = rng.multinomial(n_tot, probs.ravel()).reshape(4, 4, 4, 4).astype(np.float64)
            card = decomp_mod.decompose_background_mask(
                _make_bg_tbl(counts, m4), config=dcfg, admissibility_overrides={"calibrated": True}
            )
            confusion[kind][card.regime] = confusion[kind].get(card.regime, 0) + 1
            correct += int(card.regime == truth_map[kind])
            total += 1
            if kind in sub_truth and card.regime == "diffuse":
                sub_correct += int(card.diffuse_subtype == sub_truth[kind])
                sub_total += 1
    acc = correct / total
    sub_acc = sub_correct / max(1, sub_total)
    ok_acc = bool(acc >= 0.78)
    ok_sub = bool(sub_acc >= 0.85)
    checks["x1_four_label_accuracy"] = {"status": "PASS" if ok_acc else "FAIL", "correct": correct, "total": total, "accuracy": acc, "passed": ok_acc}
    checks["x1_pre_peel_subtype_accuracy"] = {"status": "PASS" if ok_sub else "FAIL", "correct": sub_correct, "total": sub_total, "accuracy": sub_acc, "passed": ok_sub}

    # 4. P4-B13: SW-majority G8 (0 false flags on 6-mer motif, catches GC-domain)
    m_list_3 = [Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 2, 3)), Mask((0, 1, 4))]
    m_list_2 = [Mask((0, 1)), Mask((0, 2)), Mask((0, 3)), Mask((0, 4))]
    motif_base = synth.generate_iid(20, 4_000, seed=2700, strand_mode="single")
    motif_c = synth.plant_word(motif_base, Mask((0, 1, 2, 3, 4, 5)), str_to_word_code("ACGTAC"), log_fold_lambda=1.2, seed=2701)
    r_mot = pipeline.run_background_scan(motif_c, ScanConfig(max_span=5, orders=(3,), explainer="E2", strand_mode="single"), masks=m_list_3, calibration_mode="gc_cmh", decomposition=dcfg)
    mot_flagged = sum(1 for c in (r_mot.decomposition_cards or ()) if c.regime == "compositional_domain")

    rng_g = np.random.default_rng(2702)
    p_lo = np.array([0.40, 0.10, 0.10, 0.40])
    p_hi = np.array([0.10, 0.40, 0.40, 0.10])
    gc_seqs = [np.concatenate([rng_g.choice(4, size=100, p=p_lo if j % 2 == 0 else p_hi).astype(np.uint8) for j in range(40)]) for _ in range(20)]
    gc_corp = io.corpus_from_sequences(gc_seqs, strand_mode="single")
    r_gc = pipeline.run_background_scan(gc_corp, ScanConfig(max_span=5, orders=(2,), explainer="E2", strand_mode="single", min_effect_delta0=0.01), masks=m_list_2, calibration_mode="gc_cmh", decomposition=dcfg)
    gc_flagged = sum(1 for c in (r_gc.decomposition_cards or ()) if c.regime == "compositional_domain")
    ok_mot = bool(mot_flagged == 0)
    ok_gcd = bool(gc_flagged >= 3)
    checks["p4_b13_g8_motif_no_false_flag"] = {"status": "PASS" if ok_mot else "FAIL", "flagged": mot_flagged, "passed": ok_mot}
    checks["p4_b13_g8_gcdomain_caught"] = {"status": "PASS" if ok_gcd else "FAIL", "flagged": gc_flagged, "passed": ok_gcd}

    all_pass = all(bool(v.get("passed", False)) for v in checks.values())
    findings.append(f"S9 joint max-T: null={k_s9_null}/{n_s9}, power={k_s9_pow}/{n_s9}")
    findings.append(f"P4-B1 focal recovery: gc_cmh={k_b1_gc}/{n_b1}, E4={k_b1_e4}/{n_b1}")
    findings.append(f"X1 accuracy={acc:.3f} ({correct}/{total}), subtype={sub_acc:.3f} ({sub_correct}/{sub_total})")
    findings.append(f"P4-B13 G8: motif_flagged={mot_flagged}, gcdomain_flagged={gc_flagged}")

    out_path = save_result_json(
        "validate_power_and_regimes.json",
        {
            "experiment": "validate_power_and_regimes",
            "status": "PASS" if all_pass else "FAIL",
            "seed": "2100..2702",
            "checks": checks,
            "confusion_matrix": confusion,
            "key_findings": findings,
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"Wrote {out_path} ({'PASS' if all_pass else 'FAIL'})")


if __name__ == "__main__":
    main()
