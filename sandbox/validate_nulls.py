"""Consolidated null-calibration validation harness (Opus 5.6 P4-X10).

Covers i.i.d./Markov nulls, randomised unaligned isochores (P4-B4),
simultaneous GC+repeat gcrep (P4-B6), Beta(5,3) vs Beta(30,50) contrast (P4-W4),
1:5 tandem repeats contrast (P4-B3), K=3 contrast max-T (P4-B11), sparse E4 &
direct BJ guards (P4-B9, P4-B12), and P4-B22 rank-1 + isotropic RS vs studentized
Rademacher wild bootstrap.
"""

from __future__ import annotations

import math
import time
import warnings

import numpy as np
from scipy import stats as sp_stats

from damask import calibration, counting, io, ipf, pipeline, stats, synth
from damask.types import Mask, ScanConfig
from val_common import rate_record, save_result_json


def _rand_isochore_corpus(rng: np.random.Generator, total_bp: int = 200_000) -> io.Corpus:
    seqs = []
    p_lo = np.array([0.375, 0.125, 0.125, 0.375], dtype=np.float64)
    p_hi = np.array([0.125, 0.375, 0.375, 0.125], dtype=np.float64)
    for _ in range(10):
        pos = 0
        parts = []
        target = total_bp // 10
        while pos < target:
            seg_len = int(rng.integers(1_200, 7_500))
            p = p_lo if rng.random() < 0.5 else p_hi
            parts.append(rng.choice(4, size=min(seg_len, target - pos), p=p).astype(np.uint8))
            pos += seg_len
        seqs.append(np.concatenate(parts))
    return io.corpus_from_sequences(seqs, strand_mode="single")


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    checks: dict[str, dict] = {}
    findings: list[str] = []

    # 1. i.i.d. (r=3 contiguous) and Markov-2 (gapped (0,1,3), where E3 fits Markov-2) nulls
    m3 = Mask((0, 1, 2))
    m3g = Mask((0, 1, 3))
    m4 = Mask((0, 1, 2, 3))
    cfg3 = ScanConfig(max_span=4, orders=(3,), explainer="E3", strand_mode="single", block_size=5_000)
    k_iid = k_mk2 = 0
    n_rep = 20
    for s in range(n_rep):
        c_iid = synth.generate_iid(10, 10_000, seed=100 + s, strand_mode="single")
        k_iid += int(np.any(pipeline.scan_background(c_iid, cfg3, masks=[m3]).rejected))
        c_mk2, _, _ = synth.generate_markov(10, 10_000, order=2, dirichlet_alpha=0.5, seed=200 + s, strand_mode="single")
        k_mk2 += int(np.any(pipeline.scan_background(c_mk2, cfg3, masks=[m3g]).rejected))
    checks["iid_r3_scan_background"] = rate_record(k_iid, n_rep)
    checks["markov2_gapped_r3_e3"] = rate_record(k_mk2, n_rep)

    # 2. Randomised unaligned isochores (P4-B4): r=2 descriptive, r=3 calibrated
    k_iso_r2 = k_iso_r3 = 0
    n_iso = 40
    for s in range(n_iso):
        rng = np.random.default_rng(300 + s)
        c_iso = _rand_isochore_corpus(rng, total_bp=200_000)
        r2 = pipeline.scan_background(c_iso, ScanConfig(max_span=3, orders=(2,), explainer="E2", strand_mode="single", block_size=10_000), masks=[Mask((0, 1))])
        k_iso_r2 += int(np.any(r2.rejected))
        r3 = pipeline.scan_background(c_iso, ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", block_size=10_000), masks=[m3])
        k_iso_r3 += int(np.any(r3.rejected))
    checks["unaligned_isochores_r2_descriptive"] = rate_record(k_iso_r2, n_iso)
    checks["unaligned_isochores_r3_gc_bj"] = rate_record(k_iso_r3, n_iso)

    # 3. Simultaneous GC mixture + tandem repeats gcrep (P4-B6)
    p_lo = np.array([0.40, 0.10, 0.10, 0.40], dtype=np.float64)
    p_hi = np.array([0.10, 0.40, 0.40, 0.10], dtype=np.float64)
    k_gcrep_nom = k_gcrep_gbj = 0
    n_gc = 20
    for s in range(n_gc):
        rng = np.random.default_rng(400 + s)
        seqs = [np.tile(rng.choice(4, size=2_500, p=p_lo if i < 20 else p_hi).astype(np.uint8), 4) for i in range(40)]
        corp = io.corpus_from_sequences(seqs, strand_mode="single")
        cfg_gc = ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", block_size=10_000)
        k_gcrep_nom += int(np.any(pipeline.explore(corp, cfg_gc, masks=[m3]).rejected))
        k_gcrep_gbj += int(np.any(pipeline.scan_background(corp, cfg_gc, masks=[m3]).rejected))
    checks["gcrep_oracle_explore"] = rate_record(k_gcrep_nom, n_gc)
    checks["gcrep_oracle_explore"]["passed"] = bool(k_gcrep_nom >= 15)  # oracle must fail
    checks["gcrep_r3_scan_background"] = rate_record(k_gcrep_gbj, n_gc)

    # 4. Beta(5,3) vs Beta(30,50) GC-variance-mismatched contrast (P4-W4)
    k_beta_un = k_beta_st = 0
    n_beta = 20
    for s in range(n_beta):
        rng = np.random.default_rng(500 + s)
        seqs = []
        labels = []
        for _ in range(40):
            gc0 = float(rng.beta(5.0, 3.0))
            p0 = [(1 - gc0) / 2, gc0 / 2, gc0 / 2, (1 - gc0) / 2]
            seqs.append(rng.choice(4, size=500, p=p0).astype(np.uint8))
            labels.append(0)
        for _ in range(40):
            gc1 = float(rng.beta(30.0, 50.0))
            p1 = [(1 - gc1) / 2, gc1 / 2, gc1 / 2, (1 - gc1) / 2]
            seqs.append(rng.choice(4, size=500, p=p1).astype(np.uint8))
            labels.append(1)
        corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=np.array(labels, dtype=np.int32))
        cfg_b = ScanConfig(max_span=3, orders=(2,), strand_mode="single", seed=600 + s)
        k_beta_un += int(np.any(pipeline.scan_contrast(corp, cfg_b, masks=[Mask((0, 1))], n_perm=99, stratified=False).rejected))
        k_beta_st += int(np.any(pipeline.scan_contrast(corp, cfg_b, masks=[Mask((0, 1))], n_perm=99, stratified=True).rejected))
    checks["beta_gc_mismatch_unstratified"] = rate_record(k_beta_un, n_beta)
    checks["beta_gc_mismatch_unstratified"]["passed"] = bool(k_beta_un >= 15)  # oracle must fail
    checks["beta_gc_mismatch_stratified"] = rate_record(k_beta_st, n_beta)

    # 5. 1:5 imbalanced tandem repeats contrast max-T (P4-B3 exact audit design: 40 vs 200)
    k_tand = 0
    n_tand = 20
    for s in range(n_tand):
        rng = np.random.default_rng(700 + s)
        seqs = [np.tile(rng.integers(0, 4, size=500, dtype=np.uint8), 4) for _ in range(40)]
        seqs += [rng.integers(0, 4, size=2000, dtype=np.uint8) for _ in range(200)]
        labels = np.array([1] * 40 + [0] * 200, dtype=np.int32)
        corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=labels)
        res = pipeline.scan_contrast(corp, ScanConfig(max_span=3, orders=(3,), strand_mode="single", seed=800 + s), masks=[m3], n_perm=99, stratified=False)
        k_tand += int(np.any(res.rejected))
    checks["tandem_1to5_contrast_max_t"] = rate_record(k_tand, n_tand)

    # 6. K=3 multiclass null default max-T (P4-B11)
    k_k3 = 0
    n_k3 = 20
    for s in range(n_k3):
        rng = np.random.default_rng(900 + s)
        seqs = [rng.integers(0, 4, size=500, dtype=np.uint8) for _ in range(60)]
        labels = np.array([0] * 20 + [1] * 20 + [2] * 20, dtype=np.int32)
        corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=labels)
        res = pipeline.run_contrast_scan(corp, ScanConfig(max_span=3, orders=(3,), strand_mode="single", seed=950 + s), masks=[m3], n_perm=99)
        k_k3 += int(np.any(res.rejected))
    checks["k3_null_default_max_t"] = rate_record(k_k3, n_k3)

    # 7. P4-B22: rank-1 dominant-direction (B=24,64) + isotropic (B=10,40) WB vs F
    rng_wb = np.random.default_rng(2026)
    d = 81
    for label, B, sig, is_iso in (
        ("b22_rank1_b24", 24, 0.11, False),
        ("b22_rank1_b64", 64, 0.11, False),
        ("b22_isotr_b10", 10, 0.0, True),
        ("b22_isotr_b40", 40, 0.0, True),
    ):
        n_wb = 400
        k_05 = k_0025 = 0
        for rep in range(n_wb):
            z_raw = (2.0 if is_iso else 1.0) * rng_wb.standard_normal((d, B))
            if not is_iso:
                z_raw[0, :] += math.sqrt(5000.0) * np.tanh(rng_wb.normal(0.0, sig, size=B))
            u = z_raw.sum(axis=1) / math.sqrt(B)
            q_obs = float(np.dot(u, u))
            z_c = (z_raw - z_raw.mean(axis=1, keepdims=True)) / math.sqrt(B)
            w_b = np.full(B, 1.0 / B)
            if B - 1 >= 16:
                p = calibration._studentized_rademacher_wb_p(z_c, w_b, q_obs, n_boot=999, seed=rep)
            else:
                c_w = 1.0 / (1.0 - 1.0 / B)
                k_m = c_w * (z_c @ z_c.T)
                tr_k = float(np.trace(k_m))
                tr_k2 = float(np.sum(k_m * k_m))
                nu = B - 1.0
                u_f = (nu * nu) / ((nu - 1.0) * (nu + 2.0))
                tr_l2 = max(u_f * (tr_k2 - tr_k * tr_k / nu), tr_k * tr_k / d)
                c_rs = tr_l2 / tr_k
                df_e = tr_k * tr_k / tr_l2
                p = float(sp_stats.f.sf(q_obs / c_rs / df_e, df_e, df_e * nu))
            k_05 += int(p <= 0.05)
            k_0025 += int(p <= 0.0025)
        checks[f"{label}_a05"] = rate_record(k_05, n_wb, nominal=0.05, upper_tol=0.08)
        checks[f"{label}_a0025"] = rate_record(k_0025, n_wb, nominal=0.0025, upper_tol=0.015)

    # 8. Sparse E4 and direct BJ guards (P4-B9, P4-B12)
    sparse_c = synth.generate_iid(1, 2_000, seed=1100, strand_mode="single")
    r_e4_sp = pipeline.scan_background(sparse_c, ScanConfig(max_span=7, orders=(4,), explainer="E4", strand_mode="single", e4_max_span=8), masks=[Mask((0, 2, 3, 6))])
    checks["sparse_e4_guard"] = {"passed": bool(not np.any(r_e4_sp.rejected) and r_e4_sp.multiplicity.family_size_raw == 0)}
    tbl_sp = counting.count_mask(synth.generate_iid(4, 150, seed=1101, strand_mode="single"), m4)
    blk_sp = counting.count_mask_blocks(synth.generate_iid(4, 150, seed=1101, strand_mode="single"), m4, block_unit="sequence", max_blocks=4)
    m0_sp = ipf.ipf(tbl_sp.counts)
    f_sp = stats.build_null_space_fisher(m0_sp.expected, is_palindromic_both_strand=False)
    bv_sp = calibration.block_jackknife_variance(tbl_sp, blk_sp, m0_sp, f_sp)
    checks["direct_bj_sparse_guard"] = {"passed": bool(np.all(np.isnan(bv_sp.p_calibrated)))}

    all_pass = all(bool(v.get("passed", False)) for v in checks.values())
    findings.append(f"Total checks: {len(checks)}, passed: {sum(bool(v.get('passed', False)) for v in checks.values())}/{len(checks)}")
    findings.append(f"gcrep oracle explore={k_gcrep_nom}/{n_gc} vs default scan_background={k_gcrep_gbj}/{n_gc}")
    findings.append(f"Beta(5,3) vs Beta(30,50) unstratified={k_beta_un}/{n_beta} vs stratified={k_beta_st}/{n_beta}")
    findings.append(f"Unaligned isochores r=2 descriptive={k_iso_r2}/{n_iso}, r=3 calibrated={k_iso_r3}/{n_iso}")

    out_path = save_result_json(
        "validate_nulls.json",
        {
            "experiment": "validate_nulls",
            "status": "PASS" if all_pass else "FAIL",
            "seed": "100..2026",
            "checks": checks,
            "key_findings": findings,
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"Wrote {out_path} ({'PASS' if all_pass else 'FAIL'})")


if __name__ == "__main__":
    main()
