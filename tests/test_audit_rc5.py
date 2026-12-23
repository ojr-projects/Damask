"""Regression and fault-injection tests for v0.1.0-rc5 (DMK-S21..S28, DMK-D15)."""

from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from damask import calibration, cli, contrasts, counting, io, masks, pipeline, stats
from damask.types import DecompositionConfig, Mask, ScanConfig, WordScanTable

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sandbox"))
import val_common  # noqa: E402


def _write_fa(path: Path, seqs: list[np.ndarray], prefix: str = "s") -> None:
    alpha = np.array(["A", "C", "G", "T"], dtype="<U1")
    with open(path, "wt", encoding="utf-8") as fh:
        for i, arr in enumerate(seqs):
            fh.write(f">{prefix}{i}\n{''.join(alpha[arr].tolist())}\n")


def _planted_pair_corpus(
    words: tuple[str, ...],
    rate: int,
    *,
    strand_mode: str,
    n_seqs: int = 100,
    seq_len: int = 2_000,
    seed: int = 0,
):
    lut = {"A": 0, "C": 1, "G": 2, "T": 3}
    order = len(words[0])
    rng = np.random.default_rng(seed)
    seqs = []
    for _ in range(n_seqs):
        b = rng.integers(0, 4, size=seq_len, dtype=np.uint8)
        for ws in words:
            ew = [lut[ch] for ch in ws]
            for _ in range(rng.poisson(rate)):
                p = int(rng.integers(0, seq_len - order))
                b[p : p + order] = ew
        seqs.append(b)
    return io.corpus_from_sequences(seqs, strand_mode=strand_mode)


def _tandem_corpus(period: int, *, n_seqs: int = 20, seq_len: int = 2_000, seed: int = 0):
    rng = np.random.default_rng(seed)
    seqs = []
    for _ in range(n_seqs):
        unit = rng.integers(0, 4, size=period, dtype=np.uint8)
        rep = np.tile(unit, (seq_len + period - 1) // period)[:seq_len]
        seqs.append(rep)
    return io.corpus_from_sequences(seqs, strand_mode="single")


def _check_rejected_invariant(res: pipeline.BackgroundScanResult, alpha_word: float) -> None:
    rej = np.asarray(res.rejected, dtype=bool)
    p_adj = np.asarray(res.p_adj, dtype=np.float64)
    expected = np.isfinite(p_adj) & (p_adj <= alpha_word)
    assert np.array_equal(rej, expected)
    ag_rej = res.alias_group_rejected
    assert ag_rej is not None and len(ag_rej) == len(res.words)
    assert res.words.alias_group_rejected is not None
    assert np.array_equal(ag_rej, res.words.alias_group_rejected)


def test_dmk_s21_leverage_guard_constants() -> None:
    """DMK-S21: leverage guard raised to 1e-3 in both calibration and stats."""
    assert calibration._LEVERAGE_GUARD == pytest.approx(1e-3)
    assert stats._LEVERAGE_GUARD == pytest.approx(1e-3)


def test_dmk_s21_nonconverged_ipf_fails_closed_everywhere() -> None:
    """DMK-S21: non-converged IPF (max_iter=1) yields NaN mask/word tests + mask-naming warning."""
    rng = np.random.default_rng(21001)
    seqs = [rng.integers(0, 4, size=2_000, dtype=np.uint8) for _ in range(20)]
    corp = io.corpus_from_sequences(seqs, strand_mode="single")
    m3 = Mask((0, 1, 2))
    tbl = counting.count_mask(corp, m3)

    # 1. stats.scan_mask_with_peeling
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always", UserWarning)
        m_res, w_tbl, _ = stats.scan_mask_with_peeling(tbl, max_iter=1, tol=1e-15, max_peel=4)
    assert np.isnan(m_res.p_value)
    assert np.all(np.isnan(w_tbl.p_value))
    assert np.all(np.isnan(w_tbl.z_score))
    assert any(str(m3.positions) in str(w.message) and "converge" in str(w.message).lower() for w in rec)

    # 2. calibration.stratified_cmh_core
    with warnings.catch_warnings(record=True) as rec_cmh:
        warnings.simplefilter("always", UserWarning)
        cmh = calibration.stratified_cmh_core(
            corp, m3, mode="gc_cmh", n_strata=2, max_iter=1, tol=1e-15, max_peel=4
        )
    assert cmh.n_ipf_nonconverged > 0
    assert np.isnan(cmh.mask_result.p_value)
    assert np.all(np.isnan(cmh.word_table.p_value))
    assert np.all(np.isnan(cmh.word_table.z_score))
    if cmh.word_p_jk is not None:
        assert np.all(np.isnan(cmh.word_p_jk))
    assert any(str(m3.positions) in str(w.message) and "converge" in str(w.message).lower() for w in rec_cmh)

    # 3. pipeline.run_background_scan (CMH and non-CMH)
    for cal_mode in ("gc_block_jackknife", "block_jackknife", "none"):
        with warnings.catch_warnings(record=True) as rec_pl:
            warnings.simplefilter("always", UserWarning)
            res = pipeline.run_background_scan(
                corp,
                ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", ipf_max_iter=1, ipf_tol=1e-15),
                masks=[m3],
                calibration_mode=cal_mode,
            )
        assert all(np.isnan(mr.p_value) for mr in res.mask_results)
        assert np.all(np.isnan(res.words.p_value))
        assert np.all(np.isnan(res.words.z_score))
        assert not np.any(res.rejected)
        assert any(str(m3.positions) in str(w.message) for w in rec_pl), f"missing mask warning for {cal_mode}"


def test_dmk_s21_repeat_only_tandem_no_obs_eq_exp_rejections() -> None:
    """DMK-S21: repeat-only tandem corpora do not reject obs==exp words at r=3 or r=4."""
    for period in (20, 10):
        for order in (3, 4):
            mask = Mask(tuple(range(order)))
            for seed in range(21100, 21105):
                corp = _tandem_corpus(period, seed=seed + period * 100 + order * 10)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", UserWarning)
                    res = pipeline.scan_background(
                        corp,
                        ScanConfig(max_span=order, orders=(order,), explainer="E2", strand_mode="single"),
                        masks=[mask],
                    )
                obs = np.asarray(res.words.obs, dtype=np.float64)
                exp = np.asarray(res.words.exp, dtype=np.float64)
                close_eq = np.isfinite(obs) & np.isfinite(exp) & (np.abs(obs - exp) <= 0.001 * np.maximum(exp, 1.0))
                assert not np.any(res.rejected & close_eq), (
                    f"period={period} r={order} seed={seed} rejected obs≈exp word"
                )


def test_dmk_s22_c6_c7_exclude_r2_by_default_and_preserve_r3(tmp_path: Path) -> None:
    """DMK-S22: C6/C7 exclude r=2 (NaN + warning) by default, opt in cleanly, leave r=3 unchanged."""
    rng = np.random.default_rng(22001)
    seqs = [rng.integers(0, 4, size=800, dtype=np.uint8) for _ in range(40)]
    corp = io.corpus_from_sequences(seqs, strand_mode="single")
    m2 = Mask((0, 1))
    m3 = Mask((0, 1, 2))

    # C7 direct API
    with warnings.catch_warnings(record=True) as rec_c7:
        warnings.simplefilter("always", UserWarning)
        r_c7_both = contrasts.within_sequence_strand_c7(corp, [m2, m3], n_boot=99, seed=11)
        r_c7_only3 = contrasts.within_sequence_strand_c7(corp, [m3], n_boot=99, seed=11)
    assert any("DMK-S22" in str(w.message) for w in rec_c7)
    assert bool(r_c7_both.mask_excluded_sparse[0]) is True
    assert np.isnan(r_c7_both.mask_p_marginal[0])
    assert np.isnan(r_c7_both.mask_p_adj[0])
    assert np.all(np.isnan(r_c7_both.word_obs_t[0]))
    assert np.all(np.isnan(r_c7_both.word_p_adj[0]))
    # r=3 bit-for-bit identical whether r=2 was included (and skipped) or omitted.
    assert np.array_equal(r_c7_both.word_obs_t[1], r_c7_only3.word_obs_t[0], equal_nan=True)
    assert np.array_equal(r_c7_both.word_p_adj[1], r_c7_only3.word_p_adj[0], equal_nan=True)

    # C7 opt-in
    with warnings.catch_warnings(record=True) as rec_c7_opt:
        warnings.simplefilter("always", UserWarning)
        r_c7_opt = contrasts.within_sequence_strand_c7(corp, [m2], n_boot=99, seed=11, allow_r2_inference=True)
    assert not any("DMK-S22" in str(w.message) for w in rec_c7_opt)
    assert bool(r_c7_opt.mask_excluded_sparse[0]) is False
    assert np.isfinite(r_c7_opt.mask_p_marginal[0])

    # C6 direct API
    with warnings.catch_warnings(record=True) as rec_c6:
        warnings.simplefilter("always", UserWarning)
        r_c6_both = contrasts.within_sequence_bins_c6(corp, [m2, m3], n_bins=4, n_boot=99, seed=12)
        r_c6_only3 = contrasts.within_sequence_bins_c6(corp, [m3], n_bins=4, n_boot=99, seed=12)
    assert any("DMK-S22" in str(w.message) for w in rec_c6)
    assert bool(r_c6_both.mask_excluded_sparse[0]) is True
    assert np.isnan(r_c6_both.mask_p_marginal[0])
    assert np.all(np.isnan(r_c6_both.word_obs_t[0]))
    assert np.array_equal(r_c6_both.word_obs_t[1], r_c6_only3.word_obs_t[0], equal_nan=True)

    # pipeline.scan_within_sequence default vs opt-in
    with warnings.catch_warnings(record=True) as rec_pl:
        warnings.simplefilter("always", UserWarning)
        rp = pipeline.scan_within_sequence(corp, masks=[m2, m3], mode="C6_bins", n_boot=99)
    assert any("DMK-S22" in str(w.message) for w in rec_pl)
    assert bool(rp.mask_excluded_sparse[0]) is True
    rp_opt = pipeline.scan_within_sequence(corp, masks=[m2], mode="C6_bins", n_boot=99, allow_r2_inference=True)
    assert bool(rp_opt.mask_excluded_sparse[0]) is False
    assert np.isfinite(rp_opt.mask_p_marginal[0])

    # CLI default vs --allow-r2
    fa = tmp_path / "w.fa"
    _write_fa(fa, [corp.seq_view(i) for i in range(corp.n_seqs)])
    out_def = tmp_path / "w_def"
    with warnings.catch_warnings(record=True) as rec_cli:
        warnings.simplefilter("always", UserWarning)
        rc = cli.main([
            "within", str(fa), "--mode", "C7_strand", "--orders", "2,3", "--max-span", "3",
            "--n-boot", "49", "--format", "json", "--out-dir", str(out_def),
        ])
    assert rc == 0
    assert any("DMK-S22" in str(w.message) for w in rec_cli)
    masks_def = json.loads((out_def / "masks.json").read_text(encoding="utf-8"))
    r2_row = [r for r in masks_def if r["order"] == 2][0]
    assert r2_row["excluded_sparse"] is True
    assert r2_row["p_marginal"] is None or np.isnan(r2_row["p_marginal"])

    out_opt = tmp_path / "w_opt"
    rc_opt = cli.main([
        "within", str(fa), "--mode", "C7_strand", "--orders", "2", "--max-span", "2",
        "--n-boot", "49", "--allow-r2", "--format", "json", "--out-dir", str(out_opt),
    ])
    assert rc_opt == 0
    masks_opt = json.loads((out_opt / "masks.json").read_text(encoding="utf-8"))
    assert masks_opt[0]["excluded_sparse"] is False


def test_dmk_s23_collinear_pair_shares_max_pvalue() -> None:
    """DMK-S23: collinear alias pair shares the larger (more conservative) finite p-value."""
    tbl = WordScanTable(
        mask_idx=np.array([0, 0], dtype=np.int32),
        order=np.array([3, 3], dtype=np.int32),
        word_code=np.array([0, 1], dtype=np.int32),
        obs=np.array([10.0, 10.0]),
        exp=np.array([5.0, 5.0]),
        delta_hat=np.array([0.5, 0.5]),
        delta_is_boundary=np.array([False, False]),
        se_delta=np.array([0.1, 0.1]),
        kirkwood_log_ratio=np.array([0.5, 0.5]),
        z_score=np.array([3.5, 2.5]),
        g2_1=np.array([12.25, 6.25]),
        deviance_bound=np.array([12.25, 6.25]),
        leverage_1_minus_h=np.array([0.5, 0.5]),
        p_value=np.array([1e-3, 1e-2]),
        p_min_tarone=np.array([0.0, 0.0]),
        peel_step=np.array([0, 0], dtype=np.int32),
        is_self_conjugate=np.array([False, False]),
        test_kind=np.array(["T2a_aliased", "T2b_aliased"], dtype=object),
        alias_group=np.array([7, 7], dtype=np.int32),
        suppressed_diffuse_mask=np.array([False, False]),
        alias_group_z=np.array([3.5, 2.5]),
        alias_group_p=np.array([1e-3, 1e-2]),
    )
    bvar = calibration.BlockVarianceResult(
        var_emp=np.array([1.0, 1.0]),
        var_nom=np.array([1.0, 1.0]),
        design_effect=np.array([1.0, 1.0]),
        z_calibrated=np.array([3.5, 2.5]),
        p_calibrated=np.array([1e-3, 1e-2]),
        n_blocks=10,
        effective_blocks=10.0,
        df_t=9.0,
        v_mat=None,
    )
    pipeline._apply_block_jackknife_to_word_table(tbl, bvar)
    p0, p1 = float(tbl.p_value[0]), float(tbl.p_value[1])
    assert p0 == pytest.approx(p1)
    assert float(tbl.alias_group_p[0]) == pytest.approx(p0)
    assert float(tbl.alias_group_p[1]) == pytest.approx(p1)
    # Using min instead of max would pick 1e-3; max picks 1e-2 (the larger p-value).
    assert p0 == pytest.approx(1e-2)
    assert p0 > 1e-3 * 5.0


def test_dmk_s25_dominant_sequence_warning() -> None:
    """DMK-S25: C6/C7 warn when 1-2 dominant sequences hold most window mass."""
    rng = np.random.default_rng(25001)
    seqs = [rng.integers(0, 4, size=20_000, dtype=np.uint8)] + [
        rng.integers(0, 4, size=500, dtype=np.uint8) for _ in range(10)
    ]
    corp = io.corpus_from_sequences(seqs, strand_mode="single")
    m3 = Mask((0, 1, 2))
    with warnings.catch_warnings(record=True) as rec7:
        warnings.simplefilter("always", UserWarning)
        contrasts.within_sequence_strand_c7(corp, [m3], block_size=None, n_boot=49, seed=1)
    assert any("DMK-S25" in str(w.message) for w in rec7)

    with warnings.catch_warnings(record=True) as rec6:
        warnings.simplefilter("always", UserWarning)
        contrasts.within_sequence_bins_c6(corp, [m3], n_bins=4, n_boot=49, seed=1)
    assert any("DMK-S25" in str(w.message) for w in rec6)


def test_dmk_s26_sparse_gc_strata_drop_warning() -> None:
    """DMK-S26: gc_block_jackknife warns with dropped count and retained window % on sparse 4 kb r=4 corpus."""
    rng = np.random.default_rng(26001)
    seqs = [rng.integers(0, 4, size=1_000, dtype=np.uint8) for _ in range(4)]
    corp = io.corpus_from_sequences(seqs, strand_mode="single")
    m4 = Mask((0, 1, 2, 3))
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always", UserWarning)
        calibration.stratified_cmh_core(corp, m4, mode="gc_cmh", n_strata=8, gc_window_bp=1000, min_expected_cell=5.0)
    msgs = [str(w.message) for w in rec]
    assert any("DMK-S26" in m and "%" in m and "dropped" in m.lower() for m in msgs), f"got: {msgs}"


def test_dmk_d15_kernel_sha256(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """DMK-D15: current_kernel_sha256 returns 64-char hex digest when compiled .so exists, else None."""
    digest = val_common.current_kernel_sha256()
    assert isinstance(digest, str) and len(digest) == 64
    int(digest, 16)

    import damask
    monkeypatch.setattr(damask, "_core", None, raising=False)
    assert val_common.current_kernel_sha256(repo_root=tmp_path) is None


def test_dmk_s28_peeled_2v2_own_p_and_block_jk_explore_split() -> None:
    """DMK-S28: peeled 2-vs-2 groups keep own z/p; rejected invariant holds for block_jackknife, explore(), split."""
    m3 = Mask((0, 1, 2))
    found_2v2 = False
    for seed in range(91000, 91045):
        c = _planted_pair_corpus(("TAG", "TCG"), rate=6, strand_mode="single", seed=seed)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res_bj = pipeline.run_background_scan(
                c,
                ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                masks=[m3],
                calibration_mode="block_jackknife",
                multiplicity_mode="holm",
                alpha=0.05,
            )
            res_exp = pipeline.explore(
                c,
                ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                masks=[m3],
                alpha=0.05,
            )
            res_split = pipeline.run_background_scan(
                c,
                ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                masks=[m3],
                calibration_mode="block_jackknife",
                multiplicity_mode="holm",
                alpha=0.05,
                decomposition=DecompositionConfig(joint_fwer_split=(0.75, 0.25)),
            )
        _check_rejected_invariant(res_bj, 0.05)
        _check_rejected_invariant(res_exp, 0.05)
        _check_rejected_invariant(res_split, 0.05 * 0.75)

        w = res_bj.words
        is_peeled_2v2 = (
            np.isin(w.test_kind, ("T2a_alias_group", "T2b_alias_group"))
            & (w.peel_step > 0)
            & (w.alias_group >= 0)
        )
        if np.any(is_peeled_2v2):
            found_2v2 = True
            for gid in np.unique(w.alias_group[is_peeled_2v2]).tolist():
                rows = np.flatnonzero(is_peeled_2v2 & (w.alias_group == gid))
                # Members of a peeled 2-vs-2 group must keep their own distinct p/z, not alias_group_p/z.
                own_z = np.asarray(w.z_score[rows], dtype=np.float64)
                own_p = np.asarray(w.p_value[rows], dtype=np.float64)
                grp_z = np.asarray(w.alias_group_z[rows], dtype=np.float64)
                grp_p = np.asarray(w.alias_group_p[rows], dtype=np.float64)
                assert np.all(np.isfinite(own_z)) and np.all(np.isfinite(own_p))
                assert not np.allclose(np.abs(own_z), np.abs(grp_z), atol=1e-8, rtol=1e-8) or not np.allclose(
                    own_p, grp_p, atol=1e-8, rtol=1e-8
                )
            break
    assert found_2v2, "Could not find a seed with a peeled 2-vs-2 alias group"


def test_dmk_s21_peel_step_nonconvergence_fails_closed(monkeypatch: pytest.MonkeyPatch) -> None:
    """DMK-S21 Findings 1-3: peel non-convergence fails closed even if next step converges or Rao-Scott runs."""
    import dataclasses
    from damask import ipf as ipf_mod
    from damask.types import MaskTestResult

    # Strong dual planted motif guarantees >= 2 sequential single-word peel steps.
    c = _planted_pair_corpus(("TAG", "CGA"), rate=10, strand_mode="single", n_seqs=80, seq_len=1_500, seed=21200)
    m3 = Mask((0, 1, 2))
    tbl = counting.count_mask(c, m3)
    real_ipf = ipf_mod.ipf
    real_batch = ipf_mod.ipf_batch

    # 1. stats.scan_mask_with_peeling: initial m0 converges, step-1 peel fails, later steps converge.
    calls = {"n": 0, "step1_failed": False}

    def _flaky_ipf(*args, **kwargs):
        calls["n"] += 1
        res = real_ipf(*args, **kwargs)
        mask_arg = kwargs.get("mask")
        if mask_arg is not None and int(np.count_nonzero(~mask_arg)) == 1:
            calls["step1_failed"] = True
            return dataclasses.replace(res, converged=False)
        return res

    with warnings.catch_warnings(record=True) as rec1:
        warnings.simplefilter("always", UserWarning)
        m_res, w_tbl, _ = stats.scan_mask_with_peeling(tbl, max_peel=4, peel_alpha=1e-2, ipf_fn=_flaky_ipf)
    assert calls["step1_failed"] is True
    assert np.isnan(m_res.p_value)
    assert m_res.ipf is not None and m_res.ipf.converged is False
    assert np.all(np.isnan(w_tbl.p_value))
    assert np.all(np.isnan(w_tbl.z_score))
    if w_tbl.alias_group_p is not None:
        assert np.all(np.isnan(w_tbl.alias_group_p))
    if w_tbl.alias_group_z is not None:
        assert np.all(np.isnan(w_tbl.alias_group_z))
    assert any(str(m3.positions) in str(w.message) and "converge" in str(w.message).lower() for w in rec1)

    # 2. pipeline.run_background_scan: rao_scott_scale_t1 must NOT resurrect NaN after peel non-convergence.
    for cal_mode in ("block_jackknife", "none"):
        state = {"step1_failed": False}

        def _flaky_pipe_ipf(*args, **kwargs):
            res = real_ipf(*args, **kwargs)
            mask_arg = kwargs.get("mask")
            if mask_arg is not None and int(np.count_nonzero(~mask_arg)) == 1:
                state["step1_failed"] = True
                return dataclasses.replace(res, converged=False)
            return res

        def _flaky_pipe_batch(*args, **kwargs):
            exp_b, extrap_b, conv_b, n_iter_b = real_batch(*args, **kwargs)
            masks_b = kwargs.get("masks_batch")
            if masks_b is not None:
                n_bl = np.sum(~np.asarray(masks_b, dtype=bool), axis=tuple(range(1, masks_b.ndim)))
                hit = n_bl == 1
                if np.any(hit):
                    state["step1_failed"] = True
                    conv_b = np.where(hit, False, conv_b)
            return exp_b, extrap_b, conv_b, n_iter_b

        monkeypatch.setattr(ipf_mod, "ipf", _flaky_pipe_ipf)
        monkeypatch.setattr(ipf_mod, "ipf_batch", _flaky_pipe_batch)
        with warnings.catch_warnings(record=True) as rec_p:
            warnings.simplefilter("always", UserWarning)
            res = pipeline.run_background_scan(
                c,
                ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-2),
                masks=[m3],
                calibration_mode=cal_mode,
                rao_scott=True,
                max_peel=4,
            )
        assert state["step1_failed"] is True
        assert res.n_ipf_nonconverged >= 1
        assert all(np.isnan(mr.p_value) for mr in res.mask_results), f"Rao-Scott resurrected p_value for {cal_mode}"
        assert np.all(np.isnan(res.words.p_value))
        assert np.all(np.isnan(res.words.z_score))
        assert not np.any(res.rejected)
        assert any(str(m3.positions) in str(w.message) and "converge" in str(w.message).lower() for w in rec_p)

    # Restore real IPF for direct Rao-Scott and CMH checks below.
    monkeypatch.setattr(ipf_mod, "ipf", real_ipf)
    monkeypatch.setattr(ipf_mod, "ipf_batch", real_batch)

    # 3. Direct calibration.rao_scott_scale_t1 with NaN p_value and with ipf.converged=False.
    blk = counting.count_mask_blocks(c, m3, block_size=2_000)
    m_ok, _, f0 = stats.scan_mask_with_peeling(tbl, max_peel=0)
    m_nan_p = MaskTestResult(
        mask=m_ok.mask, g2=m_ok.g2, df=m_ok.df, p_value=float("nan"),
        rs_scale=1.0, df_eff=float(m_ok.df), ipf=m_ok.ipf,
    )
    rs_nan = calibration.rao_scott_scale_t1(m_nan_p, tbl, blk, f0)
    assert np.isnan(rs_nan.p_value)
    m_nc_ipf = MaskTestResult(
        mask=m_ok.mask, g2=m_ok.g2, df=m_ok.df, p_value=m_ok.p_value,
        rs_scale=1.0, df_eff=float(m_ok.df),
        ipf=dataclasses.replace(m_ok.ipf, converged=False),
    )
    rs_nc = calibration.rao_scott_scale_t1(m_nc_ipf, tbl, blk, f0)
    assert np.isnan(rs_nc.p_value)

    # 4. CMH peel-step non-convergence clears alias_group_z and alias_group_p as well.
    cmh_state = {"calls": 0}

    def _flaky_cmh_ipf(*args, **kwargs):
        cmh_state["calls"] += 1
        res = real_ipf(*args, **kwargs)
        mask_arg = kwargs.get("mask")
        if mask_arg is not None and not np.all(mask_arg):
            return dataclasses.replace(res, converged=False)
        return res

    monkeypatch.setattr(ipf_mod, "ipf", _flaky_cmh_ipf)
    with warnings.catch_warnings(record=True) as rec_cmh:
        warnings.simplefilter("always", UserWarning)
        cmh_res = calibration.stratified_cmh_core(
            c, m3, mode="gc_cmh", n_strata=2, max_peel=4, peel_alpha=1e-2, compute_blocks=True, block_size=2_000
        )
    assert cmh_res.n_ipf_nonconverged > 0
    assert np.isnan(cmh_res.mask_result.p_value)
    assert np.all(np.isnan(cmh_res.word_table.p_value))
    assert np.all(np.isnan(cmh_res.word_table.z_score))
    if cmh_res.word_table.alias_group_z is not None:
        assert np.all(np.isnan(cmh_res.word_table.alias_group_z))
    if cmh_res.word_table.alias_group_p is not None:
        assert np.all(np.isnan(cmh_res.word_table.alias_group_p))
    if cmh_res.word_p_jk is not None:
        assert np.all(np.isnan(cmh_res.word_p_jk))
    assert any(str(m3.positions) in str(w.message) and "converge" in str(w.message).lower() for w in rec_cmh)
