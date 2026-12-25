"""Rule-removal tests for Damask v1.0 (DMK-S39, controls, detectors, exploration, batch)."""

from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from damask import (
    EXPLORATION_CAUTION,
    ControlSpec,
    ExplorationLedger,
    TargetSpec,
    batch_project,
    build_signature,
    cli,
    detect_activity,
    detect_strand,
    explore_signature,
    io,
    reproducibility_cosine,
)
from damask.masks import build_rc_word_perm
from damask.types import Mask


def _trans_cdf(probs: tuple[float, float, float, float], oe: float) -> np.ndarray:
    p = np.asarray(probs, dtype=np.float64)
    m = np.tile(p, (4, 1))
    m[1, 2] *= oe  # CpG O/E
    return (m / m.sum(axis=1, keepdims=True)).cumsum(axis=1)


def _unbal_islands_strand(G: int, L: int, seed: int):
    """CpG-depleted bulk (O/E=0.25) + GC-skewed CpG-rich island (O/E=0.90, 200 bp)."""
    rng = np.random.default_rng(seed)
    cums = np.stack([
        _trans_cdf((0.30, 0.20, 0.20, 0.30), 0.25),
        _trans_cdf((0.175, 0.2925, 0.3575, 0.175), 0.90),
    ])
    b = np.empty((G, L), dtype=np.uint8)
    z = np.zeros((G, L), dtype=np.int8)
    for g in range(G):
        st = int(rng.integers(0, L - 200))
        z[g, st : st + 200] = 1
    x = rng.integers(0, 4, G)
    u = rng.random((G, L))
    for i in range(L):
        x = np.minimum((u[:, i, None] > cums[z[:, i], x]).sum(axis=1), 3)
        b[:, i] = x
    return io.corpus_from_sequences([b[g] for g in range(G)], strand_mode="single"), [f"g{i}" for i in range(G)]


def _planted_strand(G: int, L: int, motif: tuple[int, ...], copies: int, seed: int):
    rng = np.random.default_rng(seed)
    seqs = []
    k = len(motif)
    for _ in range(G):
        s = rng.integers(0, 4, size=L, dtype=np.uint8)
        for _ in range(copies):
            p = int(rng.integers(0, L - k + 1))
            s[p : p + k] = motif
        seqs.append(s)
    return io.corpus_from_sequences(seqs, strand_mode="single"), [f"g{i}" for i in range(G)]


def test_dmk_s39_excess_removes_reproducible_composition_artifact() -> None:
    """Fails if build_signature/reproducibility_cosine revert to raw vectors (DMK-S39)."""
    m3 = Mask((0, 1, 2))
    ca, ua = _unbal_islands_strand(150, 2000, seed=101)
    cb, ub = _unbal_islands_strand(150, 2000, seed=102)
    sa = build_signature(ca, [m3], name="a", kind="strand", unit_ids=ua, n_decoys=0, n_composition_shuffles=5, seed=1)
    sb = build_signature(cb, [m3], name="b", kind="strand", unit_ids=ub, n_decoys=0, n_composition_shuffles=5, seed=2)

    rep = reproducibility_cosine(sa, sb)[0]
    # Raw vectors reproduce the unbalanced island composition strongly (>0.5); excess must NOT!
    assert rep.raw_cosine > 0.50
    assert abs(rep.cosine) < 0.40
    assert rep.lower_ci < 0.70
    # Split-half excess reproducibility is also suppressed relative to raw split-half.
    ea = sa.entries[0]
    assert ea.raw_split_half_cosine_median > 0.40
    assert ea.split_half_cosine_median < ea.raw_split_half_cosine_median - 0.25


def test_controls_matched_unmatched_none_and_composition_match_warning() -> None:
    """Fails if custom controls stop subtracting, stop adding variance, or stop warning when far off."""
    m3 = Mask((0, 1, 2))
    corp, uids = _planted_strand(50, 1200, (3, 0, 2), 12, seed=201)

    # Matched control equal to target cancels the signal completely (zero excess & zero variance -> untested).
    s_same = build_signature(
        corp, [m3], name="same", kind="strand", unit_ids=uids,
        control=ControlSpec(kind="matched", corpus=corp, unit_ids=uids), n_decoys=0,
    )
    assert s_same.entries[0].status == "untested"
    assert s_same.entries[0].untested_reason == "zero_unit_variance"
    assert "custom_control" in s_same.scope_reasons

    # Matched control containing the SAME planted signal (with independent background) removes the signal while staying tested.
    ctrl_sig, ctrl_sig_u = _planted_strand(50, 1200, (3, 0, 2), 12, seed=209)
    s_same_sig = build_signature(
        corp, [m3], name="same_sig", kind="strand", unit_ids=uids,
        control=ControlSpec(kind="matched", corpus=ctrl_sig, unit_ids=uids), n_decoys=0,
    )
    assert s_same_sig.calibration_label == "outside calibrated scope"
    assert "custom_control" in s_same_sig.scope_reasons
    assert s_same_sig.entries[0].norm < 0.45 * s_same_sig.entries[0].raw_norm
    assert s_same_sig.entries[0].omnibus_p > 0.05

    # Unmatched control adds its variance -> excess cov >= raw cov trace.
    ctrl_c, ctrl_u = _planted_strand(50, 1200, (3, 0, 2), 0, seed=202)
    s_none = build_signature(corp, [m3], name="none", kind="strand", unit_ids=uids, control="none", n_decoys=0)
    s_unm = build_signature(
        corp, [m3], name="unm", kind="strand", unit_ids=uids,
        control=ControlSpec(kind="unmatched", corpus=ctrl_c, unit_ids=ctrl_u), n_decoys=0,
    )
    assert s_none.calibration_label == "no control"
    assert s_unm.calibration_label == "outside calibrated scope"
    assert np.trace(s_unm.entries[0].covariance) > np.trace(s_none.entries[0].covariance)

    # Far-off composition match emits UserWarning and marks far_off=True.
    rng = np.random.default_rng(203)
    bad_ctrl = io.corpus_from_sequences(
        [rng.choice(4, size=1200, p=[0.45, 0.05, 0.05, 0.45]).astype(np.uint8) for _ in range(50)],
        strand_mode="single",
    )
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always", UserWarning)
        s_bad = build_signature(
            corp, [m3], name="bad", kind="strand", unit_ids=uids,
            control=ControlSpec(kind="unmatched", corpus=bad_ctrl, unit_ids=ctrl_u), n_decoys=0,
        )
    cm = s_bad.entries[0].composition_match
    assert cm is not None and cm.far_off is True
    assert cm.base_max_abs_diff > 0.10
    assert "control_composition_far_off" in s_bad.warnings
    assert any("far from target" in str(w.message) for w in rec)


def test_short_sequence_whole_window_recorded() -> None:
    """Fails if sequences shorter than window_bp are dropped or not recorded."""
    m3 = Mask((0, 1, 2))
    corp, uids = _planted_strand(80, 40, (3, 0, 2), 1, seed=301)
    sig = build_signature(corp, [m3], name="short40", kind="strand", unit_ids=uids, n_decoys=0, n_composition_shuffles=2, seed=1)
    e = sig.entries[0]
    assert e.status == "tested"
    assert e.short_sequence_used_whole is True
    assert e.n_short_sequences == 80


def test_activity_detector_disjoint_and_paired_units() -> None:
    """Fails if activity detector fails to separate planted group or handle paired shared units."""
    m3 = Mask((0, 1, 2))
    cx, _ = _planted_strand(40, 2000, (3, 0, 2), 20, seed=401)
    cy, _ = _planted_strand(40, 2000, (3, 0, 2), 0, seed=402)
    seqs = [cx.seq_view(i) for i in range(40)] + [cy.seq_view(i) for i in range(40)]
    lbl = np.array([1] * 40 + [0] * 40, dtype=np.int32)
    uids_disj = [f"x{i}" for i in range(40)] + [f"y{i}" for i in range(40)]
    corp_disj = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)

    res = detect_activity(corp_disj, [m3], unit_ids=uids_disj, n_composition_shuffles=5, n_omnibus_boot=999, n_strand_flips=1000, seed=10)[0]
    assert res.status == "tested"
    assert res.calibration_label == "calibrated"
    assert res.paired_units is False
    assert res.rejected is True

    # Shared units -> paired deletion (identical X & Y cancels to exact zero norm / untested zero_unit_variance).
    uids_pair = [f"g{i}" for i in range(40)] + [f"g{i}" for i in range(40)]
    corp_same = io.corpus_from_sequences([cx.seq_view(i) for i in range(40)] * 2, strand_mode="single", labels=lbl)
    res_pair = detect_activity(corp_same, [m3], unit_ids=uids_pair, n_composition_shuffles=2, n_strand_flips=100, seed=11)[0]
    assert res_pair.paired_units is True
    assert res_pair.status == "untested" and res_pair.untested_reason == "zero_unit_variance"


def test_strand_flip_self_check_sound_halved_se_and_ungrouped_copies() -> None:
    """Fails if strand-flip stops catching halved error bars or labelled-but-ungrouped copies."""
    m3 = Mask((0, 1, 2))
    corp, uids = _planted_strand(50, 1500, (3, 0, 2), 0, seed=501)

    r_ok = detect_strand(corp, [m3], unit_ids=uids, n_composition_shuffles=5, n_omnibus_boot=999, n_strand_flips=1000, seed=1)[0]
    assert r_ok.strand_flip_check is not None
    assert r_ok.strand_flip_check.passed is True
    assert r_ok.strand_flip_check.reject_rate <= 0.08
    assert r_ok.calibration_label == "calibrated"

    # Halved SE -> reject rate jumps well above 8% -> failed self-check!
    r_half = detect_strand(corp, [m3], unit_ids=uids, n_composition_shuffles=2, n_omnibus_boot=199, n_strand_flips=500, seed=2, _se_scale=0.5)[0]
    assert r_half.strand_flip_check is not None
    assert r_half.strand_flip_check.reject_rate > 0.15
    assert r_half.strand_flip_check.passed is False
    assert r_half.calibration_label == "failed self-check"

    # Labelled-but-ungrouped copies: 2x copies per family passed without grouping, flip groups by family!
    seqs_dup = [corp.seq_view(i) for i in range(40)] + [corp.seq_view(i) for i in range(40)]
    fam_ids = [f"f{i}" for i in range(40)] + [f"f{i}" for i in range(40)]
    c_dup = io.corpus_from_sequences(seqs_dup, strand_mode="single")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r_dup = detect_strand(
            c_dup, [m3], unit_ids=[f"row{i}" for i in range(80)],
            n_composition_shuffles=2, n_omnibus_boot=199, n_strand_flips=500, seed=3,
            _flip_unit_ids=fam_ids,
        )[0]
    assert r_dup.strand_flip_check is not None
    assert r_dup.strand_flip_check.reject_rate > 0.15
    assert r_dup.calibration_label == "failed self-check"


def test_calibrated_scope_every_criterion_and_duplicate_family_warning() -> None:
    """Fails if any calibrated-scope gate in Spec §3 stops firing."""
    m3 = Mask((0, 1, 2))
    m2 = Mask((0, 1))
    corp, uids = _planted_strand(35, 1000, (3, 0, 2), 0, seed=601)

    # Valid calibrated run
    ok = detect_strand(corp, [m3], unit_ids=uids, n_composition_shuffles=5, n_omnibus_boot=999, n_strand_flips=1000, seed=1)[0]
    assert ok.calibration_label == "calibrated" and ok.scope_reasons == ()

    # Order outside {3, 4}: use order 2 with unmatched control so excess variance is non-zero
    ctrl_m2, ctrl_m2_u = _planted_strand(35, 1000, (3, 0, 2), 0, seed=609)
    r_ord = detect_strand(
        corp, [m2], unit_ids=uids,
        control=ControlSpec(kind="unmatched", corpus=ctrl_m2, unit_ids=ctrl_m2_u),
        n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=1,
    )[0]
    assert r_ord.calibration_label == "outside calibrated scope" and "order_outside_3_4" in r_ord.scope_reasons
    # Also confirm order 2 with builtin control yields untested (dinuc shuffle preserves 2-mers exactly).
    r_m2_bi = detect_strand(corp, [m2], unit_ids=uids, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=1)[0]
    assert r_m2_bi.status == "untested" and r_m2_bi.untested_reason == "zero_unit_variance"

    # Missing family labels
    r_nou = detect_strand(corp, [m3], unit_ids=None, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=1)[0]
    assert r_nou.calibration_label == "outside calibrated scope" and "unit_ids_missing" in r_nou.scope_reasons

    # Fewer than 30 units
    c_sm, u_sm = _planted_strand(20, 1000, (3, 0, 2), 0, seed=602)
    r_sm = detect_strand(c_sm, [m3], unit_ids=u_sm, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=1)[0]
    assert r_sm.calibration_label == "outside calibrated scope" and "n_units_lt_30" in r_sm.scope_reasons

    # Dominant unit > 0.20 share
    rng = np.random.default_rng(603)
    dom_seqs = [rng.integers(0, 4, size=10000, dtype=np.uint8)] + [rng.integers(0, 4, size=500, dtype=np.uint8) for _ in range(34)]
    c_dom = io.corpus_from_sequences(dom_seqs, strand_mode="single")
    r_dom = detect_strand(c_dom, [m3], unit_ids=[f"d{i}" for i in range(35)], n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=1)[0]
    assert r_dom.calibration_label == "outside calibrated scope" and "max_unit_share_gt_0.20" in r_dom.scope_reasons

    # Control = none
    r_noctrl = detect_strand(corp, [m3], unit_ids=uids, control="none", n_omnibus_boot=99, n_strand_flips=100, seed=1)[0]
    assert r_noctrl.calibration_label == "no control"

    # Duplicate sequence across distinct families warns without blocking.
    seqs_df = [corp.seq_view(0).copy()] + [corp.seq_view(i) for i in range(34)]
    c_df = io.corpus_from_sequences(seqs_df, strand_mode="single")
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always", UserWarning)
        r_df = detect_strand(c_df, [m3], unit_ids=uids, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=1)[0]
    assert r_df.status == "tested"
    assert "duplicate_sequences_across_families" in r_df.warnings
    assert any("duplicate sequence" in str(w.message).lower() for w in rec)


def test_exploration_grouping_caution_and_ledger_fdr(tmp_path: Path) -> None:
    """Fails if exploration drops caution, names a single culprit in a tied group, or breaks ledger FDR."""
    m3 = Mask((0, 1, 2))
    corp, uids = _planted_strand(50, 1500, (3, 0, 2), 18, seed=701)
    sig = build_signature(corp, [m3], name="exp_src", kind="strand", unit_ids=uids, n_decoys=0, n_composition_shuffles=2, seed=1)
    exp = explore_signature(sig, top_k_per_mask=10)
    assert exp.caution == EXPLORATION_CAUTION
    assert exp.to_dict()["caution"] == EXPLORATION_CAUTION
    assert len(exp.ranked_leads) > 0
    # Top lead on palindromic strand mask must group TAG with its RC conjugate CTA!
    top = exp.ranked_leads[0]
    assert top.caution == EXPLORATION_CAUTION
    assert top.is_group is True
    assert "rc_conjugate" in top.group_reasons
    assert top.signed_effect is None
    assert "TAG" in top.words and "CTA" in top.words

    # Ledger persistence + BH FDR
    ledger_p = tmp_path / "ledger.json"
    ledger = ExplorationLedger()
    ledger.record(exp, dataset_name="planted")
    corp_null, uids_null = _planted_strand(50, 1500, (3, 0, 2), 0, seed=702)
    exp_null = explore_signature(corp_null, masks=[m3], name="null_src", kind="strand", unit_ids=uids_null, n_composition_shuffles=2, seed=2)
    ledger.record(exp_null, dataset_name="null")
    ledger.save(ledger_p)
    reloaded = ExplorationLedger.load(ledger_p)
    fdr = reloaded.fdr_table(alpha=0.05)
    assert fdr["caution"] == EXPLORATION_CAUTION
    assert fdr["n_rows"] == 2 and fdr["n_tested"] == 2
    assert fdr["rows"][0]["p_adj_bh"] <= fdr["rows"][1]["p_adj_bh"]


def test_batch_project_holm_and_bh() -> None:
    """Fails if batch_project does not adjust across all (signature, target, mask) pairs."""
    m3 = Mask((0, 1, 2))
    ca, ua = _planted_strand(40, 1200, (3, 0, 2), 12, seed=801)
    cb, ub = _planted_strand(40, 1200, (3, 0, 2), 0, seed=802)
    sa = build_signature(ca, [m3], name="sa", kind="strand", unit_ids=ua, n_decoys=5, n_composition_shuffles=2, seed=1)
    sb = build_signature(cb, [m3], name="sb", kind="strand", unit_ids=ub, n_decoys=5, n_composition_shuffles=2, seed=2)
    t1, u1 = _planted_strand(40, 1200, (3, 0, 2), 12, seed=803)
    t2, u2 = _planted_strand(40, 1200, (3, 0, 2), 0, seed=804)
    targets = [
        TargetSpec(name="t1", corpus=t1, target_kind="strand", unit_ids=u1),
        TargetSpec(name="t2", corpus=t2, target_kind="strand", unit_ids=u2),
    ]
    b_conf = batch_project([sa, sb], targets, mode="confirm", n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=10)
    b_exp = batch_project([sa, sb], targets, mode="explore", n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=10)
    assert b_conf.family_size == 4 and len(b_conf.rows) == 4
    assert b_conf.caution is None
    assert b_exp.caution == EXPLORATION_CAUTION
    for rc, re in zip(b_conf.rows, b_exp.rows):
        assert rc["p_adj"] == rc["p_adj_holm"]
        assert re["p_adj"] == re["p_adj_bh"]
        assert re["p_adj_bh"] <= re["p_adj_holm"] + 1e-12


def test_cli_v1_subcommands_smoke(tmp_path: Path) -> None:
    """Smoke test detect-strand, detect-activity, explore-signature, and batch-project CLI."""
    alpha = np.array(["A", "C", "G", "T"], dtype="<U1")
    rng = np.random.default_rng(901)
    seqs = [rng.integers(0, 4, size=500, dtype=np.uint8) for _ in range(32)]
    fa = tmp_path / "seqs.fa"
    fa.write_text("".join(f">s{i}\n{''.join(alpha[s].tolist())}\n" for i, s in enumerate(seqs)), encoding="utf-8")
    lbl = tmp_path / "lbl.tsv"
    lbl.write_text("".join(f"{1 if i < 16 else 0}\n" for i in range(32)), encoding="utf-8")
    uids = tmp_path / "uids.tsv"
    uids.write_text("".join(f"s{i}\tu{i}\n" for i in range(32)), encoding="utf-8")

    out_ds = tmp_path / "ds.json"
    assert cli.main(["detect-strand", str(fa), "--units", str(uids), "--masks", "0,1,2", "--n-composition-shuffles", "2", "--n-strand-flips", "100", "--out", str(out_ds)]) == 0
    assert json.loads(out_ds.read_text(encoding="utf-8"))[0]["status"] == "tested"

    out_da = tmp_path / "da.json"
    assert cli.main(["detect-activity", str(fa), "--labels", str(lbl), "--units", str(uids), "--masks", "0,1,2", "--n-composition-shuffles", "2", "--n-strand-flips", "100", "--out", str(out_da)]) == 0
    assert json.loads(out_da.read_text(encoding="utf-8"))[0]["detector_kind"] == "activity"

    out_ex = tmp_path / "ex.json"
    ledger = tmp_path / "led.json"
    assert cli.main(["explore-signature", str(fa), "--kind", "strand", "--units", str(uids), "--masks", "0,1,2", "--n-composition-shuffles", "2", "--ledger", str(ledger), "--out", str(out_ex)]) == 0
    assert json.loads(out_ex.read_text(encoding="utf-8"))["caution"] == EXPLORATION_CAUTION
    assert ledger.exists()

    sig_p = tmp_path / "s.sig.json"
    assert cli.main(["signature", str(fa), "--name", "s", "--kind", "strand", "--units", str(uids), "--masks", "0,1,2", "--n-decoys", "3", "--n-composition-shuffles", "2", "--out", str(sig_p)]) == 0
    manifest = tmp_path / "targets.json"
    manifest.write_text(json.dumps([{"name": "t1", "fasta": str(fa), "target_kind": "strand", "units": str(uids)}]), encoding="utf-8")
    out_bt = tmp_path / "batch.json"
    assert cli.main(["batch-project", "--signature", str(sig_p), "--targets-manifest", str(manifest), "--mode", "explore", "--n-composition-shuffles", "2", "--out", str(out_bt)]) == 0
    assert json.loads(out_bt.read_text(encoding="utf-8"))["caution"] == EXPLORATION_CAUTION


def test_asymmetric_gap_refused_and_symmetric_gaps_calibrated() -> None:
    """Fails if asymmetric gaps run in strand/activity mode or symmetric gaps fail calibration."""
    m_asym = Mask((0, 1, 3))
    m_sym3 = Mask((0, 2, 4))
    m_sym4 = Mask((0, 1, 5, 6))
    cx, ux = _planted_strand(40, 2500, (3, 0, 2), 0, seed=1001)
    cy, uy = _planted_strand(40, 2500, (3, 0, 2), 0, seed=1002)
    lbl = np.array([1] * 40 + [0] * 40, dtype=np.int32)
    c_act = io.corpus_from_sequences([cx.seq_view(i) for i in range(40)] + [cy.seq_view(i) for i in range(40)], strand_mode="single", labels=lbl)
    u_act = [f"x{i}" for i in range(40)] + [f"y{i}" for i in range(40)]

    sig = build_signature(cx, [m_asym, m_sym3, m_sym4], name="gaps", kind="strand", unit_ids=ux, n_decoys=0, n_composition_shuffles=5, seed=1)
    assert sig.entries[0].status == "untested"
    assert sig.entries[0].untested_reason == "asymmetric_gap_not_supported_in_strand_mode"
    assert sig.entries[1].status == "tested" and sig.entries[1].calibration_label == "calibrated"
    assert sig.entries[2].status == "tested" and sig.entries[2].calibration_label == "calibrated"

    ds = detect_strand(cx, [m_asym, m_sym3, m_sym4], unit_ids=ux, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=2)
    assert ds[0].status == "untested" and ds[0].untested_reason == "asymmetric_gap_not_supported_in_strand_mode"
    assert ds[1].status == "tested" and ds[2].status == "tested"

    da = detect_activity(c_act, [m_asym, m_sym3], unit_ids=u_act, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=3)
    assert da[0].status == "untested" and da[0].untested_reason == "asymmetric_gap_not_supported_in_strand_mode"
    assert da[1].status == "tested"


def test_strong_local_strand_skew_warning_fires_and_stays_silent_on_uniform() -> None:
    """Fails if Spec §3 strong local GC strand-skew warning disappears or false-alarms on uniform."""
    m3 = Mask((0, 1, 2))
    rng = np.random.default_rng(1101)
    # 300-bp island with strong GC skew ~0.29 (G=0.39, C=0.21, A=0.20, T=0.20)
    skew_seqs = []
    for _ in range(40):
        s = rng.integers(0, 4, size=1500, dtype=np.uint8)
        s[:300] = rng.choice(4, size=300, p=[0.20, 0.21, 0.39, 0.20]).astype(np.uint8)
        skew_seqs.append(s)
    c_skew = io.corpus_from_sequences(skew_seqs, strand_mode="single")
    uids = [f"g{i}" for i in range(40)]
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always", UserWarning)
        r_sk = detect_strand(c_skew, [m3], unit_ids=uids, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=1)[0]
    assert "strong_local_strand_skew" in r_sk.warnings
    assert any("strong local gc strand skew" in str(w.message).lower() for w in rec)

    c_uni, u_uni = _planted_strand(40, 1500, (3, 0, 2), 0, seed=1102)
    r_un = detect_strand(c_uni, [m3], unit_ids=u_uni, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=2)[0]
    assert "strong_local_strand_skew" not in r_un.warnings


def test_activity_strand_flip_sound_planted_halved_se_and_ungrouped() -> None:
    """Fails if detect_activity strand-flip mislabels sound data or misses halved SE / ungrouped copies."""
    m3 = Mask((0, 1, 2))
    cx0, _ = _planted_strand(40, 1500, (3, 0, 2), 0, seed=1201)
    cy0, _ = _planted_strand(40, 1500, (3, 0, 2), 0, seed=1202)
    cx20, _ = _planted_strand(40, 1500, (3, 0, 2), 20, seed=1203)
    lbl = np.array([1] * 40 + [0] * 40, dtype=np.int32)
    u = [f"x{i}" for i in range(40)] + [f"y{i}" for i in range(40)]

    c_null = io.corpus_from_sequences([cx0.seq_view(i) for i in range(40)] + [cy0.seq_view(i) for i in range(40)], strand_mode="single", labels=lbl)
    c_sig = io.corpus_from_sequences([cx20.seq_view(i) for i in range(40)] + [cy0.seq_view(i) for i in range(40)], strand_mode="single", labels=lbl)

    r_null = detect_activity(c_null, [m3], unit_ids=u, n_composition_shuffles=5, n_omnibus_boot=999, n_strand_flips=1000, seed=1)[0]
    assert r_null.strand_flip_check is not None and r_null.strand_flip_check.passed is True
    assert r_null.calibration_label == "calibrated"

    r_sig = detect_activity(c_sig, [m3], unit_ids=u, n_composition_shuffles=5, n_omnibus_boot=999, n_strand_flips=1000, seed=2)[0]
    assert r_sig.strand_flip_check is not None and r_sig.strand_flip_check.passed is True
    assert r_sig.calibration_label == "calibrated"

    r_half = detect_activity(c_null, [m3], unit_ids=u, n_composition_shuffles=2, n_omnibus_boot=199, n_strand_flips=500, seed=3, _se_scale=0.5)[0]
    assert r_half.strand_flip_check is not None and r_half.strand_flip_check.passed is False
    assert r_half.calibration_label == "failed self-check"

    # Labelled-but-ungrouped copies in activity detector
    sx_d = [cx0.seq_view(i) for i in range(25)] * 2
    sy_d = [cy0.seq_view(i) for i in range(25)] * 2
    lbl_d = np.array([1] * 50 + [0] * 50, dtype=np.int32)
    c_d = io.corpus_from_sequences(sx_d + sy_d, strand_mode="single", labels=lbl_d)
    fams = [f"fx{i}" for i in range(25)] * 2 + [f"fy{i}" for i in range(25)] * 2
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r_d = detect_activity(
            c_d, [m3], unit_ids=[f"r{i}" for i in range(100)],
            n_composition_shuffles=2, n_omnibus_boot=199, n_strand_flips=500, seed=4,
            _flip_unit_ids=fams,
        )[0]
    assert r_d.strand_flip_check is not None and r_d.strand_flip_check.passed is False
    assert r_d.calibration_label == "failed self-check"


def test_omnibus_strand_flip_same_planted_both_groups_and_strong_strand_hit() -> None:
    """Fails if omnibus strand-flip check strips mu*mu^T from WB null and flags real signal."""
    m3 = Mask((0, 1, 2))
    cx15, _ = _planted_strand(50, 2000, (3, 0, 2), 15, seed=1301)
    cy15, _ = _planted_strand(50, 2000, (3, 0, 2), 15, seed=1302)
    lbl = np.array([1] * 50 + [0] * 50, dtype=np.int32)
    u_act = [f"x{i}" for i in range(50)] + [f"y{i}" for i in range(50)]
    c_both = io.corpus_from_sequences(
        [cx15.seq_view(i) for i in range(50)] + [cy15.seq_view(i) for i in range(50)],
        strand_mode="single", labels=lbl,
    )
    r_both = detect_activity(
        c_both, [m3], unit_ids=u_act,
        n_composition_shuffles=5, n_omnibus_boot=999, n_strand_flips=1000, seed=11,
    )[0]
    assert r_both.strand_flip_check is not None
    assert r_both.strand_flip_check.passed is True, f"reject_rate={r_both.strand_flip_check.reject_rate}"
    assert r_both.strand_flip_check.reject_rate < 0.08
    assert r_both.calibration_label == "calibrated"

    cs20, u_s = _planted_strand(50, 2000, (3, 0, 2), 20, seed=1303)
    r_str = detect_strand(
        cs20, [m3], unit_ids=u_s,
        n_composition_shuffles=5, n_omnibus_boot=999, n_strand_flips=1000, seed=12,
    )[0]
    assert r_str.strand_flip_check is not None
    assert r_str.strand_flip_check.passed is True, f"reject_rate={r_str.strand_flip_check.reject_rate}"
    assert r_str.strand_flip_check.reject_rate < 0.08
    assert r_str.calibration_label == "calibrated"


def test_detector_signature_subset_unequal_groups_and_decoy_ranks_json() -> None:
    """Fails if detector wrapper over-adjusts Holm across omitted masks, clobbers X/Y counts, or drops decoy_ranks."""
    import math

    m3 = Mask((0, 1, 2))
    m3_sym = Mask((0, 2, 4))
    c_src, u_src = _planted_strand(40, 2000, (3, 0, 2), 15, seed=1401)
    sig_multi = build_signature(
        c_src, [m3, m3_sym], name="multi", kind="strand", unit_ids=u_src,
        n_decoys=19, n_composition_shuffles=2, n_omnibus_boot=99, seed=1402,
    )
    assert len(sig_multi.entries) == 2

    # 1) Subset mask=[m3] must yield family_size==1 and p_adj==p_value, and serialize decoy_ranks
    r_sub = detect_strand(
        c_src, [m3], signature=sig_multi, unit_ids=u_src,
        n_composition_shuffles=2, n_random_decoys=50, n_omnibus_boot=99, n_strand_flips=100, seed=1403,
    )
    assert len(r_sub) == 1
    d0 = r_sub[0]
    assert d0.family_size == 1
    assert d0.p_adj == d0.p_value
    assert math.isfinite(d0.raw_norm) and math.isfinite(d0.control_norm)
    js = d0.to_dict()
    assert "decoy_ranks" in js
    assert set(js["decoy_ranks"].keys()) == set(d0.decoy_ranks.keys())
    assert len(js["decoy_ranks"]) == 3

    # 2) detect_activity(..., signature=sig) preserves unequal X/Y unit counts & shares
    cx, _ = _planted_strand(35, 2000, (3, 0, 2), 10, seed=1404)
    cy, _ = _planted_strand(45, 2000, (3, 0, 2), 0, seed=1405)
    lbl = np.array([1] * 35 + [0] * 45, dtype=np.int32)
    c_act = io.corpus_from_sequences(
        [cx.seq_view(i) for i in range(35)] + [cy.seq_view(i) for i in range(45)],
        strand_mode="single", labels=lbl,
    )
    u_act = [f"x{i}" for i in range(35)] + [f"y{i}" for i in range(45)]
    ra = detect_activity(
        c_act, [m3], signature=sig_multi, unit_ids=u_act,
        n_composition_shuffles=2, n_random_decoys=50, n_omnibus_boot=99, n_strand_flips=100, seed=1406,
    )[0]
    assert ra.family_size == 1
    assert ra.n_units_x == 35 and ra.n_units_y == 45
    assert ra.effective_n_units_x != ra.effective_n_units_y
    assert math.isfinite(ra.raw_norm) and math.isfinite(ra.control_norm)


def test_dmk_s47_calibrated_scope_settings_python_and_cli(tmp_path: Path) -> None:
    """Fails if unexamined control window, shuffle count, cell floor, boot count, or flip count is labelled calibrated."""
    from damask.signature import FrozenSignature, TargetSpec, batch_project, project_signature, save_signature

    m3 = Mask((0, 1, 2))
    m4 = Mask((0, 1, 2, 3))
    cx, ux = _planted_strand(35, 1500, (3, 0, 2), 20, seed=1501)
    ct, ut = _planted_strand(35, 1500, (3, 0, 2), 10, seed=1505)
    cy, uy = _planted_strand(35, 1500, (3, 0, 2), 0, seed=1502)
    lbl = np.array([1] * 35 + [0] * 35, dtype=np.int32)
    c_act = io.corpus_from_sequences(
        [ct.seq_view(i) for i in range(35)] + [cy.seq_view(i) for i in range(35)],
        strand_mode="single", labels=lbl,
    )
    u_act = [f"x{i}" for i in range(35)] + [f"y{i}" for i in range(35)]

    # Default examined baseline is calibrated across all APIs.
    sig_ok = build_signature(cx, [m3], name="ok", kind="strand", unit_ids=ux, n_decoys=0, seed=1)
    assert sig_ok.calibration_label == "calibrated" and sig_ok.scope_reasons == ()
    proj_ok = project_signature(sig_ok, ct, target_kind="strand", unit_ids=ut, n_random_decoys=20, seed=2)[0]
    assert proj_ok.calibration_label == "calibrated" and proj_ok.scope_reasons == ()
    bat_ok = batch_project(
        [sig_ok], [TargetSpec(name="t", corpus=ct, target_kind="strand", unit_ids=ut)],
        mode="confirm", n_random_decoys=20, seed=3,
    )
    assert bat_ok.rows[0]["calibration_label"] == "calibrated"
    assert detect_strand(ct, [m3], unit_ids=ut, seed=4)[0].calibration_label == "calibrated"
    assert detect_strand(ct, [m3], signature=sig_ok, unit_ids=ut, n_random_decoys=20, seed=5)[0].calibration_label == "calibrated"
    assert detect_activity(c_act, [m3], unit_ids=u_act, seed=6)[0].calibration_label == "calibrated"
    assert detect_activity(c_act, [m3], signature=sig_ok, unit_ids=u_act, n_random_decoys=20, seed=7)[0].calibration_label == "calibrated"

    # 1) control_window_bp_ne_100
    for r_win in (
        build_signature(cx, [m3], name="w", kind="strand", unit_ids=ux, composition_window_bp=500, n_decoys=0, seed=1),
        project_signature(sig_ok, ct, target_kind="strand", unit_ids=ut, composition_window_bp=500, n_random_decoys=20, seed=2)[0],
        detect_strand(ct, [m3], unit_ids=ut, composition_window_bp=500, seed=4)[0],
        detect_activity(c_act, [m3], unit_ids=u_act, composition_window_bp=500, seed=6)[0],
    ):
        assert r_win.calibration_label == "outside calibrated scope" and "control_window_bp_ne_100" in r_win.scope_reasons
    b_win = batch_project(
        [sig_ok], [TargetSpec(name="t", corpus=ct, target_kind="strand", unit_ids=ut)],
        composition_window_bp=500, n_random_decoys=20, seed=3,
    )
    assert b_win.rows[0]["calibration_label"] == "outside calibrated scope" and "control_window_bp_ne_100" in b_win.rows[0]["scope_reasons"]

    # 2) n_composition_shuffles_lt_5
    s_sh = build_signature(cx, [m3], name="sh", kind="strand", unit_ids=ux, n_composition_shuffles=2, n_decoys=0, seed=1)
    assert s_sh.calibration_label == "outside calibrated scope" and "n_composition_shuffles_lt_5" in s_sh.scope_reasons
    p_sh = project_signature(sig_ok, ct, target_kind="strand", unit_ids=ut, n_composition_shuffles=2, n_random_decoys=20, seed=2)[0]
    assert p_sh.calibration_label == "outside calibrated scope" and "n_composition_shuffles_lt_5" in p_sh.scope_reasons
    b_sh = batch_project(
        [sig_ok], [TargetSpec(name="t", corpus=ct, target_kind="strand", unit_ids=ut)],
        n_composition_shuffles=2, n_random_decoys=20, seed=3,
    )
    assert b_sh.rows[0]["calibration_label"] == "outside calibrated scope" and "n_composition_shuffles_lt_5" in b_sh.rows[0]["scope_reasons"]
    d_sh = detect_strand(ct, [m3], unit_ids=ut, n_composition_shuffles=2, seed=4)[0]
    assert d_sh.calibration_label == "outside calibrated scope" and "n_composition_shuffles_lt_5" in d_sh.scope_reasons
    da_sh = detect_activity(c_act, [m3], unit_ids=u_act, n_composition_shuffles=2, seed=6)[0]
    assert da_sh.calibration_label == "outside calibrated scope" and "n_composition_shuffles_lt_5" in da_sh.scope_reasons

    # 3) min_observed_cell_lt_15 (short sequences yield sparse r=4 cells with min_observed_cell < 15)
    c_sp, u_sp = _planted_strand(35, 120, (3, 0, 2), 0, seed=1503)
    cy_sp, _ = _planted_strand(35, 120, (3, 0, 2), 0, seed=1504)
    c_sp_act = io.corpus_from_sequences(
        [c_sp.seq_view(i) for i in range(35)] + [cy_sp.seq_view(i) for i in range(35)],
        strand_mode="single", labels=lbl,
    )
    sig_m4_base = build_signature(cx, [m4], name="m4", kind="strand", unit_ids=ux, n_decoys=0, seed=1)
    s_mc = build_signature(c_sp, [m4], name="mc", kind="strand", unit_ids=u_sp, min_cell_count=1, n_decoys=0, seed=1)
    assert s_mc.entries[0].status == "tested" and s_mc.entries[0].min_observed_cell < 15
    assert s_mc.calibration_label == "outside calibrated scope" and "min_observed_cell_lt_15" in s_mc.scope_reasons
    p_mc = project_signature(sig_m4_base, c_sp, target_kind="strand", unit_ids=u_sp, min_cell_count=1, n_random_decoys=20, seed=2)[0]
    assert p_mc.status == "tested" and p_mc.min_observed_cell < 15
    assert p_mc.calibration_label == "outside calibrated scope" and "min_observed_cell_lt_15" in p_mc.scope_reasons
    b_mc = batch_project(
        [sig_m4_base], [TargetSpec(name="t", corpus=c_sp, target_kind="strand", unit_ids=u_sp)],
        min_cell_count=1, n_random_decoys=20, seed=3,
    )
    assert b_mc.rows[0]["calibration_label"] == "outside calibrated scope" and "min_observed_cell_lt_15" in b_mc.rows[0]["scope_reasons"]
    d_mc = detect_strand(c_sp, [m4], unit_ids=u_sp, min_cell_count=1, seed=4)[0]
    assert d_mc.calibration_label == "outside calibrated scope" and "min_observed_cell_lt_15" in d_mc.scope_reasons
    da_mc = detect_activity(c_sp_act, [m4], unit_ids=u_act, min_cell_count=1, seed=5)[0]
    assert da_mc.calibration_label == "outside calibrated scope" and "min_observed_cell_lt_15" in da_mc.scope_reasons

    # 4) n_omnibus_boot_lt_999 (omnibus mode only; signature mode does NOT add this reason)
    ds_b = detect_strand(ct, [m3], unit_ids=ut, n_omnibus_boot=199, seed=8)[0]
    assert ds_b.calibration_label == "outside calibrated scope" and "n_omnibus_boot_lt_999" in ds_b.scope_reasons
    da_b = detect_activity(c_act, [m3], unit_ids=u_act, n_omnibus_boot=199, seed=9)[0]
    assert da_b.calibration_label == "outside calibrated scope" and "n_omnibus_boot_lt_999" in da_b.scope_reasons
    ds_sig_b = detect_strand(ct, [m3], signature=sig_ok, unit_ids=ut, n_omnibus_boot=199, n_random_decoys=20, seed=10)[0]
    assert "n_omnibus_boot_lt_999" not in ds_sig_b.scope_reasons
    assert ds_sig_b.calibration_label == "calibrated"

    # 5) n_strand_flips_lt_1000 (detectors both modes; project_signature direct stays calibrated)
    for r_fl in (
        detect_strand(ct, [m3], unit_ids=ut, n_strand_flips=200, seed=11)[0],
        detect_strand(ct, [m3], unit_ids=ut, n_strand_flips=0, seed=12)[0],
        detect_strand(ct, [m3], signature=sig_ok, unit_ids=ut, n_strand_flips=200, n_random_decoys=20, seed=13)[0],
        detect_activity(c_act, [m3], unit_ids=u_act, n_strand_flips=200, seed=14)[0],
        detect_activity(c_act, [m3], signature=sig_ok, unit_ids=u_act, n_strand_flips=0, n_random_decoys=20, seed=15)[0],
    ):
        assert r_fl.calibration_label == "outside calibrated scope" and "n_strand_flips_lt_1000" in r_fl.scope_reasons

    # 6) CLI verification across all 5 reasons and all 5 commands
    def _write_fa(p: Path, corp: io.Corpus) -> None:
        lines = []
        alphabet = "ACGTN"
        for i in range(corp.n_seqs):
            lines.append(f">{corp.seq_ids[i]}")
            lines.append("".join(alphabet[int(b)] for b in corp.seq_view(i)))
        p.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def _write_tsv(p: Path, sids, vals) -> None:
        p.write_text("\n".join(f"{s}\t{v}" for s, v in zip(sids, vals)) + "\n", encoding="utf-8")

    fa_x = tmp_path / "x.fa"; u_x = tmp_path / "ux.tsv"
    fa_t = tmp_path / "t.fa"; u_t = tmp_path / "ut.tsv"
    fa_sp = tmp_path / "sp.fa"; u_sp_p = tmp_path / "usp.tsv"
    fa_act = tmp_path / "act.fa"; u_act_p = tmp_path / "uact.tsv"; lbl_act_p = tmp_path / "lact.tsv"
    sig_ok_p = tmp_path / "sig_ok.json"; sig_m4_p = tmp_path / "sig_m4.json"
    _write_fa(fa_x, cx); _write_tsv(u_x, cx.seq_ids, ux)
    _write_fa(fa_t, ct); _write_tsv(u_t, ct.seq_ids, ut)
    _write_fa(fa_sp, c_sp); _write_tsv(u_sp_p, c_sp.seq_ids, u_sp)
    _write_fa(fa_act, c_act); _write_tsv(u_act_p, c_act.seq_ids, u_act); _write_tsv(lbl_act_p, c_act.seq_ids, lbl.tolist())
    save_signature(sig_ok, sig_ok_p)
    save_signature(sig_m4_base, sig_m4_p)

    # signature, project, batch-project: window=500, shuffles=2, min_cell=1
    for tag, extra, fa_use, u_use, mask_use, exp_reason in (
        ("win", ["--composition-window-bp", "500"], fa_t, u_t, "0,1,2", "control_window_bp_ne_100"),
        ("shuf", ["--n-composition-shuffles", "2"], fa_t, u_t, "0,1,2", "n_composition_shuffles_lt_5"),
        ("cell", ["--min-cell-count", "1"], fa_sp, u_sp_p, "0,1,2,3", "min_observed_cell_lt_15"),
    ):
        out_s = tmp_path / f"sig_{tag}.json"
        assert cli.main(["signature", str(fa_use), "--name", tag, "--kind", "strand", "--units", str(u_use),
                         "--masks", mask_use, "--n-decoys", "0", "--out", str(out_s), *extra]) == 0
        s_sum = json.loads(out_s.with_suffix(".summary.json").read_text(encoding="utf-8"))
        assert s_sum["calibration_label"] == "outside calibrated scope" and exp_reason in s_sum["scope_reasons"]

        out_p = tmp_path / f"proj_{tag}.json"
        sp_use = sig_m4_p if tag == "cell" else sig_ok_p
        assert cli.main(["project", str(fa_use), "--signature", str(sp_use), "--target-kind", "strand",
                         "--units", str(u_use), "--n-random-decoys", "20", "--out", str(out_p), *extra]) == 0
        pr = json.loads(out_p.read_text(encoding="utf-8"))[0]
        assert pr["calibration_label"] == "outside calibrated scope" and exp_reason in pr["scope_reasons"]

        manifest = tmp_path / f"man_{tag}.json"
        manifest.write_text(json.dumps([{"name": "t", "fasta": str(fa_use), "target_kind": "strand", "units": str(u_use)}]), encoding="utf-8")
        out_b = tmp_path / f"bat_{tag}.json"
        assert cli.main(["batch-project", "--signature", str(sp_use), "--targets-manifest", str(manifest),
                         "--mode", "confirm", "--out", str(out_b), *extra]) == 0
        br = json.loads(out_b.read_text(encoding="utf-8"))["rows"][0]
        assert br["calibration_label"] == "outside calibrated scope" and exp_reason in br["scope_reasons"]

    # detect-strand & detect-activity: boot=199 and flips=200
    for extra, exp_reason in (
        (["--n-omnibus-boot", "199"], "n_omnibus_boot_lt_999"),
        (["--n-strand-flips", "200"], "n_strand_flips_lt_1000"),
    ):
        out_ds = tmp_path / f"ds_{exp_reason}.json"
        assert cli.main(["detect-strand", str(fa_t), "--units", str(u_t), "--masks", "0,1,2", "--out", str(out_ds), *extra]) == 0
        dsr = json.loads(out_ds.read_text(encoding="utf-8"))[0]
        assert dsr["calibration_label"] == "outside calibrated scope" and exp_reason in dsr["scope_reasons"]

        out_da = tmp_path / f"da_{exp_reason}.json"
        assert cli.main(["detect-activity", str(fa_act), "--labels", str(lbl_act_p), "--units", str(u_act_p),
                         "--masks", "0,1,2", "--out", str(out_da), *extra]) == 0
        dar = json.loads(out_da.read_text(encoding="utf-8"))[0]
        assert dar["calibration_label"] == "outside calibrated scope" and exp_reason in dar["scope_reasons"]


def test_dmk_s48_explore_ranks_missing_reproducibility_after_measured() -> None:
    """Fails if exploration ranks leads with missing reproducibility ahead of measured leads."""
    import math
    from dataclasses import replace

    from damask.signature import FrozenSignature

    m3 = Mask((0, 1, 2))
    m3_sym = Mask((0, 2, 4))
    cx, ux = _planted_strand(40, 2000, (3, 0, 2), 15, seed=1601)
    sig = build_signature(cx, [m3, m3_sym], name="exp", kind="strand", unit_ids=ux, n_decoys=0, seed=1602)
    e0 = replace(
        sig.entries[0],
        excess_vector=sig.entries[0].excess_vector * 1.0,
        split_half_cosine_median=0.60,
        antisymmetric_split_half_cosine_median=0.60,
    )
    e1 = replace(
        sig.entries[1],
        excess_vector=sig.entries[1].excess_vector * 5.0,
        split_half_cosine_median=float("nan"),
        antisymmetric_split_half_cosine_median=float("nan"),
    )
    tmp = replace(sig, entries=(e0, e1), content_hash="")
    sig_mod = FrozenSignature(**{**tmp.__dict__, "content_hash": tmp.compute_content_hash()})

    res = explore_signature(sig_mod, top_k_per_mask=5, top_k_overall=20)
    idx_measured = [i for i, ld in enumerate(res.ranked_leads) if ld.mask == m3]
    idx_missing = [i for i, ld in enumerate(res.ranked_leads) if ld.mask == m3_sym]
    assert idx_measured and idx_missing
    assert max(idx_measured) < min(idx_missing)
    for ld in res.ranked_leads:
        d = ld.to_dict()
        if ld.mask == m3_sym:
            assert math.isnan(ld.reproducibility)
            assert math.isnan(ld.rank_score)
            assert ld.reproducibility_status == "missing"
            assert d["reproducibility"] is None
            assert d["rank_score"] is None
            assert d["reproducibility_status"] == "missing"
        else:
            assert math.isfinite(ld.reproducibility)
            assert ld.reproducibility_status == "measured"
            assert d["reproducibility_status"] == "measured"
