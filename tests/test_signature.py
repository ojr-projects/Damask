"""Unit, contract, and fault-injection tests for damask.signature v2 (DMK-S29..S38)."""

from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import numpy as np
import pytest
from scipy import stats as sp_stats

from damask import cli, io, signature
from damask.masks import build_rc_word_perm
from damask.types import Mask


def _rand_corpus(
    n_seqs: int,
    length: int,
    *,
    seed: int = 0,
    probs: tuple[float, float, float, float] = (0.25, 0.25, 0.25, 0.25),
    strand_mode: str = "single",
    labels: np.ndarray | None = None,
):
    rng = np.random.default_rng(seed)
    p = np.asarray(probs, dtype=np.float64)
    p = p / p.sum()
    seqs = [rng.choice(4, size=length, p=p).astype(np.uint8) for _ in range(n_seqs)]
    return io.corpus_from_sequences(seqs, strand_mode=strand_mode, labels=labels)


def _write_fa(path: Path, seqs: list[np.ndarray], prefix: str = "s") -> None:
    alpha = np.array(["A", "C", "G", "T"], dtype="<U1")
    with open(path, "wt", encoding="utf-8") as fh:
        for i, arr in enumerate(seqs):
            fh.write(f">{prefix}{i}\n{''.join(alpha[arr].tolist())}\n")


def _planted_strand_corpus(n_seqs: int, length: int, motif: tuple[int, int, int], rate: int, seed: int):
    rng = np.random.default_rng(seed)
    seqs = []
    for _ in range(n_seqs):
        b = rng.integers(0, 4, size=length, dtype=np.uint8)
        for _ in range(rate):
            p = int(rng.integers(0, length - 3))
            b[p : p + 3] = motif
        seqs.append(b)
    return io.corpus_from_sequences(seqs, strand_mode="single")


def _replace_entry(sig: signature.FrozenSignature, **overrides) -> signature.FrozenSignature:
    e0 = sig.entries[0]
    new_e = signature.SignatureMaskEntry(**{**e0.__dict__, **overrides})
    tmp = signature.FrozenSignature(**{**sig.__dict__, "entries": (new_e,), "content_hash": ""})
    return signature.FrozenSignature(**{**tmp.__dict__, "content_hash": tmp.compute_content_hash()})


def test_signature_v2_save_load_integrity_and_tamper_rejected(tmp_path: Path) -> None:
    m3 = Mask((0, 1, 2))
    corp = _rand_corpus(40, 400, seed=101, labels=np.array([0] * 20 + [1] * 20, dtype=np.int32))
    sig = signature.build_signature(
        corp, [m3], name="s1", kind="contrast", n_decoys=10, aligned=True, seed=7
    )
    assert sig.schema_version == "damask.signature.v2"
    assert sig.unit_mode == "sequence"
    assert sig.unit_kind == "sequence"
    assert sig.block_size is None
    assert sig.n_splits == 20
    assert sig.entries[0].status == "tested"
    assert sig.entries[0].n_decoys_requested == 10
    assert sig.entries[0].decoy_method == "column_permute_within_class"
    assert sig.entries[0].permuted_source_decoys is not None
    assert sig.entries[0].permuted_source_decoys.shape == (10, 64)
    assert sig.entries[0].paired_units is False
    v3 = sig.entries[0].raw_vector.reshape(4, 4, 4)
    for ax in range(3):
        assert np.allclose(v3.mean(axis=ax), 0.0, atol=1e-12)

    out_p = tmp_path / "s1.sig.json"
    signature.save_signature(sig, out_p)
    raw_text = out_p.read_text(encoding="utf-8")
    parsed = json.loads(raw_text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    loaded = signature.load_signature(out_p)
    assert loaded.content_hash == sig.content_hash
    assert np.allclose(loaded.entries[0].raw_vector, sig.entries[0].raw_vector)

    # Tamper vector -> load_signature must reject!
    parsed["entries"][0]["raw_vector"][0] = float(parsed["entries"][0]["raw_vector"][0]) + 0.01
    bad_p = tmp_path / "s1_bad.sig.json"
    bad_p.write_text(json.dumps(parsed), encoding="utf-8")
    with pytest.raises(ValueError, match="hash mismatch"):
        signature.load_signature(bad_p)

    # Mutant: project_signatures MUST NOT skip hash check (both source & unrelated decoy)!
    tgt = _rand_corpus(40, 400, seed=102, labels=np.array([0] * 20 + [1] * 20, dtype=np.int32))
    bad_vec = sig.entries[0].raw_vector.copy()
    bad_vec[0] += 0.1
    tampered_e = signature.SignatureMaskEntry(**{**sig.entries[0].__dict__, "raw_vector": bad_vec})
    tampered_sig = signature.FrozenSignature(**{**sig.__dict__, "entries": (tampered_e,)})
    with pytest.raises(ValueError, match="hash mismatch"):
        signature.project_signature(tampered_sig, tgt, target_kind="contrast", labels=tgt.labels, n_composition_shuffles=2)

    dsig = signature.build_signature(
        _rand_corpus(40, 400, seed=105, labels=np.array([0] * 20 + [1] * 20, dtype=np.int32)),
        [m3], name="d1", kind="contrast", n_decoys=5, seed=8,
    )
    dv = dsig.entries[0].raw_vector.copy()
    dv[1] += 0.1
    tampered_de = signature.SignatureMaskEntry(**{**dsig.entries[0].__dict__, "raw_vector": dv})
    tampered_dsig = signature.FrozenSignature(**{**dsig.__dict__, "entries": (tampered_de,)})
    with pytest.raises(ValueError, match="hash mismatch"):
        signature.project_signature(
            sig, tgt, target_kind="contrast", labels=tgt.labels, unrelated_decoys=[tampered_dsig], n_composition_shuffles=2
        )


def test_signature_state_labelled_block_mode_and_sparse_support() -> None:
    m3 = Mask((0, 1, 2))
    corp = _rand_corpus(20, 400, seed=102, strand_mode="single")
    st = signature.build_signature(corp, [m3], name="st", kind="state", n_decoys=5, seed=1)
    assert "genome-wide" in st.label_note.lower()
    assert st.entries[0].status == "tested"

    # DMK-S36 / E6a: unit_mode='block' records unit_kind='block' and block_size.
    blk_corp = _rand_corpus(1, 20_000, seed=104, strand_mode="single")
    sb = signature.build_signature(blk_corp, [m3], name="blk", kind="state", unit_mode="block", block_size=2_000, n_decoys=3)
    assert sb.unit_mode == "block"
    assert sb.unit_kind == "block"
    assert sb.block_size == 2_000

    # Sparse source -> entire mask untested, no pseudocounts!
    sparse_c = _rand_corpus(20, 20, seed=103, probs=(0.45, 0.45, 0.08, 0.02))
    sp = signature.build_signature(sparse_c, [m3], name="sp", kind="state", min_cell_count=15, n_decoys=5)
    assert sp.entries[0].status == "untested"
    assert sp.entries[0].untested_reason == "sparse_support"
    assert np.all(np.isnan(sp.entries[0].raw_vector))

    # Mutant: target support floor enforced even when all cells > 0 and LOO > 0!
    small_tgt = _rand_corpus(20, 200, seed=106, strand_mode="single")
    # Every cell >= 1 (typically ~50-65), so set min_cell_count huge (> min cell, <= total) to prove floor fires.
    c_raw = signature._count_per_seq_mask(small_tgt, m3).sum(axis=0)
    assert np.all(c_raw > 0)
    high_floor = int(np.min(c_raw)) + 5
    r_fl = signature.project_signature(
        st, small_tgt, target_kind="state", min_cell_count=high_floor, n_composition_shuffles=2, n_random_decoys=20
    )[0]
    assert r_fl.status == "untested"
    assert r_fl.untested_reason == "sparse_support"


def test_coordinate_mismatch_and_non_palindromic_strand_mask() -> None:
    m3 = Mask((0, 1, 2))
    m_np = Mask((0, 1, 3))
    c_both = _rand_corpus(30, 400, seed=201, strand_mode="both")
    c_single = _rand_corpus(30, 400, seed=202, strand_mode="single")
    sig_both = signature.build_signature(c_both, [m3], name="sb", kind="state", n_decoys=5)
    with pytest.raises(ValueError, match="Strand-mode mismatch"):
        signature.project_signature(sig_both, c_single, target_kind="state", n_random_decoys=20, n_composition_shuffles=2)
    with pytest.raises(ValueError, match="cannot project onto strand target"):
        signature.project_signature(sig_both, c_single, target_kind="strand", n_random_decoys=20, n_composition_shuffles=2)

    # E6d: non-palindromic mask returns untested (not crash) alongside a palindromic mask!
    sig_mix = signature.build_signature(c_single, [m_np, m3], name="mix", kind="strand", n_decoys=5, seed=3)
    res = signature.project_signature(sig_mix, c_single, target_kind="strand", n_random_decoys=20, n_composition_shuffles=2, n_omnibus_boot=99)
    assert res[0].mask == m_np
    assert res[0].status == "untested"
    assert res[0].untested_reason == "non_palindromic_mask"


def test_mutant_rank_p_ties_abs_and_no_supported_boolean() -> None:
    """DMK-S30 & Auditor E mutants: +1 formula, ties count against, abs on negative decoys, no Boolean."""
    # Rank p without +1 caught.
    r1 = signature._rank_against_family(
        0.5, np.array([0.1, 0.2, 0.3, 0.4]), family="unrelated_assays", rank_stat="abs_cos", n_requested=4
    )
    assert r1.n_ge == 0
    assert math.isclose(r1.rank_p, 1.0 / 5.0, rel_tol=1e-12)

    # Exact tie counts against signature.
    r2 = signature._rank_against_family(
        0.5, np.array([0.5, 0.2, 0.3, 0.4]), family="unrelated_assays", rank_stat="abs_cos", n_requested=4
    )
    assert r2.n_ge == 1
    assert math.isclose(r2.rank_p, 2.0 / 5.0, rel_tol=1e-12)

    # Negative decoy with |decoy| > |obs| counts against signature (via _stat_for_excess_direction).
    rng = np.random.default_rng(311)
    q = signature._interaction_basis(3, subspace="full")
    u_exc = q @ rng.standard_normal(q.shape[1])
    u_exc /= np.linalg.norm(u_exc)
    w_neg = -u_exc
    lx = rng.standard_normal((10, 64))
    sv_neg = signature._stat_for_excess_direction(w_neg, u_exc, lx, None, 9.0, 9.0, 1.0, "abs_cos")
    assert math.isclose(sv_neg, 1.0, rel_tol=1e-12)
    sv_t = signature._stat_for_excess_direction(w_neg, u_exc, lx, None, 9.0, 9.0, 1.0, "abs_t")
    assert sv_t > 0.0

    # DMK-S30: transfer_claim_supported / transfer_claim_reasons / decoy_alpha removed; notes present.
    m3 = Mask((0, 1, 2))
    src = signature.build_signature(_planted_strand_corpus(20, 600, (3, 2, 2), 25, seed=312), [m3], name="src", kind="strand", n_decoys=10, seed=1)
    tgt_pos = _planted_strand_corpus(20, 600, (3, 2, 2), 25, seed=313)
    # Reverse complement target -> reversed direction!
    tgt_neg = io.corpus_from_sequences([3 - tgt_pos.seq_view(i)[::-1] for i in range(20)], strand_mode="single")
    rp = signature.project_signature(src, tgt_pos, target_kind="strand", n_composition_shuffles=2, n_random_decoys=50, n_omnibus_boot=99, seed=10)[0]
    rn = signature.project_signature(src, tgt_neg, target_kind="strand", n_composition_shuffles=2, n_random_decoys=50, n_omnibus_boot=99, seed=10)[0]
    assert not hasattr(rp, "transfer_claim_supported")
    assert not hasattr(rp, "transfer_claim_reasons")
    assert "transfer_claim_supported" not in rp.to_dict()
    assert rp.direction == "aligned" and rp.theta_excess > 0
    assert rn.direction == "reversed" and rn.theta_excess < 0
    assert "NOT adjusted" in rp.decoy_rank_note
    assert "not adjusted together" in rp.multiplicity_note.lower()
    assert rp.family_size == 1


def test_dmk_s38_decoy_seeds_within_class_perm_and_fallback_warning() -> None:
    """DMK-S38 & Auditor E mutants: within-class column perm, distinct seeds, unequal-len warning."""
    m3 = Mask((0, 1, 2))
    rng = np.random.default_rng(401)
    # Class 1 all A/C, class 0 all G/T -> column permutation within class MUST preserve class base sets!
    seqs = [rng.choice([2, 3], size=120).astype(np.uint8) for _ in range(10)] + [
        rng.choice([0, 1], size=120).astype(np.uint8) for _ in range(10)
    ]
    lbl = np.array([0] * 10 + [1] * 10, dtype=np.int32)
    c = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)
    dc, meth = signature._make_permuted_source_corpus(c, kind="contrast", aligned=True, labels=lbl, seed=42)
    assert meth == "column_permute_within_class"
    for i in range(10):
        assert np.all(dc.seq_view(i) >= 2)
    for i in range(10, 20):
        assert np.all(dc.seq_view(i) <= 1)

    # Distinct per-decoy seeds AND neighbouring seeds 5 and 6 share zero decoys!
    c_eq = _rand_corpus(30, 500, seed=402, labels=np.array([0] * 15 + [1] * 15, dtype=np.int32))
    s5 = signature.build_signature(c_eq, [m3], name="s5", kind="contrast", n_decoys=10, aligned=True, seed=5)
    s6 = signature.build_signature(c_eq, [m3], name="s6", kind="contrast", n_decoys=10, aligned=True, seed=6)
    d5 = s5.entries[0].permuted_source_decoys
    d6 = s6.entries[0].permuted_source_decoys
    assert d5 is not None and d6 is not None
    # All decoys within s5 distinct.
    for i in range(d5.shape[0]):
        for j in range(i + 1, d5.shape[0]):
            assert not np.allclose(d5[i], d5[j], atol=1e-10)
    # Zero overlap between seed=5 and seed=6 decoys!
    for i in range(d5.shape[0]):
        for j in range(d6.shape[0]):
            assert not np.allclose(d5[i], d6[j], atol=1e-10)

    # aligned=True on unequal lengths emits DMK-S38 fallback warning.
    c_uneq = io.corpus_from_sequences(
        [rng.integers(0, 4, size=300 + (i % 5) * 40, dtype=np.uint8) for i in range(20)],
        strand_mode="single",
    )
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always", UserWarning)
        su = signature.build_signature(c_uneq, [m3], name="su", kind="state", aligned=True, n_decoys=5, seed=7)
    assert su.entries[0].decoy_method == "within_seq_base_shuffle"
    assert any("DMK-S38" in str(w.message) for w in rec)


def test_mutant_antisym_repro_gate_split_half_ci_cov_and_subspaces() -> None:
    """Auditor E mutants: antisym repro gate, disjoint split-half, exact CI/SE/cov, subspaces."""
    m3 = Mask((0, 1, 2))
    # Pure noise: split halves are strictly disjoint -> median cosine stays near 0 (not ~1).
    c_noise = _rand_corpus(40, 600, seed=501, strand_mode="single")
    s_noise = signature.build_signature(c_noise, [m3], name="sn", kind="strand", n_decoys=5, seed=1)
    assert s_noise.entries[0].antisymmetric_split_half_cosine_median is not None
    assert abs(s_noise.entries[0].antisymmetric_split_half_cosine_median) < 0.45

    # Antisymmetric reproducibility gate fires even when share >= 0.05!
    s_low_repro = _replace_entry(
        s_noise,
        antisymmetric_share=0.9,
        antisymmetric_split_half_cosine_median=0.20,
    )
    r_gate = signature.project_signature(s_low_repro, c_noise, target_kind="strand", n_composition_shuffles=2, n_random_decoys=20)[0]
    assert r_gate.status == "untested"
    assert r_gate.untested_reason == "negligible_or_unreproducible_antisymmetric_part"

    # Exact CI width and p-value formula on tested projection.
    src = signature.build_signature(_planted_strand_corpus(20, 600, (3, 2, 2), 25, seed=502), [m3], name="sp", kind="strand", n_decoys=5, seed=2)
    tgt = _planted_strand_corpus(20, 600, (3, 2, 2), 25, seed=503)
    res = signature.project_signature(src, tgt, target_kind="strand", alpha=0.05, n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99)[0]
    assert res.status == "tested"
    t_crit = float(sp_stats.t.isf(0.025, df=res.df))
    assert math.isclose(res.ci_high - res.theta_excess, t_crit * res.se_theta, rel_tol=1e-12)
    assert math.isclose(res.theta_excess - res.ci_low, t_crit * res.se_theta, rel_tol=1e-12)
    assert math.isclose(res.p_value, float(2.0 * sp_stats.t.sf(abs(res.t_stat), df=res.df)), rel_tol=1e-12)

    # Exact unhalved delete-one jackknife covariance check against explicit loop.
    rng = np.random.default_rng(504)
    cx = rng.integers(20, 80, size=(8, 64)).astype(np.float64)
    cy = rng.integers(20, 80, size=(8, 64)).astype(np.float64)
    cov_paired = signature._delete_one_cov_matrix(cx, cy, 3, "contrast", paired=True)
    tx, ty = cx.sum(0), cy.sum(0)
    loo = np.array([signature._center_vec(np.log(tx - cx[g]) - np.log(ty - cy[g]), 3) for g in range(8)])
    loo -= loo.mean(0, keepdims=True)
    assert np.allclose(cov_paired, loo.T @ loo, atol=1e-12, rtol=1e-12)

    # Random directions live in exact subspaces V_r^- (15), V_r^+ (12), V_r (27).
    rc = build_rc_word_perm(3)
    for sub, dim in (("full", 27), ("antisymmetric", 15), ("symmetric", 12)):
        q = signature._interaction_basis(3, subspace=sub)
        assert q.shape == (64, dim)
        rd = signature._draw_random_unit_directions(3, n_draws=200, seed=505, subspace=sub)
        assert np.allclose(np.linalg.norm(rd, axis=1), 1.0, atol=1e-12)
        if sub == "antisymmetric":
            assert np.allclose(rd[:, rc], -rd, atol=1e-12)
        elif sub == "symmetric":
            assert np.allclose(rd[:, rc], rd, atol=1e-12)


def test_dmk_s29_composition_correction_and_zero_variance_guard() -> None:
    """DMK-S29 & DMK-S36: theta_raw - theta_composition == theta_excess; identical units -> untested."""
    m3 = Mask((0, 1, 2))
    src = signature.build_signature(_planted_strand_corpus(20, 600, (3, 2, 2), 25, seed=601), [m3], name="s", kind="strand", n_decoys=5, seed=1)
    tgt = _planted_strand_corpus(20, 600, (3, 2, 2), 25, seed=602)
    r = signature.project_signature(
        src, tgt, target_kind="strand", composition_window_bp=100, n_composition_shuffles=5, n_random_decoys=20, n_omnibus_boot=99, seed=11
    )[0]
    assert math.isclose(r.theta_excess, r.theta_raw - r.theta_composition, rel_tol=1e-12, abs_tol=1e-12)
    assert r.composition_window_bp == 100
    assert r.n_composition_shuffles == 5
    d = r.to_dict()
    for key in ("signature_content_hash", "signature_input_hash", "target_input_hash", "seed", "git_commit", "git_dirty"):
        assert key in d

    # E9 / DMK-S36: identical sequences as separate units -> zero_unit_variance (NOT p ~ 1e-132!).
    rng = np.random.default_rng(603)
    one = rng.integers(0, 4, size=1000, dtype=np.uint8)
    for _ in range(25):
        p = int(rng.integers(0, 997))
        one[p : p + 3] = [3, 2, 2]
    c_ident = io.corpus_from_sequences([one.copy() for _ in range(20)], strand_mode="single")
    r_id = signature.project_signature(
        src, c_ident, target_kind="strand", composition_window_bp=1000, n_composition_shuffles=1, n_random_decoys=20
    )[0]
    assert r_id.status == "untested"
    assert r_id.untested_reason == "zero_unit_variance"
    assert r_id.direction == "untested"
    assert np.isnan(r_id.p_value)


def test_dmk_s31_shared_units_paired_and_partial_overlap_refused() -> None:
    """DMK-S31: paired contrast matches strand SE identically; partial overlap raises ValueError."""
    m3 = Mask((0, 1, 2))
    fwd_corp = _planted_strand_corpus(20, 600, (3, 2, 2), 20, seed=701)
    rc_seqs = [3 - fwd_corp.seq_view(i)[::-1] for i in range(20)]
    fwd_seqs = [fwd_corp.seq_view(i) for i in range(20)]
    paired_corp = io.corpus_from_sequences(
        fwd_seqs + rc_seqs, strand_mode="single", labels=np.array([1] * 20 + [0] * 20, dtype=np.int32)
    )
    uids = list(range(20)) + list(range(20))

    src = signature.build_signature(fwd_corp, [m3], name="src", kind="strand", n_decoys=5, seed=1)
    r_strand = signature.project_signature(src, fwd_corp, target_kind="strand", n_composition_shuffles=3, n_random_decoys=20, n_omnibus_boot=99, seed=10)[0]
    r_pair = signature.project_signature(
        src, paired_corp, target_kind="contrast", labels=paired_corp.labels, unit_ids=uids,
        n_composition_shuffles=3, n_random_decoys=20, n_omnibus_boot=99, seed=10,
    )[0]
    assert r_pair.paired_units is True
    assert r_pair.n_units == 20
    assert math.isclose(r_pair.theta_raw, r_strand.theta_raw, rel_tol=1e-12, abs_tol=1e-12)
    # Build-side paired variance matches strand covariance identically.
    s_pair = signature.build_signature(paired_corp, [m3], name="sp", kind="contrast", unit_ids=uids, n_decoys=5, seed=2)
    assert s_pair.entries[0].paired_units is True
    assert np.allclose(s_pair.entries[0].covariance, src.entries[0].covariance, atol=1e-12, rtol=1e-12)

    # Partial overlap MUST raise ValueError!
    partial_uids = list(range(20)) + list(range(10, 30))
    with pytest.raises(ValueError, match="Partial unit_ids overlap"):
        signature.build_signature(paired_corp, [m3], name="bad", kind="contrast", unit_ids=partial_uids, n_decoys=2)
    with pytest.raises(ValueError, match="Partial unit_ids overlap"):
        signature.project_signature(src, paired_corp, target_kind="contrast", labels=paired_corp.labels, unit_ids=partial_uids, n_composition_shuffles=2)


def test_dmk_s32_decoy_validation_quality_warning_and_required_n() -> None:
    """DMK-S32: duplicate/source decoys refused; noisy decoy warns; required_n refuses short panels."""
    m3 = Mask((0, 1, 2))
    c_src = _planted_strand_corpus(25, 600, (3, 2, 2), 20, seed=801)
    c_d1 = _rand_corpus(25, 600, seed=802, strand_mode="single")
    c_tgt = _planted_strand_corpus(25, 600, (3, 2, 2), 20, seed=803)
    src = signature.build_signature(c_src, [m3], name="src", kind="strand", n_decoys=5, seed=1)
    d1 = signature.build_signature(c_d1, [m3], name="d1", kind="strand", n_decoys=5, seed=2)
    d1_same_input = signature.build_signature(c_d1, [m3], name="d1_b", kind="strand", n_decoys=5, seed=99)

    # Source itself as decoy -> refused.
    with pytest.raises(ValueError, match="content_hash|input_hash"):
        signature.project_signature(src, c_tgt, target_kind="strand", unrelated_decoys=[src], n_composition_shuffles=2)
    # Duplicate content_hash -> refused.
    with pytest.raises(ValueError, match="Duplicate unrelated decoy"):
        signature.project_signature(src, c_tgt, target_kind="strand", unrelated_decoys=[d1, d1], n_composition_shuffles=2)
    # Duplicate input_hash -> refused.
    with pytest.raises(ValueError, match="shares input_hash"):
        signature.project_signature(src, c_tgt, target_kind="strand", unrelated_decoys=[d1, d1_same_input], n_composition_shuffles=2)
    # Duplicate raw_vector with distinct hashes -> refused.
    d1_vec_dup = signature.FrozenSignature(**{**d1.__dict__, "name": "d1_v", "input_hash": "diff_in", "content_hash": ""})
    d1_vec_dup = signature.FrozenSignature(**{**d1_vec_dup.__dict__, "content_hash": d1_vec_dup.compute_content_hash()})
    with pytest.raises(ValueError, match="Duplicate unrelated decoy vector"):
        signature.project_signature(src, c_tgt, target_kind="strand", unrelated_decoys=[d1, d1_vec_dup], n_composition_shuffles=2)

    # Quality warning & required_n refusal + decoy_details.
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always", UserWarning)
        r = signature.project_signature(
            src, c_tgt, target_kind="strand", unrelated_decoys=[d1],
            required_n_unrelated_decoys=19, required_n_permuted_decoys=19,
            n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99,
        )[0]
    ua = r.decoy_ranks["unrelated_assays"]
    assert ua.n_decoys == 1 and ua.n_decoys_requested == 1
    assert np.isnan(ua.rank_p) and ua.refused_reason == "insufficient_decoys: 1 < 19"
    assert ua.decoy_quality_warning is not None
    assert len(ua.decoy_details) == 1 and ua.decoy_details[0]["name"] == "d1"
    assert r.decoy_ranks["permuted_source"].refused_reason == "insufficient_decoys: 5 < 19"
    assert any("DMK-S32" in str(w.message) for w in rec)


def test_dmk_s33_reproducibility_cosine_and_refusals() -> None:
    """DMK-S33: independent-replicate cosine + 95% one-sided LCL; refuses shared input_hash."""
    m3 = Mask((0, 1, 2))
    ca = _planted_strand_corpus(40, 600, (3, 2, 2), 20, seed=901)
    cb = _planted_strand_corpus(40, 600, (3, 2, 2), 20, seed=902)
    sa = signature.build_signature(ca, [m3], name="a", kind="strand", n_decoys=5, seed=1)
    sa_dup = signature.build_signature(ca, [m3], name="a2", kind="strand", n_decoys=5, seed=2)
    sb = signature.build_signature(cb, [m3], name="b", kind="strand", n_decoys=5, seed=3)

    with pytest.raises(ValueError, match="identical|content_hash"):
        signature.reproducibility_cosine(sa, sa)
    with pytest.raises(ValueError, match="input_hash"):
        signature.reproducibility_cosine(sa, sa_dup)

    rep = signature.reproducibility_cosine(sa, sb)[0]
    assert rep.status == "tested"
    assert rep.cosine > 0.7
    assert -1.0 <= rep.lower_ci <= rep.cosine
    assert rep.antisymmetric_cosine is not None
    assert rep.antisymmetric_lower_ci is not None
    assert -1.0 <= rep.antisymmetric_lower_ci <= rep.antisymmetric_cosine


def test_cli_signature_project_v2_and_keyerror_exit2(tmp_path: Path) -> None:
    rng = np.random.default_rng(601)
    seqs = [rng.integers(0, 4, size=400, dtype=np.uint8) for _ in range(30)]
    fa = tmp_path / "src.fa"
    _write_fa(fa, seqs)
    lbl = tmp_path / "lbl.tsv"
    lbl.write_text("\n".join(str(0 if i < 15 else 1) for i in range(30)) + "\n", encoding="utf-8")
    sig_p = tmp_path / "sig.json"
    out_p = tmp_path / "proj.json"
    rc1 = cli.main([
        "signature", str(fa), "--name", "cli_sig", "--kind", "contrast",
        "--labels", str(lbl), "--masks", "0,1,2", "--n-decoys", "5", "--out", str(sig_p),
    ])
    assert rc1 == 0 and sig_p.exists()
    rc2 = cli.main([
        "project", str(fa), "--signature", str(sig_p), "--target-kind", "contrast",
        "--labels", str(lbl), "--composition-window-bp", "100", "--n-composition-shuffles", "2",
        "--n-random-decoys", "50", "--out", str(out_p),
    ])
    assert rc2 == 0 and out_p.exists()
    recs = json.loads(out_p.read_text(encoding="utf-8"))
    assert len(recs) == 1
    assert recs[0]["status"] == "tested"
    assert "theta_excess" in recs[0] and "transfer_claim_supported" not in recs[0]

    # E6b: missing JSON key exits with code 2 (no raw KeyError traceback).
    bad_sig = tmp_path / "bad_sig.json"
    bad_sig.write_text('{"schema_version": "damask.signature.v2"}', encoding="utf-8")
    rc_bad = cli.main([
        "project", str(fa), "--signature", str(bad_sig), "--target-kind", "contrast",
        "--labels", str(lbl), "--out", str(tmp_path / "bad_out.json"),
    ])
    assert rc_bad == 2


def test_pass18_fixes_target_hash_max_blocks_rankp_order_and_zero_weight() -> None:
    """Pass 18 fixes: [IMPORTANT-1] target_input_hash, [MINOR-3..6]."""
    m3 = Mask((0, 1, 2))
    lbl = np.array([0] * 15 + [1] * 15, dtype=np.int32)
    c_no_lbl = _rand_corpus(30, 500, seed=1801, strand_mode="single")
    c_with_lbl = io.corpus_from_sequences([c_no_lbl.seq_view(i) for i in range(30)], strand_mode="single", labels=lbl)
    c_flip_lbl = io.corpus_from_sequences([c_no_lbl.seq_view(i) for i in range(30)], strand_mode="single", labels=1 - lbl)

    s1 = signature.build_signature(c_with_lbl, [m3], name="s1", kind="contrast", n_decoys=19, seed=1)
    s2 = signature.build_signature(
        _rand_corpus(30, 500, seed=1802, strand_mode="single", labels=lbl),
        [m3], name="s2", kind="contrast", n_decoys=19, seed=2,
    )

    # [IMPORTANT-1]: Corpus.labels vs labels= give identical target_input_hash; flipping labels changes it.
    r_attr = signature.project_signature(s1, c_with_lbl, target_kind="contrast", n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=5)[0]
    r_kwarg = signature.project_signature(s1, c_no_lbl, target_kind="contrast", labels=lbl, n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=5)[0]
    r_flip = signature.project_signature(s1, c_flip_lbl, target_kind="contrast", n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=5)[0]
    assert r_attr.target_input_hash == r_kwarg.target_input_hash
    assert r_attr.target_input_hash != r_flip.target_input_hash
    # Also label_x/label_y affect hash.
    r_swap = signature.project_signature(s1, c_with_lbl, target_kind="contrast", label_x=0, label_y=1, n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=5)[0]
    assert r_attr.target_input_hash != r_swap.target_input_hash

    # [MINOR-5]: tested run reports finite numeric permuted_source.rank_p in (0, 1].
    ps_rk = r_attr.decoy_ranks["permuted_source"]
    assert ps_rk.refused_reason is None
    assert math.isfinite(ps_rk.rank_p) and 0.0 < ps_rk.rank_p <= 1.0

    # [MINOR-6]: reordering signatures yields bit-identical theta_excess and omnibus_p.
    r_12 = signature.project_signatures([s1, s2], c_with_lbl, target_kind="contrast", n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=7)
    r_21 = signature.project_signatures([s2, s1], c_with_lbl, target_kind="contrast", n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=7)
    assert math.isclose(r_12[0].theta_excess, r_21[1].theta_excess, rel_tol=1e-12, abs_tol=1e-12)
    assert math.isclose(r_12[0].omnibus_p, r_21[1].omnibus_p, rel_tol=1e-12, abs_tol=1e-12)

    # [MINOR-3]: unit_mode='block' caps units at max_blocks in project_signature.
    c_long = _rand_corpus(1, 50_000, seed=1803, strand_mode="single")
    s_blk = signature.build_signature(c_long, [m3], name="sb", kind="state", unit_mode="block", block_size=500, max_blocks=20, n_decoys=5, seed=3)
    r_blk = signature.project_signature(s_blk, c_long, target_kind="state", unit_mode="block", block_size=500, max_blocks=20, n_composition_shuffles=2, n_random_decoys=20, n_omnibus_boot=99, seed=3)[0]
    assert s_blk.entries[0].n_units == 20
    assert r_blk.n_units == 20

    # [MINOR-4]: _target_excess_omnibus_wb handles zero-weight unit row cleanly.
    rng = np.random.default_rng(1804)
    u_e = signature._center_vec(rng.standard_normal(64) * 0.01, 3)
    lx = rng.standard_normal((10, 64)) * 0.01
    wx = np.ones(10, dtype=np.float64)
    _, p_nz = signature._target_excess_omnibus_wb(u_e, lx, None, wx, None, 3, subspace="full", n_boot=99, seed=42)
    lx_z = np.vstack([lx, np.zeros((1, 64))])
    wx_z = np.concatenate([wx, [0.0]])
    _, p_wz = signature._target_excess_omnibus_wb(u_e, lx_z, None, wx_z, None, 3, subspace="full", n_boot=99, seed=42)
    assert math.isfinite(p_wz) and math.isclose(p_nz, p_wz, rel_tol=1e-12, abs_tol=1e-12)
