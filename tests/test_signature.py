"""Unit and contract tests for damask.signature (frozen signatures, project, decoys, CLI)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from damask import cli, io, ipf, signature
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


def test_signature_save_load_integrity_and_tamper_rejected(tmp_path: Path) -> None:
    m3 = Mask((0, 1, 2))
    corp = _rand_corpus(40, 400, seed=101, labels=np.array([0] * 20 + [1] * 20, dtype=np.int32))
    sig = signature.build_signature(
        corp, [m3], name="s1", kind="contrast", unit_kind="construct", n_decoys=10, aligned=True, seed=7
    )
    assert sig.entries[0].status == "tested"
    assert sig.entries[0].decoy_method == "column_permute_within_class"
    assert sig.entries[0].permuted_source_decoys is not None
    assert sig.entries[0].permuted_source_decoys.shape == (10, 64)
    # Pure top-order centering: sum along every axis equals 0.
    v3 = sig.entries[0].raw_vector.reshape(4, 4, 4)
    for ax in range(3):
        assert np.allclose(v3.mean(axis=ax), 0.0, atol=1e-12)

    out_p = tmp_path / "s1.sig.json"
    signature.save_signature(sig, out_p)
    # Strict RFC-8259 check.
    raw_text = out_p.read_text(encoding="utf-8")
    parsed = json.loads(raw_text, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)))
    loaded = signature.load_signature(out_p)
    assert loaded.content_hash == sig.content_hash
    assert np.allclose(loaded.entries[0].raw_vector, sig.entries[0].raw_vector)

    # Tamper with vector -> load_signature must reject!
    parsed["entries"][0]["raw_vector"][0] = float(parsed["entries"][0]["raw_vector"][0]) + 0.01
    bad_p = tmp_path / "s1_bad.sig.json"
    bad_p.write_text(json.dumps(parsed), encoding="utf-8")
    with pytest.raises(ValueError, match="hash mismatch"):
        signature.load_signature(bad_p)


def test_signature_state_labelled_and_sparse_support_untested() -> None:
    m3 = Mask((0, 1, 2))
    corp = _rand_corpus(20, 400, seed=102, strand_mode="single")
    st = signature.build_signature(corp, [m3], name="st", kind="state", n_decoys=5, seed=1)
    assert "genome-wide" in st.label_note.lower()
    assert st.entries[0].status == "tested"

    # Sparse corpus -> entire mask untested, no pseudocounts!
    sparse_c = _rand_corpus(20, 20, seed=103, probs=(0.45, 0.45, 0.08, 0.02))
    sp = signature.build_signature(sparse_c, [m3], name="sp", kind="state", min_cell_count=15, n_decoys=5)
    e = sp.entries[0]
    assert e.status == "untested"
    assert e.untested_reason == "sparse_support"
    assert np.all(np.isnan(e.raw_vector))
    assert not bool(np.all(e.support_mask))


def test_coordinate_mismatch_refused() -> None:
    m3 = Mask((0, 1, 2))
    c_both = _rand_corpus(30, 400, seed=201, strand_mode="both")
    c_single = _rand_corpus(30, 400, seed=202, strand_mode="single")
    sig_both = signature.build_signature(c_both, [m3], name="sb", kind="state", n_decoys=5)
    with pytest.raises(ValueError, match="Strand-mode mismatch"):
        signature.project_signature(sig_both, c_single, target_kind="state", n_random_decoys=20)
    with pytest.raises(ValueError, match="cannot project onto strand target"):
        signature.project_signature(sig_both, c_single, target_kind="strand", n_random_decoys=20)


def test_unit_dedup_and_strand_pairing_exact_invariance() -> None:
    m3 = Mask((0, 1, 2))
    rng = np.random.default_rng(301)
    # Plant a reproducible strand asymmetry (TGG=3,2,2 on forward strand) so source passes Rule 4.
    base_seqs = []
    for _ in range(20):
        b = rng.integers(0, 4, size=600, dtype=np.uint8)
        for _ in range(25):
            p = int(rng.integers(0, 600 - 3))
            b[p : p + 3] = [3, 2, 2]
        base_seqs.append(b)
    c_base = io.corpus_from_sequences(base_seqs, strand_mode="single")
    src = signature.build_signature(c_base, [m3], name="src", kind="strand", n_decoys=10, seed=3)

    # Duplicate every sequence twice, sharing the same unit_id -> MUST match base exactly!
    dup_seqs = base_seqs + base_seqs
    dup_uids = list(range(20)) + list(range(20))
    c_dup = io.corpus_from_sequences(dup_seqs, strand_mode="single")

    # Project onto both c_base and c_dup (paired via unit_ids).
    r_base = signature.project_signature(src, c_base, target_kind="strand", n_random_decoys=50, n_omnibus_boot=199, seed=11)[0]
    r_dup = signature.project_signature(
        src, c_dup, target_kind="strand", unit_ids=dup_uids, n_random_decoys=50, n_omnibus_boot=199, seed=11
    )[0]
    assert r_base.status == "tested" and r_dup.status == "tested"
    assert r_base.n_units == r_dup.n_units == 20
    assert math.isclose(r_base.theta, r_dup.theta, rel_tol=1e-12, abs_tol=1e-12)
    assert math.isclose(r_base.se_theta, r_dup.se_theta, rel_tol=1e-12, abs_tol=1e-12)
    assert math.isclose(r_base.p_value, r_dup.p_value, rel_tol=1e-12, abs_tol=1e-12)
    assert math.isclose(r_base.df, r_dup.df, rel_tol=1e-12, abs_tol=1e-12)


def test_antisymmetric_projection_on_strand_target() -> None:
    m3 = Mask((0, 1, 2))
    rc_perm = build_rc_word_perm(3)
    rng = np.random.default_rng(401)
    seqs = [rng.integers(0, 4, size=600, dtype=np.uint8) for _ in range(30)]
    c = io.corpus_from_sequences(seqs, strand_mode="single")
    s = signature.build_signature(c, [m3], name="strand_sig", kind="strand", n_decoys=10, seed=4)
    e = s.entries[0]
    assert e.status == "tested"
    # Strand signature must satisfy R*u == -u identically on palindromic mask.
    assert np.allclose(e.raw_vector[rc_perm], -e.raw_vector, atol=1e-12)
    assert e.antisymmetric_share is not None and e.antisymmetric_share > 0.999

    # Purely symmetric source signature must return untested on strand target!
    c_both = io.corpus_from_sequences(seqs, strand_mode="both")
    # Build a synthetic symmetric entry by forcing raw_vector symmetric (via valid hash).
    c_lbl = io.corpus_from_sequences(
        [rng.integers(0, 4, size=400, dtype=np.uint8) for _ in range(40)],
        strand_mode="single",
        labels=np.array([0] * 20 + [1] * 20, dtype=np.int32),
    )
    src_c = signature.build_signature(c_lbl, [m3], name="sym_c", kind="contrast", n_decoys=5, seed=9)
    entry = src_c.entries[0]
    sym_v = 0.5 * (entry.raw_vector + entry.raw_vector[rc_perm])
    zero_anti = np.zeros_like(sym_v)
    new_entry = signature.SignatureMaskEntry(
        **{
            **entry.__dict__,
            "raw_vector": sym_v,
            "norm": float(np.linalg.norm(sym_v)),
            "antisymmetric_vector": zero_anti,
            "antisymmetric_norm": 0.0,
            "antisymmetric_share": 0.0,
            "antisymmetric_split_half_cosine_median": 0.0,
        }
    )
    tmp_sig = signature.FrozenSignature(**{**src_c.__dict__, "entries": (new_entry,), "content_hash": ""})
    sym_sig = signature.FrozenSignature(**{**tmp_sig.__dict__, "content_hash": tmp_sig.compute_content_hash()})
    res = signature.project_signature(sym_sig, c, target_kind="strand", n_random_decoys=20, seed=1)[0]
    assert res.status == "untested"
    assert res.untested_reason == "negligible_or_unreproducible_antisymmetric_part"
    assert res.transfer_claim_supported is False


def test_decoy_rules_and_multi_signature_holm() -> None:
    m3 = Mask((0, 1, 2))
    c_src = _rand_corpus(40, 400, seed=501, labels=np.array([0] * 20 + [1] * 20, dtype=np.int32))
    s1 = signature.build_signature(c_src, [m3], name="s1", kind="contrast", n_decoys=10, seed=5)
    s2 = signature.build_signature(c_src, [m3], name="s2", kind="contrast", n_decoys=10, seed=6)
    c_tgt = _rand_corpus(40, 400, seed=502, labels=np.array([0] * 20 + [1] * 20, dtype=np.int32))

    # Missing unrelated_assays -> transfer_claim_supported MUST be False!
    res = signature.project_signatures(
        [s1, s2], c_tgt, target_kind="contrast", labels=c_tgt.labels, n_random_decoys=100, n_omnibus_boot=199, seed=12
    )
    assert len(res) == 2
    for r in res:
        assert r.status == "tested"
        assert r.transfer_claim_supported is False
        assert "missing_mandatory_decoy_family:unrelated_assays" in r.transfer_claim_reasons
        assert set(r.decoy_ranks.keys()) == {"permuted_source", "unrelated_assays", "random_directions"}
        # Unpooled families report their own N.
        assert r.decoy_ranks["permuted_source"].n_decoys == 10
        assert r.decoy_ranks["unrelated_assays"].n_decoys == 0
        assert r.decoy_ranks["random_directions"].n_decoys == 100
    # Holm adjusts across both tested signatures.
    ps = np.array([r.p_value for r in res])
    p_min_idx = int(np.argmin(ps))
    assert math.isclose(res[p_min_idx].p_adj, min(1.0, 2.0 * ps[p_min_idx]), rel_tol=1e-12)


def test_cli_signature_and_project_round_trip(tmp_path: Path) -> None:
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
        "--labels", str(lbl), "--n-random-decoys", "50", "--out", str(out_p),
    ])
    assert rc2 == 0 and out_p.exists()
    recs = json.loads(out_p.read_text(encoding="utf-8"))
    assert len(recs) == 1
    assert recs[0]["status"] == "tested"
    assert recs[0]["transfer_claim_supported"] is False


def test_review_fixes_decoy_coords_symmetric_subspace_rfc8259_and_omnibus(tmp_path: Path) -> None:
    """Pass 16 fixes: unrelated_decoys coords, V_r^+ random dirs, strict RFC-8259 load, WB scale."""
    m3 = Mask((0, 1, 2))
    c_both = _rand_corpus(30, 500, seed=701, strand_mode="both")
    c_single = _rand_corpus(30, 500, seed=702, strand_mode="single")
    sig_both = signature.build_signature(c_both, [m3], name="sb", kind="state", n_decoys=5, seed=1)
    sig_single = signature.build_signature(c_single, [m3], name="ss", kind="state", n_decoys=5, seed=2)

    # [IMPORTANT-1]: unrelated_decoys with mismatched strand_mode must raise ValueError.
    with pytest.raises(ValueError, match="Strand-mode mismatch"):
        signature.project_signature(sig_both, c_both, target_kind="state", unrelated_decoys=[sig_single], n_random_decoys=20)
    with pytest.raises(ValueError, match="cannot project onto strand target"):
        signature.project_signature(sig_single, c_single, target_kind="strand", unrelated_decoys=[sig_both], n_random_decoys=20)

    # [IMPORTANT-2]: symmetric subspace V_r^+ random directions have unit norm in V_r^+ (rc-invariant).
    rc_perm = build_rc_word_perm(3)
    rd_sym = signature._draw_random_unit_directions(3, n_draws=200, seed=99, subspace="symmetric")
    assert rd_sym.shape == (200, 64)
    assert np.allclose(rd_sym[:, rc_perm], rd_sym, atol=1e-12)
    assert np.allclose(np.linalg.norm(rd_sym, axis=1), 1.0, atol=1e-12)
    assert signature._interaction_basis(3, subspace="symmetric").shape[1] == 12

    # [MINOR-2]: load_signature rejects bare NaN (non-RFC-8259).
    bad_nan = tmp_path / "bad_nan.json"
    bad_nan.write_text('{"schema_version": "damask.signature.v1", "x": NaN}', encoding="utf-8")
    with pytest.raises(ValueError, match="Non-RFC-8259"):
        signature.load_signature(bad_nan)

    # [MINOR-3]: min_cell_count < 1 and strand-target strand_mode check fail fast.
    with pytest.raises(ValueError, match="min_cell_count"):
        signature.project_signature(sig_both, c_both, target_kind="state", min_cell_count=0)
    with pytest.raises(ValueError, match="target_kind='strand' requires"):
        signature.project_signature(sig_single, c_both, target_kind="strand")

    # [IMPORTANT-3]: _target_omnibus_wb scales LOO diffs by (1 - w_g) so tr(K) matches Cov(u_hat).
    rng = np.random.default_rng(703)
    p0 = np.full(64, 1.0 / 64.0)
    cx_chk = np.vstack([rng.multinomial(5000, p0) for _ in range(10)]).astype(np.float64)
    tx_chk = cx_chk.sum(axis=0)
    q3 = signature._interaction_basis(3, subspace="full")
    w10 = np.full(10, 0.1, dtype=np.float64)
    psi_chk = (np.log(tx_chk[None, :] - cx_chk) - np.log(tx_chk)[None, :]) @ q3
    zr = -psi_chk * (1.0 - w10)[:, None]
    zc = (zr - zr.mean(axis=0, keepdims=True)).T
    tr_k = (1.0 / (1.0 - float(np.dot(w10, w10)))) * float(np.sum(zc * zc))
    expected_tr = float(np.sum(1.0 / tx_chk)) * (q3.shape[1] / 64.0)
    assert 0.5 < tr_k / expected_tr < 1.8, f"tr_k/expected_tr={tr_k / expected_tr:.3f}"
    rej = 0
    for r_i in range(200):
        cx = np.vstack([rng.multinomial(2500, p0) for _ in range(10)]).astype(np.float64)
        _, p_om = signature._target_omnibus_wb(cx, None, 3, "state", n_boot=199, seed=7000 + r_i)
        if p_om <= 0.05:
            rej += 1
    assert rej <= 15, f"Omnibus WB at G=10 inflated: {rej}/200"
