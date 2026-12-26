"""Unit and rule-removal tests for sandbox/run_transfer22.py (Job 1)."""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from damask import counting as d_counting
from damask import io, ipf
from damask.types import Mask

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "sandbox" / "run_transfer22.py"

_spec = importlib.util.spec_from_file_location("run_transfer22", SCRIPT)
assert _spec is not None and _spec.loader is not None
t22 = importlib.util.module_from_spec(_spec)
sys.modules["run_transfer22"] = t22
_spec.loader.exec_module(t22)


def test_kmer_counts_match_damask_counts_both_strands() -> None:
    rng = np.random.default_rng(123)
    seqs = [rng.integers(0, 5, size=120, dtype=np.uint8) for _ in range(8)]
    corp = io.corpus_from_sequences(seqs, strand_mode="both")
    for order, mask in ((3, Mask((0, 1, 2))), (4, Mask((0, 1, 2, 3)))):
        got = t22.count_kmers_both_strands(seqs, order)
        ref = d_counting.count_masks(corp, [mask])[0].counts.astype(np.float64).ravel()
        np.testing.assert_array_equal(got, ref)
        # Double-strand symmetry: count(w) == count(rc(w)).
        rc = t22._RC_TABLES[order]
        np.testing.assert_array_equal(got, got[rc])


def test_comparator_formulas_match_textbook_reference() -> None:
    rng = np.random.default_rng(456)
    fg = [rng.integers(0, 4, size=200, dtype=np.uint8) for _ in range(40)]
    bg = [rng.integers(0, 4, size=200, dtype=np.uint8) for _ in range(40)]
    for order in (3, 4):
        got = t22.compute_comparator_vectors(fg, bg, order=order)
        assert set(got.keys()) == set(t22.COMPARATOR_NAMES)
        for name, vec in got.items():
            assert vec.shape == (4 ** order,)
            assert np.all(np.isfinite(vec))
            assert abs(float(np.mean(vec))) < 1e-12, f"{name} not mean-centered"

        # Verify r=4 Markov and lower-order manually.
        if order == 4:
            n4x = t22.count_kmers_both_strands(fg, 4).reshape(4, 4, 4, 4)
            n4y = t22.count_kmers_both_strands(bg, 4).reshape(4, 4, 4, 4)
            # Manual E(abcd) = N(abc)*N(bcd)/N(bc)
            mx = np.zeros((4, 4, 4, 4))
            my = np.zeros((4, 4, 4, 4))
            for a in range(4):
                for b in range(4):
                    for c in range(4):
                        for d in range(4):
                            ex = n4x[a, b, c, :].sum() * n4x[:, b, c, d].sum() / n4x[:, b, c, :].sum()
                            ey = n4y[a, b, c, :].sum() * n4y[:, b, c, d].sum() / n4y[:, b, c, :].sum()
                            mx[a, b, c, d] = math.log(n4x[a, b, c, d] / ex)
                            my[a, b, c, d] = math.log(n4y[a, b, c, d] / ey)
            ref_mk = (mx - mx.mean()).ravel() - (my - my.mean()).ravel()
            np.testing.assert_allclose(got["markov_corrected"], ref_mk, atol=1e-12)

            # Verify short_script matches ipf.top_interaction difference.
            lx = np.log(n4x / n4x.sum())
            ly = np.log(n4y / n4y.sum())
            ref_ss = ipf.top_interaction(lx).ravel() - ipf.top_interaction(ly).ravel()
            np.testing.assert_allclose(got["short_script"], ref_ss, atol=1e-12)

            # Verify lower_order_only vanishes under top_interaction (pure order <= 2).
            lo_top = ipf.top_interaction(got["lower_order_only"].reshape(4, 4, 4, 4))
            assert float(np.max(np.abs(lo_top))) < 1e-12


def test_selex_selection_broken_link_and_truth_mismatch(tmp_path: Path) -> None:
    def _mk(name: str, n_fg: int, length: int, tf: str | None, ds: str | None = None) -> Path:
        d = tmp_path / name
        d.mkdir()
        (d / "fg.fa").write_text("".join(f">r{i}\n" + "ACGT" * (length // 4) + "\n" for i in range(n_fg)), encoding="utf-8")
        (d / "bg.fa").write_text(">r0\n" + "ACGT" * (length // 4) + "\n", encoding="utf-8")
        if tf is not None:
            (d / "truth.json").write_text(json.dumps({"tf": tf, "dataset": name if ds is None else ds}), encoding="utf-8")
        return d

    # Broken link skipped; among valid, most fg -> longest insert -> alphabetical.
    brk = tmp_path / "PROT_40N_A"
    brk.mkdir()
    (brk / "fg.fa").symlink_to(tmp_path / "missing.fa")
    (brk / "bg.fa").write_text(">r0\nACGT\n", encoding="utf-8")
    _mk("PROT_20N_Z", 5, 20, "PROT")
    _mk("PROT_40N_C", 10, 40, "PROT")
    _mk("PROT_40N_B", 10, 40, "PROT")  # wins alphabetical tiebreak
    _mk("PROT_20N_A", 10, 20, "PROT")
    res = t22.select_selex_set("PROT", tmp_path)
    assert res["drop_reason"] is None
    assert res["selected"] == "PROT_40N_B"
    assert res["skipped_broken"] == ["PROT_40N_A"]

    # truth.json mismatch drops protein without falling back to a second valid set.
    _mk("BAD_40N_A", 20, 40, "OTHER_TF")
    _mk("BAD_20N_B", 5, 20, "BAD")
    res_bad = t22.select_selex_set("BAD", tmp_path)
    assert res_bad["drop_reason"] == "truth_json_mismatch"
    assert res_bad["selected"] == "BAD_40N_A"


def test_chromosome_hygiene_and_peak_overlap_rules(tmp_path: Path) -> None:
    fa = tmp_path / "g.fa"
    fa.write_text(
        ">chr2\n" + "A" * 1000 + "\n"
        ">chr6\n" + "C" * 1000 + "\n"
        ">chr1\n" + "ACGT" * 250 + "\n"
        ">chrX\n" + "G" * 1000 + "\n",
        encoding="utf-8",
    )
    genome = t22.load_allowed_genome(fa)
    assert list(genome.keys()) == ["chr1"]

    bed = tmp_path / "p.bed"
    bed.write_text(
        "chr2\t100\t300\t.\t1000\t.\t999.0\t.\t.\t100\n"
        "chr1\t100\t300\t.\t1000\t.\t50.0\t.\t.\t100\n"   # summit 200 -> [100, 301)
        "chr1\t200\t400\t.\t1000\t.\t40.0\t.\t.\t100\n"   # summit 300 -> [200, 401) overlaps, dropped
        "chr1\t301\t501\t.\t1000\t.\t30.0\t.\t.\t100\n"   # summit 401 -> [301, 502) touches, KEPT!
        "chr1\t600\t800\t.\t1000\t.\t20.0\t.\t.\t-1\n",   # missing summit, dropped
        encoding="utf-8",
    )
    fiv, cands = t22.read_narrowpeak_allowed(bed)
    assert sum(len(v) for v in fiv.values()) == 4
    assert all(c[0] == "chr1" for c in cands)
    peaks, pseqs, stats = t22.select_peak_regions(cands, genome, max_peaks=5000)
    assert stats["n_peaks_kept"] == 2
    assert stats["n_overlap_dropped"] == 1
    assert stats["n_missing_summit"] == 1
    assert [(p["start"], p["end"]) for p in peaks] == [(100, 301), (301, 502)]
    assert all(s.size == 201 for s in pseqs)


def test_bg_pool_avoids_union_peaks_and_matches_gc_rep_bins() -> None:
    # Build synthetic chr1 of 20 windows (4020 bp) with mixed upper/lower and GC.
    chunks = []
    for i in range(20):
        if i % 2 == 0:
            chunks.append(b"acgt" * 50 + b"a")  # lower (rep_bin=4), 50% GC
        else:
            chunks.append(b"GGCC" * 50 + b"A")  # upper (rep_bin=0), ~100% GC
    genome = {"chr1": np.frombuffer(b"".join(chunks), dtype=np.uint8).copy()}
    # Block windows 0..3 using a single wide peak interval [10, 700).
    pool = t22.build_bg_pool(genome, {"chr1": [(10, 700)]})
    all_starts = sorted(int(s) for _, sa in pool.values() for s in sa)
    assert all(s >= 4 * 201 for s in all_starts)

    # Request 2 bg regions matching rep_bin=4; verify exact match and no overlap with peak interval.
    fake_peaks = [{"chrom": "chr1", "start": 100, "end": 301, "gc_bin": 24, "rep_bin": 4}]
    bg_rows, bg_seqs, bstats = t22.sample_matched_background(fake_peaks, pool, genome, seed=7, bg_per_peak=2)
    assert len(bg_rows) == 2 and len(bg_seqs) == 2
    assert bstats["n_exact_bin"] == 2 and bstats["n_gc_fallback"] == 0
    assert all(r["start"] >= 4 * 201 and r["used_rep_bin"] == 4 for r in bg_rows)


def test_scoring_ties_inconclusive_family_shuffle_and_paired_flip() -> None:
    # Ties count against diagonal.
    m = np.array([[1.0, 1.0, 0.0], [0.0, 1.0, 1.0], [0.5, 0.5, 0.5]])
    rm = t22.row_rank_matrix(m)
    assert rm.diagonal().tolist() == [2, 2, 3]

    # < 12 proteins -> Inconclusive.
    v = np.eye(11, 256)
    res11 = t22.score_transfer_matrix(v, v, list(t22.PROTEINS[:11]), n_perm=999, seed=1)
    assert res11["verdict"] == "Inconclusive"

    # Within-family exact p-value matches MC shuffle closely on a small family set.
    fams = ["ELF1", "ELK1", "GABPA", "E2F1", "E2F4", "SP1"]
    vf = np.eye(6, 256)
    rf = t22.score_transfer_matrix(vf, vf, fams, n_perm=9999, seed=2)
    wf = rf["within_family_shuffle"]
    # 3! * 2! * 1! = 12 exact permutations; identity is uniquely best (1/12).
    assert wf["total_exact_permutations"] == 12
    assert wf["exact_p"] == pytest.approx(1.0 / 12.0)
    assert abs(wf["mc_p"] - wf["exact_p"]) < 0.02

    # Paired sign-flip test detects Damask consistently better than comparator.
    pf = t22.paired_sign_flip_test([1] * 12, [4] * 12, n_flips=9999, seed=3)
    assert pf["mean_rank_diff_damask_minus_comp"] == -3.0
    assert pf["damask_better_p_le_005"] is True
    assert pf["p_value_two_sided"] <= 0.001


def test_single_shot_guards_and_order_independent_seeds(tmp_path: Path) -> None:
    existing = tmp_path / "already.json"
    existing.write_text("{}", encoding="utf-8")
    reasons = t22.check_single_shot_guards(existing, confirm=False)
    assert "missing_confirm_single_shot_flag" in reasons
    assert any(r.startswith("output_already_exists:") for r in reasons)
    assert t22.derive_seed("source_full", "E2F1") == t22.derive_seed("source_full", "E2F1")
    assert t22.derive_seed("source_full", "E2F1") != t22.derive_seed("source_full", "E2F4")


def test_bg_fallback_and_early_stop_ledger(tmp_path: Path) -> None:
    # Force GC fallback (same rep_bin) and rep fallback (different rep_bin).
    w_rep0_gc25 = b"ACGT" * 50 + b"A"     # upper, ~50% GC -> (gc_bin=24, rep_bin=0)
    w_rep0_gc28 = b"ACGG" * 50 + b"A"     # upper, ~75% GC -> (gc_bin=37, rep_bin=0)
    w_rep4_gc25 = b"acgt" * 50 + b"a"     # lower, ~50% GC -> (gc_bin=24, rep_bin=4)
    genome = {"chr1": np.frombuffer(w_rep0_gc25 + w_rep0_gc28 + w_rep4_gc25, dtype=np.uint8).copy()}
    pool = t22.build_bg_pool(genome, {})
    peaks = [{"chrom": "chr1", "start": 0, "end": 201, "gc_bin": 24, "rep_bin": 0}]
    bg_rows, _, bstats = t22.sample_matched_background(peaks, pool, genome, seed=11, bg_per_peak=3)
    assert len(bg_rows) == 3
    assert bstats["n_exact_bin"] == 1
    assert bstats["n_gc_fallback"] == 1 and bstats["max_gc_fallback_dist"] == 13
    assert bstats["n_rep_fallback"] == 1 and bstats["max_rep_fallback_dist"] == 4

    # Early stop at sources writes all 22 source rows + 1 Inconclusive score row to ledger.
    ledger = tmp_path / "safari_ledger.tsv"
    manifest = {
        "proteins": {
            p: {"selected": f"{p}_set", "eligible": i < 11, "drop_reason": None if i < 11 else "reproducibility_below_0.70"}
            for i, p in enumerate(t22.PROTEINS)
        }
    }
    t22._append_transfer22_ledger(
        timestamp_utc="2026-12-25T00:00:00+00:00",
        git_commit="deadbeef",
        git_dirty=False,
        kernel_hash=t22.EXPECTED_KERNEL_SHA256,
        manifest=manifest,
        target_infos={},
        kept_sources=list(t22.PROTEINS[:11]),
        n_final_proteins=11,
        verdict="Inconclusive",
        score_notes={"stopped_at": "sources", "targets_opened": False},
        ledger_path=ledger,
    )
    lines = ledger.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1 + 22 + 1  # header + 22 sources + 1 score row
    assert "Inconclusive" in lines[-1]
    assert "dropped:reproducibility_below_0.70" in lines[-2]


def test_dmk_s49_source_worker_preserves_repro_drop_reason(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Fails if select_selex_set's drop_reason=None overwrites reproducibility_below_0.70."""
    sroot = tmp_path / "selex"
    out_dir = tmp_path / "sources"
    ds = sroot / "FAKE_20N_A"
    ds.mkdir(parents=True)
    rng = np.random.default_rng(20261226)
    alpha = np.array(list("ACGT"))
    fg_lines = [f">f{i}\n{''.join(alpha[rng.integers(0, 4, size=20)])}\n" for i in range(4000)]
    bg_lines = [f">b{i}\n{''.join(alpha[rng.integers(0, 4, size=20)])}\n" for i in range(4000)]
    (ds / "fg.fa").write_text("".join(fg_lines), encoding="utf-8")
    (ds / "bg.fa").write_text("".join(bg_lines), encoding="utf-8")
    (ds / "truth.json").write_text(
        json.dumps({"dataset": "FAKE_20N_A", "tf": "FAKE"}), encoding="utf-8"
    )
    monkeypatch.setattr(t22, "SELEX_ROOT", sroot)
    monkeypatch.setattr(t22, "SOURCES_DIR", out_dir)

    prot, info = t22._source_worker_job2("FAKE")
    assert prot == "FAKE"
    assert info["eligible"] is False
    assert info["selected"] == "FAKE_20N_A"
    assert info["drop_reason"] == "reproducibility_below_0.70"
    assert info["repro_lower"] is not None and info["repro_lower"] < 0.70
    assert not (out_dir / "FAKE.sig.json").exists()
