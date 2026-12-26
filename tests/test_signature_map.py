"""Unit and rule-removal tests for sandbox/map_core.py (signature map)."""

from __future__ import annotations

import csv
import gzip
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
CORE_PY = ROOT / "sandbox" / "map_core.py"

_spec = importlib.util.spec_from_file_location("map_core", CORE_PY)
assert _spec is not None and _spec.loader is not None
mc = importlib.util.module_from_spec(_spec)
sys.modules["map_core"] = mc
_spec.loader.exec_module(mc)


def test_subspace_dimensions_and_participation_ratio() -> None:
    assert mc.build_interaction_subspace_basis(3, "sym").shape == (64, 12)
    assert mc.build_interaction_subspace_basis(3, "anti").shape == (64, 15)
    assert mc.build_interaction_subspace_basis(3, "full").shape == (64, 27)
    assert mc.build_interaction_subspace_basis(4, "sym").shape == (256, 45)
    assert mc.build_interaction_subspace_basis(4, "anti").shape == (256, 36)
    assert mc.build_interaction_subspace_basis(4, "full").shape == (256, 81)

    q = mc.build_interaction_subspace_basis(3, "sym")
    # 12 orthonormal directions -> PR == 12.0; 1 repeated direction -> PR == 1.0.
    assert mc.participation_ratio(q.T)["pr"] == pytest.approx(12.0, abs=1e-10)
    rep = np.repeat(q[:, :1].T, 5, axis=0)
    assert mc.participation_ratio(rep)["pr"] == pytest.approx(1.0, abs=1e-10)


def test_loo_projection_se_and_bh() -> None:
    rng = np.random.default_rng(7)
    W = 5
    q = mc.build_interaction_subspace_basis(3, "sym")
    w = q[:, 0]
    vecs = rng.normal(0.0, 1.0, size=(W, 64))
    covs = np.stack([np.eye(64) * (i + 1.0) for i in range(W)], axis=0)
    nu = np.full(W, 20, dtype=np.int64)
    out = mc._project_loo_windows(vecs, covs, nu, w)
    # Check window 0 manually: var = 1 + (2+3+4+5)/16 = 1 + 14/16 = 1.875
    proj0 = float(vecs[0] @ w)
    mean_other0 = float(np.mean(vecs[1:] @ w))
    assert out["track"][0] == pytest.approx(proj0 - mean_other0)
    assert out["se"][0] == pytest.approx(np.sqrt(1.0 + (2.0 + 3.0 + 4.0 + 5.0) / 16.0))
    qs = mc.bh_adjust(np.array([0.001, 0.02, 0.5, float("nan")]))
    assert np.isfinite(qs[:3]).all() and np.isnan(qs[3])
    assert qs[0] <= qs[1] <= qs[2]


def test_gencode_protein_coding_and_net_strand_filter(tmp_path: Path) -> None:
    gtf = tmp_path / "g.gtf.gz"
    with gzip.open(gtf, "wt", encoding="utf-8") as fh:
        fh.write('chr2\tHAVANA\tgene\t1\t5000\t.\t+\t.\tgene_type "protein_coding"; gene_name "BAD";\n')
        fh.write('chr17\tHAVANA\tgene\t1\t1000\t.\t+\t.\tgene_type "lncRNA"; gene_name "IGN";\n')
        fh.write('chr17\tHAVANA\tgene\t101\t300\t.\t+\t.\tgene_type "protein_coding"; gene_name "P1";\n')
        fh.write('chr17\tHAVANA\tgene\t201\t400\t.\t+\t.\tgene_type "protein_coding"; gene_name "P2";\n')
        fh.write('chr17\tHAVANA\tgene\t501\t600\t.\t-\t.\tgene_type "protein_coding"; gene_name "M1";\n')
    g = mc._read_gencode_protein_coding_genes(gtf, ("chr17",))
    assert list(g.keys()) == ["chr17"]
    seq = np.zeros(1000, dtype=np.uint8)
    cov = mc._window_covariates(seq, g["chr17"], 0, 1000)
    # Union plus: [100, 400) = 300 bp; union minus: [500, 600) = 100 bp; all = 400 bp
    assert cov["gene_density"] == pytest.approx(0.4)
    assert cov["net_gene_strand"] == pytest.approx(0.2)


def test_utr5_csv_loaders_and_anchor_trim(tmp_path: Path) -> None:
    p1 = tmp_path / "u1.csv.gz"
    with gzip.open(p1, "wt", encoding="ascii", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["utr", "total_reads", "rl"])
        w.writerow(["A" * 50, 50, 9.0])   # dropped (< 100)
        for i in range(6):
            s = ("ACGT" * 12) + ("AA" if i % 2 == 0 else "GG")
            # make unique
            s = s[:40] + f"{'ACGT'[i % 4]}{'ACGT'[(i // 4) % 4]}" + s[42:]
            w.writerow([s, 120, float(i)])
    hi, lo, meta = mc.load_utr5_csv(p1, min_reads=100.0, strip_cds_anchor=False)
    assert meta["n_rows_unique"] == 6 and len(hi) == 2 and len(lo) == 2

    p2 = tmp_path / "u2.csv.gz"
    with gzip.open(p2, "wt", encoding="ascii", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["utr", "total", "rl"])
        for i in range(6):
            s = ("ACGT" * 12) + "AC"
            s = s[:40] + f"{'ACGT'[i % 4]}{'ACGT'[(i // 4) % 4]}" + s[42:] + "ATGGGCGAA"
            w.writerow([s, 120, float(i)])
    hi2, lo2, meta2 = mc.load_utr5_csv(p2, min_reads=100.0, strip_cds_anchor=True)
    assert meta2["n_rows_unique"] == 6 and all(x.size == 50 for x in hi2 + lo2)


def test_real_stage_guards(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    out = tmp_path / "exists.json"
    out.write_text("{}", encoding="utf-8")
    real_git = mc._git
    status = {"text": " M some_file.py"}
    monkeypatch.setattr(mc, "_git", lambda *a: status["text"] if a[0] == "status" else real_git(*a))

    reasons = mc.check_real_stage_guards(out, confirm=False)
    assert "missing_confirm_single_shot_flag" in reasons
    assert any(r.startswith("output_already_exists:") for r in reasons)
    assert "git_tree_dirty" in reasons

    status["text"] = ""
    assert "git_tree_dirty" not in mc.check_real_stage_guards(out, confirm=False)


def test_row_rank_matrix_rejects_nan_and_strand_pooled_cpg_oe() -> None:
    with pytest.raises(ValueError, match="non-finite"):
        mc.row_rank_matrix(np.array([[float("nan"), float("nan")], [0.2, 0.5]]))

    # Strand-pooled CpG O/E uses (gc_frac / 2)^2, invariant to C vs G imbalance.
    seq_c = np.array([1, 2, 1, 1, 0, 3] * 10, dtype=np.uint8)
    seq_g = np.array([3, 0, 2, 2, 1, 2] * 10, dtype=np.uint8)[::-1]
    empty_g = {"all": (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)),
               "plus": (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)),
               "minus": (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))}
    c1 = mc._window_covariates(seq_c, empty_g, 0, seq_c.size)
    c2 = mc._window_covariates(seq_g, empty_g, 0, seq_g.size)
    assert c1["cpg_oe"] == pytest.approx(c2["cpg_oe"], abs=1e-12)
