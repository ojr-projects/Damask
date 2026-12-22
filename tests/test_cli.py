"""End-to-end tests for the Damask CLI (``damask.cli`` and ``python -m damask``)."""

from __future__ import annotations

import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from damask import cli, io, synth
from damask.masks import str_to_word_code
from damask.types import Mask

_BASE = np.array(["A", "C", "G", "T"], dtype="<U1")


def _write_fa(path: Path, seqs: list[np.ndarray], prefix: str = "s") -> None:
    with open(path, "wt", encoding="utf-8") as fh:
        for i, arr in enumerate(seqs):
            fh.write(f">{prefix}{i}\n{''.join(_BASE[arr].tolist())}\n")


def test_cli_info_text_json_and_module(capsys: pytest.CaptureFixture[str]) -> None:
    assert cli.main(["info"]) == 0
    out_txt = capsys.readouterr().out
    assert "damask " in out_txt
    assert "core_available:" in out_txt

    assert cli.main(["info", "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert "version" in payload and "core_info" in payload

    import os
    src_dir = str(Path(__file__).resolve().parents[1] / "src")
    env = dict(os.environ)
    env["PYTHONPATH"] = f"{src_dir}:{env['PYTHONPATH']}" if env.get("PYTHONPATH") else src_dir
    r = subprocess.run(
        [sys.executable, "-m", "damask", "info", "--json"],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert r.returncode == 0
    assert "version" in json.loads(r.stdout)


def test_cli_background_formats_decompose_and_explore(tmp_path: Path) -> None:
    base = synth.generate_iid(20, 600, seed=101, strand_mode="single")
    planted = synth.plant_word(base, Mask((0, 1, 2)), str_to_word_code("ACG"), log_fold_lambda=1.1, seed=102)
    fa = tmp_path / "bg.fa"
    _write_fa(fa, [planted.seq_view(i) for i in range(planted.n_seqs)])

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for fmt in ("tsv", "json", "parquet"):
            out_dir = tmp_path / f"out_{fmt}"
            rc = cli.main([
                "background", str(fa),
                "--orders", "3", "--max-span", "3",
                "--explainer", "E2", "--strand", "single",
                "--block-size", "600", "--decompose",
                "--format", fmt, "--out-dir", str(out_dir),
            ])
            assert rc == 0
            assert (out_dir / f"words.{fmt}").exists()
            assert (out_dir / f"masks.{fmt}").exists()
            assert (out_dir / f"decomposition.{fmt}").exists()
            summary = json.loads((out_dir / "summary.json").read_text(encoding="utf-8"))
            assert summary["command"] == "background"
            assert summary["n_seqs"] == 20

        out_exp = tmp_path / "out_explore"
        rc_exp = cli.main([
            "background", str(fa),
            "--orders", "3", "--max-span", "3",
            "--explainer", "E2", "--strand", "single",
            "--explore", "--out-dir", str(out_exp),
        ])
        assert rc_exp == 0
        s_exp = json.loads((out_exp / "summary.json").read_text(encoding="utf-8"))
        assert s_exp["calibration_applied"] == "nominal_uncalibrated"


def test_cli_contrast_binary_c3_and_c4(tmp_path: Path) -> None:
    rng = np.random.default_rng(202)
    bg_seqs = [rng.integers(0, 4, size=300, dtype=np.uint8) for _ in range(20)]
    fg_seqs = [rng.integers(0, 4, size=300, dtype=np.uint8) for _ in range(20)]
    for s in fg_seqs:
        pos = rng.choice(90, size=5, replace=False) * 3
        s[pos[:, None] + np.arange(3)] = np.array([0, 2, 1], dtype=np.uint8)

    fg_fa = tmp_path / "fg.fa"
    bg_fa = tmp_path / "bg.fa"
    _write_fa(fg_fa, fg_seqs, "fg")
    _write_fa(bg_fa, bg_seqs, "bg")

    out_bin = tmp_path / "out_bin"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        rc = cli.main([
            "contrast", "--fg", str(fg_fa), "--bg", str(bg_fa),
            "--orders", "3", "--max-span", "3", "--strand", "single",
            "--n-perm", "49", "--compute-rungs", "--decompose",
            "--format", "json", "--out-dir", str(out_bin),
        ])
    assert rc == 0
    s_bin = json.loads((out_bin / "summary.json").read_text(encoding="utf-8"))
    assert s_bin["command"] == "contrast" and s_bin["n_levels"] == 2
    assert (out_bin / "contrasts.json").exists()
    assert (out_bin / "decomposition.json").exists()

    # Single-file K=3 C3 + C4 strata TSVs (with header and seq_id mapping).
    all_fa = tmp_path / "all.fa"
    all_seqs = bg_seqs[:15] + fg_seqs[:15] + [rng.integers(0, 4, size=300, dtype=np.uint8) for _ in range(15)]
    _write_fa(all_fa, all_seqs, "x")
    lab_tsv = tmp_path / "labels.tsv"
    lab_tsv.write_text("seq_id\tlabel\n" + "\n".join(f"x{i}\t{i // 15}" for i in range(45)) + "\n", encoding="utf-8")
    out_c3 = tmp_path / "out_c3"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        rc_c3 = cli.main([
            "contrast", "--fasta", str(all_fa), "--labels", str(lab_tsv),
            "--orders", "3", "--max-span", "3", "--strand", "single",
            "--n-perm", "29", "--unstratified", "--out-dir", str(out_c3),
        ])
    assert rc_c3 == 0
    assert json.loads((out_c3 / "summary.json").read_text(encoding="utf-8"))["n_levels"] == 3

    # C4 matched pairs.
    pair_fa = tmp_path / "pair.fa"
    _write_fa(pair_fa, bg_seqs + fg_seqs, "p")
    pair_lab = tmp_path / "pair_lab.tsv"
    pair_lab.write_text("\n".join(str(0 if i < 20 else 1) for i in range(40)) + "\n", encoding="utf-8")
    pair_st = tmp_path / "pair_st.tsv"
    pair_st.write_text("\n".join(str(i % 20) for i in range(40)) + "\n", encoding="utf-8")
    out_c4 = tmp_path / "out_c4"
    rc_c4 = cli.main([
        "contrast", "--fasta", str(pair_fa), "--labels", str(pair_lab), "--strata", str(pair_st),
        "--orders", "3", "--max-span", "3", "--strand", "single",
        "--n-perm", "29", "--out-dir", str(out_c4),
    ])
    assert rc_c4 == 0
    assert json.loads((out_c4 / "summary.json").read_text(encoding="utf-8"))["n_seqs"] == 40


def test_cli_trend_and_within(tmp_path: Path) -> None:
    rng = np.random.default_rng(303)
    seqs = [rng.integers(0, 4, size=300, dtype=np.uint8) for _ in range(30)]
    fa = tmp_path / "seqs.fa"
    _write_fa(fa, seqs, "q")
    cov = tmp_path / "cov.tsv"
    cov.write_text("seq_id\tscore\n" + "\n".join(f"q{i}\t{float(i) / 10.0}" for i in range(30)) + "\n", encoding="utf-8")

    out_tr = tmp_path / "out_tr"
    rc_tr = cli.main([
        "trend", str(fa), "--covariates", str(cov),
        "--orders", "3", "--max-span", "3", "--strand", "single",
        "--n-perm", "29", "--unstratified", "--out-dir", str(out_tr),
    ])
    assert rc_tr == 0
    assert json.loads((out_tr / "summary.json").read_text(encoding="utf-8"))["command"] == "trend"

    for mode in ("C7_strand", "C6_bins"):
        out_w = tmp_path / f"out_{mode}"
        rc_w = cli.main([
            "within", str(fa), "--mode", mode,
            "--orders", "3", "--max-span", "3",
            "--n-boot", "29", "--n-bins", "4", "--out-dir", str(out_w),
        ])
        assert rc_w == 0
        sw = json.loads((out_w / "summary.json").read_text(encoding="utf-8"))
        assert sw["command"] == "within" and sw["mode"] == mode


def test_cli_surrogate_roundtrip_and_errors(tmp_path: Path) -> None:
    rng = np.random.default_rng(404)
    # Valid coding sequences divisible by 3 (no internal stop codons).
    codons = ["ATG", "GCT", "GCC", "GCA", "GCG", "CTG", "CTC", "AAA", "AAG", "GGT", "GGC"]
    cds_fa = tmp_path / "cds.fa"
    with open(cds_fa, "wt", encoding="utf-8") as fh:
        for i in range(10):
            seq = "".join(rng.choice(codons, size=30).tolist())
            fh.write(f">c{i}\n{seq}\n")

    for method, extra in (
        ("markov", ["--order", "2", "--block-bp", "0"]),
        ("dinuc", []),
        ("codon", ["--preserve-junctions"]),
    ):
        out_fa = tmp_path / f"surr_{method}.fa"
        rc = cli.main(["surrogate", str(cds_fa), "--method", method, "--out", str(out_fa), "--seed", "7", *extra])
        assert rc == 0
        loaded = io.load_corpus(out_fa, strand_mode="single")
        assert loaded.n_seqs == 10

    # Clean non-zero exit on invalid arguments / missing file.
    assert cli.main(["background", str(tmp_path / "missing.fa"), "--out-dir", str(tmp_path / "bad")]) == 2
    assert cli.main(["contrast", "--fg", str(cds_fa), "--out-dir", str(tmp_path / "bad2")]) == 2
    assert cli.main(["background", str(cds_fa), "--orders", "1", "--out-dir", str(tmp_path / "bad3")]) == 2

    # Pass 9 regressions:
    # 1. `within` rejects `--strand both`.
    assert cli.main(["within", str(cds_fa), "--strand", "both", "--out-dir", str(tmp_path / "bad_w")]) == 2
    # 2. `trend` and `within` validate `--alpha`.
    cov_f = tmp_path / "cov_bad.tsv"
    cov_f.write_text("\n".join(str(float(i)) for i in range(10)) + "\n", encoding="utf-8")
    assert cli.main(["trend", str(cds_fa), "--covariates", str(cov_f), "--alpha", "-0.1", "--out-dir", str(tmp_path / "bad_a1")]) == 2
    assert cli.main(["within", str(cds_fa), "--alpha", "1.5", "--out-dir", str(tmp_path / "bad_a2")]) == 2
    # 3. Headerless categorical labels (1-col and 2-col) preserve row 0, and duplicate seq_ids fail loudly.
    sids = [f"c{i}" for i in range(10)]
    cat_1col = tmp_path / "cat1.tsv"
    cat_1col.write_text("\n".join("bg" if i < 5 else "fg" for i in range(10)) + "\n", encoding="utf-8")
    assert cli._read_seq_annotations(cat_1col, sids, kind="int").tolist() == [0] * 5 + [1] * 5
    cat_2col = tmp_path / "cat2.tsv"
    cat_2col.write_text("\n".join(f"c{i}\t{'bg' if i < 5 else 'fg'}" for i in range(10)) + "\n", encoding="utf-8")
    assert cli._read_seq_annotations(cat_2col, sids, kind="int").tolist() == [0] * 5 + [1] * 5
    dup_2col = tmp_path / "dup2.tsv"
    dup_2col.write_text("\n".join(f"c{i}\t0" for i in range(10)) + "\nc0\t1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate sequence ID"):
        cli._read_seq_annotations(dup_2col, sids, kind="int")
    float_lab = tmp_path / "flab.tsv"
    float_lab.write_text("\n".join(f"{float(i % 2)}" for i in range(10)) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="numeric non-integer"):
        cli._read_seq_annotations(float_lab, sids, kind="int")
