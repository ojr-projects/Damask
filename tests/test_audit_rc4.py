"""Regression and oracle-fail tests for v0.1.0-rc4 (DMK-S17, DMK-S20, DMK-D13 git_dirty)."""

from __future__ import annotations

import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from damask import cli, io, masks, pipeline, surrogates
from damask.types import DecompositionConfig, Mask, ScanConfig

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


def _check_group_rejected_invariant(res: pipeline.BackgroundScanResult, alpha_word: float) -> None:
    rej = np.asarray(res.rejected, dtype=bool)
    p_adj = np.asarray(res.p_adj, dtype=np.float64)
    expected = np.isfinite(p_adj) & (p_adj <= alpha_word)
    assert np.array_equal(rej, expected), (
        f"rejected contradicts p_adj <= {alpha_word}: "
        f"{int(np.sum(rej & ~expected))} false True, {int(np.sum(~rej & expected))} false False"
    )
    ag_rej = res.alias_group_rejected
    assert ag_rej is not None and len(ag_rej) == len(res.words)
    assert res.words.alias_group_rejected is not None
    assert np.array_equal(ag_rej, res.words.alias_group_rejected)

    w = res.words
    is_2v2 = (
        np.isin(w.test_kind, ("T2a_alias_group", "T2b_alias_group"))
        & (np.zeros(len(w), dtype=bool) if w.alias_group is None else (w.alias_group >= 0))
    )
    # Rows outside a 2-vs-2 group must be False.
    assert not np.any(ag_rej & ~is_2v2)
    # Within each 2-vs-2 group, alias_group_rejected must be constant and True iff >=1 member rejected.
    if w.alias_group is not None:
        for gid in np.unique(w.alias_group[is_2v2]).tolist():
            rows = np.flatnonzero(is_2v2 & (w.alias_group == gid))
            want = bool(np.any(rej[rows]))
            assert np.all(ag_rej[rows] == want)


def test_dmk_s17_rejected_matches_padj_across_modes_and_split() -> None:
    """DMK-S17: rejected == (isfinite(p_adj) & (p_adj <= alpha_word)) across holm/bh/tarone, JK, split."""
    m3 = Mask((0, 1, 2))
    # Find a seed that creates a partial 2-vs-2 group (some members p_adj<=0.05, some >0.05).
    found_partial = False
    for seed in range(91000, 91040):
        c = _planted_pair_corpus(("TAG", "TCG"), rate=4, strand_mode="single", seed=seed)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res_h = pipeline.run_background_scan(
                c,
                ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                masks=[m3],
                calibration_mode="gc_block_jackknife",
                multiplicity_mode="holm",
                alpha=0.05,
            )
        _check_group_rejected_invariant(res_h, 0.05)
        if np.any(res_h.alias_group_rejected & ~res_h.rejected):
            found_partial = True
            # Check bh, tarone, uncalibrated (none), and joint_fwer_split on the same corpus.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                res_bh = pipeline.run_background_scan(
                    c,
                    ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                    masks=[m3],
                    calibration_mode="none",
                    multiplicity_mode="bh",
                    alpha=0.05,
                )
                res_tar = pipeline.run_background_scan(
                    c,
                    ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                    masks=[m3],
                    calibration_mode="none",
                    multiplicity_mode="tarone",
                    alpha=0.05,
                )
                res_split = pipeline.run_background_scan(
                    c,
                    ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                    masks=[m3],
                    calibration_mode="gc_block_jackknife",
                    multiplicity_mode="holm",
                    alpha=0.05,
                    decomposition=DecompositionConfig(joint_fwer_split=(0.75, 0.25)),
                )
            _check_group_rejected_invariant(res_bh, 0.05)
            _check_group_rejected_invariant(res_tar, 0.05)
            _check_group_rejected_invariant(res_split, 0.05 * 0.75)

            # Check dataclass row view, to_dict(), and concat preservation.
            d = res_h.words.to_dict()
            assert "alias_group_rejected" in d
            idx_extra = int(np.flatnonzero(res_h.alias_group_rejected & ~res_h.rejected)[0])
            row_obj = res_h.words.row(idx_extra, m3)
            assert row_obj.alias_group_rejected is True
            cat = pipeline._concat_word_scan_tables([res_h.words, res_split.words])
            assert cat.alias_group_rejected is not None
            assert len(cat.alias_group_rejected) == len(res_h.words) + len(res_split.words)

            # Oracle-fail test: re-applying old rc3 propagation MUST break the invariant!
            w = res_h.words
            is_grp = np.isin(w.test_kind, ("T2a_alias_group", "T2b_alias_group")) & (w.alias_group >= 0)
            rej_gids = np.unique(w.alias_group[is_grp & res_h.rejected])
            old_rc3_rej = res_h.rejected | (is_grp & np.isin(w.alias_group, rej_gids))
            assert not np.array_equal(old_rc3_rej, np.isfinite(res_h.p_adj) & (res_h.p_adj <= 0.05))
            break
    assert found_partial, "Could not find a seed with a partial 2-vs-2 group"


def test_dmk_s17_cli_exports_alias_group_rejected(tmp_path: Path) -> None:
    """CLI background export must include alias_group_rejected in words.json and words.tsv."""
    c = _planted_pair_corpus(("TAG", "TCG"), rate=6, strand_mode="single", seed=91100)
    fa = tmp_path / "bg.fa"
    _write_fa(fa, [c.seq_view(i) for i in range(c.n_seqs)])
    for fmt in ("json", "tsv"):
        out_dir = tmp_path / f"out_{fmt}"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            rc = cli.main([
                "background", str(fa),
                "--orders", "3", "--max-span", "3", "--strand", "single",
                "--explainer", "E2", "--format", fmt, "--out-dir", str(out_dir),
            ])
        assert rc == 0
        if fmt == "json":
            recs = json.loads((out_dir / "words.json").read_text(encoding="utf-8"))
            assert len(recs) > 0 and "alias_group_rejected" in recs[0]
            assert isinstance(recs[0]["alias_group_rejected"], bool)
        else:
            header = (out_dir / "words.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
            assert "alias_group_rejected" in header


def test_dmk_s20_dinucleotide_shuffle_preserves_covariates_and_dinucs() -> None:
    """DMK-S20: generate_dinucleotide_shuffle keeps covariates, labels, strata, and dinucs per sequence."""
    rng = np.random.default_rng(20200)
    seqs = [rng.integers(0, 4, size=180 + i * 7, dtype=np.uint8) for i in range(25)]
    cov = rng.normal(0.0, 1.5, size=25)
    labels = (cov > 0.0).astype(np.int32)
    strata = np.arange(25, dtype=np.int32) % 4
    seq_ids = tuple(f"seq_{i}" for i in range(25))
    corp = io.corpus_from_sequences(
        seqs, seq_ids=seq_ids, strand_mode="single", labels=labels, covariates=cov, strata=strata
    )
    shuf = surrogates.generate_dinucleotide_shuffle(corp, seed=77)
    assert shuf.seq_ids == seq_ids
    assert shuf.covariates is not None and np.array_equal(shuf.covariates, cov)
    assert shuf.labels is not None and np.array_equal(shuf.labels, labels)
    assert shuf.strata is not None and np.array_equal(shuf.strata, strata)
    changed = 0
    for i in range(corp.n_seqs):
        a = corp.seq_view(i)
        b = shuf.seq_view(i)
        assert len(a) == len(b)
        assert a[0] == b[0] and a[-1] == b[-1]
        da = np.bincount((a[:-1].astype(np.int64) << 2) | a[1:].astype(np.int64), minlength=16)
        db = np.bincount((b[:-1].astype(np.int64) << 2) | b[1:].astype(np.int64), minlength=16)
        assert np.array_equal(da, db)
        if not np.array_equal(a, b):
            changed += 1
    assert changed >= 20


def test_dmk_d13_current_git_dirty_behavior(tmp_path: Path) -> None:
    """DMK-D13: current_git_dirty detects src/build/sandbox/*.py, ignores results/summaries, returns None off-git."""
    # Non-git directory -> None (never False).
    assert val_common.current_git_dirty(tmp_path / "not_a_repo") is None
    plain = tmp_path / "plain"
    plain.mkdir()
    assert val_common.current_git_dirty(plain) is None

    repo = tmp_path / "repo"
    (repo / "src" / "damask").mkdir(parents=True)
    (repo / "sandbox" / "results").mkdir(parents=True)
    (repo / "src" / "damask" / "foo.py").write_text("x = 1\n", encoding="utf-8")
    (repo / "CMakeLists.txt").write_text("# cmake\n", encoding="utf-8")
    (repo / "pyproject.toml").write_text("[project]\n", encoding="utf-8")
    (repo / "sandbox" / "driver.py").write_text("# driver\n", encoding="utf-8")
    (repo / "sandbox" / "VALIDATION_SUMMARY.md").write_text("# summary\n", encoding="utf-8")
    (repo / "sandbox" / "results" / "out.json").write_text("{}\n", encoding="utf-8")

    subprocess.run(["git", "init"], cwd=repo, check=True, capture_output=True)
    subprocess.run(["git", "config", "user.email", "t@example.com"], cwd=repo, check=True, capture_output=True)
    subprocess.run(["git", "config", "user.name", "Test"], cwd=repo, check=True, capture_output=True)
    subprocess.run(["git", "add", "."], cwd=repo, check=True, capture_output=True)
    subprocess.run(["git", "commit", "-m", "init"], cwd=repo, check=True, capture_output=True)

    assert val_common.current_git_dirty(repo) is False

    # Excluded paths stay clean: sandbox/results/* and sandbox/*.md.
    (repo / "sandbox" / "results" / "out.json").write_text('{"a": 1}\n', encoding="utf-8")
    (repo / "sandbox" / "results" / "new.json").write_text("{}\n", encoding="utf-8")
    (repo / "sandbox" / "VALIDATION_SUMMARY.md").write_text("# updated\n", encoding="utf-8")
    assert val_common.current_git_dirty(repo) is False

    # Untracked sandbox/*.py -> dirty.
    new_py = repo / "sandbox" / "new_driver.py"
    new_py.write_text("# new\n", encoding="utf-8")
    assert val_common.current_git_dirty(repo) is True
    new_py.unlink()
    assert val_common.current_git_dirty(repo) is False

    # Untracked src/*.cpp -> dirty.
    new_cpp = repo / "src" / "new.cpp"
    new_cpp.write_text("// cpp\n", encoding="utf-8")
    assert val_common.current_git_dirty(repo) is True
    new_cpp.unlink()

    # Modified src/*.py -> dirty.
    (repo / "src" / "damask" / "foo.py").write_text("x = 2\n", encoding="utf-8")
    assert val_common.current_git_dirty(repo) is True
    (repo / "src" / "damask" / "foo.py").write_text("x = 1\n", encoding="utf-8")

    # Modified pyproject.toml -> dirty.
    (repo / "pyproject.toml").write_text("[project]\nname='x'\n", encoding="utf-8")
    assert val_common.current_git_dirty(repo) is True
    (repo / "pyproject.toml").write_text("[project]\n", encoding="utf-8")
    assert val_common.current_git_dirty(repo) is False
