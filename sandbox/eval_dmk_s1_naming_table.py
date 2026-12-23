"""Regenerate the DMK-S1 / DMK-S17 400-run naming limits table under the own-p_adj rule.

Uses fresh seeds (base 84000), 400 runs per row, 100 sequences of 2 kb,
default ``scan_background`` (``E2``, ``gc_block_jackknife``, ``holm``).
Reports both ``any_rejected`` and ``wrong_words_only`` under ``rejected``
strictly following each word's own adjusted p-value (no 2-vs-2 propagation).
"""

from __future__ import annotations

import math
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

# Set single-threaded BLAS/OpenMP before importing NumPy/SciPy/damask._core
# so forked worker processes never oversubscribe OpenMP threads.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import stats as sp_stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from val_common import clopper_pearson_ci, save_result_json  # noqa: E402

from damask import io, masks, pipeline  # noqa: E402
from damask.types import Mask, ScanConfig  # noqa: E402

BASE_LUT = {"A": 0, "C": 1, "G": 2, "T": 3}

# (label, order, words, rate_per_word, strand_mode, opus_new_rule_wrong_only)
DESIGNS: list[tuple[str, int, tuple[str, ...], int, str, int]] = [
    ("TAG+TCG (3)", 3, ("TAG", "TCG"), 3, "single", 93),
    ("TAG+TCG (4)", 3, ("TAG", "TCG"), 4, "single", 103),
    ("CACG+CATG (3)", 4, ("CACG", "CATG"), 3, "both", 140),
    ("CACG+CATG (4)", 4, ("CACG", "CATG"), 4, "both", 118),
    ("TAG+TCG (6)", 3, ("TAG", "TCG"), 6, "single", 11),
    ("CACG+CATG (6)", 4, ("CACG", "CATG"), 6, "both", 9),
    ("TAG+TCG (8)", 3, ("TAG", "TCG"), 8, "single", 0),
    ("CACG+CATG (8)", 4, ("CACG", "CATG"), 8, "both", 0),
    ("TAG alone (4)", 3, ("TAG",), 4, "single", 8),
    ("CACG alone (4)", 4, ("CACG",), 4, "both", 6),
]


def _run_design_row(args: tuple[int, str, int, tuple[str, ...], int, str, int, int, int]) -> dict[str, Any]:
    row_idx, label, order, words, rate, strand_mode, opus_ref, n_rep, seed_base = args
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    m = Mask(tuple(range(order)))
    planted_codes = {masks.str_to_word_code(w) for w in words}
    if strand_mode == "both":
        rc_perm = masks.build_rc_word_perm(order)
        planted_codes |= {int(rc_perm[c]) for c in list(planted_codes)}
    encoded_words = [[BASE_LUT[ch] for ch in w] for w in words]

    any_rej = 0
    wrong_only = 0
    any_grp_rej = 0
    n_contradictions = 0
    n_grp_extra_words = 0

    for rep in range(n_rep):
        rng = np.random.default_rng(seed_base + row_idx * 10_000 + rep)
        seqs = []
        for _ in range(100):
            b = rng.integers(0, 4, size=2_000, dtype=np.uint8)
            for ew in encoded_words:
                for _ in range(rng.poisson(rate)):
                    p = int(rng.integers(0, 2_000 - order))
                    b[p : p + order] = ew
            seqs.append(b)
        corp = io.corpus_from_sequences(seqs, strand_mode=strand_mode)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res = pipeline.scan_background(
                corp,
                ScanConfig(max_span=order, orders=(order,), explainer="E2", strand_mode=strand_mode, peel_alpha=1e-4),
                masks=[m],
            )
        w = res.words
        rej = np.asarray(res.rejected, dtype=bool)
        p_adj = np.asarray(res.p_adj, dtype=np.float64)
        expected_rej = np.isfinite(p_adj) & (p_adj <= 0.05)
        if not np.array_equal(rej, expected_rej):
            n_contradictions += 1
        ag_rej = np.asarray(res.alias_group_rejected, dtype=bool) if res.alias_group_rejected is not None else np.zeros_like(rej)
        if np.any(ag_rej):
            any_grp_rej += 1
            n_grp_extra_words += int(np.sum(ag_rej & ~rej))
        if np.any(rej):
            any_rej += 1
            rej_codes = {int(w.word_code[i]) for i in np.flatnonzero(rej)}
            if not (rej_codes & planted_codes):
                wrong_only += 1

    # Two-proportion z-test vs Opus's 400-run new-rule reference count.
    p1 = wrong_only / float(n_rep)
    p2 = opus_ref / 400.0
    p_pool = (wrong_only + opus_ref) / float(n_rep + 400)
    se_pool = math.sqrt(p_pool * (1.0 - p_pool) * (1.0 / n_rep + 1.0 / 400.0))
    if se_pool == 0.0:
        z_diff = 0.0
        p_diff = 1.0
    else:
        z_diff = (p1 - p2) / se_pool
        p_diff = float(2.0 * sp_stats.norm.sf(abs(z_diff)))
    cp_lo, cp_hi = clopper_pearson_ci(wrong_only, n_rep)
    return {
        "label": label,
        "order": order,
        "words": list(words),
        "rate_per_word_per_seq": rate,
        "strand_mode": strand_mode,
        "n_rep": n_rep,
        "any_rejected": any_rej,
        "wrong_words_only": wrong_only,
        "wrong_words_only_rate": p1,
        "wrong_words_only_cp95_low": cp_lo,
        "wrong_words_only_cp95_high": cp_hi,
        "any_group_rejected": any_grp_rej,
        "group_extra_words_total": n_grp_extra_words,
        "n_padj_contradictions": n_contradictions,
        "opus_rc3_new_rule_wrong_only": opus_ref,
        "diff_z": z_diff,
        "diff_p_two_sided": p_diff,
    }


def main() -> None:
    t0 = time.perf_counter()
    n_rep = 400
    seed_base = 84_000
    max_workers = min(len(DESIGNS), max(1, (os.cpu_count() or 4) // 2))
    jobs = [
        (idx, label, order, words, rate, strand_mode, opus_ref, n_rep, seed_base)
        for idx, (label, order, words, rate, strand_mode, opus_ref) in enumerate(DESIGNS)
    ]
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        rows = list(pool.map(_run_design_row, jobs))
    elapsed = time.perf_counter() - t0
    any_contradiction = any(r["n_padj_contradictions"] > 0 for r in rows)
    any_diff_lt_001 = any(r["diff_p_two_sided"] < 0.01 for r in rows)
    payload: dict[str, Any] = {
        "experiment": "dmk_s1_naming_table_new_rule",
        "status": "FAIL" if any_contradiction else "PASS",
        "seed_base": seed_base,
        "n_rep": n_rep,
        "n_seqs": 100,
        "seq_len": 2_000,
        "explainer": "E2",
        "calibration_mode": "gc_block_jackknife",
        "multiplicity_mode": "holm",
        "alpha": 0.05,
        "peel_alpha": 1e-4,
        "any_diff_p_lt_001_vs_opus_new_rule": any_diff_lt_001,
        "rows": rows,
    }
    out = save_result_json("dmk_s1_naming_table.json", payload, elapsed)
    print(f"Wrote {out} ({elapsed:.1f}s, status={payload['status']}, any_diff_p<0.01={any_diff_lt_001})")
    for r in rows:
        print(
            f"  {r['label']:14s}  any_rej={r['any_rejected']:3d}/{n_rep}  "
            f"wrong_only={r['wrong_words_only']:3d}/{n_rep} "
            f"[{r['wrong_words_only_cp95_low']:.3f},{r['wrong_words_only_cp95_high']:.3f}]  "
            f"opus={r['opus_rc3_new_rule_wrong_only']:3d}  p_diff={r['diff_p_two_sided']:.3f}  "
            f"contrad={r['n_padj_contradictions']}"
        )


if __name__ == "__main__":
    main()
