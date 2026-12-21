#!/usr/bin/env python3
"""Realistic CPU/OpenMP micro-benchmark suite for Damask kernels.

Measures exact wall-clock timings at the active ``OMP_NUM_THREADS`` (default
``4``) on two representative workloads:

1. **5 Mbp synthetic genome, ``(w=12, k=5)`` (561 masks):**
   ``count_masks``, ``count_contiguous_kmers``, ``E3`` Markov priors,
   ``ipf_batch``, ``T1 + T2b``, and ``scan_mask_with_peeling``.
2. **10,000 x 200 bp ChIP-like binary contrast corpus, ``(w=12, k=5)``:**
   ``build_contrast_table`` + ``test_contrast_c1_mask`` (nested Rungs 1–3)
   and ``permutation_max_t_c1`` (``n_perm=200`` for both ``g2_mask`` and
   ``t2b``, with exact per-order projections to all 561 masks and
   ``n_perm=1000`` to evaluate whether a CUDA permutation kernel is warranted).

Usage
-----
    OMP_NUM_THREADS=4 python bench/bench_kernels.py
    OMP_NUM_THREADS=4 python bench/bench_kernels.py --compare-threads
    OMP_NUM_THREADS=4 python bench/bench_kernels.py --quick
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np

# Allow running directly as `python bench/bench_kernels.py` without editable install.
_REPO_ROOT = Path(__file__).resolve().parents[1]
_SRC_DIR = _REPO_ROOT / "src"
if str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from damask import contrasts, counting, fibre, ipf as ipf_mod, masks as masks_mod, priors, stats, synth
from damask.types import Corpus, Mask

try:
    from damask import _core as _core  # type: ignore[attr-defined]
except ImportError:  # pragma: no cover
    _core = None


@dataclass
class BenchRow:
    workload: str
    kernel: str
    scope: str
    elapsed_s: float
    projected_561_s: float | None = None
    notes: str = ""


def _stratified_mask_slice(
    masks_by_order: dict[int, list[Mask]],
    per_order_caps: dict[int, int],
) -> dict[int, list[Mask]]:
    """Select an evenly spaced deterministic slice of masks from each order."""
    selected: dict[int, list[Mask]] = {}
    for r, mlist in masks_by_order.items():
        cap = per_order_caps.get(r, len(mlist))
        if len(mlist) <= cap:
            selected[r] = list(mlist)
        else:
            idx = np.linspace(0, len(mlist) - 1, cap, dtype=int)
            selected[r] = [mlist[int(i)] for i in idx]
    return selected


def _make_chip_contrast_corpus(n_seqs: int, seq_len: int, seed: int = 101) -> Corpus:
    """Create a realistic 50/50 binary ChIP-like corpus with planted sparse motif + strata."""
    half = n_seqs // 2
    bg = synth.generate_iid(half, seq_len, seed=seed, strand_mode="both")
    fg_base = synth.generate_iid(n_seqs - half, seq_len, seed=seed + 1, strand_mode="both")
    fg = synth.plant_word(
        fg_base,
        Mask((0, 1, 4, 5)),
        masks_mod.str_to_word_code("ACGT"),
        log_fold_lambda=0.45,
        seed=seed + 2,
    )
    concat = np.ascontiguousarray(
        np.concatenate([bg.concat_bases, fg.concat_bases]), dtype=np.uint8
    )
    offsets = np.arange(0, (n_seqs + 1) * seq_len, seq_len, dtype=np.int64)
    seq_ids = tuple(f"bg_{i}" for i in range(half)) + tuple(
        f"fg_{i}" for i in range(n_seqs - half)
    )
    labels = np.zeros(n_seqs, dtype=np.int32)
    labels[half:] = 1
    # 4 balanced pseudo-GC strata
    strata = (np.arange(n_seqs, dtype=np.int32) % 4)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode="both",
        labels=labels,
        strata=strata,
    )


def run_benchmarks(
    *,
    quick: bool = False,
    full_scan: bool = False,
    seed: int = 42,
) -> dict[str, Any]:
    """Run Damask genome + ChIP contrast benchmarks and return structured results."""
    max_span = 12
    orders = (2, 3, 4, 5)
    all_masks = masks_mod.enumerate_masks(max_span, orders)
    masks_by_order: dict[int, list[Mask]] = {
        r: [m for m in all_masks if m.order == r] for r in orders
    }

    if quick:
        genome_len = 100_000
        chip_n_seqs = 200
        chip_seq_len = 100
        n_perm = 10
        peel_caps = {2: 2, 3: 2, 4: 2, 5: 3}
        c1_caps = {2: 2, 3: 2, 4: 2, 5: 2}
        perm_caps = {2: 1, 3: 1, 4: 1, 5: 1}
        genome_label = "100 kbp genome (quick)"
        chip_label = "200 x 100 bp ChIP (quick)"
    else:
        genome_len = 5_000_000
        chip_n_seqs = 10_000
        chip_seq_len = 200
        n_perm = 200
        peel_caps = {2: 11, 3: 55, 4: 165, 5: 330} if full_scan else {2: 11, 3: 20, 4: 20, 5: 30}
        c1_caps = {2: 11, 3: 55, 4: 165, 5: 330} if full_scan else {2: 5, 3: 8, 4: 8, 5: 10}
        perm_caps = {2: 4, 3: 6, 4: 6, 5: 6}
        genome_label = "5 Mbp genome (w=12, k=5)"
        chip_label = "10,000 x 200 bp ChIP (w=12, k=5)"

    rows: list[BenchRow] = []

    # ------------------------------------------------------------------
    # Workload 1: Synthetic genome (w=12, k=5), 561 masks
    # ------------------------------------------------------------------
    genome = synth.generate_iid(1, genome_len, seed=seed, strand_mode="both")

    t0 = time.perf_counter()
    tables_all = counting.count_masks(genome, all_masks, use_cpp=True)
    dt_count = time.perf_counter() - t0
    rows.append(
        BenchRow(
            workload=genome_label,
            kernel="count_masks",
            scope=f"all {len(all_masks)} masks",
            elapsed_s=dt_count,
            projected_561_s=dt_count,
            notes=f"{genome_len / max(dt_count, 1e-9) / 1e6:.1f} Mbp/s",
        )
    )

    t0 = time.perf_counter()
    kmer_counts = {
        k: counting.count_contiguous_kmers(genome, k, use_cpp=True) for k in range(2, 6)
    }
    dt_kmer = time.perf_counter() - t0
    rows.append(
        BenchRow(
            workload=genome_label,
            kernel="count_contiguous_kmers",
            scope="k = 2..5",
            elapsed_s=dt_kmer,
            projected_561_s=dt_kmer,
            notes="shared across all 561 E3 priors",
        )
    )

    t0 = time.perf_counter()
    priors_all: list[np.ndarray] = []
    for m in all_masks:
        mk_ord = priors.markov_order_for_mask(m)
        kc = kmer_counts[mk_ord + 1] if mk_ord >= 1 else None
        priors_all.append(
            priors.markov_prior_for_mask(m, kc, pseudocount=0.5, strand_mode=genome.strand_mode)
        )
    dt_priors = time.perf_counter() - t0
    rows.append(
        BenchRow(
            workload=genome_label,
            kernel="E3 priors (forward DP)",
            scope=f"all {len(all_masks)} masks",
            elapsed_s=dt_priors,
            projected_561_s=dt_priors,
            notes=f"{1e3 * dt_priors / len(all_masks):.2f} ms/mask",
        )
    )

    # Group count tables and priors by order for batched IPF and T1+T2b
    idx_by_order: dict[int, list[int]] = {r: [] for r in orders}
    for idx, m in enumerate(all_masks):
        idx_by_order[m.order].append(idx)

    t0 = time.perf_counter()
    ipf_expected_all: list[np.ndarray] = [np.empty(0)] * len(all_masks)
    ipf_nit_r5: float = 0.0
    for r in orders:
        idxs = idx_by_order[r]
        c_batch = np.stack([tables_all[i].counts for i in idxs], axis=0)
        q_batch = np.stack([priors_all[i] for i in idxs], axis=0)
        exp_b, _, _, nit_b = ipf_mod.ipf_batch(
            c_batch, priors_batch=q_batch, tol=1e-10, max_iter=2000, use_cpp=True
        )
        for pos, orig_i in enumerate(idxs):
            ipf_expected_all[orig_i] = exp_b[pos]
        if r == 5:
            ipf_nit_r5 = float(nit_b.mean())
    dt_ipf = time.perf_counter() - t0
    rows.append(
        BenchRow(
            workload=genome_label,
            kernel="ipf_batch (E3 M_0)",
            scope=f"all {len(all_masks)} masks",
            elapsed_s=dt_ipf,
            projected_561_s=dt_ipf,
            notes=f"r=5 mean {ipf_nit_r5:.1f} iters",
        )
    )

    t0 = time.perf_counter()
    for idx, tbl in enumerate(tables_all):
        is_pal = bool(tbl.mask.is_palindromic and tbl.strand_mode == "both")
        exp = ipf_expected_all[idx]
        ipf_res = ipf_mod.IPFResult(
            expected=exp,
            extrapolated_expected=exp,
            log_potentials=None,
            converged=True,
            n_iter=1,
            max_margin_err=0.0,
            max_rel_change=0.0,
            has_boundary_zeros=False,
            disconnected=False,
            effective_df=0,
            top_u_diff=None,
        )
        f0 = stats.build_null_space_fisher(exp, is_palindromic_both_strand=is_pal)
        _ = stats.test_mask_t1(tbl, ipf_res, fisher=f0)
        _ = stats.score_words_t2b(tbl, ipf_res, f0, mask_idx=idx)
    dt_t1_t2b = time.perf_counter() - t0
    rows.append(
        BenchRow(
            workload=genome_label,
            kernel="T1 + T2b (Fisher + scores)",
            scope=f"all {len(all_masks)} masks",
            elapsed_s=dt_t1_t2b,
            projected_561_s=dt_t1_t2b,
            notes=f"{1e3 * dt_t1_t2b / len(all_masks):.2f} ms/mask",
        )
    )

    # scan_mask_with_peeling on stratified subset (or all 561 when --full-scan)
    peel_slice = _stratified_mask_slice(masks_by_order, peel_caps)
    mask_to_idx = {m.positions: i for i, m in enumerate(all_masks)}
    peel_time_by_r: dict[int, float] = {}
    peel_elapsed = 0.0
    peel_proj_561 = 0.0
    peel_proj_r5_330 = 0.0
    for r in orders:
        sel_m = peel_slice[r]
        t0 = time.perf_counter()
        for m in sel_m:
            orig_i = mask_to_idx[m.positions]
            stats.scan_mask_with_peeling(
                tables_all[orig_i],
                prior=priors_all[orig_i],
                mask_idx=orig_i,
                t2a_screen_z=2.5,
                peel_alpha=1e-3,
            )
        dt_r = time.perf_counter() - t0
        peel_time_by_r[r] = dt_r / max(len(sel_m), 1)
        peel_elapsed += dt_r
        peel_proj_561 += peel_time_by_r[r] * len(masks_by_order[r])
        if r == 5:
            peel_proj_r5_330 = peel_time_by_r[r] * len(masks_by_order[5])
    n_peel_run = sum(len(v) for v in peel_slice.values())
    scope_peel = (
        f"all {n_peel_run} masks"
        if n_peel_run == len(all_masks)
        else f"slice {n_peel_run}/{len(all_masks)} masks (r=5: {len(peel_slice[5])}/330)"
    )
    rows.append(
        BenchRow(
            workload=genome_label,
            kernel="scan_mask_with_peeling",
            scope=scope_peel,
            elapsed_s=peel_elapsed,
            projected_561_s=peel_proj_561,
            notes=f"proj all 330 r=5: {peel_proj_r5_330:.2f} s ({1e3 * peel_time_by_r[5]:.1f} ms/r5)",
        )
    )

    # ------------------------------------------------------------------
    # Workload 2: ChIP-like binary contrast corpus (w=12, k=5)
    # ------------------------------------------------------------------
    chip = _make_chip_contrast_corpus(chip_n_seqs, chip_seq_len, seed=seed + 10)
    c1_slice = _stratified_mask_slice(masks_by_order, c1_caps)

    c1_elapsed = 0.0
    c1_proj_561 = 0.0
    c1_per_r: dict[int, float] = {}
    for r in orders:
        sel_m = c1_slice[r]
        t0 = time.perf_counter()
        for m in sel_m:
            ctbl = contrasts.build_contrast_table(chip, m, use_cpp=True)
            contrasts.test_contrast_c1_mask(
                ctbl, t2a_screen_z=2.5, compute_rungs=True, use_cpp=True
            )
        dt_r = time.perf_counter() - t0
        c1_per_r[r] = dt_r / max(len(sel_m), 1)
        c1_elapsed += dt_r
        c1_proj_561 += c1_per_r[r] * len(masks_by_order[r])
    n_c1_run = sum(len(v) for v in c1_slice.values())
    rows.append(
        BenchRow(
            workload=chip_label,
            kernel="C1 build + Rungs 1-3",
            scope=f"slice {n_c1_run}/{len(all_masks)} masks",
            elapsed_s=c1_elapsed,
            projected_561_s=c1_proj_561,
            notes=f"r=5: {1e3 * c1_per_r[5]:.1f} ms/mask",
        )
    )

    perm_slice = _stratified_mask_slice(masks_by_order, perm_caps)
    perm_projections: dict[str, dict[str, float]] = {}
    for stat_kind in ("g2_mask", "t2b"):
        p_elapsed = 0.0
        p_proj_561 = 0.0
        p_per_r: dict[int, float] = {}
        for r in orders:
            sel_m = perm_slice[r]
            t0 = time.perf_counter()
            _ = contrasts.permutation_max_t_c1(
                chip,
                sel_m,
                n_perm=n_perm,
                seed=seed,
                stratified=True,
                stat=stat_kind,
                use_cpp=True,
            )
            dt_r = time.perf_counter() - t0
            p_per_r[r] = dt_r / max(len(sel_m), 1)
            p_elapsed += dt_r
            p_proj_561 += p_per_r[r] * len(masks_by_order[r])
        scale_1000 = 1000.0 / float(n_perm)
        proj_1000 = p_proj_561 * scale_1000
        perm_projections[stat_kind] = {
            "elapsed_slice_s": p_elapsed,
            "proj_561_nperm_s": p_proj_561,
            "proj_561_1000_s": proj_1000,
            "r5_ms_per_mask": 1e3 * p_per_r[5],
        }
        n_perm_masks = sum(len(v) for v in perm_slice.values())
        rows.append(
            BenchRow(
                workload=chip_label,
                kernel=f"permutation_max_t_c1 ({stat_kind})",
                scope=f"{n_perm} perms x {n_perm_masks}/{len(all_masks)} masks",
                elapsed_s=p_elapsed,
                projected_561_s=p_proj_561,
                notes=f"proj 561m x 1000p: {proj_1000:.1f} s (r=5: {1e3 * p_per_r[5]:.1f} ms/mask)",
            )
        )

    core_info = _core.core_info() if _core is not None else {"openmp": False, "max_threads": 1}
    return {
        "omp_num_threads_env": os.environ.get("OMP_NUM_THREADS", "unset"),
        "core_info": core_info,
        "quick": quick,
        "n_perm": n_perm,
        "rows": [asdict(r) for r in rows],
        "perm_projections": perm_projections,
    }


def _run_parity_probe(quick: bool = False) -> dict[str, Any]:
    """Run deterministic workload returning timings and exact numerical digests for OMP parity."""
    genome_len = 100_000 if quick else 1_000_000
    chip_n_seqs = 200 if quick else 2_000
    chip_seq_len = 100 if quick else 200
    n_perm = 10 if quick else 50

    genome = synth.generate_iid(1, genome_len, seed=77, strand_mode="both")
    test_masks = [
        Mask((0, 1)),
        Mask((0, 2, 5)),
        Mask((0, 1, 3, 4)),
        Mask((0, 2, 5, 8, 11)),
        Mask((0, 1, 5, 9, 10)),
    ]

    t0 = time.perf_counter()
    c_tables = counting.count_masks(genome, test_masks, use_cpp=True)
    dt_count = time.perf_counter() - t0

    t0 = time.perf_counter()
    km5 = counting.count_contiguous_kmers(genome, 5, use_cpp=True)
    dt_kmer = time.perf_counter() - t0

    # Batched IPF on 16 replicated r=5 tables
    c5_batch = np.broadcast_to(c_tables[-1].counts, (16,) + c_tables[-1].counts.shape).copy()
    q5 = priors.markov_prior_for_mask(test_masks[-1], km5, pseudocount=0.5, strand_mode="both")
    t0 = time.perf_counter()
    exp_b, _, conv_b, _ = ipf_mod.ipf_batch(c5_batch, priors_batch=q5, tol=1e-10, use_cpp=True)
    dt_ipf = time.perf_counter() - t0

    # Exact fibre batch on r=3 table
    t0 = time.perf_counter()
    p_fib, pmin_fib = fibre.exact_fibre_batch(c_tables[1].counts, use_cpp=True)
    dt_fib = time.perf_counter() - t0

    # C1 contrast + permutation max-T
    chip = _make_chip_contrast_corpus(chip_n_seqs, chip_seq_len, seed=88)
    t0 = time.perf_counter()
    ctbl = contrasts.build_contrast_table(chip, test_masks[2], use_cpp=True)
    mres, cscan = contrasts.test_contrast_c1_mask(ctbl, t2a_screen_z=0.0, use_cpp=True)
    dt_c1 = time.perf_counter() - t0

    t0 = time.perf_counter()
    acc_g2 = contrasts.permutation_max_t_c1(
        chip, test_masks[:4], n_perm=n_perm, seed=99, stat="g2_mask", use_cpp=True
    )
    acc_t2b = contrasts.permutation_max_t_c1(
        chip, test_masks[:4], n_perm=n_perm, seed=99, stat="t2b", use_cpp=True
    )
    dt_perm = time.perf_counter() - t0

    return {
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        "core_info": _core.core_info() if _core is not None else {},
        "timings_s": {
            "count_masks": dt_count,
            "count_contiguous_kmers": dt_kmer,
            "ipf_batch_16xr5": dt_ipf,
            "exact_fibre_batch_r3": dt_fib,
            "c1_contrast_r4": dt_c1,
            "perm_max_t_both": dt_perm,
        },
        "outputs": {
            "counts": [t.counts.ravel().tolist() for t in c_tables],
            "km5": km5.ravel().tolist(),
            "ipf_exp0": exp_b[0].ravel().tolist(),
            "ipf_conv": conv_b.tolist(),
            "fibre_p": p_fib.tolist(),
            "fibre_pmin": pmin_fib.tolist(),
            "c1_g2_mask": float(mres.g2),
            "c1_g2_contrast": cscan.g2_contrast.tolist(),
            "c1_rung3_p": cscan.rung3_p.tolist(),
            "c1_joint_delta": cscan.joint_delta_diff.tolist(),
            "perm_g2": acc_g2.max_stats.tolist(),
            "perm_t2b": acc_t2b.max_stats.tolist(),
        },
    }


def compare_threads(*, quick: bool = False) -> dict[str, Any]:
    """Run ``OMP_NUM_THREADS=1`` vs ``4`` in isolated subprocesses and verify parity."""
    script_path = str(Path(__file__).resolve())
    results: dict[int, dict[str, Any]] = {}
    with tempfile.TemporaryDirectory() as tmpdir:
        for n_threads in (1, 4):
            out_json = Path(tmpdir) / f"probe_{n_threads}.json"
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(n_threads)
            env["OPENBLAS_NUM_THREADS"] = str(n_threads)
            env["PYTHONPATH"] = str(_SRC_DIR)
            cmd = [sys.executable, script_path, "--_parity-probe", str(out_json)]
            if quick:
                cmd.append("--quick")
            subprocess.run(cmd, env=env, check=True)
            results[n_threads] = json.loads(out_json.read_text(encoding="utf-8"))

    o1 = results[1]["outputs"]
    o4 = results[4]["outputs"]

    max_int_diff = 0
    for c1, c4 in zip(o1["counts"], o4["counts"]):
        max_int_diff = max(max_int_diff, int(np.max(np.abs(np.array(c1) - np.array(c4)))))
    max_int_diff = max(
        max_int_diff, int(np.max(np.abs(np.array(o1["km5"]) - np.array(o4["km5"]))))
    )

    float_diffs: dict[str, float] = {}
    for key in (
        "ipf_exp0",
        "fibre_p",
        "fibre_pmin",
        "c1_g2_contrast",
        "c1_rung3_p",
        "c1_joint_delta",
        "perm_g2",
        "perm_t2b",
    ):
        a1 = np.asarray(o1[key], dtype=np.float64)
        a4 = np.asarray(o4[key], dtype=np.float64)
        float_diffs[key] = float(np.nanmax(np.abs(a1 - a4)))
    float_diffs["c1_g2_mask"] = abs(float(o1["c1_g2_mask"]) - float(o4["c1_g2_mask"]))
    max_float_diff = max(float_diffs.values())

    parity_ok = (max_int_diff == 0) and (max_float_diff < 1e-10)
    return {
        "timings_omp1_s": results[1]["timings_s"],
        "timings_omp4_s": results[4]["timings_s"],
        "max_int_diff": max_int_diff,
        "float_diffs": float_diffs,
        "max_float_diff": max_float_diff,
        "parity_ok": parity_ok,
    }


def format_markdown_report(
    bench_data: dict[str, Any],
    thread_cmp: dict[str, Any] | None = None,
) -> str:
    """Format benchmark and optional thread-comparison results as Markdown."""
    ci = bench_data["core_info"]
    lines = [
        "# Damask Kernel Benchmark Summary",
        "",
        f"- **OMP_NUM_THREADS:** `{bench_data['omp_num_threads_env']}` "
        f"(core `max_threads={ci.get('max_threads', 'n/a')}`, "
        f"`openmp={ci.get('openmp', False)}`, `bmi2={ci.get('bmi2', False)}`, "
        f"`avx512f={ci.get('avx512f', False)}`)",
        f"- **Mode:** `{'quick' if bench_data['quick'] else 'full-scale realistic'}`",
        "",
        "| Workload | Kernel | Scope | Measured (s) | Projected 561 masks (s) | Notes |",
        "|---|---|---|---:|---:|---|",
    ]
    for r in bench_data["rows"]:
        proj_str = f"{r['projected_561_s']:.2f}" if r["projected_561_s"] is not None else "—"
        lines.append(
            f"| {r['workload']} | `{r['kernel']}` | {r['scope']} | "
            f"{r['elapsed_s']:.3f} | {proj_str} | {r['notes']} |"
        )

    pp = bench_data["perm_projections"]
    g2_1000 = pp["g2_mask"]["proj_561_1000_s"]
    t2b_1000 = pp["t2b"]["proj_561_1000_s"]
    lines.extend(
        [
            "",
            "## CUDA Permutation Kernel Assessment",
            f"- Projected full `(w=12, k=5)` 561-mask × 1,000-permutation runtime: "
            f"`g2_mask` ≈ **{g2_1000:.1f} s**, `t2b` ≈ **{t2b_1000:.1f} s** (at `OMP_NUM_THREADS={bench_data['omp_num_threads_env']}`).",
            "- Assessment: "
            + (
                "CPU/OpenMP already runs well within interactive/batch budgets; a CUDA kernel is NOT justified unless scaling to `>= 10,000` permutations or `w >= 14`."
                if max(g2_1000, t2b_1000) < 600.0
                else "Large `t2b` 1,000-permutation sweeps exceed 10 minutes on 4 threads; batching Fisher solves or parallelising across masks/threads in C++ is the first optimization before considering CUDA."
            ),
        ]
    )

    if thread_cmp is not None:
        lines.extend(
            [
                "",
                "## Thread Scaling & Parity (`OMP_NUM_THREADS=1` vs `4`)",
                "",
                "| Probe Kernel | OMP=1 (s) | OMP=4 (s) | Speedup |",
                "|---|---:|---:|---:|",
            ]
        )
        t1 = thread_cmp["timings_omp1_s"]
        t4 = thread_cmp["timings_omp4_s"]
        for k in t1:
            sp = t1[k] / max(t4[k], 1e-9)
            lines.append(f"| `{k}` | {t1[k]:.4f} | {t4[k]:.4f} | {sp:.2f}× |")
        lines.extend(
            [
                "",
                f"- **Max integer count diff:** `{thread_cmp['max_int_diff']}`",
                f"- **Max float diff:** `{thread_cmp['max_float_diff']:.3e}` "
                f"(`parity_ok={thread_cmp['parity_ok']}`)",
            ]
        )

    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Damask realistic kernel benchmark suite.")
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run reduced-size smoke benchmark (fast enough for pytest).",
    )
    parser.add_argument(
        "--full-scan",
        action="store_true",
        help="Run all 561 masks without slicing for peeling and C1 contrasts.",
    )
    parser.add_argument(
        "--compare-threads",
        action="store_true",
        help="Compare OMP_NUM_THREADS=1 vs 4 timings and assert < 1e-10 parity.",
    )
    parser.add_argument(
        "--_parity-probe",
        type=str,
        default=None,
        help=argparse.SUPPRESS,
    )
    args = parser.parse_args(argv)

    if args._parity_probe is not None:
        probe = _run_parity_probe(quick=args.quick)
        Path(args._parity_probe).write_text(json.dumps(probe), encoding="utf-8")
        return 0

    bench_data = run_benchmarks(quick=args.quick, full_scan=args.full_scan)
    thread_cmp = compare_threads(quick=args.quick) if args.compare_threads else None
    print(format_markdown_report(bench_data, thread_cmp))
    if thread_cmp is not None and not thread_cmp["parity_ok"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
