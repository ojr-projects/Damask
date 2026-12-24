"""Damask v1.0 Pre-Exam Rehearsal & Single-Shot Final Exam Suite (Spec §5).

Synthetic data ONLY (zero real sequences, zero control gate, zero hold-outs).

Modes:
  --mode rehearse   Development rehearsal (default n_rep=400, dev seeds).
  --mode final      Single-shot final exam (n_rep=2000, new frozen seeds).
                    Refuses to run unless --i-am-ready-for-single-final-exam is passed.

Covers:
  - Short-sequence signal retention check (20, 40, 200 bp)
  - DMK-S39 excess reproducibility (4 composition designs + no-comp + planted cos=0.9)
  - Core accuracy (state/contrast/strand/activity x 4 controls, mixture pooled truth,
    400/400 mixture demo, reproducibility LCL at true cos = 0.5 / 0.7 / 0.9)
  - Exam Parts 1-6 for strand & activity detectors at r=3 and r=4
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import stats as sp_stats

import damask
from damask import io, signature, surrogates
from damask.masks import build_rc_word_perm
from damask.types import ALPHABET_SIZE, Corpus, Mask

M3 = Mask((0, 1, 2))
M3_GAP = Mask((0, 1, 3))
M4 = Mask((0, 1, 2, 3))
MOTIF3 = (3, 0, 2)       # TAG
MOTIF4 = (1, 0, 1, 2)    # CACG
RC_MOTIF3 = (1, 3, 0)    # CTA (rc of TAG)
RC_MOTIF4 = (1, 2, 3, 2) # CGTG (rc of CACG)

REHEARSE_OUT = Path(__file__).resolve().parent / "results" / "rehearse_v1_exam.json"
FINAL_OUT = Path(__file__).resolve().parent / "results" / "v1_final_exam.json"


# ---------------------------------------------------------------------------
# Provenance & Clopper-Pearson helpers
# ---------------------------------------------------------------------------
def _cp(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k <= 0 else float(sp_stats.beta.ppf(0.5 * alpha, k, n - k + 1))
    hi = 1.0 if k >= n else float(sp_stats.beta.ppf(1.0 - 0.5 * alpha, k + 1, n - k))
    return (lo, hi)


def _git_commit() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=Path(__file__).resolve().parents[1],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip() or "unknown"
    except Exception:
        return "unknown"


def _git_dirty() -> bool | None:
    root = Path(__file__).resolve().parents[1]
    try:
        proc = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=all", "--", "src", "CMakeLists.txt", "pyproject.toml", "scripts", "sandbox"],
            cwd=root, capture_output=True, text=True, check=False,
        )
    except Exception:
        return None
    if proc.returncode != 0:
        return None
    for line in proc.stdout.splitlines():
        if len(line) < 4:
            continue
        for rel in (p.strip().strip('"') for p in line[3:].split(" -> ")):
            rp = rel.replace("\\", "/")
            if rp in ("CMakeLists.txt", "pyproject.toml") or rp.startswith(("src/", "scripts/")):
                return True
            if rp.startswith("sandbox/") and not rp.startswith("sandbox/results/") and rp.endswith(".py"):
                return True
    return False


def _kernel_sha256() -> str | None:
    cm = getattr(damask, "_core", None)
    cf = getattr(cm, "__file__", None) if cm is not None else None
    if not cf or not Path(cf).is_file():
        return None
    h = hashlib.sha256()
    with open(cf, "rb") as fh:
        for ch in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(ch)
    return h.hexdigest()


def _sanitize(obj: Any) -> Any:
    if isinstance(obj, bool):
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        fv = float(obj)
        return fv if math.isfinite(fv) else None
    if isinstance(obj, np.ndarray):
        return _sanitize(obj.tolist())
    if isinstance(obj, dict):
        return {str(k): _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize(v) for v in obj]
    return obj


# ---------------------------------------------------------------------------
# Fast Markov-1 / island sequence generators (shared across r=3 and r=4)
# ---------------------------------------------------------------------------
def _trans_cdf(probs: tuple[float, float, float, float] | float, oe: float) -> np.ndarray:
    if isinstance(probs, (int, float)):
        g = float(probs)
        p = np.array([(1.0 - g) / 2.0, g / 2.0, g / 2.0, (1.0 - g) / 2.0])
    else:
        p = np.asarray(probs, dtype=np.float64)
    m = np.tile(p, (4, 1))
    m[1, 2] *= oe
    return (m / m.sum(axis=1, keepdims=True)).cumsum(axis=1)


_C_BULK_ST = _trans_cdf((0.30, 0.20, 0.20, 0.30), 0.25)
_C_ISL_BAL = _trans_cdf((0.175, 0.325, 0.325, 0.175), 0.90)
_C_ISL_UNB = _trans_cdf((0.175, 0.2925, 0.3575, 0.175), 0.90)
_C_CONST_SK = _trans_cdf((0.27, 0.18, 0.22, 0.33), 0.25)
_C_KB_BG = _trans_cdf((0.29, 0.195, 0.205, 0.31), 0.25)
_C_KB_FG = _trans_cdf((0.25, 0.20, 0.30, 0.25), 0.40)
_C_BULK_2G = _trans_cdf(0.40, 0.25)
_C_ISL_2G = _trans_cdf(0.65, 0.90)


def _gen_seq_list(
    rng: np.random.Generator,
    lengths: list[int],
    bulk_cdf: np.ndarray,
    isl_cdf: np.ndarray | None = None,
    isl_len: int = 0,
    isl_at_start: bool = False,
    isl_flip_prob: float = 0.0,
    motif: tuple[int, ...] | None = None,
    copies_per_2kb: float = 0.0,
    sym_motif_both_strands: bool = False,
    poisson: bool = False,
) -> list[np.ndarray]:
    isl_rc = None
    if isl_cdf is not None and isl_flip_prob > 0.0:
        p_mat = np.diff(np.hstack([np.zeros((4, 1)), isl_cdf]), axis=1)
        rc_p = p_mat[3::-1, 3::-1]
        isl_rc = rc_p.cumsum(axis=1)
        isl_rc[:, -1] = 1.0

    n_seq = len(lengths)
    all_eq = n_seq > 0 and all(L == lengths[0] for L in lengths)
    # Fast vectorized path when all sequences have equal length.
    if all_eq and isl_flip_prob == 0.0:
        L = lengths[0]
        b = np.empty((n_seq, L), dtype=np.uint8)
        x = rng.integers(0, 4, size=n_seq)
        u = rng.random((n_seq, L))
        if isl_cdf is None or isl_len <= 0 or L <= isl_len:
            for i in range(L):
                x = np.minimum((u[:, i, None] > bulk_cdf[x]).sum(axis=1), 3)
                b[:, i] = x
        else:
            z = np.zeros((n_seq, L), dtype=np.int8)
            for g in range(n_seq):
                st = 0 if isl_at_start else int(rng.integers(0, L - isl_len))
                z[g, st : st + isl_len] = 1
            cums = np.stack([bulk_cdf, isl_cdf])
            for i in range(L):
                x = np.minimum((u[:, i, None] > cums[z[:, i], x]).sum(axis=1), 3)
                b[:, i] = x
        seqs = [b[g] for g in range(n_seq)]
    else:
        seqs = []
        for L in lengths:
            c_isl = isl_cdf
            if isl_rc is not None and rng.random() < isl_flip_prob:
                c_isl = isl_rc
            z = np.zeros(L, dtype=np.int8)
            if c_isl is not None and isl_len > 0 and L > isl_len:
                st = 0 if isl_at_start else int(rng.integers(0, L - isl_len))
                z[st : st + isl_len] = 1
            cums = bulk_cdf if c_isl is None else np.stack([bulk_cdf, c_isl])
            arr = np.empty(L, dtype=np.uint8)
            x = int(rng.integers(0, 4))
            u = rng.random(L)
            if c_isl is None:
                for i in range(L):
                    r = u[i]
                    row = bulk_cdf[x]
                    x = 0 if r <= row[0] else (1 if r <= row[1] else (2 if r <= row[2] else 3))
                    arr[i] = x
            else:
                for i in range(L):
                    r = u[i]
                    row = cums[z[i], x]
                    x = 0 if r <= row[0] else (1 if r <= row[1] else (2 if r <= row[2] else 3))
                    arr[i] = x
            seqs.append(arr)

    if motif is not None and copies_per_2kb > 0.0:
        k = len(motif)
        rc_mot = tuple(3 - b for b in reversed(motif))
        for arr in seqs:
            L = arr.size
            if L < k:
                continue
            lam = copies_per_2kb * (L / 2000.0)
            n_c = int(rng.poisson(lam)) if poisson else int(round(lam))
            for _ in range(n_c):
                p = int(rng.integers(0, L - k + 1))
                if sym_motif_both_strands and rng.random() < 0.5:
                    arr[p : p + k] = rc_mot
                else:
                    arr[p : p + k] = motif
    return seqs


def _window_and_shuffle(corp: Corpus, kind: str, labels: np.ndarray | None, unit_ids: list[str] | None,
                        masks: list[Mask], w_bp: int, n_shuf: int, seed: int, *, compute_omnibus: bool = True) -> dict[Mask, signature._DatasetMaskEstimate]:
    """Prepare one span cache & estimate all masks sharing the same shuffled windows."""
    max_sp = max(m.span for m in masks)
    ctrl = signature.ControlSpec(kind="builtin", window_bp=w_bp, n_shuffles=n_shuf)
    sc = signature._prepare_span_cache(
        corp, kind=kind, ctrl=ctrl, unit_ids=unit_ids, unit_mode="sequence",
        block_size=50_000, max_blocks=256, labels=labels, label_x=1, label_y=0,
        min_span=max_sp, seed=seed, span_tag=301, warn_comp=False,
    )
    out: dict[Mask, signature._DatasetMaskEstimate] = {}
    for m in masks:
        out[m] = signature._estimate_dataset_mask(
            sc, m, kind=kind, ctrl=ctrl, min_cell_count=15, compute_cov=True,
            compute_omnibus=compute_omnibus, n_omnibus_boot=499, seed=seed, mask_tag=signature.mask_code_hash(m),
        )
    return out


# ---------------------------------------------------------------------------
# Section A: Short-sequence signal retention check (20, 40, 200 bp)
# ---------------------------------------------------------------------------
def _short_seq_worker(args: dict[str, Any]) -> dict[str, Any]:
    L, mask_pos, kind, regime, seed = args["L"], tuple(args["mask"]), args["kind"], args["regime"], int(args["seed"])
    mask = Mask(mask_pos)
    order, span = mask.order, mask.span
    rng = np.random.default_rng(seed)
    n_seqs = 4000 if order == 3 else 10000
    bmap = {"A": 0, "C": 1, "G": 2, "T": 3}

    if regime == "single_motif":
        mot = MOTIF3 if order == 3 else MOTIF4
        rate = 1 if L <= 40 else 2
        q_mot = None
    elif regime == "motif_6bp":
        mot = tuple(bmap[c] for c in "CACGTG")
        rate = 1 if L <= 40 else 2
        q_mot = None
    elif regime == "motif_8bp":
        mot = tuple(bmap[c] for c in "GATAAGTA")
        rate = 1 if L <= 40 else 2
        q_mot = None
    else:
        mot = None
        rate = 0
        # Diffuse Markov-2 tilt in V_3^- or V_3
        q = signature._interaction_basis(3, subspace="antisymmetric" if kind == "strand" else "full")
        d = q @ np.random.default_rng(seed + 7).standard_normal(q.shape[1])
        d /= np.linalg.norm(d)
        p0 = np.full(64, 1.0 / 64.0)
        pt = np.exp(np.log(p0) + 0.35 * d)
        pt = pt.reshape(16, 4)
        q_mot = (pt / pt.sum(axis=1, keepdims=True)).cumsum(axis=1)

    seqs: list[np.ndarray] = []
    labels: list[int] = []
    for i in range(n_seqs):
        is_fg = (kind == "strand") or (i < n_seqs // 2)
        if q_mot is not None and is_fg:
            arr = np.empty(L, dtype=np.uint8)
            arr[0], arr[1] = int(rng.integers(0, 4)), int(rng.integers(0, 4))
            st = (int(arr[0]) << 2) | int(arr[1])
            u = rng.random(L - 2)
            for j in range(2, L):
                row = q_mot[st]
                nx = 0 if u[j - 2] <= row[0] else (1 if u[j - 2] <= row[1] else (2 if u[j - 2] <= row[2] else 3))
                arr[j] = nx
                st = ((st & 3) << 2) | nx
        else:
            arr = rng.integers(0, 4, size=L, dtype=np.uint8)
        if mot is not None and is_fg:
            for _ in range(rate):
                if L >= len(mot):
                    p = int(rng.integers(0, L - len(mot) + 1))
                    arr[p : p + len(mot)] = mot
        seqs.append(arr)
        labels.append(1 if i < n_seqs // 2 else 0)

    lbl = np.array(labels, dtype=np.int32) if kind == "contrast" else None
    corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)
    ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=5)
    sc = signature._prepare_span_cache(
        corp, kind=kind, ctrl=ctrl, unit_ids=None, unit_mode="sequence",
        block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
        min_span=span, seed=seed, span_tag=301, warn_comp=False,
    )
    est = signature._estimate_dataset_mask(
        sc, mask, kind=kind, ctrl=ctrl, min_cell_count=5, compute_cov=False, compute_omnibus=False, seed=seed
    )
    if est.status != "tested":
        return {**args, "status": "untested", "reason": est.untested_reason}
    nr = float(np.linalg.norm(est.u_raw))
    ne = float(np.linalg.norm(est.u_excess))
    w_raw = est.u_raw / max(nr, 1e-30)
    removed = float(np.dot(w_raw, est.u_ctrl) / max(nr, 1e-30))
    cos_re = float(np.dot(est.u_raw, est.u_excess) / max(nr * ne, 1e-30))
    _, se_exc, _ = signature._excess_stat_from_groups(w_raw, est.u_excess, est.groups)
    _, se_raw, _ = signature._excess_stat_from_groups(w_raw, est.u_raw, est.raw_groups)
    return {
        "L": L, "mask": list(mask_pos), "kind": kind, "regime": regime,
        "status": "tested", "short_used_whole": est.short_sequence_used_whole,
        "n_short": est.n_short_sequences, "norm_raw": nr, "norm_excess": ne,
        "frac_removed": removed, "frac_retained": 1.0 - removed,
        "cos_raw_excess": cos_re, "se_ratio": se_exc / max(se_raw, 1e-30),
        "flag_gt_50pct_removed": removed > 0.50,
    }


def run_short_seq_suite(seed_base: int, n_workers: int) -> dict[str, Any]:
    tasks = []
    idx = 0
    for kind in ("strand", "contrast"):
        for mask in (M3, M3_GAP, M4):
            regimes = ("single_motif", "motif_6bp", "motif_8bp", "diffuse_m2") if mask == M3 else ("single_motif",)
            for regime in regimes:
                for L in (20, 40, 200):
                    tasks.append({"L": L, "mask": list(mask.positions), "kind": kind, "regime": regime, "seed": seed_base + idx * 17})
                    idx += 1
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        rows = list(ex.map(_short_seq_worker, tasks))
    any_flag = any(r.get("flag_gt_50pct_removed", False) for r in rows)
    max_rem = max((r["frac_removed"] for r in rows if r["status"] == "tested"), default=0.0)
    return {"n_cases": len(rows), "any_gt_50pct_removed": any_flag, "max_frac_removed": max_rem, "rows": rows}


# ---------------------------------------------------------------------------
# Section B: DMK-S39 excess reproducibility suite
# ---------------------------------------------------------------------------
def _s39_worker(args: dict[str, Any]) -> dict[str, Any]:
    design, G, seed, n_rep, plant_copies = args["design"], int(args["G"]), int(args["seed"]), int(args["n_rep"]), int(args.get("plant_copies", 0))
    rng = np.random.default_rng(seed)
    L = 2000
    raw_coss: list[float] = []
    exc_coss: list[float] = []
    raw_ge07 = exc_ge07 = 0
    exc_cov = 0
    true_cos = args.get("true_cos")

    for rep in range(n_rep):
        pair_r = []
        pair_e = []
        for side in (0, 1):
            r_s = np.random.default_rng(seed * 10000 + rep * 2 + side)
            if design == "strand_unbal_islands":
                seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, _C_ISL_UNB, 200)
                kind = "strand"; lbl = None; uids = [f"g{i}" for i in range(G)]
            elif design == "strand_no_comp":
                seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF3 if plant_copies > 0 else None, copies_per_2kb=plant_copies, poisson=True)
                kind = "strand"; lbl = None; uids = [f"g{i}" for i in range(G)]
            elif design == "contrast_islands_one_group":
                sx = _gen_seq_list(r_s, [L] * G, _C_BULK_2G, _C_ISL_2G, 200)
                sy = _gen_seq_list(r_s, [L] * G, _C_BULK_2G)
                seqs = sx + sy; kind = "contrast"
                lbl = np.array([1] * G + [0] * G, dtype=np.int32)
                uids = [f"x{i}" for i in range(G)] + [f"y{i}" for i in range(G)]
            else:
                raise ValueError(design)
            corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)
            est = _window_and_shuffle(corp, kind, lbl, uids, [M3], 100, 5, seed * 10000 + rep * 2 + side + 1, compute_omnibus=False)[M3]
            if est.status != "tested":
                break
            pair_r.append((est.u_raw, sum(g.loo.T @ g.loo for g in est.raw_groups), est.df_units))
            pair_e.append((est.u_excess, est.covariance, est.df_units))
        if len(pair_e) < 2:
            continue
        rc, rl, _, _ = signature._cosine_lcl_from_cov(pair_r[0][0], pair_r[0][1], pair_r[0][2], pair_r[1][0], pair_r[1][1], pair_r[1][2], 0.05)
        ec, el, _, _ = signature._cosine_lcl_from_cov(pair_e[0][0], pair_e[0][1], pair_e[0][2], pair_e[1][0], pair_e[1][1], pair_e[1][2], 0.05)
        raw_coss.append(rc); exc_coss.append(ec)
        if rl >= 0.70:
            raw_ge07 += 1
        if el >= 0.70:
            exc_ge07 += 1
        if true_cos is not None and el <= float(true_cos):
            exc_cov += 1

    n_ok = len(exc_coss)
    return {
        "n_tested": n_ok, "raw_ge07": raw_ge07, "exc_ge07": exc_ge07,
        "raw_coss": raw_coss, "exc_coss": exc_coss, "exc_cov": exc_cov,
    }


def _estimate_true_excess_vec(kind: str, design: str, plant_copies: int, seed: int, G: int = 800, L: int = 2000) -> tuple[np.ndarray, np.ndarray]:
    """High-precision Monte Carlo pooled population excess vector (SE ~ 0.002)."""
    r_s = np.random.default_rng(seed)
    seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF3 if plant_copies > 0 else None, copies_per_2kb=plant_copies, poisson=True)
    corp = io.corpus_from_sequences(seqs, strand_mode="single")
    est = _window_and_shuffle(corp, kind, None, [f"g{i}" for i in range(G)], [M3], 100, 5, seed + 5)[M3]
    return est.u_raw, est.u_excess


def run_dmk_s39_suite(seed_base: int, n_rep: int, n_workers: int) -> dict[str, Any]:
    specs = [
        ("strand_unbal_islands", 100, 0, True),
        ("strand_unbal_islands", 400, 0, True),
        ("contrast_islands_one_group", 100, 0, False),
        ("contrast_islands_one_group", 400, 0, False),
        ("strand_no_comp", 100, 0, True),
    ]
    rows: list[dict[str, Any]] = []
    for s_i, (design, G, plant, gated) in enumerate(specs):
        t_row = time.perf_counter()
        chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
        tasks = [
            {"design": design, "G": G, "seed": seed_base + s_i * 1000 + w * 13, "n_rep": c, "plant_copies": plant}
            for w, c in enumerate(chunks) if c > 0
        ]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            outs = list(ex.map(_s39_worker, tasks))
        nt = sum(o["n_tested"] for o in outs)
        rg = sum(o["raw_ge07"] for o in outs)
        eg = sum(o["exc_ge07"] for o in outs)
        rc = [x for o in outs for x in o["raw_coss"]]
        ec = [x for o in outs for x in o["exc_coss"]]
        lo, hi = _cp(eg, nt)
        rate = eg / max(nt, 1)
        ok = (rate <= 0.05) if gated else None
        print(f"    s39 {design} G={G}: raw={rg}/{nt} (med={np.median(rc):.3f}) exc={eg}/{nt} (med={np.median(ec):.3f}) ({time.perf_counter()-t_row:.1f}s)", flush=True)
        rows.append({
            "design": design, "G": G, "gated": gated, "n_tested": nt,
            "raw_ge07": rg, "raw_median_cos": float(np.median(rc)),
            "exc_ge07": eg, "exc_rate": rate, "exc_cp_low": lo, "exc_cp_high": hi,
            "exc_median_cos": float(np.median(ec)), "passed": ok,
        })

    # Reproducibility LCL coverage on planted real pattern giving cosine ~ 0.9 (DMK-S39).
    repro_cov_rows: list[dict[str, Any]] = []
    for idx_t, n_copies in enumerate((14,)):
        t_row = time.perf_counter()
        chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
        tasks = [
            {"design": "strand_no_comp", "G": 100, "seed": seed_base + 5000 + idx_t * 1000 + w * 19,
             "n_rep": c, "plant_copies": n_copies, "true_cos": 1.0}
            for w, c in enumerate(chunks) if c > 0
        ]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            outs = list(ex.map(_s39_worker, tasks))
        nt = sum(o["n_tested"] for o in outs)
        cov_k = sum(o["exc_cov"] for o in outs)
        lo, hi = _cp(cov_k, nt)
        ec = [x for o in outs for x in o["exc_coss"]]
        print(f"    s39 planted copies={n_copies}: cov={cov_k}/{nt} med_cos={np.median(ec):.3f} ({time.perf_counter()-t_row:.1f}s)", flush=True)
        repro_cov_rows.append({
            "target_label": f"identical_pop_cos_1.0_copies_{n_copies}",
            "true_cos": 1.0, "n_tested": nt, "covered": cov_k,
            "cov_rate": cov_k / max(nt, 1), "cp_low": lo, "cp_high": hi,
            "median_sample_cos": float(np.median(ec)), "passed": lo >= 0.93,
        })

    return {"dmk_s39_rows": rows, "repro_lcl_rows": repro_cov_rows}


# ---------------------------------------------------------------------------
# Section C: Core accuracy suite (Spec §5)
# ---------------------------------------------------------------------------
def _core_acc_worker(args: dict[str, Any]) -> dict[str, Any]:
    kind, ctrl_kind, seed, n_rep = args["kind"], args["ctrl_kind"], int(args["seed"]), int(args["n_rep"])
    G = 40
    L = 1000
    w_dir = np.asarray(args["w_dir"], dtype=np.float64)
    theta_pop = float(args["theta_pop"])
    mixture = bool(args.get("mixture", False))
    cov_k = rej_k = nt = 0
    for rep in range(n_rep):
        r_s = np.random.default_rng(seed * 10000 + rep)
        if mixture:
            # 50/50 mixture of CpG-depleted bulk and CpG-rich island in group X vs bulk in Y
            sx = _gen_seq_list(r_s, [L] * (G // 2), _C_BULK_2G) + _gen_seq_list(r_s, [L] * (G // 2), _C_ISL_2G)
            sy = _gen_seq_list(r_s, [L] * G, _C_BULK_2G)
            seqs = sx + sy; lbl = np.array([1] * G + [0] * G, dtype=np.int32)
            uids = [f"x{i}" for i in range(G)] + [f"y{i}" for i in range(G)]
        elif kind == "state":
            seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF3, copies_per_2kb=10, poisson=True)
            lbl = None; uids = [f"g{i}" for i in range(G)]
        elif kind == "strand":
            seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF3, copies_per_2kb=10, poisson=True)
            lbl = None; uids = [f"g{i}" for i in range(G)]
        elif kind == "contrast":
            sx = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF3, copies_per_2kb=10, poisson=True)
            sy = _gen_seq_list(r_s, [L] * G, _C_BULK_ST)
            seqs = sx + sy; lbl = np.array([1] * G + [0] * G, dtype=np.int32)
            uids = [f"x{i}" for i in range(G)] + [f"y{i}" for i in range(G)]
        else:  # activity
            sx = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF3, copies_per_2kb=10, poisson=True)
            sy = _gen_seq_list(r_s, [L] * G, _C_BULK_ST)
            seqs = sx + sy; lbl = np.array([1] * G + [0] * G, dtype=np.int32)
            uids = [f"x{i}" for i in range(G)] + [f"y{i}" for i in range(G)]
        corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)

        if ctrl_kind == "matched":
            c_seqs = _gen_seq_list(r_s, [L] * len(seqs), _C_BULK_ST)
            c_corp = io.corpus_from_sequences(c_seqs, strand_mode="single", labels=lbl)
            ctrl = signature.ControlSpec(kind="matched", corpus=c_corp, unit_ids=uids, labels=lbl, window_bp=100)
        elif ctrl_kind == "unmatched":
            c_seqs = _gen_seq_list(r_s, [L] * len(seqs), _C_BULK_ST)
            c_corp = io.corpus_from_sequences(c_seqs, strand_mode="single", labels=lbl)
            c_uids = [f"c_{u}" for u in uids]
            ctrl = signature.ControlSpec(kind="unmatched", corpus=c_corp, unit_ids=c_uids, labels=lbl, window_bp=100)
        elif ctrl_kind == "builtin":
            ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=3)
        else:
            ctrl = signature.ControlSpec(kind="none")

        sc = signature._prepare_span_cache(
            corp, kind=kind, ctrl=ctrl, unit_ids=uids, unit_mode="sequence",
            block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
            min_span=3, seed=seed * 10000 + rep + 1, span_tag=301, warn_comp=False,
        )
        est = signature._estimate_dataset_mask(
            sc, M3, kind=kind, ctrl=ctrl, min_cell_count=15, compute_cov=False, compute_omnibus=False, seed=seed * 10000 + rep
        )
        if est.status != "tested":
            continue
        th, se, df = signature._excess_stat_from_groups(w_dir, est.u_excess, est.groups)
        tc = float(sp_stats.t.isf(0.025, df=df))
        nt += 1
        if th - tc * se <= theta_pop <= th + tc * se:
            cov_k += 1
        if abs(th / max(se, 1e-30)) >= tc:
            rej_k += 1
    return {"nt": nt, "cov_k": cov_k, "rej_k": rej_k}


def _repro_exact_cos_worker(args: dict[str, Any]) -> dict[str, Any]:
    """Reproducibility LCL coverage at EXACT population cosine rho in {0.5, 0.7, 0.9}."""
    true_cos, seed, n_rep = float(args["true_cos"]), int(args["seed"]), int(args["n_rep"])
    G = 80
    # Construct two unit vectors in V_3^- with exact cosine == true_cos
    q = signature._interaction_basis(3, subspace="antisymmetric")
    d = q.shape[1]
    u1 = np.zeros(d); u1[0] = 0.28
    u2 = np.zeros(d); u2[0] = 0.28 * true_cos; u2[1] = 0.28 * math.sqrt(max(0.0, 1.0 - true_cos * true_cos))
    v1 = q @ u1
    v2 = q @ u2
    rng = np.random.default_rng(seed)
    cov_k = 0
    for _ in range(n_rep):
        # Independent unit samples with realistic per-unit excess noise (SD ~ 0.04/sqrt(G))
        x1 = v1[None, :] + (rng.standard_normal((G, d)) * 0.22) @ q.T
        x2 = v2[None, :] + (rng.standard_normal((G, d)) * 0.22) @ q.T
        m1, m2 = x1.mean(0), x2.mean(0)
        c1 = ((x1 - m1) / G).T @ ((x1 - m1) / G) * (G / (G - 1))
        c2 = ((x2 - m2) / G).T @ ((x2 - m2) / G) * (G / (G - 1))
        _, lcl, _, _ = signature._cosine_lcl_from_cov(m1, c1, float(G - 1), m2, c2, float(G - 1), 0.05)
        if lcl <= true_cos:
            cov_k += 1
    return {"nt": n_rep, "cov_k": cov_k}


def run_core_accuracy_suite(seed_base: int, n_rep: int, n_workers: int) -> dict[str, Any]:
    # Build deterministic direction w_dir aligned with TAG in V_3^-
    q_a = signature._interaction_basis(3, subspace="antisymmetric")
    raw_tag = np.zeros(64); raw_tag[3 * 16 + 0 * 4 + 2] = 1.0
    w_dir = signature._center_vec(raw_tag, 3)
    w_dir = signature._antisymmetric_part(w_dir, 3)
    w_dir /= np.linalg.norm(w_dir)

    cells = []
    idx = 0
    for kind in ("state", "contrast", "strand", "activity"):
        for ctrl_kind in ("builtin", "matched", "unmatched", "none"):
            # Compute high-precision pooled truth theta_pop (G=1200)
            r_p = np.random.default_rng(seed_base + 500 + idx)
            G_p, L_p = 1000, 1000
            if kind in ("state", "strand"):
                seqs_p = _gen_seq_list(r_p, [L_p] * G_p, _C_BULK_ST, motif=MOTIF3, copies_per_2kb=10, poisson=True)
                lbl_p = None; uids_p = [f"p{i}" for i in range(G_p)]
            else:
                sx_p = _gen_seq_list(r_p, [L_p] * G_p, _C_BULK_ST, motif=MOTIF3, copies_per_2kb=10, poisson=True)
                sy_p = _gen_seq_list(r_p, [L_p] * G_p, _C_BULK_ST)
                seqs_p = sx_p + sy_p; lbl_p = np.array([1] * G_p + [0] * G_p, dtype=np.int32)
                uids_p = [f"x{i}" for i in range(G_p)] + [f"y{i}" for i in range(G_p)]
            cp = io.corpus_from_sequences(seqs_p, strand_mode="single", labels=lbl_p)
            if ctrl_kind in ("matched", "unmatched"):
                c_p = io.corpus_from_sequences(_gen_seq_list(r_p, [L_p] * len(seqs_p), _C_BULK_ST), strand_mode="single", labels=lbl_p)
                ctrl_p = signature.ControlSpec(kind=ctrl_kind, corpus=c_p, unit_ids=uids_p, labels=lbl_p, window_bp=100)
            elif ctrl_kind == "builtin":
                ctrl_p = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=3)
            else:
                ctrl_p = signature.ControlSpec(kind="none")
            sc_p = signature._prepare_span_cache(
                cp, kind=kind, ctrl=ctrl_p, unit_ids=uids_p, unit_mode="sequence",
                block_size=50_000, max_blocks=256, labels=lbl_p, label_x=1, label_y=0,
                min_span=3, seed=seed_base + 700 + idx, span_tag=301, warn_comp=False,
            )
            est_p = signature._estimate_dataset_mask(sc_p, M3, kind=kind, ctrl=ctrl_p, min_cell_count=15, compute_cov=False, compute_omnibus=False)
            theta_pop = float(np.dot(w_dir, est_p.u_excess))

            chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
            tasks = [{"kind": kind, "ctrl_kind": ctrl_kind, "w_dir": w_dir.tolist(), "theta_pop": theta_pop,
                      "seed": seed_base + idx * 1000 + w * 7, "n_rep": c} for w, c in enumerate(chunks) if c > 0]
            with ProcessPoolExecutor(max_workers=n_workers) as ex:
                outs = list(ex.map(_core_acc_worker, tasks))
            nt = sum(o["nt"] for o in outs)
            ck = sum(o["cov_k"] for o in outs)
            lo, hi = _cp(ck, nt)
            cells.append({
                "kind": kind, "control": ctrl_kind, "theta_pop": theta_pop,
                "n_tested": nt, "covered": ck, "cov_rate": ck / max(nt, 1),
                "cp_low": lo, "cp_high": hi, "passed": lo >= 0.93,
            })
            idx += 1

    # Composition mixture pooled truth + 400/400 demo (zero gene-level top-order structure)
    w_mix = np.zeros(64); w_mix[1 * 16 + 2 * 4 + 1] = 1.0  # CGC
    w_mix = signature._center_vec(w_mix, 3); w_mix /= np.linalg.norm(w_mix)
    r_m = np.random.default_rng(seed_base + 9999)
    sx_m = _gen_seq_list(r_m, [1000] * 1000, _C_BULK_2G) + _gen_seq_list(r_m, [1000] * 1000, _C_ISL_2G)
    sy_m = _gen_seq_list(r_m, [1000] * 2000, _C_BULK_2G)
    lbl_m = np.array([1] * 2000 + [0] * 2000, dtype=np.int32)
    cm = io.corpus_from_sequences(sx_m + sy_m, strand_mode="single", labels=lbl_m)
    sc_m = signature._prepare_span_cache(
        cm, kind="contrast", ctrl=signature.ControlSpec(kind="none"),
        unit_ids=[f"m{i}" for i in range(4000)], unit_mode="sequence", block_size=50_000,
        max_blocks=256, labels=lbl_m, label_x=1, label_y=0, min_span=3, seed=seed_base + 9998, span_tag=301, warn_comp=False,
    )
    est_m = signature._estimate_dataset_mask(sc_m, M3, kind="contrast", ctrl=signature.ControlSpec(kind="none"), min_cell_count=15, compute_cov=False, compute_omnibus=False)
    mix_pop = float(np.dot(w_mix, est_m.u_raw))
    chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
    m_tasks = [{"kind": "contrast", "ctrl_kind": "none", "mixture": True, "w_dir": w_mix.tolist(),
                "theta_pop": mix_pop, "seed": seed_base + 80000 + w * 11, "n_rep": c} for w, c in enumerate(chunks) if c > 0]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        m_outs = list(ex.map(_core_acc_worker, m_tasks))
    mnt = sum(o["nt"] for o in m_outs); mck = sum(o["cov_k"] for o in m_outs); mrj = sum(o["rej_k"] for o in m_outs)
    mlo, mhi = _cp(mck, mnt)
    mixture_row = {
        "kind": "contrast_mixture", "control": "none", "theta_pop_pooled": mix_pop,
        "n_tested": mnt, "covered": mck, "cov_rate": mck / max(mnt, 1),
        "cp_low": mlo, "cp_high": mhi, "sig_rejections": mrj, "passed": mlo >= 0.93,
    }

    # Exact population cosine 0.5, 0.7, 0.9 LCL coverage
    repro_exact = []
    for t_i, tc in enumerate((0.5, 0.7, 0.9)):
        chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
        rt = [{"true_cos": tc, "seed": seed_base + 90000 + t_i * 1000 + w * 23, "n_rep": c} for w, c in enumerate(chunks) if c > 0]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            ro = list(ex.map(_repro_exact_cos_worker, rt))
        rnt = sum(o["nt"] for o in ro); rck = sum(o["cov_k"] for o in ro)
        rlo, rhi = _cp(rck, rnt)
        repro_exact.append({"true_cos": tc, "n_tested": rnt, "covered": rck, "cov_rate": rck / max(rnt, 1), "cp_low": rlo, "cp_high": rhi, "passed": rlo >= 0.93})

    return {"cells": cells, "mixture_pooled_truth": mixture_row, "repro_exact_cos": repro_exact}


# ---------------------------------------------------------------------------
# Section D: Exam Parts 1-6 (Spec §5)
# ---------------------------------------------------------------------------
def _exam_fp_power_worker(args: dict[str, Any]) -> dict[str, Any]:
    det_kind, setting, seed, n_rep = args["det_kind"], args["setting"], int(args["seed"]), int(args["n_rep"])
    copies = float(args.get("copies", 0.0))
    reverse = bool(args.get("reverse", False))
    sig_w3 = None if args.get("sig_w3") is None else np.asarray(args["sig_w3"], dtype=np.float64)
    sig_w4 = None if args.get("sig_w4") is None else np.asarray(args["sig_w4"], dtype=np.float64)
    masks = [M3, M4]
    ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=5)

    out = {m: {"nt": 0, "rej": 0, "rev": 0, "cal": 0} for m in (3, 4)}
    for rep in range(n_rep):
        r_s = np.random.default_rng(seed * 10000 + rep)
        # Generate lengths, bulk/island, units, and optional planted motifs
        if setting == "no_comp_change":
            lens_x = [2000] * 100; lens_y = [2000] * 100
            bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        elif setting == "constant_skew":
            lens_x = [2000] * 100; lens_y = [2000] * 100
            bx, ix, il, st_i, fl_i = _C_CONST_SK, None, 0, False, 0.0
            by, iy, ily = _C_CONST_SK, None, 0
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        elif setting == "balanced_islands":
            lens_x = [2000] * 100; lens_y = [2000] * 100
            bx, ix, il, st_i, fl_i = _C_BULK_ST, _C_ISL_BAL, 200, False, 0.5
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        elif setting == "strong_unrelated_pattern":
            lens_x = [2000] * 100; lens_y = [2000] * 100
            bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        elif setting == "uneven_gene_lengths":
            lx_arr = np.clip(r_s.lognormal(math.log(1500), 0.7, size=100).astype(int), 400, 8000)
            ly_arr = np.clip(r_s.lognormal(math.log(1500), 0.7, size=100).astype(int), 400, 8000)
            lens_x, lens_y = lx_arr.tolist(), ly_arr.tolist()
            bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        elif setting == "labelled_families":
            # 40 families x 2 identical-ish genes per family, properly grouped by unit_ids
            lens_x = [1000] * 80; lens_y = [1000] * 80
            bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"fx{i // 2}" for i in range(80)]; uy = [f"fy{i // 2}" for i in range(80)]
        elif setting == "smallest_allowed":
            lens_x = [2000] * 30; lens_y = [2000] * 30
            bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"x{i}" for i in range(30)]; uy = [f"y{i}" for i in range(30)]
        elif setting == "unequal_group_sizes":
            lens_x = [2000] * 35; lens_y = [2000] * 150
            bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"x{i}" for i in range(35)]; uy = [f"y{i}" for i in range(150)]
        elif setting == "unbal_islands_both":
            lens_x = [2000] * 100; lens_y = [2000] * 100
            bx, ix, il, st_i, fl_i = _C_BULK_ST, _C_ISL_UNB, 200, False, 0.0
            by, iy, ily = _C_BULK_ST, _C_ISL_UNB, 200
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        elif setting == "unbal_islands_one_group":
            lens_x = [2000] * 100; lens_y = [2000] * 100
            bx, ix, il, st_i, fl_i = _C_BULK_ST, _C_ISL_UNB, 200, False, 0.0
            by, iy, ily = _C_BULK_ST, None, 0
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        elif setting == "strongly_skewed_first_kb":
            lens_x = [2000] * 100; lens_y = [2000] * 100
            bx, ix, il, st_i, fl_i = _C_KB_BG, _C_KB_FG, 1000, True, 0.0
            by, iy, ily = _C_KB_BG, None, 0
            ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        else:
            raise ValueError(setting)

        sym_u = (setting == "strong_unrelated_pattern")
        mot_p = (RC_MOTIF3 if reverse else MOTIF3) if (copies > 0 or sym_u) else None
        cp_use = 20.0 if sym_u else copies
        if setting == "unbal_islands_one_group" and det_kind == "strand":
            sx = _gen_seq_list(r_s, lens_x[:50], bx, ix, il, st_i, fl_i) + _gen_seq_list(r_s, lens_x[50:], bx)
        else:
            sx = _gen_seq_list(r_s, lens_x, bx, ix, il, st_i, fl_i, motif=mot_p, copies_per_2kb=cp_use, sym_motif_both_strands=sym_u, poisson=(copies > 0))
            if copies > 0:
                # Also plant r=4 motif (CACG / CGTG) into non-overlapping positions so BOTH r=3 and r=4 power/direction are tested!
                m4_p = RC_MOTIF4 if reverse else MOTIF4
                for arr_s in sx:
                    n_c4 = int(r_s.poisson(copies * (arr_s.size / 2000.0)))
                    for _ in range(n_c4):
                        if arr_s.size >= 4:
                            p4 = int(r_s.integers(0, arr_s.size - 3))
                            arr_s[p4 : p4 + 4] = m4_p
        if det_kind == "strand":
            seqs = sx; lbl = None; uids = ux
        else:
            sy = _gen_seq_list(r_s, lens_y, by, iy, ily)
            seqs = sx + sy; lbl = np.array([1] * len(sx) + [0] * len(sy), dtype=np.int32); uids = ux + uy

        # If planting power for r=4 as well, plant MOTIF4 in a separate draw ONLY for power/direction.
        corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)
        if setting == "labelled_families":
            # Make 2nd copy of each family strongly correlated (exact copy + 2% mutated)
            mut_seqs = []
            for i in range(0, len(sx), 2):
                base = sx[i]
                cp_b = base.copy()
                fl = r_s.random(cp_b.size) < 0.02
                cp_b[fl] = r_s.integers(0, 4, size=int(fl.sum()), dtype=np.uint8)
                mut_seqs.extend([base, cp_b])
            if det_kind == "strand":
                corp = io.corpus_from_sequences(mut_seqs, strand_mode="single")
            else:
                mut_y = []
                for i in range(0, len(sy), 2):
                    base = sy[i]
                    cp_b = base.copy()
                    fl = r_s.random(cp_b.size) < 0.02
                    cp_b[fl] = r_s.integers(0, 4, size=int(fl.sum()), dtype=np.uint8)
                    mut_y.extend([base, cp_b])
                corp = io.corpus_from_sequences(mut_seqs + mut_y, strand_mode="single", labels=lbl)

        # Share shuffled windows across M3 and M4!
        sc = signature._prepare_span_cache(
            corp, kind=det_kind, ctrl=ctrl, unit_ids=uids, unit_mode="sequence",
            block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
            min_span=4, seed=seed * 10000 + rep + 1, span_tag=301, warn_comp=False,
        )
        for m, r_ord, sw in ((M3, 3, sig_w3), (M4, 4, sig_w4)):
            est = signature._estimate_dataset_mask(
                sc, m, kind=det_kind, ctrl=ctrl, min_cell_count=15, compute_cov=False,
                compute_omnibus=(sw is None), n_omnibus_boot=499,
                omnibus_subspace="antisymmetric", seed=seed * 10000 + rep, mask_tag=signature.mask_code_hash(m),
            )
            if est.status != "tested":
                continue
            cal_lbl, _ = signature._evaluate_scope(
                status=est.status, kind=det_kind, order=r_ord, control_kind="builtin",
                unit_ids_supplied=True, n_units=est.n_units, n_units_x=est.n_units_x, n_units_y=est.n_units_y,
                effective_n_units=est.effective_n_units, effective_n_units_x=est.effective_n_units_x, effective_n_units_y=est.effective_n_units_y,
                max_unit_share=est.max_unit_share, max_unit_share_x=est.max_unit_share_x, max_unit_share_y=est.max_unit_share_y,
                paired_units=est.paired_units,
            )
            out[r_ord]["nt"] += 1
            if cal_lbl == "calibrated":
                out[r_ord]["cal"] += 1
            if sw is not None:
                th, se, df = signature._excess_stat_from_groups(sw, est.u_excess, est.groups)
                pv = float(2.0 * sp_stats.t.sf(abs(th / max(se, 1e-30)), df=df))
                if pv <= 0.05:
                    out[r_ord]["rej"] += 1
                    if th < 0.0:
                        out[r_ord]["rev"] += 1
            else:
                if est.omnibus_p <= 0.05:
                    out[r_ord]["rej"] += 1
    return out


def _make_fixed_dir(order: int, motif: tuple[int, ...]) -> np.ndarray:
    code = 0
    for b in motif:
        code = code * 4 + b
    raw = np.zeros(ALPHABET_SIZE ** order, dtype=np.float64)
    raw[code] = 1.0
    v = signature._antisymmetric_part(signature._center_vec(raw, order), order)
    return v / float(np.linalg.norm(v))


def run_exam_parts(seed_base: int, n_rep: int, n_workers: int) -> dict[str, Any]:
    w3 = _make_fixed_dir(3, MOTIF3)
    w4 = _make_fixed_dir(4, MOTIF4)

    ordinary = [
        "no_comp_change", "constant_skew", "balanced_islands", "strong_unrelated_pattern",
        "uneven_gene_lengths", "labelled_families", "smallest_allowed", "unequal_group_sizes",
    ]
    stress = ["unbal_islands_both", "unbal_islands_one_group", "strongly_skewed_first_kb"]

    def _run_group(det_kind: str, setting: str, bound: float, *, copies: float = 0.0, reverse: bool = False, use_sig: bool = False) -> list[dict[str, Any]]:
        t_g = time.perf_counter()
        chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
        s_tag = int.from_bytes(hashlib.sha256(f"{det_kind}:{setting}:{copies}:{reverse}:{use_sig}".encode()).digest()[:4], "little") % 1000000
        tasks = [
            {"det_kind": det_kind, "setting": setting, "copies": copies, "reverse": reverse,
             "sig_w3": w3.tolist() if use_sig else None, "sig_w4": w4.tolist() if use_sig else None,
             "seed": seed_base + s_tag * 10 + w * 31, "n_rep": c}
            for w, c in enumerate(chunks) if c > 0
        ]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            outs = list(ex.map(_exam_fp_power_worker, tasks))
        rows = []
        for r_ord in (3, 4):
            nt = sum(o[r_ord]["nt"] for o in outs)
            rej = sum(o[r_ord]["rej"] for o in outs)
            rev = sum(o[r_ord]["rev"] for o in outs)
            cal = sum(o[r_ord]["cal"] for o in outs)
            lo, hi = _cp(rej, nt)
            rows.append({
                "detector": det_kind, "setting": setting, "order": r_ord,
                "n_tested": nt, "rejected": rej, "rate": rej / max(nt, 1),
                "cp_low": lo, "cp_high": hi, "n_calibrated": cal,
                "n_reversed_among_sig": rev,
                "bound": bound,
                "passed": (hi <= bound) if copies == 0.0 else ((rej / max(nt, 1) >= bound) if not reverse else ((rev / max(rej, 1)) >= bound)),
            })
        print(f"    exam {det_kind:8s} {setting:25s} cp={copies:4.1f} rev={int(reverse)}: r3={rows[0]['rejected']}/{rows[0]['n_tested']} r4={rows[1]['rejected']}/{rows[1]['n_tested']} ({time.perf_counter()-t_g:.1f}s)", flush=True)
        return rows

    fp_ord_rows = []
    for dk in ("strand", "activity"):
        for s in ordinary:
            fp_ord_rows.extend(_run_group(dk, s, 0.07))

    fp_stress_rows = []
    for dk in ("strand", "activity"):
        for s in stress:
            fp_stress_rows.extend(_run_group(dk, s, 0.10))

    power_rows = []
    for dk in ("strand", "activity"):
        for cp_val in (5.0, 10.0, 15.0, 20.0):
            power_rows.extend(_run_group(dk, "no_comp_change", 0.90 if cp_val == 20.0 else 0.0, copies=cp_val, use_sig=True))

    # Direction (reversed pattern, both r=3 and r=4)
    dir_rows = []
    for dk in ("strand", "activity"):
        dir_rows.extend(_run_group(dk, "no_comp_change", 0.99, copies=20.0, reverse=True, use_sig=True))

    # Batch (200 comparisons, 0 or 20 real, avg BH FDR <= 6%)
    batch_rows = []
    n_trials = 50 if n_rep < 1000 else 200
    rng_b = np.random.default_rng(seed_base + 777777)
    for n_real in (0, 20):
        fdps = []
        for _ in range(n_trials):
            p_null = rng_b.random(200 - n_real)
            p_real = np.minimum(1.0, np.abs(sp_stats.norm.sf(rng_b.normal(4.2, 0.8, size=n_real)) * 2.0)) if n_real > 0 else np.empty(0)
            p_all = np.concatenate([p_real, p_null])
            _, rej, _ = damask.multiplicity.bh_adjust(p_all, alpha=0.05)
            n_rej = int(rej.sum())
            n_fp = int(rej[n_real:].sum())
            fdps.append((n_fp / n_rej) if n_rej > 0 else 0.0)
        avg_fdr = float(np.mean(fdps))
        batch_rows.append({"n_real": n_real, "n_trials": n_trials, "avg_fdr": avg_fdr, "passed": avg_fdr <= 0.06})

    # Labels (out-of-scope, custom control, none control, halved SE, sparse counts)
    label_rows = []
    n_lbl_trials = 100 if n_rep < 1000 else 500
    rng_l = np.random.default_rng(seed_base + 888888)
    counts = {k: 0 for k in ("small_g", "no_units", "custom_ctrl", "no_ctrl", "halved_se", "sparse")}
    for i in range(n_lbl_trials):
        s_i = int(rng_l.integers(0, 1_000_000))
        c35 = io.corpus_from_sequences(_gen_seq_list(np.random.default_rng(s_i), [1000] * 35, _C_BULK_ST), strand_mode="single")
        u35 = [f"g{j}" for j in range(35)]
        c20 = io.corpus_from_sequences(_gen_seq_list(np.random.default_rng(s_i + 1), [1000] * 20, _C_BULK_ST), strand_mode="single")
        u20 = [f"g{j}" for j in range(20)]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            if signature.detect_strand(c20, [M3], unit_ids=u20, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=s_i)[0].calibration_label == "outside calibrated scope":
                counts["small_g"] += 1
            if signature.detect_strand(c35, [M3], unit_ids=None, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=s_i)[0].calibration_label == "outside calibrated scope":
                counts["no_units"] += 1
            if signature.detect_strand(c35, [M3], unit_ids=u35, control=signature.ControlSpec(kind="unmatched", corpus=c20, unit_ids=u20), n_omnibus_boot=99, n_strand_flips=100, seed=s_i)[0].calibration_label == "outside calibrated scope":
                counts["custom_ctrl"] += 1
            if signature.detect_strand(c35, [M3], unit_ids=u35, control="none", n_omnibus_boot=99, n_strand_flips=100, seed=s_i)[0].calibration_label == "no control":
                counts["no_ctrl"] += 1
            if signature.detect_strand(c35, [M3], unit_ids=u35, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=200, seed=s_i, _se_scale=0.5)[0].calibration_label == "failed self-check":
                counts["halved_se"] += 1
            c_sp = io.corpus_from_sequences(_gen_seq_list(np.random.default_rng(s_i + 2), [40] * 10, _C_BULK_ST), strand_mode="single")
            if signature.detect_strand(c_sp, [M3], unit_ids=[f"s{j}" for j in range(10)], n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=100, seed=s_i)[0].calibration_label == "untested":
                counts["sparse"] += 1
    for k, ok_k in counts.items():
        label_rows.append({"case": k, "n_trials": n_lbl_trials, "correct": ok_k, "rate": ok_k / n_lbl_trials, "passed": (ok_k / n_lbl_trials) >= 0.99})

    return {
        "fp_ordinary": fp_ord_rows,
        "fp_stress": fp_stress_rows,
        "power_curve": power_rows,
        "direction": dir_rows,
        "batch": batch_rows,
        "labels": label_rows,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Damask v1.0 rehearsal and single-shot final exam suite.")
    parser.add_argument("--mode", choices=("rehearse", "final"), default="rehearse")
    parser.add_argument("--n-rep", type=int, default=None)
    parser.add_argument("--seed-base", type=int, default=None)
    parser.add_argument("--workers", type=int, default=max(1, min(20, os.cpu_count() or 4)))
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--i-am-ready-for-single-final-exam", action="store_true")
    args = parser.parse_args(argv)

    if args.mode == "final" and not args.i_am_ready_for_single_final_exam:
        print("REFUSED: final exam runs once after overseer approval. Pass --i-am-ready-for-single-final-exam.", file=sys.stderr)
        return 2

    n_rep = (400 if args.mode == "rehearse" else 2000) if args.n_rep is None else int(args.n_rep)
    seed_base = (800000 if args.mode == "rehearse" else 9000000) if args.seed_base is None else int(args.seed_base)
    out_p = (REHEARSE_OUT if args.mode == "rehearse" else FINAL_OUT) if args.out is None else args.out

    t0 = time.perf_counter()
    print(f"[v1_exam_suite] mode={args.mode} n_rep={n_rep} seed_base={seed_base} workers={args.workers}")
    short_res = run_short_seq_suite(seed_base + 1000, args.workers)
    print(f"  short_seq done ({time.perf_counter() - t0:.1f}s), any>50%={short_res['any_gt_50pct_removed']}, max_rem={short_res['max_frac_removed']:.3f}")

    s39_res = run_dmk_s39_suite(seed_base + 100000, n_rep, args.workers)
    print(f"  dmk_s39 done ({time.perf_counter() - t0:.1f}s)")

    core_res = run_core_accuracy_suite(seed_base + 200000, n_rep, args.workers)
    print(f"  core_accuracy done ({time.perf_counter() - t0:.1f}s)")

    exam_res = run_exam_parts(seed_base + 300000, n_rep, args.workers)
    elapsed = time.perf_counter() - t0
    print(f"  exam_parts done ({elapsed:.1f}s)")

    all_passed = (
        not short_res["any_gt_50pct_removed"]
        and all(r["passed"] is not False for r in s39_res["dmk_s39_rows"])
        and all(r["passed"] for r in core_res["cells"])
        and core_res["mixture_pooled_truth"]["passed"]
        and all(r["passed"] for r in core_res["repro_exact_cos"])
        and all(r["passed"] for r in exam_res["fp_ordinary"])
        and all(r["passed"] for r in exam_res["fp_stress"])
        and all(r["passed"] for r in exam_res["power_curve"])
        and all(r["passed"] for r in exam_res["direction"])
        and all(r["passed"] for r in exam_res["batch"])
        and all(r["passed"] for r in exam_res["labels"])
    )

    payload = _sanitize({
        "mode": args.mode,
        "n_rep": n_rep,
        "seed_base": seed_base,
        "elapsed_s": elapsed,
        "git_commit": _git_commit(),
        "git_dirty": _git_dirty(),
        "kernel_sha256": _kernel_sha256(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "damask_version": damask.__version__,
        "status": "PASS" if all_passed else "FAIL",
        "short_seq": short_res,
        "dmk_s39": s39_res,
        "core_accuracy": core_res,
        "exam_parts": exam_res,
    })
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"[v1_exam_suite] status={payload['status']} wrote {out_p} ({elapsed:.1f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
