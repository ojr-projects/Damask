"""Validation panel v2 for damask.signature (DMK-S29..S38, SIGNATURE_MODE_AUDIT_OPUS56 §4).

Synthetic data ONLY (zero real sequences, zero hold-out chromosomes).
Covers:
  - Broad-null checks (lower-order shift, orthogonal interactions r=3/r=4, unequal units,
    overlapping Markov-2 sequences across state/strand/contrast, single/both strands)
  - Power/coverage curve (aligned & reversed)
  - DMK-S29 windowed dinucleotide-shuffle correction (5 strand designs + 4 two-group
    contrast designs + power rows; two-group mixed designs reported as limits, not passes)
  - DMK-S31 shared-units paired deletion vs flawed added-variance comparator
  - DMK-S33 independent-replicate reproducibility cosine LCL coverage (full & antisymmetric)
  - Replaced Case 8: separately generated sources, target, and unrelated decoys (M=1, M=10,
    true transfer cos=1.0 / 0.7, reversed cos=-1.0), plus duplicate-decoy refusal check
  - Omnibus null (contrast and strand)
  - Sparse support ("in the worst direction"), dominant-unit refusal, 4x dup invariance, Holm FWER

Writes strict RFC-8259 JSON to ``sandbox/results/validate_signature_project.json``
stamped with ``git_commit``, ``git_dirty``, and ``kernel_sha256``.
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
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import stats as sp_stats

import damask
from damask import io, ipf, signature, surrogates
from damask.masks import build_rc_word_perm
from damask.types import ALPHABET_SIZE, Mask

RESULTS_PATH = Path(__file__).resolve().parent / "results" / "validate_signature_project.json"


# ---------------------------------------------------------------------------
# Provenance & Clopper-Pearson helpers
# ---------------------------------------------------------------------------
def _clopper_pearson(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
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
    core_mod = getattr(damask, "_core", None)
    cf = getattr(core_mod, "__file__", None) if core_mod is not None else None
    if not cf or not Path(cf).is_file():
        return None
    h = hashlib.sha256()
    with open(cf, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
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
# Exact analytical population distributions & helpers
# ---------------------------------------------------------------------------
def _center(v: np.ndarray, order: int) -> np.ndarray:
    return ipf.top_interaction(v.reshape((ALPHABET_SIZE,) * order)).ravel()


def _unit_vec(v: np.ndarray) -> np.ndarray:
    return v / float(np.linalg.norm(v))


def _orthogonal_unit_dir(u_pop: np.ndarray, order: int, antisymmetric: bool, seed: int) -> np.ndarray:
    q = signature._interaction_basis(order, antisymmetric)
    u_q = u_pop @ q
    un = float(np.linalg.norm(u_q))
    rng = np.random.default_rng(seed)
    z = rng.standard_normal(q.shape[1])
    if un > 1e-12:
        ehat = u_q / un
        z = z - float(np.dot(z, ehat)) * ehat
    return _unit_vec(q @ z)


def _tilted_probs(base_p: np.ndarray, u_vec: np.ndarray) -> np.ndarray:
    logp = np.log(base_p) + u_vec
    logp -= float(np.max(logp))
    p = np.exp(logp)
    return p / float(p.sum())


def _indep_base_probs(pi: tuple[float, float, float, float], order: int) -> np.ndarray:
    p = np.asarray(pi, dtype=np.float64)
    p = p / p.sum()
    out = p
    for _ in range(order - 1):
        out = np.outer(out, p).ravel()
    return out


def _markov2_stationary_and_mask_prob(trans_16x4: np.ndarray, mask: Mask) -> tuple[np.ndarray, np.ndarray]:
    M = np.zeros((16, 16), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            s0 = a * 4 + b
            for c in range(4):
                M[s0, b * 4 + c] = trans_16x4[s0, c]
    vals, vecs = np.linalg.eig(M.T)
    idx = int(np.argmin(np.abs(vals - 1.0)))
    pi2 = np.real(vecs[:, idx])
    if float(pi2.sum()) < 0.0:
        pi2 = -pi2
    pi2 = np.maximum(pi2, 0.0)
    pi2 /= float(pi2.sum())
    span = mask.span
    if span == 3:
        p_win = (pi2[:, None] * trans_16x4).reshape(4, 4, 4)
    elif span == 4:
        p_win = np.zeros((4, 4, 4, 4), dtype=np.float64)
        for a in range(4):
            for b in range(4):
                pab = pi2[a * 4 + b]
                for c in range(4):
                    p_win[a, b, c, :] = pab * trans_16x4[a * 4 + b, c] * trans_16x4[b * 4 + c, :]
    elif span == 5:
        p_win = np.zeros((4, 4, 4, 4, 4), dtype=np.float64)
        for a in range(4):
            for b in range(4):
                pab = pi2[a * 4 + b]
                for c in range(4):
                    pabc = pab * trans_16x4[a * 4 + b, c]
                    for d in range(4):
                        p_win[a, b, c, d, :] = pabc * trans_16x4[b * 4 + c, d] * trans_16x4[c * 4 + d, :]
    else:
        raise ValueError(f"Unsupported span={span}")
    drop = tuple(ax for ax in range(span) if ax not in mask.positions)
    p_mask = p_win.sum(axis=drop).ravel() if drop else p_win.ravel()
    return pi2, p_mask / float(p_mask.sum())


def _sample_markov2_seqs(trans_16x4: np.ndarray, pi2: np.ndarray, n_units: int, lens: np.ndarray, rng: np.random.Generator) -> list[np.ndarray]:
    cdf_pi2 = np.cumsum(pi2); cdf_pi2[-1] = 1.0
    cdf_t = np.cumsum(trans_16x4, axis=1); cdf_t[:, -1] = 1.0
    seqs: list[np.ndarray] = []
    for g in range(n_units):
        L = int(lens[g])
        arr = np.empty(L, dtype=np.uint8)
        s0 = int(np.searchsorted(cdf_pi2, rng.random()))
        arr[0], arr[1] = s0 >> 2, s0 & 3
        state = s0
        u = rng.random(L - 2)
        for i in range(2, L):
            row = cdf_t[state]
            rv = u[i - 2]
            nxt = 0 if rv <= row[0] else (1 if rv <= row[1] else (2 if rv <= row[2] else 3))
            arr[i] = nxt
            state = ((state & 3) << 2) | nxt
        seqs.append(arr)
    return seqs


def _build_tilted_markov2(u_amp: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    q = signature._interaction_basis(3, antisymmetric=False)
    d = _unit_vec(q @ rng.standard_normal(q.shape[1]))
    p0 = _indep_base_probs((0.30, 0.20, 0.20, 0.30), 3)
    pt = _tilted_probs(p0, u_amp * d).reshape(16, 4)
    return pt / pt.sum(axis=1, keepdims=True), d


def _raw_uncentred_test_p(w: np.ndarray, c_x: np.ndarray, c_y: np.ndarray) -> float:
    t_x, t_y = c_x.sum(axis=0), c_y.sum(axis=0)
    theta = float(np.dot(w, np.log(t_x / t_x.sum()) - np.log(t_y / t_y.sum())))
    lx = (np.log((t_x[None, :] - c_x) / (t_x.sum() - c_x.sum(axis=1, keepdims=True)))) @ w
    ly = (-np.log((t_y[None, :] - c_y) / (t_y.sum() - c_y.sum(axis=1, keepdims=True)))) @ w
    lx_c, ly_c = lx - lx.mean(), ly - ly.mean()
    se = math.sqrt(max(float(np.dot(lx_c, lx_c) + np.dot(ly_c, ly_c)), 1e-30))
    df = signature._satterthwaite_df_from_shares(c_x.sum(axis=1))
    return float(2.0 * sp_stats.t.sf(abs(theta / se), df=df))


def _naive_window_indep_p(w: np.ndarray, c_x: np.ndarray, c_y: np.ndarray | None, kind: str) -> float:
    t_x = c_x.sum(axis=0)
    order = int(round(math.log(w.size, 4)))
    if kind == "state":
        theta = float(np.dot(w, _center(np.log(t_x), order)))
        se = math.sqrt(float(np.sum((w * w) / t_x)))
    else:
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        theta = float(np.dot(w, _center(np.log(t_x) - np.log(t_y), order)))
        se = math.sqrt(float(np.sum((w * w) * (1.0 / t_x + 1.0 / t_y))))
    return float(2.0 * sp_stats.norm.sf(abs(theta / max(se, 1e-30))))


# ---------------------------------------------------------------------------
# 1. Existing broad-null / overlapping-sequence workers
# ---------------------------------------------------------------------------
def _run_null_multinomial_setting(args: dict[str, Any]) -> dict[str, Any]:
    name, order, target_kind = args["name"], int(args["order"]), args["target_kind"]
    mask = Mask(tuple(args["mask"]))
    n_rep, seed = int(args["n_rep"]), int(args["seed"])
    px = np.asarray(args["px"], dtype=np.float64)
    py = None if args["py"] is None else np.asarray(args["py"], dtype=np.float64)
    w = np.asarray(args["w"], dtype=np.float64)
    sizes_x = np.asarray(args["sizes_x"], dtype=np.int64)
    sizes_y = None if args["sizes_y"] is None else np.asarray(args["sizes_y"], dtype=np.int64)
    min_cell, max_share = int(args["min_cell_count"]), float(args["max_unit_share"])
    do_raw, do_indep = bool(args.get("flawed_raw", False)), bool(args.get("flawed_indep", False))
    w_raw = None if not do_raw else np.asarray(args["w_raw"], dtype=np.float64)
    overdisp = float(args.get("overdisp_dirichlet", 0.0))
    flawed_omni = bool(args.get("flawed_omni", False))

    rng = np.random.default_rng(seed)
    n_tested = n_untested = rej = cov = flawed_rej = omni_rej = 0
    alpha = 0.05
    for rep_i in range(n_rep):
        if overdisp > 0.0:
            cx = np.vstack([rng.multinomial(int(sz), rng.dirichlet(overdisp * px)) for sz in sizes_x]).astype(np.float64)
            cy = None if (py is None or sizes_y is None) else np.vstack([rng.multinomial(int(sz), rng.dirichlet(overdisp * py)) for sz in sizes_y]).astype(np.float64)
        else:
            cx = np.vstack([rng.multinomial(int(sz), px) for sz in sizes_x]).astype(np.float64)
            cy = None if (py is None or sizes_y is None) else np.vstack([rng.multinomial(int(sz), py) for sz in sizes_y]).astype(np.float64)
        tx = cx.sum(axis=0)
        ty = None if cy is None else cy.sum(axis=0)
        if np.any(tx < min_cell) or (ty is not None and np.any(ty < min_cell)) or not bool(np.all((tx[None, :] - cx) > 0.0)) or (cy is not None and not bool(np.all((ty[None, :] - cy) > 0.0))):
            n_untested += 1
            continue
        nx, ex, sx = signature._unit_stats(cx)
        if target_kind == "contrast" and cy is not None:
            ny, ey, sy = signature._unit_stats(cy)
            nu, eu, smax = min(nx, ny), min(ex, ey), max(sx, sy)
        else:
            nu, eu, smax = nx, ex, sx
        if smax > max_share or nu < signature.DEFAULT_MIN_UNITS or eu < signature.DEFAULT_MIN_EFFECTIVE_UNITS:
            n_untested += 1
            continue
        n_tested += 1
        th, se, df, _ = signature._jackknife_theta_and_se(w, cx, cy, target_kind)
        if 2.0 * sp_stats.t.sf(abs(th / se), df=df) <= alpha:
            rej += 1
        tc = float(sp_stats.t.isf(0.5 * alpha, df=df))
        if (th - tc * se) <= 0.0 <= (th + tc * se):
            cov += 1
        if do_raw and cy is not None and w_raw is not None and _raw_uncentred_test_p(w_raw, cx, cy) <= alpha:
            flawed_rej += 1
        if do_indep and _naive_window_indep_p(w, cx, cy, target_kind) <= alpha:
            flawed_rej += 1
        if flawed_omni:
            _, p_om = signature._target_omnibus_wb(cx, cy, order, target_kind, n_boot=99, seed=seed + 100_000 + rep_i)
            if math.isfinite(p_om) and p_om <= alpha:
                omni_rej += 1

    lo, hi = _clopper_pearson(rej, n_tested)
    clo, chi = _clopper_pearson(cov, n_tested)
    out: dict[str, Any] = {
        "name": name, "order": order, "mask": list(mask.positions), "target_kind": target_kind,
        "n_rep": n_rep, "n_tested": n_tested, "n_untested": n_untested,
        "rej": rej, "size": rej / n_tested if n_tested else None, "size_cp95": [lo, hi],
        "cov": cov, "coverage": cov / n_tested if n_tested else None, "cov_cp95": [clo, chi],
        "passed": bool(n_tested >= int(0.9 * n_rep) and hi <= 0.07 and clo >= 0.93),
    }
    if do_raw or do_indep:
        flo, fhi = _clopper_pearson(flawed_rej, n_tested)
        out["flawed_label"] = "uncentred_source_w" if do_raw else "window_independent_se"
        out["flawed_rej"] = flawed_rej
        out["flawed_rate"] = flawed_rej / n_tested if n_tested else None
        out["flawed_cp95"] = [flo, fhi]
    if flawed_omni:
        olo, ohi = _clopper_pearson(omni_rej, n_tested)
        out["flawed_omni_rej"] = omni_rej
        out["flawed_omni_rate"] = omni_rej / n_tested if n_tested else None
        out["flawed_omni_cp95"] = [olo, ohi]
    return out


def _run_overlapping_markov_null(args: dict[str, Any]) -> dict[str, Any]:
    name, mask = args["name"], Mask(tuple(args["mask"]))
    strand_mode, target_kind = args["strand_mode"], args["target_kind"]
    n_rep, seed = int(args["n_rep"]), int(args["seed"])
    n_units, unit_len, min_cell = int(args["n_units"]), int(args["unit_len"]), int(args["min_cell_count"])

    trans, _ = _build_tilted_markov2(0.5, seed=seed - 1)
    pi2, p_fwd = _markov2_stationary_and_mask_prob(trans, mask)
    rc_perm = build_rc_word_perm(mask.order)
    if target_kind == "contrast":
        q_c = signature._interaction_basis(mask.order, antisymmetric=False)
        w = _unit_vec(q_c @ np.random.default_rng(seed + 7).standard_normal(q_c.shape[1]))
    elif strand_mode == "both":
        _, p_mir = _markov2_stationary_and_mask_prob(trans, mask.mirror())
        u_pop = _center(np.log(0.5 * (p_fwd + p_mir[rc_perm])), mask.order)
        w = _orthogonal_unit_dir(u_pop, mask.order, antisymmetric=False, seed=seed + 7)
    elif target_kind == "strand":
        u_pop = _center(np.log(p_fwd) - np.log(p_fwd[rc_perm]), mask.order)
        w = _orthogonal_unit_dir(u_pop, mask.order, antisymmetric=True, seed=seed + 7)
    else:
        u_pop = _center(np.log(p_fwd), mask.order)
        w = _orthogonal_unit_dir(u_pop, mask.order, antisymmetric=False, seed=seed + 7)

    rng = np.random.default_rng(seed)
    lens = np.full(n_units, unit_len, dtype=np.int64)
    n_tested = n_untested = rej = cov = 0
    for _ in range(n_rep):
        seqs = _sample_markov2_seqs(trans, pi2, n_units, lens, rng)
        corp = io.corpus_from_sequences(seqs, strand_mode=strand_mode)
        if target_kind == "contrast":
            seqs_y = _sample_markov2_seqs(trans, pi2, n_units, lens, rng)
            corp_y = io.corpus_from_sequences(seqs_y, strand_mode=strand_mode)
            cx, _, _, _ = signature._count_unit_matrices(corp, mask, kind="state")
            cy, _, _, _ = signature._count_unit_matrices(corp_y, mask, kind="state")
        else:
            cx, cy, _, _ = signature._count_unit_matrices(corp, mask, kind=target_kind)
        tx = cx.sum(axis=0)
        ty = None if cy is None else cy.sum(axis=0)
        if np.any(tx < min_cell) or (ty is not None and np.any(ty < min_cell)) or not bool(np.all((tx[None, :] - cx) > 0.0)) or (cy is not None and not bool(np.all((ty[None, :] - cy) > 0.0))):
            n_untested += 1
            continue
        n_tested += 1
        th, se, df, _ = signature._jackknife_theta_and_se(w, cx, cy, target_kind)
        if 2.0 * sp_stats.t.sf(abs(th / se), df=df) <= 0.05:
            rej += 1
        tc = float(sp_stats.t.isf(0.025, df=df))
        if (th - tc * se) <= 0.0 <= (th + tc * se):
            cov += 1
    lo, hi = _clopper_pearson(rej, n_tested)
    clo, chi = _clopper_pearson(cov, n_tested)
    return {
        "name": name, "order": mask.order, "mask": list(mask.positions),
        "strand_mode": strand_mode, "target_kind": target_kind,
        "n_rep": n_rep, "n_tested": n_tested, "n_untested": n_untested,
        "rej": rej, "size": rej / n_tested if n_tested else None, "size_cp95": [lo, hi],
        "cov": cov, "coverage": cov / n_tested if n_tested else None, "cov_cp95": [clo, chi],
        "passed": bool(n_tested >= int(0.9 * n_rep) and hi <= 0.07 and clo >= 0.93),
    }


# ---------------------------------------------------------------------------
# 2. DMK-S29 Windowed dinucleotide-shuffle composition correction panel
# ---------------------------------------------------------------------------
_L29 = 2000
_G29 = 100
_W29 = 100
_S29 = 5
_RC3 = build_rc_word_perm(3)


def _trans_cdf(p: tuple[float, float, float, float] | float, oe: float) -> np.ndarray:
    if isinstance(p, (int, float)):
        g = float(p)
        probs = np.array([(1.0 - g) / 2.0, g / 2.0, g / 2.0, (1.0 - g) / 2.0])
    else:
        probs = np.asarray(p, dtype=np.float64)
    M = np.tile(probs, (4, 1))
    M[1, 2] *= oe
    return (M / M.sum(axis=1, keepdims=True)).cumsum(axis=1)


_BULK_2G = _trans_cdf(0.40, 0.25)
_ISL_2G = _trans_cdf(0.65, 0.90)
_B_ST = ((0.30, 0.20, 0.20, 0.30), 0.25)
_STRAND_DESIGNS = {
    "island_strand_balanced": (_B_ST, ((0.175, 0.325, 0.325, 0.175), 0.90), 200, True),
    "island_gc_skew_0.10": (_B_ST, ((0.175, 0.2925, 0.3575, 0.175), 0.90), 200, False),
    "first_kb_mild_skew": (((0.29, 0.195, 0.205, 0.31), 0.25), ((0.278, 0.19, 0.23, 0.302), 0.25), 1000, False),
    "first_kb_strong_gc_skew_0.20": (((0.29, 0.195, 0.205, 0.31), 0.25), ((0.25, 0.20, 0.30, 0.25), 0.40), 1000, False),
    "constant_skew_no_regions": (((0.27, 0.18, 0.22, 0.33), 0.25), ((0.27, 0.18, 0.22, 0.33), 0.25), 200, False),
}


def _gen_chain_matrix(rng: np.random.Generator, cums_2x4x4: np.ndarray, z: np.ndarray, plant: int) -> np.ndarray:
    b = np.empty((_G29, _L29), dtype=np.uint8)
    x = rng.integers(0, 4, _G29)
    u = rng.random((_G29, _L29))
    for i in range(_L29):
        x = np.minimum((u[:, i, None] > cums_2x4x4[z[:, i], x]).sum(axis=1), 3)
        b[:, i] = x
    if plant > 0:
        for g in range(_G29):
            for _ in range(rng.poisson(plant)):
                p = int(rng.integers(0, _L29 - 3))
                b[g, p : p + 3] = (3, 0, 2)  # TAG
    return b


def _cnt_triplets_windowed(b: np.ndarray, w: int) -> np.ndarray:
    g_n, l_n = b.shape
    x = b.reshape(-1, w).astype(np.int64)
    c = x[:, :-2] * 16 + x[:, 1:-1] * 4 + x[:, 2:]
    k = l_n // w
    u = np.repeat(np.arange(g_n), k * (w - 2))
    return np.bincount(u * 64 + c.ravel(), minlength=g_n * 64).reshape(g_n, 64).astype(np.float64)


def _shuf_windows(b: np.ndarray, w: int, seed: int) -> np.ndarray:
    win_seqs = list(b.reshape(-1, w))
    s_corp = surrogates.generate_dinucleotide_shuffle(
        io.corpus_from_sequences(win_seqs, strand_mode="single"), seed=seed
    )
    return np.asarray(s_corp.concat_bases, dtype=np.uint8).reshape(b.shape)


def _s29_worker(args: tuple[str, str, int, list[int]]) -> tuple[int, int, int, int]:
    """Returns ``(raw_rej, exc_rej, n_tested, n_untested)`` for a batch of reps."""
    kind, design, plant, seeds = args
    raw_rej = exc_rej = n_tested = n_untested = 0
    if kind == "strand":
        b0, b1, rlen, sym = _STRAND_DESIGNS[design]
        C = np.stack([_trans_cdf(*b0), _trans_cdf(*b1)])
    else:
        C = np.stack([_BULK_2G, _ISL_2G])

    def _make_mat(rng: np.random.Generator, mode: str, pl: int) -> np.ndarray:
        z = np.zeros((_G29, _L29), dtype=np.intp)
        if kind == "strand":
            for g in range(_G29):
                p = 0 if rlen == 1000 else int(rng.integers(0, _L29 - rlen + 1))
                z[g, p : p + rlen] = 1
            mat = _gen_chain_matrix(rng, C, z, pl)
            if sym:
                fl = rng.random(_G29) < 0.5
                mat[fl] = 3 - mat[fl][:, ::-1]
            return mat
        if mode == "between":
            z[rng.permutation(_G29)[:10]] = 1
        elif mode == "within":
            for g in range(_G29):
                p = int(rng.integers(0, _L29 - 200 + 1))
                z[g, p : p + 200] = 1
        elif mode == "within_half":
            for g in range(_G29):
                p = int(rng.integers(0, _L29 - 1000 + 1))
                z[g, p : p + 1000] = 1
        return _gen_chain_matrix(rng, C, z, pl)

    for rep_seed in seeds:
        rng = np.random.default_rng(rep_seed)
        if kind == "strand":
            Xs = _make_mat(rng, design, plant)
            cs_f = _cnt_triplets_windowed(Xs, _L29)
            cs_r = cs_f[:, _RC3]
            txs, tys = cs_f.sum(0), cs_r.sum(0)
            if np.any(txs <= 0) or np.any(tys <= 0):
                n_untested += 1
                continue
            w = _unit_vec(_center(np.log(txs) - np.log(tys), 3))

            X = _make_mat(rng, design, plant)
            cf_r = _cnt_triplets_windowed(X, _W29)
            cr_r = cf_r[:, _RC3]
            tx_r, ty_r = cf_r.sum(0), cr_r.sum(0)
            if np.any(tx_r < 15) or np.any(ty_r < 15) or not np.all((tx_r - cf_r) > 0) or not np.all((ty_r - cr_r) > 0):
                n_untested += 1
                continue
            cf_sh, cr_sh = [], []
            ok = True
            for si in range(_S29):
                xs = _shuf_windows(X, _W29, signature._derive_seed(rep_seed, 31, si))
                csx = _cnt_triplets_windowed(xs, _W29)
                csy = csx[:, _RC3]
                if np.any(csx.sum(0) < 15) or np.any(csy.sum(0) < 15) or not np.all((csx.sum(0) - csx) > 0) or not np.all((csy.sum(0) - csy) > 0):
                    ok = False
                    break
                cf_sh.append(csx)
                cr_sh.append(csy)
            if not ok:
                n_untested += 1
                continue
            n_tested += 1
            th_r, se_r, df_r, _ = signature._jackknife_theta_and_se(w, cf_r, cr_r, "strand")
            if 2.0 * sp_stats.t.sf(abs(th_r / se_r), df=df_r) <= 0.05:
                raw_rej += 1
            _, _, u_exc, _, lx_e, ly_e = signature._precompute_excess_loo(cf_r, cr_r, cf_sh, cr_sh, 3, "strand", paired=True)
            df_u = signature._satterthwaite_df_from_shares(cf_r.sum(1) + cr_r.sum(1))
            th_e, se_e, df_e = signature._excess_stat_from_loo(w, u_exc, lx_e, ly_e, df_u, df_u)
            if 2.0 * sp_stats.t.sf(abs(th_e / se_e), df=df_e) <= 0.05:
                exc_rej += 1
        else:
            Xs, Ys = _make_mat(rng, design, plant), _make_mat(rng, "none", 0)
            cxs, cys = _cnt_triplets_windowed(Xs, _L29), _cnt_triplets_windowed(Ys, _L29)
            txs, tys = cxs.sum(0), cys.sum(0)
            if np.any(txs <= 0) or np.any(tys <= 0):
                n_untested += 1
                continue
            w = _unit_vec(_center(np.log(txs) - np.log(tys), 3))

            X, Y = _make_mat(rng, design, plant), _make_mat(rng, "none", 0)
            cx_r, cy_r = _cnt_triplets_windowed(X, _W29), _cnt_triplets_windowed(Y, _W29)
            tx_r, ty_r = cx_r.sum(0), cy_r.sum(0)
            if np.any(tx_r < 15) or np.any(ty_r < 15) or not np.all((tx_r - cx_r) > 0) or not np.all((ty_r - cy_r) > 0):
                n_untested += 1
                continue
            cx_sh, cy_sh = [], []
            ok = True
            for si in range(_S29):
                xs = _shuf_windows(X, _W29, signature._derive_seed(rep_seed, 41, si))
                ys = _shuf_windows(Y, _W29, signature._derive_seed(rep_seed, 42, si))
                csx, csy = _cnt_triplets_windowed(xs, _W29), _cnt_triplets_windowed(ys, _W29)
                if np.any(csx.sum(0) < 15) or np.any(csy.sum(0) < 15) or not np.all((csx.sum(0) - csx) > 0) or not np.all((csy.sum(0) - csy) > 0):
                    ok = False
                    break
                cx_sh.append(csx)
                cy_sh.append(csy)
            if not ok:
                n_untested += 1
                continue
            n_tested += 1
            th_r, se_r, df_r, _ = signature._jackknife_theta_and_se(w, cx_r, cy_r, "contrast", paired=False)
            if 2.0 * sp_stats.t.sf(abs(th_r / se_r), df=df_r) <= 0.05:
                raw_rej += 1
            _, _, u_exc, _, lx_e, ly_e = signature._precompute_excess_loo(cx_r, cy_r, cx_sh, cy_sh, 3, "contrast", paired=False)
            df_x = signature._satterthwaite_df_from_shares(cx_r.sum(1))
            df_y = signature._satterthwaite_df_from_shares(cy_r.sum(1))
            th_e, se_e, df_e = signature._excess_stat_from_loo(w, u_exc, lx_e, ly_e, df_x, df_y)
            if 2.0 * sp_stats.t.sf(abs(th_e / se_e), df=df_e) <= 0.05:
                exc_rej += 1
    return raw_rej, exc_rej, n_tested, n_untested


def _run_dmk_s29_panel(n_rep: int, seed_base: int, n_workers: int) -> dict[str, Any]:
    specs = [
        ("strand", "island_strand_balanced", 0, 0.10, True),
        ("strand", "island_gc_skew_0.10", 0, 0.10, True),
        ("strand", "first_kb_mild_skew", 0, 0.10, True),
        ("strand", "first_kb_strong_gc_skew_0.20", 0, 0.10, True),
        ("strand", "constant_skew_no_regions", 0, 0.07, True),
        ("strand", "constant_skew_no_regions", 10, None, False),
        ("contrast", "none", 0, 0.07, True),
        ("contrast", "between", 0, None, False),
        ("contrast", "within_half", 0, None, False),
        ("contrast", "within", 0, None, False),
        ("contrast", "none", 10, None, False),
        ("contrast", "none", 20, None, False),
        ("contrast", "within", 10, None, False),
    ]
    rows = []
    all_pass = True
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for idx, (kind, design, plant, upper_lim, is_gated) in enumerate(specs):
            all_seeds = [signature._derive_seed(seed_base, 29, idx, r) for r in range(n_rep)]
            chunks = [(kind, design, plant, all_seeds[i::n_workers]) for i in range(n_workers)]
            parts = list(pool.map(_s29_worker, chunks))
            raw_r = sum(p[0] for p in parts)
            exc_r = sum(p[1] for p in parts)
            nt = sum(p[2] for p in parts)
            nu = sum(p[3] for p in parts)
            rlo, rhi = _clopper_pearson(raw_r, nt)
            elo, ehi = _clopper_pearson(exc_r, nt)
            row_pass = True if not is_gated else bool(nt >= int(0.9 * n_rep) and ehi <= float(upper_lim))
            if is_gated and not row_pass:
                all_pass = False
            role = (
                "gated_null" if is_gated
                else ("power" if plant > 0 else "limit_reported_not_pass")
            )
            rows.append({
                "kind": kind, "design": design, "plant": plant, "role": role,
                "window_bp": _W29, "n_shuffles": _S29,
                "n_rep": n_rep, "n_tested": nt, "n_untested": nu,
                "raw_rej": raw_r, "raw_rate": raw_r / nt if nt else None, "raw_cp95": [rlo, rhi],
                "excess_rej": exc_r, "excess_rate": exc_r / nt if nt else None, "excess_cp95": [elo, ehi],
                "upper_limit": upper_lim,
                "passed": row_pass if is_gated else None,
            })
    return {"name": "dmk_s29_windowed_composition_correction", "rows": rows, "passed": all_pass}


# ---------------------------------------------------------------------------
# 3. DMK-S31 Shared units, DMK-S33 Reproducibility LCL, Case 8, Omnibus null
# ---------------------------------------------------------------------------
def _run_dmk_s31_shared_units(n_rep: int, seed_base: int) -> dict[str, Any]:
    G = 40
    rows = []
    ok = True
    for k, label in ((-1, "opposite"), (0, "different_genes"), (1, "same")):
        rng = np.random.default_rng(signature._derive_seed(seed_base, 31, k + 2))
        paired_fp = indep_fp = 0
        for _ in range(n_rep):
            w = _unit_vec(_center(rng.standard_normal(64), 3))
            ex = 0.4 * rng.standard_normal(G)
            ey = 0.4 * rng.standard_normal(G) if k == 0 else k * ex
            px = np.exp(np.outer(ex, w)); px /= px.sum(1, keepdims=True)
            py = np.exp(np.outer(ey, w)); py /= py.sum(1, keepdims=True)
            cx = np.stack([rng.multinomial(1500, p) for p in px]).astype(np.float64)
            cy = np.stack([rng.multinomial(1500, p) for p in py]).astype(np.float64)
            th_p, se_p, df_p, _ = signature._jackknife_theta_and_se(w, cx, cy, "contrast", paired=True)
            if 2.0 * sp_stats.t.sf(abs(th_p / se_p), df=df_p) <= 0.05:
                paired_fp += 1
            th_i, se_i, df_i, _ = signature._jackknife_theta_and_se(w, cx, cy, "contrast", paired=False)
            if 2.0 * sp_stats.t.sf(abs(th_i / se_i), df=df_i) <= 0.05:
                indep_fp += 1
        plo, phi = _clopper_pearson(paired_fp, n_rep)
        ilo, ihi = _clopper_pearson(indep_fp, n_rep)
        r_ok = bool(phi <= 0.07)
        if not r_ok:
            ok = False
        rows.append({
            "relation": label, "n_units": G, "n_rep": n_rep,
            "paired_rej": paired_fp, "paired_rate": paired_fp / n_rep, "paired_cp95": [plo, phi],
            "flawed_indep_rej": indep_fp, "flawed_indep_rate": indep_fp / n_rep, "flawed_indep_cp95": [ilo, ihi],
            "passed": r_ok,
        })
    return {"name": "dmk_s31_shared_units_paired_vs_indep", "rows": rows, "passed": ok}


def _s33_cell_worker(args: tuple[bool, int, float, int, int]) -> dict[str, Any]:
    anti, G, rho_t, n_rep, seed = args
    Q = signature._interaction_basis(3, subspace="antisymmetric" if anti else "full")
    rc = build_rc_word_perm(3)
    e1, e2 = Q[:, 0], rho_t * Q[:, 0] + math.sqrt(max(0.0, 1.0 - rho_t * rho_t)) * Q[:, 1]
    p0 = np.full(64, 1.0 / 64.0)
    amp = 1.0
    pa, pb = _tilted_probs(p0, amp * e1), _tilted_probs(p0, amp * e2)
    ua_pop = _center(np.log(pa) - np.log(p0), 3)
    ub_pop = _center(np.log(pb) - np.log(p0), 3)
    if anti:
        ua_pop = 0.5 * (ua_pop - ua_pop[rc])
        ub_pop = 0.5 * (ub_pop - ub_pop[rc])
    pop_cos = float(np.dot(ua_pop, ub_pop) / (np.linalg.norm(ua_pop) * np.linalg.norm(ub_pop)))
    a_mat = 0.5 * (np.eye(64) - np.eye(64)[rc])

    rng = np.random.default_rng(seed)
    covered = 0
    for _ in range(n_rep):
        cxa = rng.multinomial(2000, pa, size=G).astype(np.float64)
        cya = rng.multinomial(2000, p0, size=G).astype(np.float64)
        cxb = rng.multinomial(2000, pb, size=G).astype(np.float64)
        cyb = rng.multinomial(2000, p0, size=G).astype(np.float64)
        va = _center(np.log(cxa.sum(0)) - np.log(cya.sum(0)), 3)
        vb = _center(np.log(cxb.sum(0)) - np.log(cyb.sum(0)), 3)
        ca = signature._delete_one_cov_matrix(cxa, cya, 3, "strand", paired=True)
        cb = signature._delete_one_cov_matrix(cxb, cyb, 3, "strand", paired=True)
        if anti:
            va = 0.5 * (va - va[rc])
            vb = 0.5 * (vb - vb[rc])
            ca = a_mat @ ca @ a_mat.T
            cb = a_mat @ cb @ a_mat.T
        _, lcl, _, _ = signature._cosine_lcl_from_cov(va, ca, G - 1.0, vb, cb, G - 1.0, 0.05)
        if math.isfinite(lcl) and lcl <= pop_cos:
            covered += 1
    clo, chi = _clopper_pearson(covered, n_rep)
    return {
        "antisymmetric": anti, "n_units": G, "true_cosine": pop_cos, "amp": amp,
        "n_rep": n_rep, "covered": covered, "coverage": covered / n_rep, "cov_cp95": [clo, chi],
        "passed": bool(clo >= 0.93),
    }


def _run_dmk_s33_panel(n_rep: int, seed_base: int, n_workers: int) -> dict[str, Any]:
    tasks = []
    for ai, anti in enumerate((False, True)):
        for G in (30, 100):
            for rho in (0.5, 0.7, 0.9):
                tasks.append((anti, G, rho, n_rep, signature._derive_seed(seed_base, 33, ai, G, int(rho * 100))))
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        rows = list(pool.map(_s33_cell_worker, tasks))
    return {"name": "dmk_s33_reproducibility_cosine_lcl", "rows": rows, "passed": all(r["passed"] for r in rows)}


def _run_case8_replaced(n_rep: int, seed_base: int) -> dict[str, Any]:
    """Replaced Case 8: separately generated sources, target, and 19 unrelated decoys."""
    q = signature._interaction_basis(3, subspace="full")
    p0 = np.full(64, 1.0 / 64.0)
    rng = np.random.default_rng(seed_base)
    G = 30
    N_dec = 19
    amp = 0.8

    # Fixed generic shared structure (present in target and decoys) + orthogonal components.
    def _sample_dir(norm_g: float, extra_dir: np.ndarray | None = None, g_vec: np.ndarray | None = None) -> np.ndarray:
        if extra_dir is not None:
            return extra_dir
        return _unit_vec(q @ rng.standard_normal(q.shape[1]))

    def _run_scenario(mode: str) -> dict[str, Any]:
        sig_rej_m1 = decoy_ok_m1 = both_m1 = rev_cnt = any_both_m10 = per_sig_m10 = 0
        m_sigs = 10 if mode == "M10_unrelated" else 1
        for _ in range(n_rep):
            # Target: independent strong direction
            u_tgt_d = _unit_vec(q @ rng.standard_normal(q.shape[1]))
            pt = _tilted_probs(p0, amp * u_tgt_d)
            cxt = rng.multinomial(1500, pt, size=G).astype(np.float64)
            cyt = rng.multinomial(1500, p0, size=G).astype(np.float64)
            ut = _center(np.log(cxt.sum(0)) - np.log(cyt.sum(0)), 3)
            nt = float(np.linalg.norm(ut))

            # 19 independent unrelated decoys (each from its own separate direction!)
            d_vecs = []
            for _ in range(N_dec):
                ud = _unit_vec(q @ rng.standard_normal(q.shape[1]))
                pd = _tilted_probs(p0, amp * ud)
                cxd = rng.multinomial(1500, pd, size=G).astype(np.float64)
                cyd = rng.multinomial(1500, p0, size=G).astype(np.float64)
                d_vecs.append(_unit_vec(_center(np.log(cxd.sum(0)) - np.log(cyd.sum(0)), 3)))
            d_mat = np.vstack(d_vecs)
            d_abs_cos = np.abs((d_mat @ ut) / max(nt, 1e-30))

            hit_any_10 = False
            for _ in range(m_sigs):
                if mode in ("M1_unrelated", "M10_unrelated"):
                    us = _unit_vec(q @ rng.standard_normal(q.shape[1]))
                elif mode == "true_cos_1.0":
                    us = u_tgt_d
                elif mode == "true_cos_0.7":
                    orth = _orthogonal_unit_dir(u_tgt_d, 3, False, int(rng.integers(1, 2**31)))
                    us = 0.7 * u_tgt_d + math.sqrt(1.0 - 0.49) * orth
                else:  # reversed_cos_-1.0
                    us = -u_tgt_d
                ps = _tilted_probs(p0, amp * us)
                cxs = rng.multinomial(1500, ps, size=G).astype(np.float64)
                cys = rng.multinomial(1500, p0, size=G).astype(np.float64)
                ws = _unit_vec(_center(np.log(cxs.sum(0)) - np.log(cys.sum(0)), 3))
                th, se, df, _ = signature._jackknife_theta_and_se(ws, cxt, cyt, "contrast")
                p_v = float(2.0 * sp_stats.t.sf(abs(th / se), df=df))
                obs_ac = abs(th / max(nt, 1e-30))
                rk = signature._rank_against_family(obs_ac, d_abs_cos, family="unrelated_assays", rank_stat="abs_cos", n_requested=N_dec)
                if p_v <= 0.05:
                    sig_rej_m1 += 1
                if rk.rank_p <= 0.05:
                    decoy_ok_m1 += 1
                if p_v <= 0.05 and rk.rank_p <= 0.05:
                    both_m1 += 1
                    hit_any_10 = True
                    per_sig_m10 += 1
                if th < 0.0:
                    rev_cnt += 1
            if hit_any_10:
                any_both_m10 += 1

        if mode == "M10_unrelated":
            lo, hi = _clopper_pearson(any_both_m10, n_rep)
            return {
                "scenario": mode, "n_rep": n_rep, "n_signatures": 10, "n_decoys": N_dec,
                "unadjusted_any_of_10_both": any_both_m10, "unadjusted_any_of_10_rate": any_both_m10 / n_rep,
                "unadjusted_any_of_10_cp95": [lo, hi],
                "per_sig_both": per_sig_m10, "per_sig_rate": per_sig_m10 / (10 * n_rep),
                "note": "Reported honestly: decoy ranks are NOT adjusted across signatures (DMK-S30).",
                "passed": True,
            }
        lo, hi = _clopper_pearson(both_m1, n_rep)
        out_s: dict[str, Any] = {
            "scenario": mode, "n_rep": n_rep, "n_decoys": N_dec,
            "p_le_005": sig_rej_m1, "decoy_rank_le_005": decoy_ok_m1,
            "both": both_m1, "both_rate": both_m1 / n_rep, "both_cp95": [lo, hi],
            "reversed_direction_count": rev_cnt,
        }
        if mode == "M1_unrelated":
            out_s["passed"] = bool(hi <= 0.07)
        elif mode == "true_cos_1.0":
            out_s["passed"] = bool(lo >= 0.80)
        elif mode == "true_cos_0.7":
            out_s["passed"] = bool(lo >= 0.30)
        else:
            out_s["passed"] = bool(rev_cnt >= int(0.95 * n_rep))
        return out_s

    scenarios = [_run_scenario(m) for m in ("M1_unrelated", "M10_unrelated", "true_cos_1.0", "true_cos_0.7", "reversed_cos_-1.0")]

    # Duplicate-decoy refusal check through public API.
    m3 = Mask((0, 1, 2))
    ca = io.corpus_from_sequences([rng.integers(0, 4, size=500, dtype=np.uint8) for _ in range(20)], strand_mode="single")
    cb = io.corpus_from_sequences([rng.integers(0, 4, size=500, dtype=np.uint8) for _ in range(20)], strand_mode="single")
    sa = signature.build_signature(ca, [m3], name="sa", kind="strand", n_decoys=5, seed=seed_base + 1)
    sb = signature.build_signature(cb, [m3], name="sb", kind="strand", n_decoys=5, seed=seed_base + 2)
    dup_refused = False
    try:
        signature.project_signature(sa, ca, target_kind="strand", unrelated_decoys=[sb, sb], n_composition_shuffles=2)
    except ValueError:
        dup_refused = True

    return {
        "name": "case8_independent_sources_and_decoys",
        "scenarios": scenarios,
        "duplicate_decoy_refused": dup_refused,
        "passed": bool(dup_refused and all(s["passed"] for s in scenarios)),
    }


def _omnibus_excess_worker(args: tuple[str, list[int]]) -> tuple[int, int]:
    """Validate v2 ``signature._target_excess_omnibus_wb`` on windowed dinuc-shuffled nulls."""
    kind, seeds = args
    rej = n_tested = 0
    L = 2000
    G = 20
    for rs in seeds:
        rng = np.random.default_rng(rs)
        if kind == "strand":
            X = rng.integers(0, 4, size=(G, L), dtype=np.uint8)
            cf_r = _cnt_triplets_windowed(X, _W29)
            cr_r = cf_r[:, _RC3]
            tx, ty = cf_r.sum(0), cr_r.sum(0)
            if np.any(tx < 15) or np.any(ty < 15) or not np.all((tx - cf_r) > 0) or not np.all((ty - cr_r) > 0):
                continue
            cf_sh, cr_sh = [], []
            ok = True
            for si in range(_S29):
                xs = _shuf_windows(X, _W29, signature._derive_seed(rs, 91, si))
                csx = _cnt_triplets_windowed(xs, _W29)
                csy = csx[:, _RC3]
                if np.any(csx.sum(0) < 15) or np.any(csy.sum(0) < 15) or not np.all((csx.sum(0) - csx) > 0) or not np.all((csy.sum(0) - csy) > 0):
                    ok = False
                    break
                cf_sh.append(csx)
                cr_sh.append(csy)
            if not ok:
                continue
            n_tested += 1
            _, _, u_exc, lx_e, ly_e = signature._precompute_excess_loo(cf_r, cr_r, cf_sh, cr_sh, 3, "strand", paired=True)
            wx = cf_r.sum(1) + cr_r.sum(1)
            _, p_om = signature._target_excess_omnibus_wb(u_exc, lx_e, ly_e, wx, None, 3, subspace="antisymmetric", n_boot=199, seed=signature._derive_seed(rs, 92))
        else:
            X = rng.integers(0, 4, size=(G, L), dtype=np.uint8)
            Y = rng.integers(0, 4, size=(G, L), dtype=np.uint8)
            cx_r, cy_r = _cnt_triplets_windowed(X, _W29), _cnt_triplets_windowed(Y, _W29)
            tx, ty = cx_r.sum(0), cy_r.sum(0)
            if np.any(tx < 15) or np.any(ty < 15) or not np.all((tx - cx_r) > 0) or not np.all((ty - cy_r) > 0):
                continue
            cx_sh, cy_sh = [], []
            ok = True
            for si in range(_S29):
                xs = _shuf_windows(X, _W29, signature._derive_seed(rs, 93, si))
                ys = _shuf_windows(Y, _W29, signature._derive_seed(rs, 94, si))
                csx, csy = _cnt_triplets_windowed(xs, _W29), _cnt_triplets_windowed(ys, _W29)
                if np.any(csx.sum(0) < 15) or np.any(csy.sum(0) < 15) or not np.all((csx.sum(0) - csx) > 0) or not np.all((csy.sum(0) - csy) > 0):
                    ok = False
                    break
                cx_sh.append(csx)
                cy_sh.append(csy)
            if not ok:
                continue
            n_tested += 1
            _, _, u_exc, lx_e, ly_e = signature._precompute_excess_loo(cx_r, cy_r, cx_sh, cy_sh, 3, "contrast", paired=False)
            _, p_om = signature._target_excess_omnibus_wb(u_exc, lx_e, ly_e, cx_r.sum(1), cy_r.sum(1), 3, subspace="full", n_boot=199, seed=signature._derive_seed(rs, 95))
        if math.isfinite(p_om) and p_om <= 0.05:
            rej += 1
    return rej, n_tested


def _run_omnibus_null(n_rep: int, seed_base: int, n_workers: int = 1) -> dict[str, Any]:
    rows = []
    ok = True
    with ProcessPoolExecutor(max_workers=max(1, n_workers)) as pool:
        for ki, kind in enumerate(("contrast", "strand")):
            all_seeds = [signature._derive_seed(seed_base, 88, ki, r_i) for r_i in range(n_rep)]
            chunks = [(kind, all_seeds[i::max(1, n_workers)]) for i in range(max(1, n_workers))]
            parts = list(pool.map(_omnibus_excess_worker, chunks))
            rej = sum(p[0] for p in parts)
            nt = sum(p[1] for p in parts)
            lo, hi = _clopper_pearson(rej, nt)
            rp = bool(nt >= int(0.9 * n_rep) and hi <= 0.07)
            if not rp:
                ok = False
            rows.append({
                "kind": kind, "estimator": "_target_excess_omnibus_wb",
                "window_bp": _W29, "n_shuffles": _S29,
                "n_units": 20, "n_rep": n_rep, "n_tested": nt,
                "rej": rej, "size": rej / nt if nt else None, "cp95": [lo, hi], "passed": rp,
            })
    return {"name": "omnibus_excess_null_panel", "rows": rows, "passed": ok}


# ---------------------------------------------------------------------------
# 4. Existing structural/contract checks (Cases 3, 4b, 5, 6, 7)
# ---------------------------------------------------------------------------
def _run_case3_aligned_reversed_power(n_rep: int, seed_base: int) -> dict[str, Any]:
    q = signature._interaction_basis(3, antisymmetric=False)
    w = _unit_vec(q @ np.random.default_rng(seed_base).standard_normal(q.shape[1]))
    p0 = _indep_base_probs((0.30, 0.20, 0.20, 0.30), 3)
    sizes = np.full(40, 2000, dtype=np.int64)
    results = []
    for theta_true in (-0.30, -0.15, 0.0, 0.15, 0.30):
        px = _tilted_probs(p0, theta_true * w)
        rng = np.random.default_rng(seed_base + int(round((theta_true + 1.0) * 1000)))
        rej = cov = right_sign = sig_right_sign = 0
        for _ in range(n_rep):
            cx = np.vstack([rng.multinomial(int(s), px) for s in sizes]).astype(np.float64)
            cy = np.vstack([rng.multinomial(int(s), p0) for s in sizes]).astype(np.float64)
            th, se, df, _ = signature._jackknife_theta_and_se(w, cx, cy, "contrast")
            p = float(2.0 * sp_stats.t.sf(abs(th / se), df=df))
            tc = float(sp_stats.t.isf(0.025, df=df))
            if (th - tc * se) <= theta_true <= (th + tc * se):
                cov += 1
            if p <= 0.05:
                rej += 1
                if theta_true != 0.0 and th * theta_true > 0.0:
                    sig_right_sign += 1
            if theta_true != 0.0 and th * theta_true > 0.0:
                right_sign += 1
        clo, chi = _clopper_pearson(cov, n_rep)
        rlo, rhi = _clopper_pearson(rej, n_rep)
        results.append({
            "theta_true": theta_true, "n_rep": n_rep,
            "power_or_size": rej / n_rep, "power_cp95": [rlo, rhi],
            "coverage": cov / n_rep, "cov_cp95": [clo, chi],
            "sign_accuracy_all": right_sign / n_rep if theta_true != 0.0 else None,
            "sign_accuracy_sig": sig_right_sign / rej if (theta_true != 0.0 and rej > 0) else None,
        })
    return {"name": "case3_aligned_reversed_power_and_coverage", "rows": results, "passed": all(r["cov_cp95"][0] >= 0.93 for r in results)}


def _run_case4b_dominant(seed_base: int) -> dict[str, Any]:
    m3 = Mask((0, 1, 2))
    rng = np.random.default_rng(seed_base)
    src = signature.build_signature(io.corpus_from_sequences([rng.integers(0, 4, size=800, dtype=np.uint8) for _ in range(30)], strand_mode="single"), [m3], name="src4b", kind="state", n_decoys=5, seed=seed_base)
    tgt = io.corpus_from_sequences([rng.integers(0, 4, size=L, dtype=np.uint8) for L in ([20_000] + [500] * 19)], strand_mode="single")
    res = signature.project_signature(src, tgt, target_kind="state", n_composition_shuffles=2, n_random_decoys=50, n_omnibus_boot=99, seed=seed_base + 1)[0]
    return {"name": "case4b_one_dominant_unit_untested", "status": res.status, "untested_reason": res.untested_reason, "max_unit_share": res.max_unit_share, "passed": bool(res.status == "untested" and res.untested_reason == "dominant_unit")}


def _run_case5_dup_invariance(n_rep: int, seed_base: int) -> dict[str, Any]:
    m3 = Mask((0, 1, 2))
    rng = np.random.default_rng(seed_base)
    base_seqs = []
    for _ in range(25):
        b = rng.integers(0, 4, size=800, dtype=np.uint8)
        for _ in range(30):
            p = int(rng.integers(0, 797))
            b[p : p + 3] = [3, 2, 2]
        base_seqs.append(b)
    c_base = io.corpus_from_sequences(base_seqs, strand_mode="single")
    src = signature.build_signature(c_base, [m3], name="src5", kind="strand", n_decoys=10, seed=seed_base)
    r_base = signature.project_signature(src, c_base, target_kind="strand", n_composition_shuffles=2, n_random_decoys=50, n_omnibus_boot=99, seed=seed_base)[0]
    c_dup = io.corpus_from_sequences(base_seqs * 4, strand_mode="single")
    r_dup = signature.project_signature(src, c_dup, target_kind="strand", unit_ids=[i for _ in range(4) for i in range(25)], n_composition_shuffles=2, n_random_decoys=50, n_omnibus_boot=99, seed=seed_base)[0]
    exact_match = (
        r_base.status == "tested" and r_dup.status == "tested" and r_base.n_units == r_dup.n_units == 25
        and math.isclose(r_base.theta_excess, r_dup.theta_excess, rel_tol=1e-12, abs_tol=1e-12)
        and math.isclose(r_base.se_theta, r_dup.se_theta, rel_tol=1e-12, abs_tol=1e-12)
    )
    w = signature._normalize(src.entries[0].antisymmetric_vector)[0]
    p_null = np.full(64, 1.0 / 64.0)
    rng2 = np.random.default_rng(seed_base + 55)
    paired_fp = flawed_fp = 0
    for _ in range(n_rep):
        cf = np.vstack([rng2.multinomial(800, p_null) for _ in range(25)]).astype(np.float64)
        cr = cf[:, _RC3]
        th, se, df, _ = signature._jackknife_theta_and_se(w, cf, cr, "strand")
        if 2.0 * sp_stats.t.sf(abs(th / se), df=df) <= 0.05:
            paired_fp += 1
        thf, sef, dff, _ = signature._jackknife_theta_and_se(w, np.vstack([cf] * 4), np.vstack([cr] * 4), "strand")
        if 2.0 * sp_stats.t.sf(abs(thf / sef), df=dff) <= 0.05:
            flawed_fp += 1
    plo, phi = _clopper_pearson(paired_fp, n_rep)
    flo, fhi = _clopper_pearson(flawed_fp, n_rep)
    return {"name": "case5_strand_and_dup_invariance", "exact_invariance_4x_dup": exact_match, "paired_fp": paired_fp, "paired_cp95": [plo, phi], "flawed_unpaired_dup_fp": flawed_fp, "flawed_cp95": [flo, fhi], "passed": bool(exact_match and phi <= 0.07 and flo > 0.10)}


def _run_case6_multi_sig_holm(n_rep: int, seed_base: int) -> dict[str, Any]:
    m = 10
    q = signature._interaction_basis(3, antisymmetric=False)
    W = np.vstack([_unit_vec(q @ np.random.default_rng(seed_base + k).standard_normal(q.shape[1])) for k in range(m)])
    p0 = _indep_base_probs((0.30, 0.20, 0.20, 0.30), 3)
    rng = np.random.default_rng(seed_base + 100)
    holm_fwer = unadj_fwer = 0
    for _ in range(n_rep):
        cx = rng.multinomial(1500, p0, size=30).astype(np.float64)
        cy = rng.multinomial(1500, p0, size=30).astype(np.float64)
        ps = [float(2.0 * sp_stats.t.sf(abs(signature._jackknife_theta_and_se(W[k], cx, cy, "contrast")[0] / signature._jackknife_theta_and_se(W[k], cx, cy, "contrast")[1]), df=signature._jackknife_theta_and_se(W[k], cx, cy, "contrast")[2])) for k in range(m)]
        if float(np.min(signature._holm_adjust(ps))) <= 0.05:
            holm_fwer += 1
        if float(np.min(ps)) <= 0.05:
            unadj_fwer += 1
    hlo, hhi = _clopper_pearson(holm_fwer, n_rep)
    ulo, uhi = _clopper_pearson(unadj_fwer, n_rep)
    return {"name": "case6_multi_signature_fwer_M10", "n_rep": n_rep, "holm_fwer_k": holm_fwer, "holm_cp95": [hlo, hhi], "flawed_unadj_best_k": unadj_fwer, "flawed_unadj_cp95": [ulo, uhi], "passed": bool(hhi <= 0.07 and ulo > 0.10)}


def _run_case7_sparse(n_rep: int, seed_base: int) -> dict[str, Any]:
    px = _indep_base_probs((0.48, 0.42, 0.05, 0.05), 3)
    py = _indep_base_probs((0.25, 0.25, 0.25, 0.25), 3)
    n_tot = 20.0 * 40.0
    w = _unit_vec(_center(np.log(n_tot * px + 0.5) - np.log(n_tot * py + 0.5), 3))
    rng = np.random.default_rng(seed_base + 1)
    n_untested = flawed = 0
    for _ in range(n_rep):
        cx = rng.multinomial(40, px, size=20).astype(np.float64)
        cy = rng.multinomial(40, py, size=20).astype(np.float64)
        if np.any(cx.sum(0) < 15) or np.any(cy.sum(0) < 15):
            n_untested += 1
        th, se, df, _ = signature._jackknife_theta_and_se(w, cx + 0.5 / 20.0, cy + 0.5 / 20.0, "contrast")
        if 2.0 * sp_stats.t.sf(abs(th / se), df=df) <= 0.05:
            flawed += 1
    flo, fhi = _clopper_pearson(flawed, n_rep)
    return {
        "name": "case7_sparse_support_vs_pseudocount_worst_dir",
        "note": "w aligned with deterministic +0.5 pseudocount distortion (worst direction, Auditor D-6).",
        "n_rep": n_rep, "n_untested": n_untested,
        "flawed_pseudocount_rej": flawed, "flawed_cp95": [flo, fhi],
        "passed": bool(n_untested == n_rep and flo > 0.10),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-rep", type=int, default=1000)
    parser.add_argument("--seed-base", type=int, default=700000)
    parser.add_argument("--only-omnibus-excess", action="store_true", help="Run only the v2 _target_excess_omnibus_wb null panel (Run #5b addendum).")
    args = parser.parse_args()

    t0 = time.perf_counter()
    n_rep = int(args.n_rep)
    sb = int(args.seed_base)
    mc = signature.DEFAULT_MIN_CELL_COUNT
    ms = signature.DEFAULT_MAX_UNIT_SHARE
    n_workers = min(10, max(1, (os.cpu_count() or 4) // 2))

    if args.only_omnibus_excess:
        omni = _run_omnibus_null(n_rep, sb, n_workers=n_workers)
        out_p = RESULTS_PATH.parent / "validate_signature_omnibus_excess.json"
        payload = {
            "experiment": "signature_excess_omnibus_null_addendum",
            "status": "PASS" if omni["passed"] else "FAIL",
            "schema_version": signature.SIGNATURE_SCHEMA_VERSION,
            "seed_base": sb,
            "n_rep": n_rep,
            "git_commit": _git_commit(),
            "git_dirty": _git_dirty(),
            "kernel_sha256": _kernel_sha256(),
            "platform": platform.platform(),
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "elapsed_sec": round(time.perf_counter() - t0, 3),
            "check": omni,
        }
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(_sanitize(payload), indent=2, allow_nan=False), encoding="utf-8")
        print(f"Wrote {out_p} ({payload['status']}, {payload['elapsed_sec']}s)")
        for r in omni["rows"]:
            print(f"  {r['kind']}: {r['rej']}/{r['n_tested']} = {r['size']:.4f} {r['cp95']} passed={r['passed']}")
        return

    p_low_x = _indep_base_probs((0.40, 0.15, 0.15, 0.30), 3)
    p_low_y = _indep_base_probs((0.20, 0.30, 0.30, 0.20), 3)
    q3 = signature._interaction_basis(3, antisymmetric=False)
    w_r3_null = _unit_vec(q3 @ np.random.default_rng(sb + 10).standard_normal(q3.shape[1]))
    w_raw_r3 = _unit_vec(np.log(p_low_x) - np.log(p_low_y))
    u_orth_r3 = _orthogonal_unit_dir(w_r3_null, 3, False, sb + 11)
    p_base3 = _indep_base_probs((0.25, 0.25, 0.25, 0.25), 3)
    p_orth_x = _tilted_probs(p_base3, 0.8 * u_orth_r3)
    m4g = Mask((0, 1, 3, 4))
    q4 = signature._interaction_basis(4, antisymmetric=False)
    w_r4_null = _unit_vec(q4 @ np.random.default_rng(sb + 12).standard_normal(q4.shape[1]))
    u_orth_r4 = _orthogonal_unit_dir(w_r4_null, 4, False, sb + 13)
    p_base4 = _indep_base_probs((0.28, 0.22, 0.22, 0.28), 4)
    p_orth4_x = _tilted_probs(p_base4, 0.6 * u_orth_r4)
    sizes_unequal = np.array([7000, 6000, 4500, 3500, 2500] + [500] * 15, dtype=np.int64)
    sizes_eq30 = np.full(30, 1500, dtype=np.int64)
    sizes_eq40_r4 = np.full(40, 3000, dtype=np.int64)

    mult_jobs = [
        {"name": "case1_r3_lower_order_shift_vs_uncentred_source", "order": 3, "mask": (0, 1, 2), "target_kind": "contrast", "n_rep": n_rep, "seed": sb + 1000, "px": p_low_x, "py": p_low_y, "w": w_r3_null, "w_raw": w_raw_r3, "sizes_x": sizes_eq30, "sizes_y": sizes_eq30, "min_cell_count": mc, "max_unit_share": ms, "flawed_raw": True},
        {"name": "case2_r3_strong_orthogonal_vs_omnibus", "order": 3, "mask": (0, 1, 2), "target_kind": "contrast", "n_rep": n_rep, "seed": sb + 2000, "px": p_orth_x, "py": p_base3, "w": w_r3_null, "sizes_x": sizes_eq30, "sizes_y": sizes_eq30, "min_cell_count": mc, "max_unit_share": ms, "flawed_omni": True},
        {"name": "case2b_r4_gapped_strong_orthogonal", "order": 4, "mask": m4g.positions, "target_kind": "contrast", "n_rep": n_rep, "seed": sb + 3000, "px": p_orth4_x, "py": p_base4, "w": w_r4_null, "sizes_x": sizes_eq40_r4, "sizes_y": sizes_eq40_r4, "min_cell_count": mc, "max_unit_share": ms, "flawed_omni": True},
        {"name": "case4a_r3_very_unequal_units_vs_indep", "order": 3, "mask": (0, 1, 2), "target_kind": "contrast", "n_rep": n_rep, "seed": sb + 4000, "px": p_base3, "py": p_base3, "w": w_r3_null, "sizes_x": sizes_unequal, "sizes_y": sizes_unequal, "min_cell_count": mc, "max_unit_share": ms, "flawed_indep": True, "overdisp_dirichlet": 120.0},
    ]
    overlap_jobs = [
        {"name": "overlap_r3_contig_single_strand_null", "mask": (0, 1, 2), "strand_mode": "single", "target_kind": "strand", "n_rep": n_rep, "seed": sb + 5000, "n_units": 30, "unit_len": 1500, "min_cell_count": mc},
        {"name": "overlap_r3_gapped_both_strand_state_null", "mask": (0, 1, 3), "strand_mode": "both", "target_kind": "state", "n_rep": n_rep, "seed": sb + 6000, "n_units": 30, "unit_len": 1500, "min_cell_count": mc},
        {"name": "overlap_r4_contig_both_contrast_null", "mask": (0, 1, 2, 3), "strand_mode": "both", "target_kind": "contrast", "n_rep": n_rep, "seed": sb + 6500, "n_units": 25, "unit_len": 2500, "min_cell_count": mc},
    ]

    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        mult_res = list(pool.map(_run_null_multinomial_setting, mult_jobs))
        ov_res = list(pool.map(_run_overlapping_markov_null, overlap_jobs))

    print("[panel] running DMK-S29 windowed composition correction...", flush=True)
    s29 = _run_dmk_s29_panel(n_rep, sb, n_workers)
    print(f"[panel] DMK-S29 done: passed={s29['passed']}", flush=True)

    print("[panel] running DMK-S31 shared units...", flush=True)
    s31 = _run_dmk_s31_shared_units(n_rep, sb)
    print(f"[panel] DMK-S31 done: passed={s31['passed']}", flush=True)

    print("[panel] running DMK-S33 reproducibility cosine LCL...", flush=True)
    s33 = _run_dmk_s33_panel(n_rep, sb, n_workers)
    print(f"[panel] DMK-S33 done: passed={s33['passed']}", flush=True)

    print("[panel] running Case 8 replaced + omnibus null...", flush=True)
    case8 = _run_case8_replaced(n_rep, sb + 12000)
    omni = _run_omnibus_null(n_rep, sb + 13000, n_workers=n_workers)

    case3 = _run_case3_aligned_reversed_power(n_rep, sb + 7000)
    case4b = _run_case4b_dominant(sb + 8000)
    case5 = _run_case5_dup_invariance(n_rep, sb + 9000)
    case6 = _run_case6_multi_sig_holm(n_rep, sb + 10000)
    case7 = _run_case7_sparse(n_rep, sb + 11000)

    all_checks = mult_res + ov_res + [case3, case4b, case5, case6, case7, s29, s31, s33, case8, omni]
    overall_pass = all(bool(c.get("passed", False)) for c in all_checks)
    payload = {
        "experiment": "signature_project_validation_panel_v2",
        "status": "PASS" if overall_pass else "FAIL",
        "schema_version": signature.SIGNATURE_SCHEMA_VERSION,
        "seed_base": sb,
        "n_rep": n_rep,
        "git_commit": _git_commit(),
        "git_dirty": _git_dirty(),
        "kernel_sha256": _kernel_sha256(),
        "platform": platform.platform(),
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "checks": all_checks,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(_sanitize(payload), indent=2, allow_nan=False), encoding="utf-8")
    print(f"Wrote {RESULTS_PATH} ({payload['status']}, {payload['elapsed_sec']}s)")
    for c in all_checks:
        print(f"  {c['name']}: passed={c['passed']}")


if __name__ == "__main__":
    main()
