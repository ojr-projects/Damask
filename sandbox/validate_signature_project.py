"""Validation panel for damask.signature (SIGNATURE_TRANSFER_PLAN.md §7 step 1, Handoff B4).

Synthetic data ONLY (zero real sequences, zero hold-out chromosomes).
Computes exact population top-order vectors ``u_pop`` analytically from each
generating model (exact cell distribution for independent/tilted windows; exact
stationary Markov-2 eigenvector for overlapping long sequences), then sets:
  - ``w`` strictly orthogonal to ``u_pop`` (so ``theta_true == 0`` exactly) for nulls,
  - ``w`` at an exact chosen angle / amplitude for aligned and reversed power+coverage.

Covers all 8 cases and all 8 flawed comparisons across r=3 and r=4, contiguous
and gapped masks, single and both strands, and separate short vs overlapping long
sequences. Writes strict RFC-8259 JSON to ``sandbox/results/validate_signature_project.json``
stamped with ``git_commit`` and ``git_dirty``.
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

from damask import io, ipf, signature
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
# Exact analytical population distributions & subspace vectors
# ---------------------------------------------------------------------------
def _center(v: np.ndarray, order: int) -> np.ndarray:
    return ipf.top_interaction(v.reshape((ALPHABET_SIZE,) * order)).ravel()


def _anti(v: np.ndarray, order: int) -> np.ndarray:
    rc = build_rc_word_perm(order)
    return 0.5 * (v - v[rc])


def _unit_vec(v: np.ndarray) -> np.ndarray:
    return v / float(np.linalg.norm(v))


def _orthogonal_unit_dir(u_pop: np.ndarray, order: int, antisymmetric: bool, seed: int) -> np.ndarray:
    """Return an exact unit vector ``w`` in V_r (or V_r^-) strictly orthogonal to ``u_pop``."""
    q = signature._interaction_basis(order, antisymmetric)
    u_q = u_pop @ q
    un = float(np.linalg.norm(u_q))
    rng = np.random.default_rng(seed)
    z = rng.standard_normal(q.shape[1])
    if un > 1e-12:
        ehat = u_q / un
        z = z - float(np.dot(z, ehat)) * ehat
    w = q @ z
    return _unit_vec(w)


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


def _markov2_stationary_and_mask_prob(
    trans_16x4: np.ndarray,
    mask: Mask,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact stationary 16-state dinuc dist and exact mask word probability for Markov-2."""
    # Transition matrix M on pairs (a, b) -> (b, c).
    M = np.zeros((16, 16), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            s0 = a * 4 + b
            for c in range(4):
                s1 = b * 4 + c
                M[s0, s1] = trans_16x4[s0, c]
    vals, vecs = np.linalg.eig(M.T)
    idx = int(np.argmin(np.abs(vals - 1.0)))
    pi2 = np.real(vecs[:, idx])
    if float(pi2.sum()) < 0.0:
        pi2 = -pi2
    pi2 = np.maximum(pi2, 0.0)
    pi2_sum = float(pi2.sum())
    if not (math.isfinite(pi2_sum) and pi2_sum > 0.0):
        raise ValueError(f"Failed to normalize stationary Markov-2 eigenvector: sum={pi2_sum}")
    pi2 /= pi2_sum

    # Exact distribution of length span window (for span <= 5).
    span = mask.span
    if span == 3:
        p_win = (pi2[:, None] * trans_16x4).reshape(4, 4, 4)
    elif span == 4:
        p_win = np.zeros((4, 4, 4, 4), dtype=np.float64)
        for a in range(4):
            for b in range(4):
                pab = pi2[a * 4 + b]
                for c in range(4):
                    pabc = pab * trans_16x4[a * 4 + b, c]
                    p_win[a, b, c, :] = pabc * trans_16x4[b * 4 + c, :]
    elif span == 5:
        p_win = np.zeros((4, 4, 4, 4, 4), dtype=np.float64)
        for a in range(4):
            for b in range(4):
                pab = pi2[a * 4 + b]
                for c in range(4):
                    pabc = pab * trans_16x4[a * 4 + b, c]
                    for d in range(4):
                        pabcd = pabc * trans_16x4[b * 4 + c, d]
                        p_win[a, b, c, d, :] = pabcd * trans_16x4[c * 4 + d, :]
    else:
        raise ValueError(f"Unsupported span={span}")
    drop = tuple(ax for ax in range(span) if ax not in mask.positions)
    p_mask = p_win.sum(axis=drop).ravel() if drop else p_win.ravel()
    return pi2, p_mask / float(p_mask.sum())


def _sample_markov2_seqs(
    trans_16x4: np.ndarray,
    pi2: np.ndarray,
    n_units: int,
    unit_lengths: np.ndarray,
    rng: np.random.Generator,
) -> list[np.ndarray]:
    cdf_pi2 = np.cumsum(pi2)
    cdf_pi2[-1] = 1.0
    cdf_t = np.cumsum(trans_16x4, axis=1)
    cdf_t[:, -1] = 1.0
    seqs: list[np.ndarray] = []
    for g in range(n_units):
        L = int(unit_lengths[g])
        arr = np.empty(L, dtype=np.uint8)
        s0 = int(np.searchsorted(cdf_pi2, rng.random()))
        arr[0] = s0 >> 2
        arr[1] = s0 & 3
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


def _build_tilted_markov2(u_amp: float, order: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Build stationary Markov-2 transition matrix with non-zero top-order structure."""
    rng = np.random.default_rng(seed)
    q = signature._interaction_basis(3, antisymmetric=False)
    d = _unit_vec(q @ rng.standard_normal(q.shape[1]))
    p0 = _indep_base_probs((0.30, 0.20, 0.20, 0.30), 3)
    pt = _tilted_probs(p0, u_amp * d).reshape(16, 4)
    trans = pt / pt.sum(axis=1, keepdims=True)
    return trans, d


def _raw_uncentred_test_p(w: np.ndarray, c_x: np.ndarray, c_y: np.ndarray) -> float:
    """Flawed comparison 1: project onto RAW uncentred log(p_X) - log(p_Y) without P_r."""
    t_x = c_x.sum(axis=0)
    t_y = c_y.sum(axis=0)
    theta = float(np.dot(w, np.log(t_x / t_x.sum()) - np.log(t_y / t_y.sum())))
    lx = (np.log((t_x[None, :] - c_x) / (t_x.sum() - c_x.sum(axis=1, keepdims=True)))) @ w
    ly = (-np.log((t_y[None, :] - c_y) / (t_y.sum() - c_y.sum(axis=1, keepdims=True)))) @ w
    lx_c = lx - lx.mean()
    ly_c = ly - ly.mean()
    vx = float(np.dot(lx_c, lx_c))
    vy = float(np.dot(ly_c, ly_c))
    se = math.sqrt(max(vx + vy, 1e-30))
    df = signature._satterthwaite_df_from_shares(c_x.sum(axis=1))
    return float(2.0 * sp_stats.t.sf(abs(theta / se), df=df))


def _naive_window_indep_p(w: np.ndarray, c_x: np.ndarray, c_y: np.ndarray | None, kind: str) -> float:
    """Flawed comparison 4: treat every window/word as an independent multinomial draw."""
    t_x = c_x.sum(axis=0)
    # Delta-method variance of w^T log(T) under multinomial(N, p) is sum_c w_c^2 / T_c (since sum w = 0).
    if kind == "state":
        u = _center(np.log(t_x), int(round(math.log(w.size, 4))))
        theta = float(np.dot(w, u))
        se = math.sqrt(float(np.sum((w * w) / t_x)))
    else:
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        u = _center(np.log(t_x) - np.log(t_y), int(round(math.log(w.size, 4))))
        theta = float(np.dot(w, u))
        se = math.sqrt(float(np.sum((w * w) * (1.0 / t_x + 1.0 / t_y))))
    return float(2.0 * sp_stats.norm.sf(abs(theta / max(se, 1e-30))))


# ---------------------------------------------------------------------------
# Panel workers (each runs independent replicates from its own seed offset)
# ---------------------------------------------------------------------------
def _run_null_multinomial_setting(args: dict[str, Any]) -> dict[str, Any]:
    name = args["name"]
    order = int(args["order"])
    mask = Mask(tuple(args["mask"]))
    n_rep = int(args["n_rep"])
    seed = int(args["seed"])
    target_kind = args["target_kind"]
    px = np.asarray(args["px"], dtype=np.float64)
    py = None if args["py"] is None else np.asarray(args["py"], dtype=np.float64)
    w = np.asarray(args["w"], dtype=np.float64)
    sizes_x = np.asarray(args["sizes_x"], dtype=np.int64)
    sizes_y = None if args["sizes_y"] is None else np.asarray(args["sizes_y"], dtype=np.int64)
    min_cell = int(args["min_cell_count"])
    max_share = float(args["max_unit_share"])
    do_flawed_raw = bool(args.get("flawed_raw", False))
    do_flawed_raw_w = None if not do_flawed_raw else np.asarray(args["w_raw"], dtype=np.float64)
    do_flawed_indep = bool(args.get("flawed_indep", False))
    do_flawed_overdisp = float(args.get("overdisp_dirichlet", 0.0))
    flawed_omni = bool(args.get("flawed_omni", False))

    rng = np.random.default_rng(seed)
    n_tested = 0
    n_untested = 0
    untested_reasons: dict[str, int] = {}
    rej = 0
    cov = 0
    flawed_rej = 0
    omni_rej = 0
    alpha = 0.05

    for rep_i in range(n_rep):
        if do_flawed_overdisp > 0.0:
            # Each unit draws its own random top-order/lower-order vector around px/py -> cluster correlation!
            ax = do_flawed_overdisp * px
            cx = np.vstack([rng.multinomial(int(sz), rng.dirichlet(ax)) for sz in sizes_x]).astype(np.float64)
            if py is not None and sizes_y is not None:
                ay = do_flawed_overdisp * py
                cy = np.vstack([rng.multinomial(int(sz), rng.dirichlet(ay)) for sz in sizes_y]).astype(np.float64)
            else:
                cy = None
        else:
            cx = np.vstack([rng.multinomial(int(sz), px) for sz in sizes_x]).astype(np.float64)
            cy = None if (py is None or sizes_y is None) else np.vstack([rng.multinomial(int(sz), py) for sz in sizes_y]).astype(np.float64)

        tx = cx.sum(axis=0)
        ty = None if cy is None else cy.sum(axis=0)
        sparse = bool(np.any(tx < min_cell)) or (ty is not None and bool(np.any(ty < min_cell)))
        loo_ok = bool(np.all((tx[None, :] - cx) > 0.0)) and (cy is None or bool(np.all((ty[None, :] - cy) > 0.0)))
        if sparse or not loo_ok:
            n_untested += 1
            untested_reasons["sparse_support"] = untested_reasons.get("sparse_support", 0) + 1
            continue
        nx, ex, sx = signature._unit_stats(cx)
        if target_kind == "contrast" and cy is not None:
            ny, ey, sy = signature._unit_stats(cy)
            nu, eu, smax = min(nx, ny), min(ex, ey), max(sx, sy)
        else:
            nu, eu, smax = nx, ex, sx
        if smax > max_share:
            n_untested += 1
            untested_reasons["dominant_unit"] = untested_reasons.get("dominant_unit", 0) + 1
            continue
        if nu < signature.DEFAULT_MIN_UNITS or eu < signature.DEFAULT_MIN_EFFECTIVE_UNITS:
            n_untested += 1
            untested_reasons["insufficient_effective_units"] = untested_reasons.get("insufficient_effective_units", 0) + 1
            continue

        n_tested += 1
        th, se, df, _ = signature._jackknife_theta_and_se(w, cx, cy, target_kind)
        t_stat = th / se
        p = float(2.0 * sp_stats.t.sf(abs(t_stat), df=df))
        tcrit = float(sp_stats.t.isf(0.5 * alpha, df=df))
        if p <= alpha:
            rej += 1
        if (th - tcrit * se) <= 0.0 <= (th + tcrit * se):
            cov += 1

        if do_flawed_raw and cy is not None and do_flawed_raw_w is not None:
            if _raw_uncentred_test_p(do_flawed_raw_w, cx, cy) <= alpha:
                flawed_rej += 1
        if do_flawed_indep:
            if _naive_window_indep_p(w, cx, cy, target_kind) <= alpha:
                flawed_rej += 1
        if flawed_omni:
            # Evaluate the REAL studentized Rademacher WB omnibus test (not a chi2 proxy).
            _, p_om = signature._target_omnibus_wb(
                cx, cy, order, target_kind, antisymmetric=False, n_boot=99, seed=seed + 100_000 + rep_i
            )
            if math.isfinite(p_om) and p_om <= alpha:
                omni_rej += 1

    cp_lo, cp_hi = _clopper_pearson(rej, n_tested)
    cov_lo, cov_hi = _clopper_pearson(cov, n_tested)
    out: dict[str, Any] = {
        "name": name,
        "order": order,
        "mask": list(mask.positions),
        "target_kind": target_kind,
        "n_rep": n_rep,
        "n_tested": n_tested,
        "n_untested": n_untested,
        "untested_reasons": untested_reasons,
        "rej": rej,
        "size": rej / n_tested if n_tested else float("nan"),
        "size_cp95": [cp_lo, cp_hi],
        "cov": cov,
        "coverage": cov / n_tested if n_tested else float("nan"),
        "cov_cp95": [cov_lo, cov_hi],
        "passed": bool(n_tested >= 1800 and cp_hi <= 0.07 and cov_lo >= 0.93),
    }
    if do_flawed_raw or do_flawed_indep:
        flo, fhi = _clopper_pearson(flawed_rej, n_tested)
        out["flawed_rej"] = flawed_rej
        out["flawed_rate"] = flawed_rej / n_tested if n_tested else float("nan")
        out["flawed_cp95"] = [flo, fhi]
        out["flawed_failed_clearly"] = bool(flo > 0.10)
    if flawed_omni:
        olo, ohi = _clopper_pearson(omni_rej, n_tested)
        out["flawed_omni_rej"] = omni_rej
        out["flawed_omni_rate"] = omni_rej / n_tested if n_tested else float("nan")
        out["flawed_omni_cp95"] = [olo, ohi]
        out["flawed_failed_clearly"] = bool(olo > 0.10)
    return out


def _run_overlapping_markov_null(args: dict[str, Any]) -> dict[str, Any]:
    """Null setting on genuine overlapping long sequences (Markov-2, contiguous or gapped, single or both)."""
    name = args["name"]
    mask = Mask(tuple(args["mask"]))
    strand_mode = args["strand_mode"]
    target_kind = args["target_kind"]
    n_rep = int(args["n_rep"])
    seed = int(args["seed"])
    n_units = int(args["n_units"])
    unit_len = int(args["unit_len"])
    min_cell = int(args["min_cell_count"])

    trans, _ = _build_tilted_markov2(0.5, 3, seed=seed - 1)
    pi2, p_fwd = _markov2_stationary_and_mask_prob(trans, mask)
    rc_perm = build_rc_word_perm(mask.order)
    if target_kind == "contrast":
        # Identical stationary model in X and Y => u_pop = 0 identically (theta_true == 0 for every w in V_r).
        q_c = signature._interaction_basis(mask.order, antisymmetric=False)
        w = _unit_vec(q_c @ np.random.default_rng(seed + 7).standard_normal(q_c.shape[1]))
    elif strand_mode == "both":
        _, p_mir = _markov2_stationary_and_mask_prob(trans, mask.mirror())
        p_pop = 0.5 * (p_fwd + p_mir[rc_perm])
        u_pop = _center(np.log(p_pop), mask.order)
        w = _orthogonal_unit_dir(u_pop, mask.order, antisymmetric=False, seed=seed + 7)
    elif target_kind == "strand":
        u_pop = _center(np.log(p_fwd) - np.log(p_fwd[rc_perm]), mask.order)
        w = _orthogonal_unit_dir(u_pop, mask.order, antisymmetric=True, seed=seed + 7)
    else:
        u_pop = _center(np.log(p_fwd), mask.order)
        w = _orthogonal_unit_dir(u_pop, mask.order, antisymmetric=False, seed=seed + 7)

    rng = np.random.default_rng(seed)
    lens = np.full(n_units, unit_len, dtype=np.int64)
    n_tested = 0
    n_untested = 0
    rej = 0
    cov = 0
    flawed_indep_rej = 0
    alpha = 0.05

    for _ in range(n_rep):
        seqs = _sample_markov2_seqs(trans, pi2, n_units, lens, rng)
        corp = io.corpus_from_sequences(seqs, strand_mode=strand_mode)
        if target_kind == "contrast":
            # Build a balanced two-class overlapping-sequence corpus from the same stationary model.
            seqs_y = _sample_markov2_seqs(trans, pi2, n_units, lens, rng)
            corp_y = io.corpus_from_sequences(seqs_y, strand_mode=strand_mode)
            cx, _, _ = signature._count_unit_matrices(corp, mask, kind="state")
            cy, _, _ = signature._count_unit_matrices(corp_y, mask, kind="state")
        else:
            cx, cy, _ = signature._count_unit_matrices(corp, mask, kind=target_kind)
        tx = cx.sum(axis=0)
        ty = None if cy is None else cy.sum(axis=0)
        sparse = bool(np.any(tx < min_cell)) or (ty is not None and bool(np.any(ty < min_cell)))
        loo_ok = bool(np.all((tx[None, :] - cx) > 0.0)) and (cy is None or bool(np.all((ty[None, :] - cy) > 0.0)))
        if sparse or not loo_ok:
            n_untested += 1
            continue
        n_tested += 1
        th, se, df, _ = signature._jackknife_theta_and_se(w, cx, cy, target_kind)
        t_stat = th / se
        p = float(2.0 * sp_stats.t.sf(abs(t_stat), df=df))
        tcrit = float(sp_stats.t.isf(0.5 * alpha, df=df))
        if p <= alpha:
            rej += 1
        if (th - tcrit * se) <= 0.0 <= (th + tcrit * se):
            cov += 1
        if target_kind != "strand":
            if _naive_window_indep_p(w, cx, cy, target_kind) <= alpha:
                flawed_indep_rej += 1

    cp_lo, cp_hi = _clopper_pearson(rej, n_tested)
    cov_lo, cov_hi = _clopper_pearson(cov, n_tested)
    out = {
        "name": name,
        "order": mask.order,
        "mask": list(mask.positions),
        "strand_mode": strand_mode,
        "target_kind": target_kind,
        "n_rep": n_rep,
        "n_tested": n_tested,
        "n_untested": n_untested,
        "rej": rej,
        "size": rej / n_tested if n_tested else float("nan"),
        "size_cp95": [cp_lo, cp_hi],
        "cov": cov,
        "coverage": cov / n_tested if n_tested else float("nan"),
        "cov_cp95": [cov_lo, cov_hi],
        "passed": bool(n_tested >= 1800 and cp_hi <= 0.07 and cov_lo >= 0.93),
    }
    if target_kind != "strand":
        flo, fhi = _clopper_pearson(flawed_indep_rej, n_tested)
        out["flawed_indep_rej"] = flawed_indep_rej
        out["flawed_indep_rate"] = flawed_indep_rej / n_tested if n_tested else float("nan")
        out["flawed_indep_cp95"] = [flo, fhi]
    return out


def _run_case3_aligned_reversed_power(n_rep: int, seed_base: int) -> dict[str, Any]:
    """Case 3: weak aligned and weak reversed effects (sign accuracy, coverage, power curve) vs unsigned."""
    m3 = Mask((0, 1, 2))
    q = signature._interaction_basis(3, antisymmetric=False)
    rng0 = np.random.default_rng(seed_base)
    w = _unit_vec(q @ rng0.standard_normal(q.shape[1]))
    p0 = _indep_base_probs((0.30, 0.20, 0.20, 0.30), 3)
    sizes = np.full(40, 2000, dtype=np.int64)
    results = []
    alpha = 0.05
    for theta_true in (-0.30, -0.15, 0.0, 0.15, 0.30):
        px = _tilted_probs(p0, theta_true * w)
        py = p0
        rng = np.random.default_rng(seed_base + int(round((theta_true + 1.0) * 1000)))
        rej = 0
        cov = 0
        right_sign = 0
        sig_right_sign = 0
        unsigned_confuses_sign = 0
        for _ in range(n_rep):
            cx = np.vstack([rng.multinomial(int(s), px) for s in sizes]).astype(np.float64)
            cy = np.vstack([rng.multinomial(int(s), py) for s in sizes]).astype(np.float64)
            th, se, df, _ = signature._jackknife_theta_and_se(w, cx, cy, "contrast")
            t_stat = th / se
            p = float(2.0 * sp_stats.t.sf(abs(t_stat), df=df))
            tc = float(sp_stats.t.isf(0.5 * alpha, df=df))
            if (th - tc * se) <= theta_true <= (th + tc * se):
                cov += 1
            if p <= alpha:
                rej += 1
                if theta_true != 0.0 and (th * theta_true > 0.0):
                    sig_right_sign += 1
                if theta_true < 0.0:
                    # Unsigned statistic reports positive |theta|, cannot distinguish reversed from aligned.
                    unsigned_confuses_sign += 1
            if theta_true != 0.0 and (th * theta_true > 0.0):
                right_sign += 1
        clo, chi = _clopper_pearson(cov, n_rep)
        rlo, rhi = _clopper_pearson(rej, n_rep)
        results.append({
            "theta_true": theta_true,
            "n_rep": n_rep,
            "power_or_size": rej / n_rep,
            "power_cp95": [rlo, rhi],
            "coverage": cov / n_rep,
            "cov_cp95": [clo, chi],
            "sign_accuracy_all": right_sign / n_rep if theta_true != 0.0 else None,
            "sign_accuracy_sig": sig_right_sign / rej if (theta_true != 0.0 and rej > 0) else None,
            "flawed_unsigned_reversed_missed": unsigned_confuses_sign if theta_true < 0.0 else 0,
        })
    passed = all(r["cov_cp95"][0] >= 0.93 for r in results) and results[0]["flawed_unsigned_reversed_missed"] > int(0.5 * n_rep)
    return {"name": "case3_aligned_reversed_power_and_coverage", "rows": results, "passed": passed}


def _run_case5_strand_and_dup_invariance(n_rep: int, seed_base: int) -> dict[str, Any]:
    """Case 5: exact invariance under paired strand/dup unit_ids vs flawed naive unpairing."""
    m3 = Mask((0, 1, 2))
    rng = np.random.default_rng(seed_base)
    base_seqs = []
    for _ in range(25):
        b = rng.integers(0, 4, size=800, dtype=np.uint8)
        for _ in range(30):
            p = int(rng.integers(0, 800 - 3))
            b[p : p + 3] = [3, 2, 2]
        base_seqs.append(b)
    c_base = io.corpus_from_sequences(base_seqs, strand_mode="single")
    src = signature.build_signature(c_base, [m3], name="src5", kind="strand", n_decoys=10, seed=seed_base)
    r_base = signature.project_signature(src, c_base, target_kind="strand", n_random_decoys=50, n_omnibus_boot=199, seed=seed_base)[0]

    # Duplicate each unit 4x with shared unit_ids -> exact invariance.
    dup_seqs = base_seqs * 4
    dup_uids = [i for _ in range(4) for i in range(25)]
    c_dup = io.corpus_from_sequences(dup_seqs, strand_mode="single")
    r_dup = signature.project_signature(src, c_dup, target_kind="strand", unit_ids=dup_uids, n_random_decoys=50, n_omnibus_boot=199, seed=seed_base)[0]
    exact_match = (
        r_base.status == "tested"
        and r_dup.status == "tested"
        and r_base.n_units == r_dup.n_units == 25
        and math.isclose(r_base.theta, r_dup.theta, rel_tol=1e-12, abs_tol=1e-12)
        and math.isclose(r_base.se_theta, r_dup.se_theta, rel_tol=1e-12, abs_tol=1e-12)
        and math.isclose(r_base.p_value, r_dup.p_value, rel_tol=1e-12, abs_tol=1e-12)
    )

    # Flawed comparison: treat 4x duplicated copies as independent units (null size check, n_rep runs).
    w = signature._normalize(src.entries[0].antisymmetric_vector)[0]
    p_null = np.full(64, 1.0 / 64.0)
    flawed_fp = 0
    paired_fp = 0
    rng2 = np.random.default_rng(seed_base + 55)
    for _ in range(n_rep):
        cf_base = np.vstack([rng2.multinomial(800, p_null) for _ in range(25)]).astype(np.float64)
        cr_base = cf_base[:, build_rc_word_perm(3)]
        th_p, se_p, df_p, _ = signature._jackknife_theta_and_se(w, cf_base, cr_base, "strand")
        if 2.0 * sp_stats.t.sf(abs(th_p / se_p), df=df_p) <= 0.05:
            paired_fp += 1
        # Flawed: treat 4 copies of each unit as 100 independent units!
        cf_dup = np.vstack([cf_base] * 4)
        cr_dup = np.vstack([cr_base] * 4)
        th_f, se_f, df_f, _ = signature._jackknife_theta_and_se(w, cf_dup, cr_dup, "strand")
        if 2.0 * sp_stats.t.sf(abs(th_f / se_f), df=df_f) <= 0.05:
            flawed_fp += 1
    flo, fhi = _clopper_pearson(flawed_fp, n_rep)
    plo, phi = _clopper_pearson(paired_fp, n_rep)
    return {
        "name": "case5_strand_and_dup_invariance",
        "exact_invariance_4x_dup": exact_match,
        "paired_null_fp": paired_fp,
        "paired_null_n": n_rep,
        "paired_null_cp95": [plo, phi],
        "flawed_unpaired_dup_fp": flawed_fp,
        "flawed_unpaired_dup_cp95": [flo, fhi],
        "flawed_failed_clearly": bool(flo > 0.10),
        "passed": bool(exact_match and phi <= 0.07 and flo > 0.10),
    }


def _run_case6_multi_signature_fwer(n_rep: int, seed_base: int) -> dict[str, Any]:
    """Case 6: M=10 signatures on a null target: Holm FWER vs flawed reporting best unadjusted."""
    m = 10
    q = signature._interaction_basis(3, antisymmetric=False)
    rng0 = np.random.default_rng(seed_base)
    W = np.vstack([_unit_vec(q @ rng0.standard_normal(q.shape[1])) for _ in range(m)])
    p0 = _indep_base_probs((0.30, 0.20, 0.20, 0.30), 3)
    sizes = np.full(30, 1500, dtype=np.int64)
    rng = np.random.default_rng(seed_base + 1)
    holm_fwer = 0
    unadj_fwer = 0
    for _ in range(n_rep):
        cx = np.vstack([rng.multinomial(int(s), p0) for s in sizes]).astype(np.float64)
        cy = np.vstack([rng.multinomial(int(s), p0) for s in sizes]).astype(np.float64)
        ps = []
        for k in range(m):
            th, se, df, _ = signature._jackknife_theta_and_se(W[k], cx, cy, "contrast")
            ps.append(float(2.0 * sp_stats.t.sf(abs(th / se), df=df)))
        padj = signature._holm_adjust(ps)
        if float(np.min(padj)) <= 0.05:
            holm_fwer += 1
        if float(np.min(ps)) <= 0.05:
            unadj_fwer += 1
    hlo, hhi = _clopper_pearson(holm_fwer, n_rep)
    ulo, uhi = _clopper_pearson(unadj_fwer, n_rep)
    return {
        "name": "case6_multi_signature_fwer_M10",
        "n_signatures": m,
        "n_rep": n_rep,
        "holm_fwer_k": holm_fwer,
        "holm_fwer_rate": holm_fwer / n_rep,
        "holm_cp95": [hlo, hhi],
        "flawed_unadj_best_k": unadj_fwer,
        "flawed_unadj_best_rate": unadj_fwer / n_rep,
        "flawed_unadj_cp95": [ulo, uhi],
        "flawed_failed_clearly": bool(ulo > 0.10),
        "passed": bool(hhi <= 0.07 and ulo > 0.10),
    }


def _run_case7_sparse_support(n_rep: int, seed_base: int) -> dict[str, Any]:
    """Case 7: sparse support returns untested vs flawed pseudocount-and-proceed (bias/inflation)."""
    # Strongly skewed composition so rare words (e.g. GGG) hit zero frequently,
    # while BOTH px and py are independent so true u_pop == 0 and theta_true == 0 for EVERY w in V_3!
    px = _indep_base_probs((0.48, 0.42, 0.05, 0.05), 3)
    py = _indep_base_probs((0.25, 0.25, 0.25, 0.25), 3)
    sizes = np.full(20, 40, dtype=np.int64)
    n_tot = float(sizes.sum())
    # Align w in V_3 with the deterministic +0.5 pseudocount distortion (still strictly theta_true == 0).
    u_pseudo = _center(np.log(n_tot * px + 0.5) - np.log(n_tot * py + 0.5), 3)
    w = _unit_vec(u_pseudo)
    rng = np.random.default_rng(seed_base + 1)
    n_untested = 0
    flawed_pseudo_rej = 0
    for _ in range(n_rep):
        cx = np.vstack([rng.multinomial(int(s), px) for s in sizes]).astype(np.float64)
        cy = np.vstack([rng.multinomial(int(s), py) for s in sizes]).astype(np.float64)
        tx, ty = cx.sum(axis=0), cy.sum(axis=0)
        if np.any(tx < signature.DEFAULT_MIN_CELL_COUNT) or np.any(ty < signature.DEFAULT_MIN_CELL_COUNT):
            n_untested += 1
        # Flawed: add +0.5 pseudocount and pretend it's a valid test!
        cxp, cyp = cx + 0.5 / len(sizes), cy + 0.5 / len(sizes)
        th, se, df, _ = signature._jackknife_theta_and_se(w, cxp, cyp, "contrast")
        if 2.0 * sp_stats.t.sf(abs(th / se), df=df) <= 0.05:
            flawed_pseudo_rej += 1
    flo, fhi = _clopper_pearson(flawed_pseudo_rej, n_rep)
    return {
        "name": "case7_sparse_support_vs_pseudocount",
        "n_rep": n_rep,
        "n_untested": n_untested,
        "untested_rate": n_untested / n_rep,
        "flawed_pseudocount_rej": flawed_pseudo_rej,
        "flawed_pseudocount_rate": flawed_pseudo_rej / n_rep,
        "flawed_pseudocount_cp95": [flo, fhi],
        "flawed_failed_clearly": bool(flo > 0.10),
        "passed": bool(n_untested == n_rep and flo > 0.10),
    }


def _run_case8_large_target_unrelated_source(seed_base: int) -> dict[str, Any]:
    """Case 8: large target structure + unrelated source -> p significant, transfer_claim_supported=False."""
    m3 = Mask((0, 1, 2))
    q = signature._interaction_basis(3, antisymmetric=False)
    rng = np.random.default_rng(seed_base)
    u_dir = _unit_vec(q @ rng.standard_normal(q.shape[1]))
    p_base = _indep_base_probs((0.25, 0.25, 0.25, 0.25), 3)
    px = _tilted_probs(p_base, 1.2 * u_dir)
    # Convert exact 64-word distributions to stationary Markov-2 chains so sampled sequences carry u_dir.
    tx = px.reshape(16, 4)
    tx = tx / tx.sum(axis=1, keepdims=True)
    pi2_x, _ = _markov2_stationary_and_mask_prob(tx, m3)
    tb = p_base.reshape(16, 4)
    tb = tb / tb.sum(axis=1, keepdims=True)
    pi2_b, _ = _markov2_stationary_and_mask_prob(tb, m3)
    lens30 = np.full(30, 800, dtype=np.int64)
    lens40 = np.full(40, 800, dtype=np.int64)

    c_src = io.corpus_from_sequences(
        _sample_markov2_seqs(tx, pi2_x, 30, lens30, rng) + _sample_markov2_seqs(tb, pi2_b, 30, lens30, rng),
        strand_mode="single",
        labels=np.array([1] * 30 + [0] * 30, dtype=np.int32),
    )
    sig = signature.build_signature(c_src, [m3], name="src_unrelated", kind="contrast", n_decoys=20, seed=seed_base)
    # Unrelated assays (N=20 so 1/(1+N) = 0.0476 < 0.05 — rejection reflects real decoy failure, not small N!).
    unrel_sigs = []
    for k in range(20):
        cs = io.corpus_from_sequences(
            _sample_markov2_seqs(tx, pi2_x, 30, lens30, rng) + _sample_markov2_seqs(tb, pi2_b, 30, lens30, rng),
            strand_mode="single",
            labels=np.array([1] * 30 + [0] * 30, dtype=np.int32),
        )
        unrel_sigs.append(signature.build_signature(cs, [m3], name=f"unrel_{k}", kind="contrast", n_decoys=5, seed=seed_base + 100 + k))
    c_tgt = io.corpus_from_sequences(
        _sample_markov2_seqs(tx, pi2_x, 40, lens40, rng) + _sample_markov2_seqs(tb, pi2_b, 40, lens40, rng),
        strand_mode="single",
        labels=np.array([1] * 40 + [0] * 40, dtype=np.int32),
    )
    res = signature.project_signature(
        sig, c_tgt, target_kind="contrast", labels=c_tgt.labels, unrelated_decoys=unrel_sigs,
        n_random_decoys=200, n_omnibus_boot=199, seed=seed_base + 200,
    )[0]
    return {
        "name": "case8_large_target_unrelated_source_decoys",
        "status": res.status,
        "p_value": res.p_value,
        "p_adj": res.p_adj,
        "alignment_cos": res.alignment_cos,
        "unrelated_rank_p": res.decoy_ranks["unrelated_assays"].rank_p,
        "unrelated_n_decoys": res.decoy_ranks["unrelated_assays"].n_decoys,
        "permuted_rank_p": res.decoy_ranks["permuted_source"].rank_p,
        "transfer_claim_supported": res.transfer_claim_supported,
        "transfer_claim_reasons": list(res.transfer_claim_reasons),
        "flawed_pvalue_only_claims_transfer": bool(res.p_adj <= 0.05),
        "passed": bool(res.status == "tested" and res.p_adj <= 0.05 and (not res.transfer_claim_supported)),
    }


def _run_case4_dominant_unit_untested(seed_base: int) -> dict[str, Any]:
    """Case 4b: one dominant unit (share > max_unit_share) fails closed to untested via project_signature."""
    m3 = Mask((0, 1, 2))
    rng = np.random.default_rng(seed_base)
    src_seqs = [rng.integers(0, 4, size=800, dtype=np.uint8) for _ in range(30)]
    src = signature.build_signature(
        io.corpus_from_sequences(src_seqs, strand_mode="single"),
        [m3], name="src4b", kind="state", n_decoys=5, seed=seed_base,
    )
    lens = [20_000] + [500] * 19
    tgt_seqs = [rng.integers(0, 4, size=L, dtype=np.uint8) for L in lens]
    tgt = io.corpus_from_sequences(tgt_seqs, strand_mode="single")
    res = signature.project_signature(src, tgt, target_kind="state", n_random_decoys=50, n_omnibus_boot=199, seed=seed_base + 1)[0]
    return {
        "name": "case4b_one_dominant_unit_untested",
        "status": res.status,
        "untested_reason": res.untested_reason,
        "max_unit_share": res.max_unit_share,
        "threshold": signature.DEFAULT_MAX_UNIT_SHARE,
        "returned_untested": bool(res.status == "untested"),
        "passed": bool(res.status == "untested" and res.untested_reason == "dominant_unit"),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-rep", type=int, default=2000)
    parser.add_argument("--seed-base", type=int, default=500000)
    args = parser.parse_args()

    t0 = time.perf_counter()
    n_rep = int(args.n_rep)
    sb = int(args.seed_base)
    mc = signature.DEFAULT_MIN_CELL_COUNT
    ms = signature.DEFAULT_MAX_UNIT_SHARE

    # Build deterministic null jobs (r=3 & r=4, contiguous & gapped, single & both, short & overlapping).
    p_low_x = _indep_base_probs((0.40, 0.15, 0.15, 0.30), 3)
    p_low_y = _indep_base_probs((0.20, 0.30, 0.30, 0.20), 3)
    q3 = signature._interaction_basis(3, antisymmetric=False)
    w_r3_null = _unit_vec(q3 @ np.random.default_rng(sb + 10).standard_normal(q3.shape[1]))
    # Uncentred direction that aligns with the lower-order shift (so flawed raw projection MUST fail!).
    w_raw_r3 = _unit_vec(np.log(p_low_x) - np.log(p_low_y))

    # Strong orthogonal r=3 interaction (theta_true == 0, omnibus rejects!).
    u_orth_r3 = _orthogonal_unit_dir(w_r3_null, 3, antisymmetric=False, seed=sb + 11)
    p_base3 = _indep_base_probs((0.25, 0.25, 0.25, 0.25), 3)
    p_orth_x = _tilted_probs(p_base3, 0.8 * u_orth_r3)

    # r=4 gapped mask (0, 1, 3, 4) with strong orthogonal top-order interaction.
    m4g = Mask((0, 1, 3, 4))
    q4 = signature._interaction_basis(4, antisymmetric=False)
    w_r4_null = _unit_vec(q4 @ np.random.default_rng(sb + 12).standard_normal(q4.shape[1]))
    u_orth_r4 = _orthogonal_unit_dir(w_r4_null, 4, antisymmetric=False, seed=sb + 13)
    p_base4 = _indep_base_probs((0.28, 0.22, 0.22, 0.28), 4)
    p_orth4_x = _tilted_probs(p_base4, 0.6 * u_orth_r4)

    # Very unequal unit sizes (max_unit_share=0.226 <= 0.35, G_eff=6.99 >= 6.0).
    sizes_unequal = np.array([7000, 6000, 4500, 3500, 2500] + [500] * 15, dtype=np.int64)
    sizes_eq30 = np.full(30, 1500, dtype=np.int64)
    sizes_eq40_r4 = np.full(40, 3000, dtype=np.int64)

    mult_jobs = [
        {
            "name": "case1_r3_lower_order_shift_only_vs_raw",
            "order": 3, "mask": (0, 1, 2), "target_kind": "contrast",
            "n_rep": n_rep, "seed": sb + 1000,
            "px": p_low_x, "py": p_low_y, "w": w_r3_null, "w_raw": w_raw_r3,
            "sizes_x": sizes_eq30, "sizes_y": sizes_eq30,
            "min_cell_count": mc, "max_unit_share": ms,
            "flawed_raw": True,
        },
        {
            "name": "case2_r3_strong_orthogonal_vs_omnibus",
            "order": 3, "mask": (0, 1, 2), "target_kind": "contrast",
            "n_rep": n_rep, "seed": sb + 2000,
            "px": p_orth_x, "py": p_base3, "w": w_r3_null,
            "sizes_x": sizes_eq30, "sizes_y": sizes_eq30,
            "min_cell_count": mc, "max_unit_share": ms,
            "flawed_omni": True,
        },
        {
            "name": "case2b_r4_gapped_strong_orthogonal",
            "order": 4, "mask": m4g.positions, "target_kind": "contrast",
            "n_rep": n_rep, "seed": sb + 3000,
            "px": p_orth4_x, "py": p_base4, "w": w_r4_null,
            "sizes_x": sizes_eq40_r4, "sizes_y": sizes_eq40_r4,
            "min_cell_count": mc, "max_unit_share": ms,
            "flawed_omni": True,
        },
        {
            "name": "case4a_r3_very_unequal_units_vs_indep",
            "order": 3, "mask": (0, 1, 2), "target_kind": "contrast",
            "n_rep": n_rep, "seed": sb + 4000,
            "px": p_base3, "py": p_base3, "w": w_r3_null,
            "sizes_x": sizes_unequal, "sizes_y": sizes_unequal,
            "min_cell_count": mc, "max_unit_share": ms,
            "flawed_indep": True, "overdisp_dirichlet": 120.0,
        },
    ]

    overlap_jobs = [
        {
            "name": "overlap_r3_contig_single_strand_null",
            "mask": (0, 1, 2), "strand_mode": "single", "target_kind": "strand",
            "n_rep": n_rep, "seed": sb + 5000, "n_units": 30, "unit_len": 1500, "min_cell_count": mc,
        },
        {
            "name": "overlap_r3_gapped_both_strand_state_null",
            "mask": (0, 1, 3), "strand_mode": "both", "target_kind": "state",
            "n_rep": n_rep, "seed": sb + 6000, "n_units": 30, "unit_len": 1500, "min_cell_count": mc,
        },
        {
            "name": "overlap_r4_contig_both_contrast_null",
            "mask": (0, 1, 2, 3), "strand_mode": "both", "target_kind": "contrast",
            "n_rep": n_rep, "seed": sb + 6500, "n_units": 25, "unit_len": 2500, "min_cell_count": mc,
        },
    ]

    n_workers = min(7, max(1, (os.cpu_count() or 4) // 2))
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        mult_res = list(pool.map(_run_null_multinomial_setting, mult_jobs))
        ov_res = list(pool.map(_run_overlapping_markov_null, overlap_jobs))

    case3 = _run_case3_aligned_reversed_power(n_rep, sb + 7000)
    case4b = _run_case4_dominant_unit_untested(sb + 8000)
    case5 = _run_case5_strand_and_dup_invariance(n_rep, sb + 9000)
    case6 = _run_case6_multi_signature_fwer(n_rep, sb + 10000)
    case7 = _run_case7_sparse_support(n_rep, sb + 11000)
    case8 = _run_case8_large_target_unrelated_source(sb + 12000)

    all_checks = mult_res + ov_res + [case3, case4b, case5, case6, case7, case8]
    overall_pass = all(c.get("passed", False) for c in all_checks)
    payload = {
        "experiment": "signature_project_validation_panel_b4",
        "status": "PASS" if overall_pass else "FAIL",
        "seed_base": sb,
        "n_rep_null": n_rep,
        "min_cell_count": mc,
        "max_unit_share": ms,
        "min_cell_count_rationale": "Chosen from dev sweep over {5,10,15,20} on skewed lower-order tables (see SIGNATURE_VALIDATION_LOG.md).",
        "elapsed_sec": float(time.perf_counter() - t0),
        "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        "git_commit": _git_commit(),
        "git_dirty": _git_dirty(),
        "platform": platform.platform(),
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "null_settings": mult_res + ov_res,
        "case3_power_coverage": case3,
        "case4b_dominant_unit": case4b,
        "case5_invariance": case5,
        "case6_multi_sig_fwer": case6,
        "case7_sparse": case7,
        "case8_decoys": case8,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(_sanitize(payload), indent=2, allow_nan=False), encoding="utf-8")
    print(f"Wrote {RESULTS_PATH} (status={payload['status']}, elapsed={payload['elapsed_sec']:.1f}s)")
    for c in mult_res + ov_res:
        print(
            f"  {c['name']:44s} n={c['n_tested']:4d} size={c['size']:.4f} {c['size_cp95']} "
            f"cov={c['coverage']:.4f} {c['cov_cp95']} pass={c['passed']}"
        )
    print(f"  case3 pass={case3['passed']}")
    print(f"  case4b pass={case4b['passed']} smax={case4b['max_unit_share']:.4f}")
    print(f"  case5 pass={case5['passed']} exact={case5['exact_invariance_4x_dup']} paired_fp={case5['paired_null_fp']}/{case5['paired_null_n']} flawed_fp={case5['flawed_unpaired_dup_fp']}/{case5['paired_null_n']}")
    print(f"  case6 pass={case6['passed']} holm={case6['holm_fwer_k']}/{case6['n_rep']} unadj={case6['flawed_unadj_best_k']}/{case6['n_rep']}")
    print(f"  case7 pass={case7['passed']} untested={case7['n_untested']}/{case7['n_rep']} pseudo_rej={case7['flawed_pseudocount_rej']}/{case7['n_rep']}")
    print(f"  case8 pass={case8['passed']} p_adj={case8['p_adj']:.3e} supported={case8['transfer_claim_supported']}")


if __name__ == "__main__":
    main()
