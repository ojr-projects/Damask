"""Damask v1.0 Pre-Exam Rehearsal & Single-Shot Final Exam Suite (Spec §5, Handoff §3.1).

Synthetic data ONLY (zero real sequences, zero control gate, zero hold-outs).

Modes:
  --mode rehearse   Development rehearsal (default n_rep=400, dev seeds).
  --mode final      Single-shot final exam (n_rep=2000, new frozen seeds).
                    Refuses to run unless --i-am-ready-for-single-final-exam is passed.

Implements DMK-S40, DMK-S41, DMK-S42 and all Spec §5 additions:
  - Contiguous + symmetric gapped masks at r=3 and r=4: (0,1,2), (0,2,4), (0,1,2,3), (0,1,5,6)
  - Short sequences: 20, 40, 200 bp single-strand + 14, 20, 30, 40, 200 bp two-group both-strand r=4
    (reporting signal retained and share of sequences with no distinct shuffle)
  - DMK-S39 excess reproducibility (4 composition designs + no-comp + planted cos ~0.9)
  - Core accuracy (state/contrast/strand/activity x 4 controls, high-precision pooled truth,
    mixture pooled truth, end-to-end sequence-level reproducibility LCL at true cos ~0.5/0.7/0.9)
  - DMK-S40: Real batch test calling public signature.batch_project() on 200 sequence comparisons
  - DMK-S41: Both omnibus AND frozen-signature forms computed on the SAME data in every FP setting
  - DMK-S42: Exact parity check (50 runs/detector) vs public detect_strand and detect_activity
  - Strict p <= 0.01 counts in every FP setting (CP upper <= 0.02 ordinary, <= 0.04 stress/combined)
  - Three combined FP settings + 300-bp stress settings + known-limit curve (skew 0.20, 0.30)
  - Untested-run reporting (setting fails if tested_frac < 0.95)
  - Strand-flip self-check inside detector exam workers (n_flips=1000)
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
from damask import io, signature
from damask.types import ALPHABET_SIZE, Corpus, Mask

M3 = Mask((0, 1, 2))
M3_SYM = Mask((0, 2, 4))
M4 = Mask((0, 1, 2, 3))
M4_SYM = Mask((0, 1, 5, 6))
EXAM_MASKS = (M3, M3_SYM, M4, M4_SYM)

# Planted motifs aligned with each mask (for power/direction/signature-mode tests).
MOTIF_MAP: dict[Mask, tuple[int, ...]] = {
    M3: (3, 0, 2),       # TAG
    M3_SYM: (3, 0, 0, 0, 2), # T.A.G
    M4: (1, 0, 1, 2),    # CACG
    M4_SYM: (1, 0, 0, 0, 0, 1, 2), # CA...CG
}
# Sparse base tuples at mask positions (used to build unit directions w in V_r^-).
WORD_MAP: dict[Mask, tuple[int, ...]] = {
    M3: (3, 0, 2),
    M3_SYM: (3, 0, 2),
    M4: (1, 0, 1, 2),
    M4_SYM: (1, 0, 1, 2),
}
ORTHO_MOTIF3 = (0, 2, 3)  # AGT (non-CpG, RC ACT, distinct from TAG/CTA in V_3^-)

REHEARSE_OUT = Path(__file__).resolve().parent / "results" / "rehearse_v1_exam.json"
FINAL_OUT = Path(__file__).resolve().parent / "results" / "v1_final_exam.json"

RETRY_N_REP_FINAL = 10_000
RETRY_SEED_OFFSET = 50_000_000
BATCH_TRIALS_FINAL = 2_000

COMP_SETTINGS: tuple[str, ...] = (
    "constant_skew",
    "balanced_islands",
    "unbal_islands_200_both",
    "unbal_islands_200_one_group",
    "unbal_islands_300_both",
    "unbal_islands_300_one_group",
    "strongly_skewed_first_kb",
    "comb_unbal_uneven_families",
    "known_limit_300_skew_0.20",
    "known_limit_300_skew_0.30",
)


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
# Markov-1 / island / masked-repeat sequence generators
# ---------------------------------------------------------------------------
def _trans_cdf(probs: tuple[float, float, float, float] | float, oe: float) -> np.ndarray:
    if isinstance(probs, (int, float)):
        g = float(probs)
        p = np.array([(1.0 - g) / 2.0, g / 2.0, g / 2.0, (1.0 - g) / 2.0])
    else:
        p = np.asarray(probs, dtype=np.float64)
    J = np.outer(p, p)
    J[1, 2] *= oe
    # Sinkhorn scaling preserves exact stationary distribution p and exact
    # reverse-complement symmetry J(a,b) == J(3-b,3-a) whenever p is symmetric.
    for _ in range(50):
        J *= (p / J.sum(axis=1))[:, None]
        J *= (p / J.sum(axis=0))[None, :]
    P = J / J.sum(axis=1, keepdims=True)
    cdf = P.cumsum(axis=1)
    cdf[:, -1] = 1.0
    return cdf


def _island_cdf_for_skew(gc_skew: float, gc_frac: float = 0.65, oe: float = 0.90) -> np.ndarray:
    """Build Markov-1 island CDF with exact GC skew (G-C)/(G+C) = gc_skew."""
    g = 0.5 * gc_frac * (1.0 + gc_skew)
    c = 0.5 * gc_frac * (1.0 - gc_skew)
    a = t = 0.5 * (1.0 - gc_frac)
    return _trans_cdf((a, c, g, t), oe)


_C_BULK_ST = _trans_cdf((0.30, 0.20, 0.20, 0.30), 0.25)
_C_ISL_BAL = _island_cdf_for_skew(0.00, 0.65, 0.90)
_C_ISL_UNB_10 = _island_cdf_for_skew(0.10, 0.65, 0.90)
_C_ISL_UNB_20 = _island_cdf_for_skew(0.20, 0.65, 0.90)
_C_ISL_UNB_30 = _island_cdf_for_skew(0.30, 0.65, 0.90)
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
        vals, vecs = np.linalg.eig(p_mat.T)
        pi = np.real(vecs[:, np.argmin(np.abs(vals - 1.0))])
        if float(pi.sum()) < 0.0:
            pi = -pi
        pi = np.maximum(pi, 0.0)
        pi = pi / float(pi.sum())
        j_mat = pi[:, None] * p_mat
        j_rc = j_mat[3::-1, 3::-1].T
        rc_p = j_rc / np.maximum(j_rc.sum(axis=1, keepdims=True), 1e-30)
        isl_rc = rc_p.cumsum(axis=1)
        isl_rc[:, -1] = 1.0
        assert np.all(np.isfinite(isl_rc))

    n_seq = len(lengths)
    all_eq = n_seq > 0 and all(L == lengths[0] for L in lengths)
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


def _plant_mask_motif(arr: np.ndarray, mask: Mask, bases: tuple[int, ...], n_copies: int, rng: np.random.Generator, *, reverse: bool = False) -> None:
    assert len(bases) == mask.order, f"Expected {mask.order} bases for mask {mask.positions}, got {len(bases)}"
    span = mask.span
    if arr.size < span or n_copies <= 0:
        return
    if reverse:
        # Reverse complement word at mirror positions (symmetric mask -> same mask).
        pos_use = tuple(span - 1 - p for p in reversed(mask.positions))
        b_use = tuple(3 - b for b in reversed(bases))
    else:
        pos_use = mask.positions
        b_use = bases
    for _ in range(n_copies):
        p0 = int(rng.integers(0, arr.size - span + 1))
        for off, b in zip(pos_use, b_use):
            arr[p0 + off] = b


def _apply_masked_gaps_and_repeats(seqs: list[np.ndarray], rng: np.random.Generator) -> list[np.ndarray]:
    """Insert N-masked gaps leaving short valid fragments (150-400 bp) plus ~8% leftover repeats."""
    out: list[np.ndarray] = []
    for arr in seqs:
        s = arr.copy()
        L = s.size
        pos = 0
        while pos < L:
            frag = int(rng.integers(150, 401))
            pos += frag
            gap = int(rng.integers(40, 121))
            if pos < L:
                s[pos : min(L, pos + gap)] = 255
            pos += gap
        # Leftover unmasked 16-bp repeat unit copied within sequence (random unit per gene).
        rep_unit = rng.integers(0, 4, size=16, dtype=np.uint8)
        n_rep = max(1, int(0.08 * L / 16))
        valid_pos = np.flatnonzero(s < 4)
        if valid_pos.size > 32:
            for _ in range(n_rep):
                st = int(rng.integers(0, L - 16))
                if np.all(s[st : st + 16] < 4):
                    s[st : st + 16] = rep_unit
        out.append(s)
    return out


def _make_fixed_dir(mask: Mask, word_bases: tuple[int, ...]) -> np.ndarray:
    order = mask.order
    code = 0
    for b in word_bases:
        code = code * 4 + b
    raw = np.zeros(ALPHABET_SIZE ** order, dtype=np.float64)
    raw[code] = 1.0
    v = signature._antisymmetric_part(signature._center_vec(raw, order), order)
    return v / float(np.linalg.norm(v))


def _make_frozen_sig_from_dir(mask: Mask, w_dir: np.ndarray, name: str, kind: str = "strand") -> signature.FrozenSignature:
    """Wrap a fixed unit direction into a valid content-hashed FrozenSignature for parity/exam tests."""
    order = mask.order
    n_words = ALPHABET_SIZE ** order
    e = signature.SignatureMaskEntry(
        mask=mask, order=order, is_palindromic=mask.is_palindromic, status="tested", untested_reason=None,
        raw_vector=w_dir.copy(), control_vector=np.zeros(n_words, dtype=np.float64),
        excess_vector=w_dir.copy(), norm=1.0, raw_norm=1.0, control_norm=0.0,
        antisymmetric_vector=w_dir.copy(), antisymmetric_raw_vector=w_dir.copy(),
        antisymmetric_norm=1.0, antisymmetric_share=1.0,
        covariance=np.eye(n_words, dtype=np.float64) * 1e-4,
        omnibus_stat=1.0, omnibus_p=0.01, raw_omnibus_stat=1.0, raw_omnibus_p=0.01,
        n_units=100, n_units_x=100, n_units_y=100,
        effective_n_units=100.0, effective_n_units_x=100.0, effective_n_units_y=100.0,
        df_units=99.0, df_units_x=99.0, df_units_y=99.0, paired_units=True,
        max_unit_share=0.01, max_unit_share_x=0.01, max_unit_share_y=0.01,
        split_half_cosine_median=0.95, split_half_cosine_iqr=0.02, raw_split_half_cosine_median=0.95,
        antisymmetric_split_half_cosine_median=0.95, min_cell_count=15, min_observed_cell=50,
        support_mask=np.ones(n_words, dtype=bool), short_sequence_used_whole=False, n_short_sequences=0,
        composition_match=None, calibration_label="calibrated", scope_reasons=(),
        decoy_method=None, decoy_seed=None, n_decoys_requested=0, permuted_source_decoys=None,
    )
    tmp = signature.FrozenSignature(
        schema_version=signature.SIGNATURE_SCHEMA_VERSION, name=name, kind=kind,  # type: ignore[arg-type]
        label_note="Fixed exam direction.", alphabet=("A", "C", "G", "T"), axis_order="msb_c_order",
        strand_mode="single", sign_convention="sense - rc", unit_kind="gene", unit_mode="sequence",
        unit_ids_supplied=True, block_size=None, n_splits=20, control_kind="builtin",
        composition_window_bp=100, n_composition_shuffles=5, control_input_hash=None,
        calibration_label="calibrated", scope_reasons=(), warnings=(), entries=(e,),
        input_hash=hashlib.sha256(name.encode("utf-8")).hexdigest(),
        git_commit=_git_commit(), git_dirty=_git_dirty(), seed=0, damask_version=damask.__version__,
        content_hash="",
    )
    return signature.FrozenSignature(**{**tmp.__dict__, "content_hash": tmp.compute_content_hash()})


# ---------------------------------------------------------------------------
# Section A: Short-sequence signal retention (incl. 14/20/30/40/200 both-strand r=4)
# ---------------------------------------------------------------------------
def _short_seq_worker(args: dict[str, Any]) -> dict[str, Any]:
    L, mask_pos, kind, strand_mode, regime, seed = (
        int(args["L"]), tuple(args["mask"]), args["kind"], args["strand_mode"], args["regime"], int(args["seed"])
    )
    mask = Mask(mask_pos)
    order, span = mask.order, mask.span
    rng = np.random.default_rng(seed)
    n_seqs = 4000 if order == 3 else 10000
    bmap = {"A": 0, "C": 1, "G": 2, "T": 3}

    if regime == "single_motif":
        mot = (3, 0, 2) if order == 3 else (1, 0, 1, 2)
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
        mot = None; rate = 0
        q = signature._interaction_basis(3, subspace="antisymmetric" if kind == "strand" else "full")
        d = q @ np.random.default_rng(seed + 7).standard_normal(q.shape[1])
        d /= np.linalg.norm(d)
        pt = np.exp(np.log(np.full(64, 1.0 / 64.0)) + 0.35 * d).reshape(16, 4)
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
                arr[j] = nx; st = ((st & 3) << 2) | nx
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
    corp = io.corpus_from_sequences(seqs, strand_mode=strand_mode, labels=lbl)
    ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=5)
    cmap: dict[tuple[int, int, bytes], signature._PreparedSpanCache] = {}
    sc = signature._get_or_prepare_span_cache(
        cmap, corp, kind=kind, ctrl=ctrl, unit_ids=None, unit_mode="sequence",
        block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
        min_span=span, seed=seed, warn_comp=False,
    )
    # Compute share of sequences with NO distinct dinucleotide shuffle (1 shuffle & all 5 shuffles).
    w_orig = sc.tgt_bundle.w_corp
    n_w = w_orig.n_seqs
    unch_1 = 0
    unch_all5 = 0
    for i in range(n_w):
        orig_s = w_orig.seq_view(i)
        same_flags = [np.array_equal(orig_s, sh_c.seq_view(i)) for sh_c in sc.shuf_corpora]
        if same_flags[0]:
            unch_1 += 1
        if all(same_flags):
            unch_all5 += 1

    est = signature._estimate_dataset_mask(
        sc, mask, kind=kind, ctrl=ctrl, min_cell_count=5, compute_cov=False, compute_omnibus=False, seed=seed
    )
    if est.status != "tested":
        return {**args, "status": "untested", "reason": est.untested_reason,
                "frac_no_distinct_shuffle_1": unch_1 / max(n_w, 1),
                "frac_no_distinct_shuffle_all5": unch_all5 / max(n_w, 1)}
    nr = float(np.linalg.norm(est.u_raw))
    ne = float(np.linalg.norm(est.u_excess))
    w_raw = est.u_raw / max(nr, 1e-30)
    removed = float(np.dot(w_raw, est.u_ctrl) / max(nr, 1e-30))
    cos_re = float(np.dot(est.u_raw, est.u_excess) / max(nr * ne, 1e-30))
    _, se_exc, _ = signature._excess_stat_from_groups(w_raw, est.u_excess, est.groups)
    _, se_raw, _ = signature._excess_stat_from_groups(w_raw, est.u_raw, est.raw_groups)
    return {
        "L": L, "mask": list(mask_pos), "kind": kind, "strand_mode": strand_mode, "regime": regime,
        "status": "tested", "short_used_whole": est.short_sequence_used_whole,
        "n_short": est.n_short_sequences, "norm_raw": nr, "norm_excess": ne,
        "frac_removed": removed, "frac_retained": 1.0 - removed,
        "cos_raw_excess": cos_re, "se_ratio": se_exc / max(se_raw, 1e-30),
        "frac_no_distinct_shuffle_1": unch_1 / max(n_w, 1),
        "frac_no_distinct_shuffle_all5": unch_all5 / max(n_w, 1),
        "flag_gt_50pct_removed": removed > 0.50,
    }


def run_short_seq_suite(seed_base: int, n_workers: int) -> dict[str, Any]:
    tasks = []
    idx = 0
    # Existing single-strand 20, 40, 200 bp suite
    for kind in ("strand", "contrast"):
        for mask in (M3, M3_SYM, M4):
            regimes = ("single_motif", "motif_6bp", "motif_8bp", "diffuse_m2") if mask == M3 else ("single_motif",)
            for regime in regimes:
                for L in (20, 40, 200):
                    tasks.append({"L": L, "mask": list(mask.positions), "kind": kind, "strand_mode": "single",
                                  "regime": regime, "seed": seed_base + idx * 17})
                    idx += 1
    # Handoff §3.1 addition: two-group both-strand pooled at r=4 for 14, 20, 30, 40, 200 bp
    for mask in (M4, M4_SYM):
        for regime in ("single_motif", "motif_6bp", "motif_8bp"):
            for L in (14, 20, 30, 40, 200):
                tasks.append({"L": L, "mask": list(mask.positions), "kind": "contrast", "strand_mode": "both",
                              "regime": regime, "seed": seed_base + 5000 + idx * 17})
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
    L = 2000
    raw_coss: list[float] = []
    exc_coss: list[float] = []
    raw_ge07 = exc_ge07 = exc_cov = 0
    true_cos = args.get("true_cos")
    ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=5)

    for rep in range(n_rep):
        pair_r = []
        pair_e = []
        for side in (0, 1):
            r_s = np.random.default_rng(seed * 10000 + rep * 2 + side)
            if design == "strand_unbal_islands":
                seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, _C_ISL_UNB_10, 200)
                kind = "strand"; lbl = None; uids = [f"g{i}" for i in range(G)]
            elif design == "strand_no_comp":
                seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF_MAP[M3] if plant_copies > 0 else None, copies_per_2kb=plant_copies, poisson=True)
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
            cmap: dict[tuple[int, int, bytes], signature._PreparedSpanCache] = {}
            sc = signature._get_or_prepare_span_cache(
                cmap, corp, kind=kind, ctrl=ctrl, unit_ids=uids, unit_mode="sequence",
                block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
                min_span=3, seed=seed * 10000 + rep * 2 + side + 1, warn_comp=False,
            )
            est = signature._estimate_dataset_mask(
                sc, M3, kind=kind, ctrl=ctrl, min_cell_count=15, compute_cov=True, compute_omnibus=False
            )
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
    return {"n_tested": len(exc_coss), "raw_ge07": raw_ge07, "exc_ge07": exc_ge07, "raw_coss": raw_coss, "exc_coss": exc_coss, "exc_cov": exc_cov}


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
        t_r = time.perf_counter()
        chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
        tasks = [{"design": design, "G": G, "seed": seed_base + s_i * 1000 + w * 13, "n_rep": c, "plant_copies": plant} for w, c in enumerate(chunks) if c > 0]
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
        print(f"    s39 {design} G={G}: raw={rg}/{nt} (med={np.median(rc):.3f}) exc={eg}/{nt} (med={np.median(ec):.3f}) ({time.perf_counter()-t_r:.1f}s)", flush=True)
        rows.append({
            "design": design, "G": G, "gated": gated, "n_tested": nt,
            "raw_ge07": rg, "raw_median_cos": float(np.median(rc)),
            "exc_ge07": eg, "exc_rate": rate, "exc_cp_low": lo, "exc_cp_high": hi,
            "exc_median_cos": float(np.median(ec)), "passed": ok,
        })

    # Planted real pattern strong enough to give median cosine >= 0.90 (30 copies/2 kb).
    t_r = time.perf_counter()
    chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
    tasks = [{"design": "strand_no_comp", "G": 100, "seed": seed_base + 5000 + w * 19, "n_rep": c, "plant_copies": 30, "true_cos": 1.0} for w, c in enumerate(chunks) if c > 0]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        outs = list(ex.map(_s39_worker, tasks))
    nt = sum(o["n_tested"] for o in outs); ck = sum(o["exc_cov"] for o in outs)
    lo, hi = _cp(ck, nt); ec = [x for o in outs for x in o["exc_coss"]]
    print(f"    s39 planted copies=30: cov={ck}/{nt} med_cos={np.median(ec):.3f} ({time.perf_counter()-t_r:.1f}s)", flush=True)
    repro_cov_rows = [{
        "target_label": "identical_pop_cos_1.0_copies_30", "true_cos": 1.0,
        "n_tested": nt, "covered": ck, "cov_rate": ck / max(nt, 1),
        "cp_low": lo, "cp_high": hi, "median_sample_cos": float(np.median(ec)),
        "passed": lo >= 0.93,
    }]
    return {"dmk_s39_rows": rows, "repro_lcl_rows": repro_cov_rows}


# ---------------------------------------------------------------------------
# Section C: Core accuracy (high-precision pooled truth + sequence-level repro LCL)
# ---------------------------------------------------------------------------
def _core_acc_worker(args: dict[str, Any]) -> dict[str, Any]:
    kind, ctrl_kind, seed, n_rep = args["kind"], args["ctrl_kind"], int(args["seed"]), int(args["n_rep"])
    G, L = 40, 1000
    w_dir = np.asarray(args["w_dir"], dtype=np.float64)
    theta_pop = float(args["theta_pop"])
    mixture = bool(args.get("mixture", False))
    cov_k = rej_k = nt = 0
    for rep in range(n_rep):
        r_s = np.random.default_rng(seed * 10000 + rep)
        if mixture:
            sx = _gen_seq_list(r_s, [L] * (G // 2), _C_BULK_2G) + _gen_seq_list(r_s, [L] * (G // 2), _C_ISL_2G)
            sy = _gen_seq_list(r_s, [L] * G, _C_BULK_2G)
            seqs = sx + sy; lbl = np.array([1] * G + [0] * G, dtype=np.int32)
            uids = [f"x{i}" for i in range(G)] + [f"y{i}" for i in range(G)]
        elif kind in ("state", "strand"):
            seqs = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=10, poisson=True)
            lbl = None; uids = [f"g{i}" for i in range(G)]
        else:
            sx = _gen_seq_list(r_s, [L] * G, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=10, poisson=True)
            sy = _gen_seq_list(r_s, [L] * G, _C_BULK_ST)
            seqs = sx + sy; lbl = np.array([1] * G + [0] * G, dtype=np.int32)
            uids = [f"x{i}" for i in range(G)] + [f"y{i}" for i in range(G)]
        corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)
        if ctrl_kind == "matched":
            c_corp = io.corpus_from_sequences(_gen_seq_list(r_s, [L] * len(seqs), _C_BULK_ST), strand_mode="single", labels=lbl)
            ctrl = signature.ControlSpec(kind="matched", corpus=c_corp, unit_ids=uids, labels=lbl, window_bp=100)
        elif ctrl_kind == "unmatched":
            c_corp = io.corpus_from_sequences(_gen_seq_list(r_s, [L] * len(seqs), _C_BULK_ST), strand_mode="single", labels=lbl)
            ctrl = signature.ControlSpec(kind="unmatched", corpus=c_corp, unit_ids=[f"c_{u}" for u in uids], labels=lbl, window_bp=100)
        elif ctrl_kind == "builtin":
            ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=3)
        else:
            ctrl = signature.ControlSpec(kind="none")
        cmap: dict[tuple[int, int, bytes], signature._PreparedSpanCache] = {}
        sc = signature._get_or_prepare_span_cache(
            cmap, corp, kind=kind, ctrl=ctrl, unit_ids=uids, unit_mode="sequence",
            block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
            min_span=3, seed=seed * 10000 + rep + 1, warn_comp=False,
        )
        est = signature._estimate_dataset_mask(sc, M3, kind=kind, ctrl=ctrl, min_cell_count=15, compute_cov=False, compute_omnibus=False)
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


def _repro_seq_worker(args: dict[str, Any]) -> dict[str, Any]:
    """End-to-end sequence-level reproducibility_cosine LCL coverage at measured true excess cosine."""
    c1, c2, true_cos, seed, n_rep = float(args["c1"]), float(args["c2"]), float(args["true_cos"]), int(args["seed"]), int(args["n_rep"])
    G, L = 80, 1500
    cov_k = nt = 0
    for rep in range(n_rep):
        s_a = np.random.default_rng(seed * 10000 + rep * 2)
        s_b = np.random.default_rng(seed * 10000 + rep * 2 + 1)
        seqs_a = _gen_seq_list(s_a, [L] * G, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=25.0, poisson=True)
        seqs_b = _gen_seq_list(s_b, [L] * G, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=c1, poisson=True)
        for arr in seqs_b:
            for _ in range(int(s_b.poisson(c2 * (L / 2000.0)))):
                p = int(s_b.integers(0, L - 3))
                arr[p : p + 3] = ORTHO_MOTIF3
        ca = io.corpus_from_sequences(seqs_a, strand_mode="single")
        cb = io.corpus_from_sequences(seqs_b, strand_mode="single")
        ua = [f"a{i}" for i in range(G)]; ub = [f"b{i}" for i in range(G)]
        sa = signature.build_signature(ca, [M3], name="ra", kind="strand", unit_ids=ua, n_decoys=0, n_composition_shuffles=3, n_omnibus_boot=99, seed=seed * 10000 + rep * 2)
        sb = signature.build_signature(cb, [M3], name="rb", kind="strand", unit_ids=ub, n_decoys=0, n_composition_shuffles=3, n_omnibus_boot=99, seed=seed * 10000 + rep * 2 + 1)
        res = signature.reproducibility_cosine(sa, sb)[0]
        if res.status == "tested":
            nt += 1
            if res.lower_ci <= true_cos:
                cov_k += 1
    return {"nt": nt, "cov_k": cov_k}


def _high_precision_theta_pop(kind: str, ctrl_kind: str, w_dir: np.ndarray, seed: int, *, mixture: bool = False) -> float:
    """Average 10 large independent batches (10,000 seqs total) so SE_pop << SE_sample."""
    vals = []
    G_p, L_p = 500, 1000
    for b_i in range(10):
        r_p = np.random.default_rng(seed + b_i * 97)
        if mixture:
            sx = _gen_seq_list(r_p, [L_p] * (G_p // 2), _C_BULK_2G) + _gen_seq_list(r_p, [L_p] * (G_p // 2), _C_ISL_2G)
            sy = _gen_seq_list(r_p, [L_p] * G_p, _C_BULK_2G)
            seqs_p = sx + sy; lbl_p = np.array([1] * G_p + [0] * G_p, dtype=np.int32)
            uids_p = [f"x{i}" for i in range(G_p)] + [f"y{i}" for i in range(G_p)]
        elif kind in ("state", "strand"):
            seqs_p = _gen_seq_list(r_p, [L_p] * G_p, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=10, poisson=True)
            lbl_p = None; uids_p = [f"p{i}" for i in range(G_p)]
        else:
            sx = _gen_seq_list(r_p, [L_p] * G_p, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=10, poisson=True)
            sy = _gen_seq_list(r_p, [L_p] * G_p, _C_BULK_ST)
            seqs_p = sx + sy; lbl_p = np.array([1] * G_p + [0] * G_p, dtype=np.int32)
            uids_p = [f"x{i}" for i in range(G_p)] + [f"y{i}" for i in range(G_p)]
        cp = io.corpus_from_sequences(seqs_p, strand_mode="single", labels=lbl_p)
        if ctrl_kind in ("matched", "unmatched"):
            c_p = io.corpus_from_sequences(_gen_seq_list(r_p, [L_p] * len(seqs_p), _C_BULK_ST), strand_mode="single", labels=lbl_p)
            ctrl_p = signature.ControlSpec(kind=ctrl_kind, corpus=c_p, unit_ids=uids_p, labels=lbl_p, window_bp=100)
        elif ctrl_kind == "builtin":
            ctrl_p = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=3)
        else:
            ctrl_p = signature.ControlSpec(kind="none")
        cmap: dict[tuple[int, int, bytes], signature._PreparedSpanCache] = {}
        sc = signature._get_or_prepare_span_cache(
            cmap, cp, kind=kind, ctrl=ctrl_p, unit_ids=uids_p, unit_mode="sequence",
            block_size=50_000, max_blocks=256, labels=lbl_p, label_x=1, label_y=0,
            min_span=3, seed=seed + 1000 + b_i, warn_comp=False,
        )
        est = signature._estimate_dataset_mask(sc, M3, kind=kind, ctrl=ctrl_p, min_cell_count=15, compute_cov=False, compute_omnibus=False)
        vals.append(float(np.dot(w_dir, est.u_excess)))
    return float(np.mean(vals))


def _finalize_row(row: dict[str, Any], *, gated: bool = True) -> dict[str, Any]:
    """Attach DMK-S44 retry provenance fields to a row before any retry runs."""
    ip = row["passed"]
    row["gated"] = gated
    row["initial_passed"] = ip
    row["final_passed"] = ip
    row["decided_by"] = "initial"
    row["retry"] = None
    return row


def _build_comp_bias_one(args: tuple[str, int, dict[str, list[float]]]) -> tuple[str, dict[str, list[float]]]:
    """Build unit raw-strand bias direction from an independent 1,500-gene corpus (DMK-S43)."""
    setting, seed, sig_ws_raw = args
    r_s = np.random.default_rng(seed)
    n_genes = 1500
    lens = [2000] * n_genes
    bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
    uids = [f"cb{i}" for i in range(n_genes)]

    if setting == "constant_skew":
        bx = _C_CONST_SK
    elif setting == "balanced_islands":
        ix, il, fl_i = _C_ISL_BAL, 200, 0.5
    elif setting in ("unbal_islands_200_both", "unbal_islands_200_one_group"):
        ix, il = _C_ISL_UNB_10, 200
    elif setting in ("unbal_islands_300_both", "unbal_islands_300_one_group"):
        ix, il = _C_ISL_UNB_10, 300
    elif setting == "strongly_skewed_first_kb":
        bx, ix, il, st_i = _C_KB_BG, _C_KB_FG, 1000, True
    elif setting == "comb_unbal_uneven_families":
        lens = np.clip(r_s.lognormal(math.log(2800), 0.65, size=n_genes).astype(int), 600, 9000).tolist()
        ix, il = _C_ISL_UNB_10, 200
        uids = [f"cbf{i // 2}" for i in range(n_genes)]
    elif setting == "known_limit_300_skew_0.20":
        ix, il = _C_ISL_UNB_20, 300
    elif setting == "known_limit_300_skew_0.30":
        ix, il = _C_ISL_UNB_30, 300
    else:
        raise ValueError(f"Unknown composition setting: {setting!r}")

    seqs = _gen_seq_list(r_s, lens, bx, ix, il, st_i, fl_i)
    if setting == "comb_unbal_uneven_families":
        mut = []
        for i in range(0, len(seqs), 2):
            base = seqs[i]
            c2 = base.copy()
            fl = r_s.random(c2.size) < 0.02
            c2[fl] = r_s.integers(0, 4, size=int(fl.sum()), dtype=np.uint8)
            mut.extend([base, c2])
        seqs = mut

    corp = io.corpus_from_sequences(seqs, strand_mode="single")
    ctrl_none = signature.ControlSpec(kind="none")
    cmap: dict[tuple[int, int, bytes], signature._PreparedSpanCache] = {}
    out: dict[str, list[float]] = {}
    for m in EXAM_MASKS:
        sc = signature._get_or_prepare_span_cache(
            cmap, corp, kind="strand", ctrl=ctrl_none, unit_ids=uids, unit_mode="sequence",
            block_size=50_000, max_blocks=256, labels=None, label_x=1, label_y=0,
            min_span=m.span, seed=seed, warn_comp=False,
        )
        est = signature._estimate_dataset_mask(
            sc, m, kind="strand", ctrl=ctrl_none, min_cell_count=15,
            compute_cov=False, compute_omnibus=False, seed=seed,
            mask_tag=signature._derive_seed(300, *m.positions),
        )
        if est.status == "tested":
            v_anti = signature._antisymmetric_part(est.u_raw, m.order)
            nrm = float(np.linalg.norm(v_anti))
            if nrm > 1e-15:
                out[str(list(m.positions))] = (v_anti / nrm).tolist()
                continue
        out[str(list(m.positions))] = list(sig_ws_raw[str(list(m.positions))])
    return setting, out


def _build_comp_bias_signatures(seed_base: int, n_workers: int, sig_ws_raw: dict[str, list[float]]) -> dict[str, dict[str, list[float]]]:
    tasks = [(s, seed_base + 777000 + i * 97, sig_ws_raw) for i, s in enumerate(COMP_SETTINGS)]
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=min(n_workers, len(tasks))) as ex:
            res = list(ex.map(_build_comp_bias_one, tasks))
    else:
        res = [_build_comp_bias_one(t) for t in tasks]
    return dict(res)


def _run_core_cell(kind: str, ctrl_kind: str, w_dir: np.ndarray, theta_pop: float, seed_base: int, n_rep: int, n_workers: int, *, mixture: bool = False) -> dict[str, Any]:
    chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
    tasks = [{
        "kind": kind, "ctrl_kind": ctrl_kind, "mixture": mixture,
        "w_dir": w_dir.tolist(), "theta_pop": theta_pop,
        "seed": seed_base + w * 7, "n_rep": c,
    } for w, c in enumerate(chunks) if c > 0]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        outs = list(ex.map(_core_acc_worker, tasks))
    nt = sum(o["nt"] for o in outs)
    ck = sum(o["cov_k"] for o in outs)
    rj = sum(o["rej_k"] for o in outs)
    lo, hi = _cp(ck, nt)
    if mixture:
        row = {"kind": "contrast_mixture", "control": "none", "theta_pop_pooled": theta_pop, "n_rep": n_rep,
               "n_tested": nt, "covered": ck, "cov_rate": ck / max(nt, 1), "cp_low": lo, "cp_high": hi,
               "sig_rejections": rj, "passed": lo >= 0.93}
    else:
        row = {"kind": kind, "control": ctrl_kind, "theta_pop": theta_pop, "n_rep": n_rep,
               "n_tested": nt, "covered": ck, "cov_rate": ck / max(nt, 1), "cp_low": lo, "cp_high": hi,
               "passed": lo >= 0.93}
    return _finalize_row(row, gated=True)


def _run_repro_seq_target(label_t: str, c1: float, c2: float, true_cos: float, seed_base: int, n_rep: int, n_workers: int) -> dict[str, Any]:
    chunks = [n_rep // n_workers + (1 if w < n_rep % n_workers else 0) for w in range(min(n_workers, n_rep))]
    rt = [{"c1": c1, "c2": c2, "true_cos": true_cos, "seed": seed_base + w * 23, "n_rep": c} for w, c in enumerate(chunks) if c > 0]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        ro = list(ex.map(_repro_seq_worker, rt))
    rnt = sum(o["nt"] for o in ro)
    rck = sum(o["cov_k"] for o in ro)
    rlo, rhi = _cp(rck, rnt)
    return _finalize_row({
        "target_label": label_t, "c1": c1, "c2": c2, "true_cos_measured": true_cos, "n_rep": n_rep,
        "n_tested": rnt, "covered": rck, "cov_rate": rck / max(rnt, 1),
        "cp_low": rlo, "cp_high": rhi, "passed": rlo >= 0.93,
    }, gated=True)


def run_core_accuracy_suite(
    seed_base: int,
    n_rep: int,
    n_workers: int,
    *,
    retry_n_rep: int = RETRY_N_REP_FINAL,
    forced_retries: set[str] | None = None,
    only_keys: set[str] | None = None,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    forced = forced_retries or set()
    retry_log: list[dict[str, Any]] = []
    w_dir = _make_fixed_dir(M3, WORD_MAP[M3])
    cells: list[dict[str, Any]] = []
    idx = 0
    for kind in ("state", "contrast", "strand", "activity"):
        for ctrl_kind in ("builtin", "matched", "unmatched", "none"):
            key = f"core:{kind}:{ctrl_kind}"
            if only_keys is not None and key not in only_keys:
                idx += 1
                continue
            theta_pop = _high_precision_theta_pop(kind, ctrl_kind, w_dir, seed_base + 500 + idx * 100)
            row = _run_core_cell(kind, ctrl_kind, w_dir, theta_pop, seed_base + idx * 1000, n_rep, n_workers)
            if (not row["initial_passed"]) or (key in forced):
                is_forced = row["initial_passed"] and (key in forced)
                r_seed = seed_base + RETRY_SEED_OFFSET + idx * 1000
                t_rt = time.perf_counter()
                r_row = _run_core_cell(kind, ctrl_kind, w_dir, theta_pop, r_seed, retry_n_rep, n_workers)
                el_rt = time.perf_counter() - t_rt
                row["decided_by"] = "retry"
                row["final_passed"] = r_row["passed"]
                row["retry"] = r_row
                retry_log.append({"section": "core_accuracy", "key": key, "forced": is_forced, "retry_n_rep": retry_n_rep,
                                  "retry_seed_base": r_seed, "elapsed_s": el_rt, "initial_passed": row["initial_passed"],
                                  "retry_passed": r_row["passed"], "retry_row": r_row})
                print(f"    [RETRY] {key} forced={is_forced} n={retry_n_rep}: init={row['cov_rate']:.4f} retry={r_row['cov_rate']:.4f} pass={r_row['passed']} ({el_rt:.1f}s)", flush=True)
            cells.append(row)
            idx += 1

    # Composition mixture pooled truth (high-precision)
    mixture_row: dict[str, Any] | None = None
    mix_key = "core:contrast_mixture:none"
    if only_keys is None or mix_key in only_keys:
        w_mix = np.zeros(64); w_mix[1 * 16 + 2 * 4 + 1] = 1.0  # CGC
        w_mix = signature._center_vec(w_mix, 3); w_mix /= np.linalg.norm(w_mix)
        mix_pop = _high_precision_theta_pop("contrast", "none", w_mix, seed_base + 9999, mixture=True)
        mixture_row = _run_core_cell("contrast", "none", w_mix, mix_pop, seed_base + 80000, n_rep, n_workers, mixture=True)
        if (not mixture_row["initial_passed"]) or (mix_key in forced):
            is_forced = mixture_row["initial_passed"] and (mix_key in forced)
            r_seed = seed_base + RETRY_SEED_OFFSET + 80000
            t_rt = time.perf_counter()
            r_row = _run_core_cell("contrast", "none", w_mix, mix_pop, r_seed, retry_n_rep, n_workers, mixture=True)
            el_rt = time.perf_counter() - t_rt
            mixture_row["decided_by"] = "retry"
            mixture_row["final_passed"] = r_row["passed"]
            mixture_row["retry"] = r_row
            retry_log.append({"section": "core_accuracy", "key": mix_key, "forced": is_forced, "retry_n_rep": retry_n_rep,
                              "retry_seed_base": r_seed, "elapsed_s": el_rt, "initial_passed": mixture_row["initial_passed"],
                              "retry_passed": r_row["passed"], "retry_row": r_row})

    # End-to-end sequence-level reproducibility LCL at target true cosines ~0.5, ~0.7, ~0.9
    repro_seq: list[dict[str, Any]] = []
    if only_keys is None:
        for t_i, (label_t, c1, c2) in enumerate((("~0.5", 14.0, 20.0), ("~0.7", 18.0, 18.0), ("~0.9", 25.0, 10.0))):
            ra = np.random.default_rng(seed_base + 91000 + t_i * 50)
            rb = np.random.default_rng(seed_base + 91001 + t_i * 50)
            sa_big = _gen_seq_list(ra, [1500] * 1000, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=25.0, poisson=True)
            sb_big = _gen_seq_list(rb, [1500] * 1000, _C_BULK_ST, motif=MOTIF_MAP[M3], copies_per_2kb=c1, poisson=True)
            for arr in sb_big:
                for _ in range(int(rb.poisson(c2 * 0.75))):
                    p = int(rb.integers(0, 1497)); arr[p : p + 3] = ORTHO_MOTIF3
            sig_a_pop = signature.build_signature(io.corpus_from_sequences(sa_big, strand_mode="single"), [M3], name="pa", kind="strand", n_decoys=0, n_composition_shuffles=3, n_omnibus_boot=99, seed=seed_base + 91010 + t_i)
            sig_b_pop = signature.build_signature(io.corpus_from_sequences(sb_big, strand_mode="single"), [M3], name="pb", kind="strand", n_decoys=0, n_composition_shuffles=3, n_omnibus_boot=99, seed=seed_base + 91020 + t_i)
            true_cos = float(signature._cosine(sig_a_pop.entries[0].excess_vector, sig_b_pop.entries[0].excess_vector))

            rkey = f"core:repro:{label_t}"
            row = _run_repro_seq_target(label_t, c1, c2, true_cos, seed_base + 92000 + t_i * 1000, n_rep, n_workers)
            if (not row["initial_passed"]) or (rkey in forced):
                is_forced = row["initial_passed"] and (rkey in forced)
                r_seed = seed_base + RETRY_SEED_OFFSET + 92000 + t_i * 1000
                t_rt = time.perf_counter()
                r_row = _run_repro_seq_target(label_t, c1, c2, true_cos, r_seed, retry_n_rep, n_workers)
                el_rt = time.perf_counter() - t_rt
                row["decided_by"] = "retry"
                row["final_passed"] = r_row["passed"]
                row["retry"] = r_row
                retry_log.append({"section": "core_accuracy", "key": rkey, "forced": is_forced, "retry_n_rep": retry_n_rep,
                                  "retry_seed_base": r_seed, "elapsed_s": el_rt, "initial_passed": row["initial_passed"],
                                  "retry_passed": r_row["passed"], "retry_row": r_row})
            repro_seq.append(row)

    return {"cells": cells, "mixture_pooled_truth": mixture_row, "repro_seq_cos": repro_seq}, retry_log


# ---------------------------------------------------------------------------
# Section D: DMK-S42 exact parity check vs public detect_strand & detect_activity
# ---------------------------------------------------------------------------
def _exam_fast_one(corp: Corpus, det_kind: str, uids: list[str], lbl: np.ndarray | None,
                   frozen_sigs: dict[Mask, signature.FrozenSignature] | None, seed: int) -> dict[Mask, dict[str, Any]]:
    ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=5)
    cmap: dict[tuple[int, int, bytes], signature._PreparedSpanCache] = {}
    out: dict[Mask, dict[str, Any]] = {}
    for m in EXAM_MASKS:
        sc = signature._get_or_prepare_span_cache(
            cmap, corp, kind=det_kind, ctrl=ctrl, unit_ids=uids, unit_mode="sequence",
            block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
            min_span=m.span, seed=seed, warn_comp=False,
        )
        est = signature._estimate_dataset_mask(
            sc, m, kind=det_kind, ctrl=ctrl, min_cell_count=15, compute_cov=False,
            compute_omnibus=True, n_omnibus_boot=999, omnibus_subspace="antisymmetric",
            seed=seed, mask_tag=signature._derive_seed(300, *m.positions),
        )
        if est.status != "tested":
            out[m] = {"status": "untested", "label": "untested", "stat": float("nan"), "p": float("nan"), "flip_rate": float("nan"), "flip_pass": True}
            continue
        if frozen_sigs is not None:
            w = frozen_sigs[m].entries[0].antisymmetric_vector
            assert w is not None
            w = w / float(np.linalg.norm(w))
            th, se, df = signature._excess_stat_from_groups(w, est.u_excess, est.groups)
            pv = float(2.0 * sp_stats.t.sf(abs(th / max(se, 1e-30)), df=df))
            flip = signature._run_strand_flip_check(
                est, w=w, se_ref=se, df_ref=df, subspace="antisymmetric", alpha=0.05,
                n_flips=1000, seed=seed, orig_unit_labels_x=sc.tgt_bundle.raw_unit_labels_x,
                orig_unit_labels_y=sc.tgt_bundle.raw_unit_labels_y, corpus_labels=lbl,
            )
            st_val = th
        else:
            st_val, pv = est.omnibus_stat, est.omnibus_p
            flip = signature._run_strand_flip_check(
                est, w=None, subspace="antisymmetric", alpha=0.05, n_flips=1000, seed=seed,
                orig_unit_labels_x=sc.tgt_bundle.raw_unit_labels_x,
                orig_unit_labels_y=sc.tgt_bundle.raw_unit_labels_y, corpus_labels=lbl,
            )
        cal_lbl, _ = signature._evaluate_scope(
            status="tested", kind=det_kind, order=m.order, control_kind="builtin", unit_ids_supplied=True,
            n_units=est.n_units, n_units_x=est.n_units_x, n_units_y=est.n_units_y,
            effective_n_units=est.effective_n_units, effective_n_units_x=est.effective_n_units_x, effective_n_units_y=est.effective_n_units_y,
            max_unit_share=est.max_unit_share, max_unit_share_x=est.max_unit_share_x, max_unit_share_y=est.max_unit_share_y,
            paired_units=est.paired_units, strand_flip_check=flip,
        )
        out[m] = {"status": "tested", "label": cal_lbl, "stat": st_val, "p": pv, "flip_rate": flip.reject_rate, "flip_pass": flip.passed}
    return out


def _parity_one_worker(args: tuple[str, str, int, int, dict[str, list[float]]]) -> dict[str, Any]:
    det_kind, form, i, seed_base, sig_ws_raw = args
    fsigs = {m: _make_frozen_sig_from_dir(m, np.asarray(sig_ws_raw[str(list(m.positions))], dtype=np.float64), f"par_{m.order}") for m in EXAM_MASKS}
    s = seed_base + i * 37 + (0 if det_kind == "strand" else 5000)
    rng = np.random.default_rng(s)
    sx = _gen_seq_list(rng, [2000] * 40, _C_BULK_ST)
    if det_kind == "strand":
        corp = io.corpus_from_sequences(sx, strand_mode="single")
        uids = [f"g{j}" for j in range(40)]; lbl = None
        if form == "omnibus":
            pub = signature.detect_strand(corp, list(EXAM_MASKS), unit_ids=uids, n_omnibus_boot=999, n_strand_flips=1000, seed=s)
            fast = _exam_fast_one(corp, det_kind, uids, lbl, None, s)
        else:
            pub = [
                signature.detect_strand(corp, [m], signature=fsigs[m], unit_ids=uids, n_omnibus_boot=999, n_strand_flips=1000, seed=s)[0]
                for m in EXAM_MASKS
            ]
            fast = _exam_fast_one(corp, det_kind, uids, lbl, fsigs, s)
    else:
        sy = _gen_seq_list(rng, [2000] * 40, _C_BULK_ST)
        lbl = np.array([1] * 40 + [0] * 40, dtype=np.int32)
        corp = io.corpus_from_sequences(sx + sy, strand_mode="single", labels=lbl)
        uids = [f"x{j}" for j in range(40)] + [f"y{j}" for j in range(40)]
        if form == "omnibus":
            pub = signature.detect_activity(corp, list(EXAM_MASKS), unit_ids=uids, n_omnibus_boot=999, n_strand_flips=1000, seed=s)
            fast = _exam_fast_one(corp, det_kind, uids, lbl, None, s)
        else:
            pub = [
                signature.detect_activity(corp, [m], signature=fsigs[m], unit_ids=uids, n_omnibus_boot=999, n_strand_flips=1000, seed=s)[0]
                for m in EXAM_MASKS
            ]
            fast = _exam_fast_one(corp, det_kind, uids, lbl, fsigs, s)
    run_ok = True
    max_st = max_p = max_fl = 0.0
    for pr in pub:
        fr = fast[pr.mask]
        if pr.status != fr["status"] or pr.calibration_label != fr["label"]:
            run_ok = False
        if pr.status == "tested" and fr["status"] == "tested":
            ds = abs(pr.stat - fr["stat"])
            dp = abs(pr.p_value - fr["p"])
            df = abs((pr.strand_flip_check.reject_rate if pr.strand_flip_check else 0.0) - fr["flip_rate"])
            max_st = max(max_st, ds); max_p = max(max_p, dp); max_fl = max(max_fl, df)
            if ds > 1e-12 or dp > 1e-12 or df > 1e-12:
                run_ok = False
    return {"ok": run_ok, "max_st": max_st, "max_p": max_p, "max_fl": max_fl}


def run_parity_check(seed_base: int, n_runs: int = 50, n_workers: int = 1) -> dict[str, Any]:
    """DMK-S42: verify exact match vs public detect_strand & detect_activity on >=50 runs/detector."""
    sig_ws_raw = {str(list(m.positions)): _make_fixed_dir(m, WORD_MAP[m]).tolist() for m in EXAM_MASKS}
    summary = []
    for det_kind in ("strand", "activity"):
        for form in ("omnibus", "signature"):
            tasks = [(det_kind, form, i, seed_base, sig_ws_raw) for i in range(n_runs)]
            if n_workers > 1:
                with ProcessPoolExecutor(max_workers=min(n_workers, n_runs)) as ex:
                    outs = list(ex.map(_parity_one_worker, tasks))
            else:
                outs = [_parity_one_worker(t) for t in tasks]
            n_ok = sum(1 for o in outs if o["ok"])
            max_st = max((o["max_st"] for o in outs), default=0.0)
            max_p = max((o["max_p"] for o in outs), default=0.0)
            max_fl = max((o["max_fl"] for o in outs), default=0.0)
            summary.append({
                "detector": det_kind, "form": form, "n_runs": n_runs, "n_exact_runs": n_ok,
                "max_abs_stat_diff": max_st, "max_abs_p_diff": max_p, "max_abs_flip_diff": max_fl,
                "passed": (n_ok == n_runs and max_st <= 1e-12 and max_p <= 1e-12 and max_fl <= 1e-12),
            })
    return {"passed": all(r["passed"] for r in summary), "rows": summary}


# ---------------------------------------------------------------------------
# Section E: DMK-S40 real batch test calling public signature.batch_project()
# ---------------------------------------------------------------------------
def _batch_trial_worker(args: tuple[int, int]) -> float:
    """Real batch_project() on 200 sequence comparisons (4 sigs x 50 targets).

    When n_real == 20, signatures s0..s3 carry independent samples of the planted
    TAG direction and targets t0..t4 carry TAG (20 true pairs), while t5..t49 are
    independent null targets (180 strict H_0: w.u_target = 0 null pairs; max
    shared-target correlation block size is 4 rather than 20).
    """
    n_real, seed = args
    G, L = 40, 2000
    sigs = []
    for s_i in range(4):
        rng = np.random.default_rng(seed * 100 + s_i)
        plant = 15.0 if n_real == 20 else 0.0
        seqs = _gen_seq_list(rng, [L] * G, _C_BULK_ST, motif=MOTIF_MAP[M3] if plant > 0 else None, copies_per_2kb=plant, poisson=True)
        c = io.corpus_from_sequences(seqs, strand_mode="single")
        sigs.append(signature.build_signature(
            c, [M3], name=f"s{s_i}", kind="strand", unit_ids=[f"su{j}" for j in range(G)],
            n_decoys=0, n_composition_shuffles=3, n_omnibus_boot=99, seed=seed * 100 + s_i,
        ))
    targets = []
    for t_i in range(50):
        rng = np.random.default_rng(seed * 100 + 50 + t_i)
        plant = 15.0 if (n_real == 20 and t_i < 5) else 0.0
        seqs = _gen_seq_list(rng, [L] * G, _C_BULK_ST, motif=MOTIF_MAP[M3] if plant > 0 else None, copies_per_2kb=plant, poisson=True)
        c = io.corpus_from_sequences(seqs, strand_mode="single")
        targets.append(signature.TargetSpec(
            name=f"t{t_i}", corpus=c, target_kind="strand", unit_ids=[f"tu{j}" for j in range(G)],
        ))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        tbl = signature.batch_project(
            sigs, targets, mode="explore", alpha=0.05,
            n_composition_shuffles=3, n_random_decoys=0, n_omnibus_boot=99, n_strand_flips=0, seed=seed,
        )
    real_set = {(f"s{si}", f"t{ti}") for si in range(4) for ti in range(5)} if n_real == 20 else set()
    n_rej = 0; n_fp = 0
    for r in tbl.rows:
        if r["rejected"]:
            n_rej += 1
            if (r["signature_name"], r["target_name"]) not in real_set:
                n_fp += 1
    return (n_fp / n_rej) if n_rej > 0 else 0.0


def _run_batch_one(n_real: int, seed_base: int, n_trials: int, n_workers: int) -> dict[str, Any]:
    t0 = time.perf_counter()
    tasks = [(n_real, seed_base + n_real * 10000 + i) for i in range(n_trials)]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        fdps = list(ex.map(_batch_trial_worker, tasks))
    avg_fdr = float(np.mean(fdps))
    el = time.perf_counter() - t0
    print(f"    batch real={n_real:2d} ({n_trials} trials x 200 cmp): avg_fdr={avg_fdr:.4f} ({el:.1f}s)", flush=True)
    return _finalize_row({
        "n_real": n_real, "n_trials": n_trials, "comparisons_per_trial": 200,
        "avg_fdr": avg_fdr, "elapsed_s": el, "passed": avg_fdr <= 0.06,
    }, gated=True)


def run_batch_suite(
    seed_base: int,
    n_trials: int,
    n_workers: int,
    *,
    retry_n_trials: int = RETRY_N_REP_FINAL,
    forced_retries: set[str] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    forced = forced_retries or set()
    retry_log: list[dict[str, Any]] = []
    out: list[dict[str, Any]] = []
    for n_real in (0, 20):
        key = f"batch:real={n_real}"
        row = _run_batch_one(n_real, seed_base, n_trials, n_workers)
        if (not row["initial_passed"]) or (key in forced):
            is_forced = row["initial_passed"] and (key in forced)
            r_seed = seed_base + RETRY_SEED_OFFSET
            r_row = _run_batch_one(n_real, r_seed, retry_n_trials, n_workers)
            row["decided_by"] = "retry"
            row["final_passed"] = r_row["passed"]
            row["retry"] = r_row
            retry_log.append({"section": "batch", "key": key, "forced": is_forced, "retry_n_rep": retry_n_trials,
                              "retry_seed_base": r_seed, "elapsed_s": r_row["elapsed_s"],
                              "initial_passed": row["initial_passed"], "retry_passed": r_row["passed"], "retry_row": r_row})
        out.append(row)
    return out, retry_log


# ---------------------------------------------------------------------------
# Section F: Exam Parts 1-4 (both forms DMK-S41, p<=0.01, combined, known limits, flip check)
# ---------------------------------------------------------------------------
def _exam_fp_power_worker(args: dict[str, Any]) -> dict[str, Any]:
    det_kind, setting, seed, n_rep = args["det_kind"], args["setting"], int(args["seed"]), int(args["n_rep"])
    copies = float(args.get("copies", 0.0))
    reverse = bool(args.get("reverse", False))
    sig_ws = {m: np.asarray(args["sig_ws"][str(list(m.positions))], dtype=np.float64) for m in EXAM_MASKS}
    comp_ws_raw = args.get("comp_ws")
    comp_ws = (
        None
        if comp_ws_raw is None
        else {m: np.asarray(comp_ws_raw[str(list(m.positions))], dtype=np.float64) for m in EXAM_MASKS}
    )
    ctrl = signature.ControlSpec(kind="builtin", window_bp=100, n_shuffles=5)
    run_flip = bool(args.get("run_flip", True))

    out: dict[str, Any] = {}
    for m in EXAM_MASKS:
        mk = str(list(m.positions))
        out[mk] = {
            "nt": 0, "cal": 0,
            "om_05": 0, "om_01": 0, "om_flip_fail": 0, "om_raw_05": 0, "om_raw_01": 0,
            "sg_05": 0, "sg_01": 0, "sg_flip_fail": 0, "sg_rev": 0, "sg_raw_05": 0, "sg_raw_01": 0,
            "sgc_05": 0, "sgc_01": 0, "sgc_flip_fail": 0, "sgc_raw_05": 0, "sgc_raw_01": 0,
        }

    for rep in range(n_rep):
        r_s = np.random.default_rng(seed * 10000 + rep)
        mask_rep = False
        plant_both = False
        # Default lengths & models
        lens_x = [2000] * 100; lens_y = [2000] * 100
        bx, ix, il, st_i, fl_i = _C_BULK_ST, None, 0, False, 0.0
        by, iy, ily = _C_BULK_ST, None, 0
        ux = [f"x{i}" for i in range(100)]; uy = [f"y{i}" for i in range(100)]
        sym_u = False

        if setting == "no_comp_change":
            pass
        elif setting == "constant_skew":
            bx = by = _C_CONST_SK
        elif setting == "balanced_islands":
            ix, il, fl_i = _C_ISL_BAL, 200, 0.5
        elif setting == "strong_unrelated_pattern":
            sym_u = True
        elif setting == "uneven_gene_lengths":
            lens_x = np.clip(r_s.lognormal(math.log(2000), 0.7, size=100).astype(int), 500, 8000).tolist()
            lens_y = np.clip(r_s.lognormal(math.log(2000), 0.7, size=100).astype(int), 500, 8000).tolist()
        elif setting == "labelled_families":
            # 40 families x 2 correlated copies x 3000 bp (keeps r=4 >= 95% tested under CpG depletion!)
            lens_x = [3000] * 80; lens_y = [3000] * 80
            ux = [f"fx{i // 2}" for i in range(80)]; uy = [f"fy{i // 2}" for i in range(80)]
        elif setting == "smallest_allowed":
            lens_x = [7000] * 30; lens_y = [7000] * 30
            ux = [f"x{i}" for i in range(30)]; uy = [f"y{i}" for i in range(30)]
        elif setting == "unequal_group_sizes":
            lens_x = [7000] * 35; lens_y = [2000] * 150
            ux = [f"x{i}" for i in range(35)]; uy = [f"y{i}" for i in range(150)]
        elif setting == "unbal_islands_200_both":
            ix, il = _C_ISL_UNB_10, 200; iy, ily = _C_ISL_UNB_10, 200
        elif setting == "unbal_islands_200_one_group":
            ix, il = _C_ISL_UNB_10, 200
        elif setting == "unbal_islands_300_both":
            ix, il = _C_ISL_UNB_10, 300; iy, ily = _C_ISL_UNB_10, 300
        elif setting == "unbal_islands_300_one_group":
            ix, il = _C_ISL_UNB_10, 300
        elif setting == "strongly_skewed_first_kb":
            bx = by = _C_KB_BG; ix, il, st_i = _C_KB_FG, 1000, True
        elif setting == "known_limit_300_skew_0.20":
            ix, il = _C_ISL_UNB_20, 300; iy, ily = _C_ISL_UNB_20, 300
        elif setting == "known_limit_300_skew_0.30":
            ix, il = _C_ISL_UNB_30, 300; iy, ily = _C_ISL_UNB_30, 300
        elif setting == "comb_unbal_uneven_families":
            lens_x = np.clip(r_s.lognormal(math.log(2800), 0.65, size=80).astype(int), 600, 9000).tolist()
            lens_y = np.clip(r_s.lognormal(math.log(2800), 0.65, size=80).astype(int), 600, 9000).tolist()
            ix, il = _C_ISL_UNB_10, 200; iy, ily = _C_ISL_UNB_10, 200
            ux = [f"fx{i // 2}" for i in range(80)]; uy = [f"fy{i // 2}" for i in range(80)]
        elif setting == "comb_short_masked_repeats":
            lens_x = [4000] * 100; lens_y = [4000] * 100
            mask_rep = True
        elif setting == "comb_same_planted_both_groups":
            plant_both = True
        else:
            raise ValueError(setting)

        if setting in ("unbal_islands_200_one_group", "unbal_islands_300_one_group") and det_kind == "strand":
            sx = _gen_seq_list(r_s, lens_x[:50], bx, ix, il, st_i, fl_i) + _gen_seq_list(r_s, lens_x[50:], bx)
        else:
            sx = _gen_seq_list(r_s, lens_x, bx, ix, il, st_i, fl_i,
                               motif=(3, 0, 2) if sym_u else None, copies_per_2kb=20.0 if sym_u else 0.0,
                               sym_motif_both_strands=sym_u)
        if copies > 0.0 or plant_both:
            cp_use = 15.0 if plant_both else copies
            for arr_s in sx:
                for mm in EXAM_MASKS:
                    n_c = int(r_s.poisson(cp_use * (arr_s.size / 2000.0)))
                    _plant_mask_motif(arr_s, mm, WORD_MAP[mm], n_c, r_s, reverse=reverse)
        if det_kind == "strand":
            sy = []
        else:
            sy = _gen_seq_list(r_s, lens_y, by, iy, ily)
            if plant_both:
                for arr_s in sy:
                    for mm in EXAM_MASKS:
                        n_c = int(r_s.poisson(15.0 * (arr_s.size / 2000.0)))
                        _plant_mask_motif(arr_s, mm, WORD_MAP[mm], n_c, r_s, reverse=False)

        if setting in ("labelled_families", "comb_unbal_uneven_families"):
            mut_x = []
            for i in range(0, len(sx), 2):
                base = sx[i]; c2 = base.copy(); fl = r_s.random(c2.size) < 0.02
                c2[fl] = r_s.integers(0, 4, size=int(fl.sum()), dtype=np.uint8)
                mut_x.extend([base, c2])
            sx = mut_x
            if det_kind == "activity":
                mut_y = []
                for i in range(0, len(sy), 2):
                    base = sy[i]; c2 = base.copy(); fl = r_s.random(c2.size) < 0.02
                    c2[fl] = r_s.integers(0, 4, size=int(fl.sum()), dtype=np.uint8)
                    mut_y.extend([base, c2])
                sy = mut_y

        if mask_rep:
            sx = _apply_masked_gaps_and_repeats(sx, r_s)
            if det_kind == "activity":
                sy = _apply_masked_gaps_and_repeats(sy, r_s)

        if det_kind == "strand":
            seqs = sx; lbl = None; uids = ux
        else:
            seqs = sx + sy; lbl = np.array([1] * len(sx) + [0] * len(sy), dtype=np.int32); uids = ux + uy

        corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=lbl)
        cmap: dict[tuple[int, int, bytes], signature._PreparedSpanCache] = {}
        r_seed = seed * 10000 + rep
        for m in EXAM_MASKS:
            mk = str(list(m.positions))
            sc = signature._get_or_prepare_span_cache(
                cmap, corp, kind=det_kind, ctrl=ctrl, unit_ids=uids, unit_mode="sequence",
                block_size=50_000, max_blocks=256, labels=lbl, label_x=1, label_y=0,
                min_span=m.span, seed=r_seed, warn_comp=False,
            )
            est = signature._estimate_dataset_mask(
                sc, m, kind=det_kind, ctrl=ctrl, min_cell_count=15, compute_cov=False,
                compute_omnibus=True, n_omnibus_boot=999, omnibus_subspace="antisymmetric",
                seed=r_seed, mask_tag=signature._derive_seed(300, *m.positions),
            )
            if est.status != "tested":
                continue
            cal_lbl, _ = signature._evaluate_scope(
                status="tested", kind=det_kind, order=m.order, control_kind="builtin",
                unit_ids_supplied=True, n_units=est.n_units, n_units_x=est.n_units_x, n_units_y=est.n_units_y,
                effective_n_units=est.effective_n_units, effective_n_units_x=est.effective_n_units_x, effective_n_units_y=est.effective_n_units_y,
                max_unit_share=est.max_unit_share, max_unit_share_x=est.max_unit_share_x, max_unit_share_y=est.max_unit_share_y,
                paired_units=est.paired_units,
            )
            row = out[mk]
            row["nt"] += 1
            if cal_lbl == "calibrated":
                row["cal"] += 1

            # 1) Omnibus form (DMK-S41) + ungated uncorrected rate (DMK-S43)
            if est.omnibus_p <= 0.05:
                row["om_05"] += 1
            if est.omnibus_p <= 0.01:
                row["om_01"] += 1
            if math.isfinite(est.raw_omnibus_p):
                if est.raw_omnibus_p <= 0.05:
                    row["om_raw_05"] += 1
                if est.raw_omnibus_p <= 0.01:
                    row["om_raw_01"] += 1
            if run_flip:
                fl_om = signature._run_strand_flip_check(
                    est, w=None, subspace="antisymmetric", alpha=0.05, n_flips=1000, seed=r_seed,
                    orig_unit_labels_x=sc.tgt_bundle.raw_unit_labels_x,
                    orig_unit_labels_y=sc.tgt_bundle.raw_unit_labels_y, corpus_labels=lbl,
                )
                if not fl_om.passed:
                    row["om_flip_fail"] += 1

            # 2) Frozen-signature form on the exact same data (DMK-S41) + ungated uncorrected rate
            w = sig_ws[m]
            th, se, df = signature._excess_stat_from_groups(w, est.u_excess, est.groups)
            pv_s = float(2.0 * sp_stats.t.sf(abs(th / max(se, 1e-30)), df=df))
            if pv_s <= 0.05:
                row["sg_05"] += 1
                if th < 0.0:
                    row["sg_rev"] += 1
            if pv_s <= 0.01:
                row["sg_01"] += 1
            th_r, se_r, df_r = signature._excess_stat_from_groups(w, est.u_raw, est.raw_groups)
            pv_sr = float(2.0 * sp_stats.t.sf(abs(th_r / max(se_r, 1e-30)), df=df_r))
            if pv_sr <= 0.05:
                row["sg_raw_05"] += 1
            if pv_sr <= 0.01:
                row["sg_raw_01"] += 1
            if run_flip:
                fl_sg = signature._run_strand_flip_check(
                    est, w=w, se_ref=se, df_ref=df, subspace="antisymmetric", alpha=0.05, n_flips=1000, seed=r_seed,
                    orig_unit_labels_x=sc.tgt_bundle.raw_unit_labels_x,
                    orig_unit_labels_y=sc.tgt_bundle.raw_unit_labels_y, corpus_labels=lbl,
                )
                if not fl_sg.passed:
                    row["sg_flip_fail"] += 1

            # 3) Composition-aligned frozen signature on the exact same data (DMK-S43)
            if comp_ws is not None:
                wc = comp_ws[m]
                thc, sec, dfc = signature._excess_stat_from_groups(wc, est.u_excess, est.groups)
                pv_c = float(2.0 * sp_stats.t.sf(abs(thc / max(sec, 1e-30)), df=dfc))
                if pv_c <= 0.05:
                    row["sgc_05"] += 1
                if pv_c <= 0.01:
                    row["sgc_01"] += 1
                thcr, secr, dfcr = signature._excess_stat_from_groups(wc, est.u_raw, est.raw_groups)
                pv_cr = float(2.0 * sp_stats.t.sf(abs(thcr / max(secr, 1e-30)), df=dfcr))
                if pv_cr <= 0.05:
                    row["sgc_raw_05"] += 1
                if pv_cr <= 0.01:
                    row["sgc_raw_01"] += 1
                if run_flip:
                    fl_c = signature._run_strand_flip_check(
                        est, w=wc, se_ref=sec, df_ref=dfc, subspace="antisymmetric", alpha=0.05, n_flips=1000, seed=r_seed,
                        orig_unit_labels_x=sc.tgt_bundle.raw_unit_labels_x,
                        orig_unit_labels_y=sc.tgt_bundle.raw_unit_labels_y, corpus_labels=lbl,
                    )
                    if not fl_c.passed:
                        row["sgc_flip_fail"] += 1
    return out


def run_exam_parts(
    seed_base: int,
    n_rep: int,
    n_workers: int,
    *,
    retry_n_rep: int = RETRY_N_REP_FINAL,
    forced_retries: set[str] | None = None,
    only_changed: bool = False,
) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
    forced = forced_retries or set()
    retry_log: list[dict[str, Any]] = []
    timings: dict[str, Any] = {}
    sig_ws = {str(list(m.positions)): _make_fixed_dir(m, WORD_MAP[m]).tolist() for m in EXAM_MASKS}
    t_cb = time.perf_counter()
    comp_bias_map = _build_comp_bias_signatures(seed_base, n_workers, sig_ws)
    timings["build_comp_bias_s"] = time.perf_counter() - t_cb
    print(f"    built {len(comp_bias_map)} DMK-S43 composition-bias signatures (1,500 genes each) ({timings['build_comp_bias_s']:.1f}s)", flush=True)

    ordinary = [
        "no_comp_change", "constant_skew", "balanced_islands", "strong_unrelated_pattern",
        "uneven_gene_lengths", "labelled_families", "smallest_allowed", "unequal_group_sizes",
    ]
    stress = [
        "unbal_islands_200_both", "unbal_islands_200_one_group",
        "unbal_islands_300_both", "unbal_islands_300_one_group",
        "strongly_skewed_first_kb",
    ]
    known_limits = ["known_limit_300_skew_0.20", "known_limit_300_skew_0.30"]
    combined_both = ["comb_unbal_uneven_families", "comb_short_masked_repeats"]

    def _run_setting_once(
        det_kind: str,
        setting: str,
        bound05: float | None,
        bound01: float | None,
        run_n_rep: int,
        run_seed_base: int,
        *,
        copies: float = 0.0,
        reverse: bool = False,
        is_power: bool = False,
        is_dir: bool = False,
        tag: str = "exam",
    ) -> tuple[list[dict[str, Any]], float]:
        t_g = time.perf_counter()
        chunks = [run_n_rep // n_workers + (1 if w < run_n_rep % n_workers else 0) for w in range(min(n_workers, run_n_rep))]
        s_tag = int.from_bytes(hashlib.sha256(f"{det_kind}:{setting}:{copies}:{reverse}".encode()).digest()[:4], "little") % 1000000
        comp_ws = comp_bias_map.get(setting) if (not is_power and not is_dir and setting in comp_bias_map) else None
        tasks = [
            {"det_kind": det_kind, "setting": setting, "copies": copies, "reverse": reverse,
             "sig_ws": sig_ws, "comp_ws": comp_ws, "run_flip": (not is_power and not is_dir),
             "seed": run_seed_base + s_tag * 10 + w * 31, "n_rep": c}
            for w, c in enumerate(chunks) if c > 0
        ]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            outs = list(ex.map(_exam_fp_power_worker, tasks))
        rows: list[dict[str, Any]] = []
        brief: list[str] = []
        for m in EXAM_MASKS:
            mk = str(list(m.positions))
            nt = sum(o[mk]["nt"] for o in outs)
            un = run_n_rep - nt
            tf = nt / max(run_n_rep, 1)
            cal = sum(o[mk]["cal"] for o in outs)
            forms: list[tuple[str, str, str, str, str, str]] = [
                ("omnibus", "om_05", "om_01", "om_flip_fail", "om_raw_05", "om_raw_01"),
                ("signature", "sg_05", "sg_01", "sg_flip_fail", "sg_raw_05", "sg_raw_01"),
            ]
            if is_dir:
                forms = [("signature", "sg_05", "sg_01", "sg_flip_fail", "sg_raw_05", "sg_raw_01")]
            elif comp_ws is not None:
                forms.append(("signature_comp_aligned", "sgc_05", "sgc_01", "sgc_flip_fail", "sgc_raw_05", "sgc_raw_01"))

            for form, k05, k01, kf, kr05, kr01 in forms:
                r05 = sum(o[mk][k05] for o in outs)
                r01 = sum(o[mk][k01] for o in outs)
                ff = sum(o[mk][kf] for o in outs)
                rev = sum(o[mk]["sg_rev"] for o in outs) if form == "signature" else 0
                lo05, hi05 = _cp(r05, nt)
                lo01, hi01 = _cp(r01, nt)
                is_gated = True
                if is_dir:
                    ok: bool | None = (tf >= 0.95) and ((rev / max(r05, 1)) >= 0.99)
                elif is_power:
                    if form == "omnibus":
                        ok = None
                        is_gated = False
                    else:
                        ok = (tf >= 0.95) and ((r05 / max(nt, 1)) >= (0.90 if copies == 20.0 else 0.0))
                        is_gated = (copies == 20.0)
                elif bound05 is None:
                    ok = None
                    is_gated = False
                else:
                    ok = (tf >= 0.95) and (hi05 <= bound05) and (hi01 <= (bound01 if bound01 is not None else 1.0))

                row_d: dict[str, Any] = {
                    "detector": det_kind, "form": form, "setting": setting, "mask": list(m.positions),
                    "order": m.order, "n_rep": run_n_rep, "n_tested": nt, "n_untested": un, "tested_frac": tf,
                    "n_calibrated": cal, "n_failed_self_check": ff,
                    "rej_05": r05, "rate_05": r05 / max(nt, 1), "cp05_low": lo05, "cp05_high": hi05,
                    "rej_01": r01, "rate_01": r01 / max(nt, 1), "cp01_low": lo01, "cp01_high": hi01,
                    "n_reversed_among_sig": rev, "bound_05": bound05, "bound_01": bound01, "passed": ok,
                }
                if is_power:
                    row_d["copies_per_2kb"] = copies
                    row_d["power_note"] = (
                        "Frozen signature matches the planted pattern exactly."
                        if form == "signature"
                        else "Omnibus power (ungated); no frozen signature supplied."
                    )
                if setting in COMP_SETTINGS and not is_power and not is_dir:
                    rr05 = sum(o[mk][kr05] for o in outs)
                    rr01 = sum(o[mk][kr01] for o in outs)
                    row_d["uncorr_rej_05"] = rr05
                    row_d["uncorr_rate_05"] = rr05 / max(nt, 1)
                    row_d["uncorr_rej_01"] = rr01
                    row_d["uncorr_rate_01"] = rr01 / max(nt, 1)
                rows.append(_finalize_row(row_d, gated=is_gated))
            if is_power:
                s_r = [rr for rr in rows if rr["mask"] == list(m.positions) and rr["form"] == "signature"][-1]
                o_r = [rr for rr in rows if rr["mask"] == list(m.positions) and rr["form"] == "omnibus"][-1]
                brief.append(f"{mk}:sg={s_r['rej_05']}/{nt},om={o_r['rej_05']}/{nt}")
            elif comp_ws is not None:
                c_r = [rr for rr in rows if rr["mask"] == list(m.positions) and rr["form"] == "signature_comp_aligned"][-1]
                brief.append(f"{mk}:cb={c_r['rej_05']}/{nt}(raw={c_r['uncorr_rej_05']})")
            else:
                r0 = [rr for rr in rows if rr["mask"] == list(m.positions)][0]
                brief.append(f"{mk}:{r0['rej_05']}/{nt}")
        el = time.perf_counter() - t_g
        print(f"    {tag:4s} {det_kind:8s} {setting:29s} cp={copies:4.1f} rev={int(reverse)} n={run_n_rep:5d}: {' '.join(brief)} ({el:.1f}s)", flush=True)
        return rows, el

    def _run_setting(
        section_name: str,
        det_kind: str,
        setting: str,
        bound05: float | None,
        bound01: float | None,
        *,
        copies: float = 0.0,
        reverse: bool = False,
        is_power: bool = False,
        is_dir: bool = False,
    ) -> list[dict[str, Any]]:
        rows, el = _run_setting_once(
            det_kind, setting, bound05, bound01, n_rep, seed_base,
            copies=copies, reverse=reverse, is_power=is_power, is_dir=is_dir, tag="exam",
        )
        timings.setdefault(section_name, {})[f"{det_kind}:{setting}:cp={copies}:rev={int(reverse)}"] = el

        # DMK-S44: single automatic retry for eligible gated settings (NO retry for known_limits/ungated)
        if bound05 is None and not is_power and not is_dir:
            return rows
        key = f"{det_kind}:{setting}" if (not is_power and not is_dir) else (
            f"{det_kind}:{setting}:cp={copies:g}" if is_power else f"{det_kind}:{setting}:rev=1"
        )
        missed_idxs = [i for i, r in enumerate(rows) if r["gated"] and r["initial_passed"] is False]
        is_forced = (not missed_idxs) and (key in forced)
        if not missed_idxs and not is_forced:
            return rows
        if is_forced:
            # Force-trigger the first gated row so rehearsal proves sibling passing rows stay decided_by="initial".
            target_idxs = [i for i, r in enumerate(rows) if r["gated"]][:1]
        else:
            target_idxs = missed_idxs

        retry_rows, r_el = _run_setting_once(
            det_kind, setting, bound05, bound01, retry_n_rep, seed_base + RETRY_SEED_OFFSET,
            copies=copies, reverse=reverse, is_power=is_power, is_dir=is_dir, tag="RTRY",
        )
        for idx_r in target_idxs:
            rr = retry_rows[idx_r]
            rows[idx_r]["decided_by"] = "retry"
            rows[idx_r]["final_passed"] = rr["passed"]
            rows[idx_r]["retry"] = {k: rr[k] for k in rr if k not in ("initial_passed", "final_passed", "decided_by", "retry")}
        retry_log.append({
            "section": section_name, "key": key, "forced": is_forced,
            "retry_n_rep": retry_n_rep, "retry_seed_base": seed_base + RETRY_SEED_OFFSET,
            "elapsed_s": r_el, "decided_row_indices": target_idxs,
            "all_retry_rows": [{k: rr[k] for k in rr if k not in ("initial_passed", "final_passed", "decided_by", "retry")} for rr in retry_rows],
        })
        return rows

    def _keep(dk: str, s: str) -> bool:
        if not only_changed:
            return True
        return (s in COMP_SETTINGS) or (f"{dk}:{s}" in forced)

    fp_ord = [r for dk in ("strand", "activity") for s in ordinary if _keep(dk, s) for r in _run_setting("fp_ordinary", dk, s, 0.07, 0.02)]
    fp_str = [r for dk in ("strand", "activity") for s in stress if _keep(dk, s) for r in _run_setting("fp_stress", dk, s, 0.10, 0.04)]
    fp_comb = [r for dk in ("strand", "activity") for s in combined_both if _keep(dk, s) for r in _run_setting("fp_combined", dk, s, 0.10, 0.04)]
    if _keep("activity", "comb_same_planted_both_groups"):
        fp_comb.extend(_run_setting("fp_combined", "activity", "comb_same_planted_both_groups", 0.10, 0.04))
    fp_lim = [r for dk in ("strand", "activity") for s in known_limits if _keep(dk, s) for r in _run_setting("fp_known_limits", dk, s, None, None)]
    power = [r for dk in ("strand", "activity") for cp_v in (5.0, 10.0, 15.0, 20.0) for r in _run_setting("power_curve", dk, "no_comp_change", 0.90 if cp_v == 20.0 else 0.0, None, copies=cp_v, is_power=True)]
    direction = [] if only_changed else [r for dk in ("strand", "activity") for r in _run_setting("direction", dk, "no_comp_change", 0.99, None, copies=20.0, reverse=True, is_dir=True)]

    # Labels (>= 99% exact expected label; using default n_strand_flips=1000; NO retry per §3.2)
    label_rows: list[dict[str, Any]] = []
    if not only_changed:
        n_lbl = 100 if n_rep < 1000 else 500
        rng_l = np.random.default_rng(seed_base + 888888)
        counts = {k: 0 for k in ("small_g", "no_units", "custom_ctrl", "no_ctrl", "halved_se", "sparse", "asym_gap")}
        m_asym = Mask((0, 1, 3))
        for _ in range(n_lbl):
            s_i = int(rng_l.integers(0, 1_000_000))
            c35 = io.corpus_from_sequences(_gen_seq_list(np.random.default_rng(s_i), [1000] * 35, _C_BULK_ST), strand_mode="single")
            u35 = [f"g{j}" for j in range(35)]
            c20 = io.corpus_from_sequences(_gen_seq_list(np.random.default_rng(s_i + 1), [1000] * 20, _C_BULK_ST), strand_mode="single")
            u20 = [f"g{j}" for j in range(20)]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                if signature.detect_strand(c20, [M3], unit_ids=u20, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=1000, seed=s_i)[0].calibration_label == "outside calibrated scope":
                    counts["small_g"] += 1
                if signature.detect_strand(c35, [M3], unit_ids=None, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=1000, seed=s_i)[0].calibration_label == "outside calibrated scope":
                    counts["no_units"] += 1
                if signature.detect_strand(c35, [M3], unit_ids=u35, control=signature.ControlSpec(kind="unmatched", corpus=c20, unit_ids=u20), n_omnibus_boot=99, n_strand_flips=1000, seed=s_i)[0].calibration_label == "outside calibrated scope":
                    counts["custom_ctrl"] += 1
                if signature.detect_strand(c35, [M3], unit_ids=u35, control="none", n_omnibus_boot=99, n_strand_flips=1000, seed=s_i)[0].calibration_label == "no control":
                    counts["no_ctrl"] += 1
                if signature.detect_strand(c35, [M3], unit_ids=u35, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=1000, seed=s_i, _se_scale=0.5)[0].calibration_label == "failed self-check":
                    counts["halved_se"] += 1
                c_sp = io.corpus_from_sequences(_gen_seq_list(np.random.default_rng(s_i + 2), [40] * 10, _C_BULK_ST), strand_mode="single")
                if signature.detect_strand(c_sp, [M3], unit_ids=[f"s{j}" for j in range(10)], n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=1000, seed=s_i)[0].calibration_label == "untested":
                    counts["sparse"] += 1
                if signature.detect_strand(c35, [m_asym], unit_ids=u35, n_composition_shuffles=2, n_omnibus_boot=99, n_strand_flips=1000, seed=s_i)[0].calibration_label == "untested":
                    counts["asym_gap"] += 1
        label_rows = [{"case": k, "n_trials": n_lbl, "correct": ok_k, "rate": ok_k / n_lbl, "passed": (ok_k / n_lbl) >= 0.99} for k, ok_k in counts.items()]

    return {
        "fp_ordinary": fp_ord,
        "fp_stress": fp_str,
        "fp_combined": fp_comb,
        "fp_known_limits": fp_lim,
        "power_curve": power,
        "direction": direction,
        "labels": label_rows,
    }, retry_log, timings


def _parse_forced_retries(raw_list: list[str] | None) -> set[str]:
    out: set[str] = set()
    for item in raw_list or []:
        for tok in item.split(","):
            t = tok.strip()
            if t:
                out.add(t)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Damask v1.0 rehearsal and single-shot final exam suite.")
    parser.add_argument("--mode", choices=("rehearse", "final"), default="rehearse")
    parser.add_argument("--n-rep", type=int, default=None)
    parser.add_argument("--n-batch-trials", type=int, default=None)
    parser.add_argument("--retry-n-rep", type=int, default=None)
    parser.add_argument("--force-retry-setting", action="append", default=None)
    parser.add_argument("--only", choices=("all", "changed"), default=None)
    parser.add_argument("--seed-base", type=int, default=None)
    parser.add_argument("--workers", type=int, default=max(1, min(22, os.cpu_count() or 4)))
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--i-am-ready-for-single-final-exam", action="store_true")
    args = parser.parse_args(argv)

    if args.mode == "final":
        if not args.i_am_ready_for_single_final_exam:
            print("REFUSED: final exam runs once after overseer approval. Pass --i-am-ready-for-single-final-exam.", file=sys.stderr)
            return 2
        if args.force_retry_setting or args.retry_n_rep is not None or args.n_batch_trials is not None or args.only not in (None, "all"):
            print(
                "REFUSED: --force-retry-setting, --retry-n-rep, --n-batch-trials, and --only=changed "
                "are rehearsal-only options and are refused in --mode final.",
                file=sys.stderr,
            )
            return 2

    n_rep = (400 if args.mode == "rehearse" else 2000) if args.n_rep is None else int(args.n_rep)
    n_batch_trials = (100 if args.mode == "rehearse" else BATCH_TRIALS_FINAL) if args.n_batch_trials is None else int(args.n_batch_trials)
    retry_n_rep = RETRY_N_REP_FINAL if args.retry_n_rep is None else int(args.retry_n_rep)
    forced_retries = _parse_forced_retries(args.force_retry_setting)
    only_changed = (args.only == "changed")
    seed_base = (850000 if args.mode == "rehearse" else 9000000) if args.seed_base is None else int(args.seed_base)
    out_p = (REHEARSE_OUT if args.mode == "rehearse" else FINAL_OUT) if args.out is None else args.out

    t0 = time.perf_counter()
    all_retries: list[dict[str, Any]] = []
    print(
        f"[v1_exam_suite] mode={args.mode} only={'changed' if only_changed else 'all'} "
        f"n_rep={n_rep} n_batch_trials={n_batch_trials} retry_n_rep={retry_n_rep} "
        f"forced_retries={sorted(forced_retries)} seed_base={seed_base} workers={args.workers}",
        flush=True,
    )

    if only_changed:
        parity_res: dict[str, Any] = {"skipped": True, "passed": True, "rows": []}
        short_res: dict[str, Any] = {"skipped": True, "any_gt_50pct_removed": False, "rows": []}
        s39_res: dict[str, Any] = {"skipped": True, "dmk_s39_rows": [], "repro_lcl_rows": []}
        core_keys = {k for k in forced_retries if k.startswith("core:")}
        if core_keys:
            core_res, c_retries = run_core_accuracy_suite(
                seed_base + 200000, n_rep, args.workers,
                retry_n_rep=retry_n_rep, forced_retries=forced_retries, only_keys=core_keys,
            )
            all_retries.extend(c_retries)
            print(f"  core_accuracy (forced subset {sorted(core_keys)}) done ({time.perf_counter() - t0:.1f}s)", flush=True)
        else:
            core_res = {"skipped": True, "cells": [], "mixture_pooled_truth": None, "repro_seq_cos": []}
    else:
        parity_res = run_parity_check(seed_base + 500, n_runs=50, n_workers=args.workers)
        print(f"  parity (DMK-S42) done ({time.perf_counter() - t0:.1f}s), passed={parity_res['passed']}", flush=True)

        short_res = run_short_seq_suite(seed_base + 20000, args.workers)
        print(f"  short_seq done ({time.perf_counter() - t0:.1f}s), any>50%={short_res['any_gt_50pct_removed']}, max_rem={short_res['max_frac_removed']:.3f}", flush=True)

        s39_res = run_dmk_s39_suite(seed_base + 100000, n_rep, args.workers)
        print(f"  dmk_s39 done ({time.perf_counter() - t0:.1f}s)", flush=True)

        core_res, c_retries = run_core_accuracy_suite(
            seed_base + 200000, n_rep, args.workers,
            retry_n_rep=retry_n_rep, forced_retries=forced_retries,
        )
        all_retries.extend(c_retries)
        print(f"  core_accuracy done ({time.perf_counter() - t0:.1f}s)", flush=True)

    t_b0 = time.perf_counter()
    batch_res, b_retries = run_batch_suite(
        seed_base + 280000, n_batch_trials, args.workers,
        retry_n_trials=retry_n_rep, forced_retries=forced_retries,
    )
    all_retries.extend(b_retries)
    batch_el = time.perf_counter() - t_b0
    print(f"  batch (DMK-S40/S45) done ({time.perf_counter() - t0:.1f}s)", flush=True)

    exam_res, e_retries, exam_timings = run_exam_parts(
        seed_base + 300000, n_rep, args.workers,
        retry_n_rep=retry_n_rep, forced_retries=forced_retries, only_changed=only_changed,
    )
    all_retries.extend(e_retries)
    exam_res["batch"] = batch_res
    exam_timings["batch_s"] = batch_el
    elapsed = time.perf_counter() - t0
    print(f"  exam_parts done ({elapsed:.1f}s), n_retries={len(all_retries)}", flush=True)

    def _ok_rows(rows: list[dict[str, Any]]) -> bool:
        return all(r.get("final_passed", r["passed"]) is not False for r in rows)

    mix_row = core_res.get("mixture_pooled_truth")
    all_passed = (
        parity_res["passed"]
        and not short_res["any_gt_50pct_removed"]
        and all(r["passed"] is not False for r in s39_res["dmk_s39_rows"])
        and all(r["passed"] for r in s39_res["repro_lcl_rows"])
        and _ok_rows(core_res["cells"])
        and (True if mix_row is None else bool(mix_row.get("final_passed", mix_row["passed"])))
        and _ok_rows(core_res["repro_seq_cos"])
        and _ok_rows(exam_res["fp_ordinary"])
        and _ok_rows(exam_res["fp_stress"])
        and _ok_rows(exam_res["fp_combined"])
        and _ok_rows(exam_res["power_curve"])
        and _ok_rows(exam_res["direction"])
        and _ok_rows(exam_res["batch"])
        and all(r["passed"] for r in exam_res["labels"])
    )

    payload = _sanitize({
        "mode": args.mode,
        "only": "changed" if only_changed else "all",
        "n_rep": n_rep,
        "n_batch_trials": n_batch_trials,
        "retry_n_rep": retry_n_rep,
        "retry_seed_offset": RETRY_SEED_OFFSET,
        "forced_retries": sorted(forced_retries),
        "seed_base": seed_base,
        "elapsed_s": elapsed,
        "timings": exam_timings,
        "git_commit": _git_commit(),
        "git_dirty": _git_dirty(),
        "kernel_sha256": _kernel_sha256(),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "damask_version": damask.__version__,
        "status": "PASS" if all_passed else "FAIL",
        "n_retries": len(all_retries),
        "retries": all_retries,
        "parity": parity_res,
        "short_seq": short_res,
        "dmk_s39": s39_res,
        "core_accuracy": core_res,
        "exam_parts": exam_res,
    })
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"[v1_exam_suite] status={payload['status']} n_retries={len(all_retries)} wrote {out_p} ({elapsed:.1f}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
