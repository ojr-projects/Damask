"""Matched surrogate generators, split-sample helpers, and lsgkm benchmark wrapper.

Implements Damask Phase 4A Wave 4A-1 controls (``DC-A7``, ``DC-F9``):
- ``generate_local_block_markov_surrogate``: per-block Markov-``order`` surrogate
  preserving local GC isochores and local strand orientation.
- ``generate_dinucleotide_shuffle``: exact Altschul-Erickson (1985) Eulerian-path
  dinucleotide-preserving shuffle (Wilson/BEST-theorem spanning arborescence on
  the 4-base de Bruijn graph for rejection-free sampling).
- ``generate_synonymous_codon_shuffle``: exact amino-acid- and codon-count-
  preserving synonymous shuffle with optional junction-dinucleotide MCMC.
- ``generate_importance_resampled_spike_in``: softmax importance-resampled
  spike-in corpus over valid mask windows.
- ``split_corpus_halves``: deterministic non-overlapping split-sample halves.
- ``lsgkm_two_sample_test``: isolated stratified-CV wrapper around external
  ``gkmtrain`` / ``gkmpredict`` binaries.

Acyclic import DAG: imports ONLY ``types``, ``masks``, ``io``, ``counting``,
and ``priors`` from ``damask`` (plus stdlib, ``numpy``, and ``scipy``).
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import tempfile
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import numpy as np
from scipy.stats import mannwhitneyu

from damask.counting import extract_sparse_seq_windows
from damask.types import (
    ALPHABET_SIZE,
    Corpus,
    Mask,
)

# ---------------------------------------------------------------------------
# Standard genetic code (MSB-first codon code b0*16 + b1*4 + b2, A=0 C=1 G=2 T=3)
# ---------------------------------------------------------------------------
_STANDARD_CODON_AA_STR = (
    # AA* (0..3):  AAA AAC AAG AAT
    "KNKN"
    # AC* (4..7):  ACA ACC ACG ACT
    "TTTT"
    # AG* (8..11): AGA AGC AGG AGT
    "RSRS"
    # AT* (12..15): ATA ATC ATG ATT
    "IIMI"
    # CA* (16..19): CAA CAC CAG CAT
    "QHQH"
    # CC* (20..23): CCA CCC CCG CCT
    "PPPP"
    # CG* (24..27): CGA CGC CGG CGT
    "RRRR"
    # CT* (28..31): CTA CTC CTG CTT
    "LLLL"
    # GA* (32..35): GAA GAC GAG GAT
    "EDED"
    # GC* (36..39): GCA GCC GCG GCT
    "AAAA"
    # GG* (40..43): GGA GGC GGG GGT
    "GGGG"
    # GT* (44..47): GTA GTC GTG GTT
    "VVVV"
    # TA* (48..51): TAA TAC TAG TAT
    "*Y*Y"
    # TC* (52..55): TCA TCC TCG TCT
    "SSSS"
    # TG* (56..59): TGA TGC TGG TGT
    "*CWC"
    # TT* (60..63): TTA TTC TTG TTT
    "LFLF"
)

_AA_LIST: tuple[str, ...] = tuple(sorted(set(_STANDARD_CODON_AA_STR)))
_AA_TO_ID: dict[str, int] = {aa: idx for idx, aa in enumerate(_AA_LIST)}
CODON_TO_AA: np.ndarray = np.array(
    [_AA_TO_ID[aa] for aa in _STANDARD_CODON_AA_STR], dtype=np.int8
)
CODON_FIRST_BASE: np.ndarray = np.array([(c >> 4) & 0b11 for c in range(64)], dtype=np.uint8)
CODON_LAST_BASE: np.ndarray = np.array([c & 0b11 for c in range(64)], dtype=np.uint8)
STANDARD_GENETIC_CODE: tuple[str, ...] = tuple(_STANDARD_CODON_AA_STR)

_BASE_TO_ASCII_LUT = np.full(256, ord("N"), dtype=np.uint8)
_BASE_TO_ASCII_LUT[0] = ord("A")
_BASE_TO_ASCII_LUT[1] = ord("C")
_BASE_TO_ASCII_LUT[2] = ord("G")
_BASE_TO_ASCII_LUT[3] = ord("T")


def _check_pos_int(val: int, name: str, *, min_val: int = 1) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise TypeError(f"{name} must be an integer, got {val!r}")
    out = int(val)
    if out < min_val:
        raise ValueError(f"{name} must be >= {min_val}, got {out}")
    return out


def _valid_runs(arr: np.ndarray) -> list[tuple[int, int]]:
    """Return maximal half-open ``[start, end)`` runs where ``arr < 4``."""
    n = len(arr)
    if n == 0:
        return []
    valid = arr < ALPHABET_SIZE
    if valid.all():
        return [(0, n)]
    if not valid.any():
        return []
    padded = np.empty(n + 2, dtype=np.int8)
    padded[0] = 0
    padded[1:-1] = valid
    padded[-1] = 0
    diff = np.diff(padded)
    starts = np.flatnonzero(diff == 1)
    ends = np.flatnonzero(diff == -1)
    return [(int(s), int(e)) for s, e in zip(starts, ends)]


def _copy_meta(
    corpus: Corpus,
    *,
    indices: np.ndarray | None = None,
) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    if indices is None:
        return (
            None if corpus.labels is None else corpus.labels.copy(),
            None if corpus.covariates is None else corpus.covariates.copy(),
            None if corpus.strata is None else corpus.strata.copy(),
        )
    return (
        None if corpus.labels is None else np.ascontiguousarray(corpus.labels[indices]),
        None if corpus.covariates is None else np.ascontiguousarray(corpus.covariates[indices]),
        None if corpus.strata is None else np.ascontiguousarray(corpus.strata[indices]),
    )


def _pack_chunks_to_corpus(
    chunks: list[np.ndarray],
    seq_ids: list[str],
    strand_mode: Literal["single", "both"],
    labels: np.ndarray | None = None,
    covariates: np.ndarray | None = None,
    strata: np.ndarray | None = None,
) -> Corpus:
    n = len(chunks)
    offsets = np.empty(n + 1, dtype=np.int64)
    offsets[0] = 0
    if n == 0:
        return Corpus(
            concat_bases=np.empty(0, dtype=np.uint8),
            offsets=offsets,
            seq_ids=(),
            strand_mode=strand_mode,
            labels=labels,
            covariates=covariates,
            strata=strata,
        )
    lengths = np.fromiter((len(c) for c in chunks), dtype=np.int64, count=n)
    np.cumsum(lengths, dtype=np.int64, out=offsets[1:])
    concat = np.empty(int(offsets[-1]), dtype=np.uint8)
    for i, c in enumerate(chunks):
        if len(c) > 0:
            concat[offsets[i] : offsets[i + 1]] = c
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=tuple(seq_ids),
        strand_mode=strand_mode,
        labels=labels,
        covariates=covariates,
        strata=strata,
    )


# ---------------------------------------------------------------------------
# 1. Unified hierarchical back-off Markov surrogate (P4-B19)
# ---------------------------------------------------------------------------
def _fit_backoff_cdfs(
    segments: list[np.ndarray],
    order: int,
    *,
    mass: float = 2.0,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """Fit dense hierarchical back-off Markov-``order`` CDFs across valid runs.

    Starts at the empirical smoothed 1-mer distribution ``p1`` and recursively
    backs off order ``j`` transitions toward order ``j - 1`` with Dirichlet
    concentration ``mass`` (default ``2.0``), avoiding uniform-composition drift
    at low GC and high order (``P4-B19``).
    """
    counts_1 = np.zeros(ALPHABET_SIZE, dtype=np.float64)
    for seg in segments:
        counts_1 += np.bincount(seg, minlength=ALPHABET_SIZE)
    p1 = counts_1 + 0.5
    p1 /= p1.sum()
    if order == 0:
        return p1, np.cumsum(p1), []

    t_mat = p1[None, :]
    for j in range(1, order + 1):
        k = j + 1
        n_kmers = ALPHABET_SIZE ** k
        counts_flat = np.zeros(n_kmers, dtype=np.int64)
        for seg in segments:
            rlen = len(seg)
            if rlen < k:
                continue
            n_starts = rlen - k + 1
            codes = np.zeros(n_starts, dtype=np.int64)
            for idx in range(k):
                codes = (codes << 2) | seg[idx : idx + n_starts].astype(np.int64)
            counts_flat += np.bincount(codes, minlength=n_kmers)
        n_mat = counts_flat.reshape(-1, ALPHABET_SIZE).astype(np.float64)
        prior_mat = np.tile(t_mat, (ALPHABET_SIZE, 1))
        t_mat = (n_mat + float(mass) * prior_mat) / (
            n_mat.sum(axis=1, keepdims=True) + float(mass)
        )

    cdf = np.cumsum(t_mat, axis=1)
    cdf[:, -1] = 1.0
    init_segs = [seg for seg in segments if len(seg) >= order]
    return p1, cdf, init_segs


def _sample_runs_from_dense_backoff(
    block: np.ndarray,
    runs: list[tuple[int, int]],
    order: int,
    p1: np.ndarray,
    cdf: np.ndarray,
    init_segs: list[np.ndarray],
    rng: np.random.Generator,
) -> np.ndarray:
    out = block.copy()
    if not runs:
        return out
    if order == 0 or not init_segs:
        valid_mask = block < ALPHABET_SIZE
        n_val = int(np.count_nonzero(valid_mask))
        if n_val > 0:
            out[valid_mask] = rng.choice(ALPHABET_SIZE, size=n_val, p=p1).astype(np.uint8)
        return out

    init_weights = np.array([len(s) - order + 1 for s in init_segs], dtype=np.float64)
    init_weights /= init_weights.sum()
    c0_list = cdf[:, 0].tolist()
    c1_list = cdf[:, 1].tolist()
    c2_list = cdf[:, 2].tolist()
    ctx_mask = (ALPHABET_SIZE ** order) - 1

    for s, e in runs:
        rlen = e - s
        if rlen <= order:
            out[s:e] = rng.choice(ALPHABET_SIZE, size=rlen, p=p1).astype(np.uint8)
            continue
        seg_i = int(rng.choice(len(init_segs), p=init_weights))
        src_seg = init_segs[seg_i]
        start_pos = int(rng.integers(0, len(src_seg) - order + 1))
        out[s : s + order] = src_seg[start_pos : start_pos + order]
        ctx = 0
        for j in range(order):
            ctx = (ctx << 2) | int(out[s + j])
        draws = rng.random(rlen - order).tolist()
        for idx, u in enumerate(draws):
            if u < c0_list[ctx]:
                b = 0
            elif u < c1_list[ctx]:
                b = 1
            elif u < c2_list[ctx]:
                b = 2
            else:
                b = 3
            out[s + order + idx] = b
            ctx = ((ctx << 2) | b) & ctx_mask
    return out


def _sample_block_markov(
    block: np.ndarray,
    order: int,
    rng: np.random.Generator,
    mass: float = 2.0,
) -> np.ndarray:
    runs = _valid_runs(block)
    if not runs:
        return block.copy()
    segments = [block[s:e] for s, e in runs]
    if order <= 7:
        p1, cdf, init_segs = _fit_backoff_cdfs(segments, order, mass=mass)
        return _sample_runs_from_dense_backoff(block, runs, order, p1, cdf, init_segs, rng)

    # Sparse high-order back-off (order >= 8): shrink toward empirical local 1-mer p1.
    out = block.copy()
    valid_bases = block[block < ALPHABET_SIZE]
    counts_1 = np.bincount(valid_bases, minlength=ALPHABET_SIZE).astype(np.float64)
    p1 = counts_1 + 0.5
    p1 /= p1.sum()
    prior_row = [float(p1[b]) * float(mass) for b in range(ALPHABET_SIZE)]
    ctx_counts: dict[int, list[float]] = {}
    init_contexts: list[int] = []
    ctx_mask_big = (1 << (2 * order)) - 1
    for s, e in runs:
        rlen = e - s
        if rlen <= order:
            continue
        run_list = block[s:e].tolist()
        ctx = 0
        for j in range(order):
            ctx = (ctx << 2) | run_list[j]
        for j in range(order, rlen):
            b = run_list[j]
            init_contexts.append(ctx)
            row = ctx_counts.get(ctx)
            if row is None:
                row = prior_row.copy()
                ctx_counts[ctx] = row
            row[b] += 1.0
            ctx = ((ctx << 2) | b) & ctx_mask_big
    if not init_contexts:
        out[block < ALPHABET_SIZE] = rng.choice(
            ALPHABET_SIZE, size=len(valid_bases), p=p1
        ).astype(np.uint8)
        return out

    ctx_cdfs = {
        k_ctx: (r[0] / sum(r), (r[0] + r[1]) / sum(r), (r[0] + r[1] + r[2]) / sum(r))
        for k_ctx, r in ctx_counts.items()
    }
    default_cdf = (float(p1[0]), float(p1[0] + p1[1]), float(p1[0] + p1[1] + p1[2]))
    for s, e in runs:
        rlen = e - s
        if rlen <= order:
            out[s:e] = rng.choice(ALPHABET_SIZE, size=rlen, p=p1).astype(np.uint8)
            continue
        ctx = init_contexts[int(rng.integers(len(init_contexts)))]
        for j in range(order):
            out[s + j] = (ctx >> (2 * (order - 1 - j))) & 0b11
        draws = rng.random(rlen - order).tolist()
        for idx, u in enumerate(draws):
            c0, c1, c2 = ctx_cdfs.get(ctx, default_cdf)
            b = 0 if u < c0 else (1 if u < c1 else (2 if u < c2 else 3))
            out[s + order + idx] = b
            ctx = ((ctx << 2) | b) & ctx_mask_big
    return out


def generate_local_block_markov_surrogate(
    corpus: Corpus,
    order: int,
    *,
    block_bp: int | None = 5_000,
    mass: float = 2.0,
    seed: int = 0,
) -> Corpus:
    """Generate a matched-length hierarchical back-off Markov-``order`` surrogate.

    When ``block_bp`` is an integer, each sequence is partitioned into
    non-overlapping ``block_bp`` windows and fit independently per block.
    When ``block_bp is None``, a single pooled hierarchical back-off model is
    fit across the whole corpus (recommended for short reads, ``P4-B19``).
    Ambiguous (``255`` / ``N``) positions, offsets, and metadata are preserved.
    """
    m = _check_pos_int(order, "order", min_val=0)
    if not math.isfinite(mass) or mass <= 0.0:
        raise ValueError(f"mass must be finite and > 0, got {mass}")
    bsize = None if block_bp is None else _check_pos_int(block_bp, "block_bp", min_val=1)
    # DMK-S14: automatically pool short reads whose max length is below block_bp.
    if bsize is not None and corpus.n_seqs > 1 and int(np.max(corpus.lengths)) < bsize:
        import warnings
        warnings.warn(
            f"generate_local_block_markov_surrogate: max sequence length ({int(np.max(corpus.lengths))} bp) "
            f"< block_bp ({bsize} bp); pooling sequences into one Markov-{m} fit to avoid per-read overfitting (DMK-S14).",
            UserWarning,
            stacklevel=2,
        )
        bsize = None
    rng = np.random.default_rng(seed)

    out_concat = corpus.concat_bases.copy()
    if bsize is None:
        if m <= 7:
            all_segs: list[np.ndarray] = []
            seq_runs: list[tuple[int, int, list[tuple[int, int]]]] = []
            for i in range(corpus.n_seqs):
                o0 = int(corpus.offsets[i])
                o1 = int(corpus.offsets[i + 1])
                if o1 <= o0:
                    seq_runs.append((o0, o1, []))
                    continue
                runs = _valid_runs(out_concat[o0:o1])
                seq_runs.append((o0, o1, runs))
                for s, e in runs:
                    all_segs.append(out_concat[o0 + s : o0 + e])
            if all_segs:
                p1, cdf, init_segs = _fit_backoff_cdfs(all_segs, m, mass=mass)
                for o0, o1, runs in seq_runs:
                    if runs:
                        out_concat[o0:o1] = _sample_runs_from_dense_backoff(
                            out_concat[o0:o1], runs, m, p1, cdf, init_segs, rng
                        )
        else:
            for i in range(corpus.n_seqs):
                o0 = int(corpus.offsets[i])
                o1 = int(corpus.offsets[i + 1])
                if o1 <= o0:
                    continue
                out_concat[o0:o1] = _sample_block_markov(
                    out_concat[o0:o1], m, rng, mass=mass
                )
            # Restore N positions explicitly across sequence boundaries.
            invalid = corpus.concat_bases >= ALPHABET_SIZE
            out_concat[invalid] = corpus.concat_bases[invalid]
    else:
        for i in range(corpus.n_seqs):
            o0 = int(corpus.offsets[i])
            o1 = int(corpus.offsets[i + 1])
            if o1 <= o0:
                continue
            for start in range(o0, o1, bsize):
                end = min(start + bsize, o1)
                out_concat[start:end] = _sample_block_markov(
                    out_concat[start:end], m, rng, mass=mass
                )

    labels, cov, strata = _copy_meta(corpus)
    return Corpus(
        concat_bases=out_concat,
        offsets=corpus.offsets.copy(),
        seq_ids=corpus.seq_ids,
        strand_mode=corpus.strand_mode,
        labels=labels,
        covariates=cov,
        strata=strata,
    )


# ---------------------------------------------------------------------------
# 2. Exact Altschul-Erickson (1985) Eulerian-path dinucleotide shuffle
# ---------------------------------------------------------------------------
def _shuffle_dinuc_segment(seg: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    n = len(seg)
    if n <= 2:
        return seg.copy()

    start = int(seg[0])
    end = int(seg[-1])
    src = seg[:-1]
    dst = seg[1:]

    # Build outgoing multiedge lists and non-self-loop multiplicity counts (4x4).
    adj: list[np.ndarray] = []
    counts = np.zeros((ALPHABET_SIZE, ALPHABET_SIZE), dtype=np.int64)
    for u in range(ALPHABET_SIZE):
        targets = dst[src == u].copy()
        adj.append(targets)
        if len(targets) > 0:
            counts[u] = np.bincount(targets, minlength=ALPHABET_SIZE)

    # Sample a spanning arborescence rooted at `end` over active vertices via
    # Wilson's loop-erased random walk with self-loops removed. By the BEST
    # theorem, this produces exact Altschul-Erickson / uniform Eulerian-path
    # weights proportional to prod_{u != end} count(u, last_edge[u]), while
    # staying O(1)-fast even on extreme homopolymer runs.
    no_self = counts.copy()
    np.fill_diagonal(no_self, 0)
    non_self_row = no_self.sum(axis=1)

    in_tree = [False] * ALPHABET_SIZE
    in_tree[end] = True
    last_edge: dict[int, int] = {}

    for u in range(ALPHABET_SIZE):
        if u == end or len(adj[u]) == 0 or in_tree[u]:
            continue
        # Loop-erased random walk from u until hitting in_tree.
        path: list[int] = [u]
        pos_in_path: dict[int, int] = {u: 0}
        cur = u
        while not in_tree[cur]:
            w_sum = int(non_self_row[cur])
            r = int(rng.integers(w_sum))
            acc = 0
            nxt = 0
            for v in range(ALPHABET_SIZE):
                c_uv = int(no_self[cur, v])
                if c_uv == 0:
                    continue
                acc += c_uv
                if r < acc:
                    nxt = v
                    break
            if nxt in pos_in_path:
                cut = pos_in_path[nxt]
                for removed in path[cut + 1 :]:
                    del pos_in_path[removed]
                path = path[: cut + 1]
                cur = nxt
            else:
                pos_in_path[nxt] = len(path)
                path.append(nxt)
                cur = nxt
        # Attach erased path into the arborescence.
        for a, b in zip(path[:-1], path[1:]):
            last_edge[a] = b
            in_tree[a] = True

    # Place chosen last_edge at the end of each non-root vertex list, and shuffle
    # all remaining outgoing edges uniformly.
    edge_lists: list[list[int]] = []
    for u in range(ALPHABET_SIZE):
        arr = adj[u]
        if len(arr) <= 1:
            edge_lists.append(arr.tolist())
            continue
        if u in last_edge:
            le = last_edge[u]
            pos = int(np.flatnonzero(arr == le)[0])
            arr[pos], arr[-1] = arr[-1], arr[pos]
            rng.shuffle(arr[:-1])
        else:
            rng.shuffle(arr)
        edge_lists.append(arr.tolist())

    # Follow the Eulerian trail from `start` to `end`.
    out = np.empty(n, dtype=np.uint8)
    out[0] = start
    ptrs = [0, 0, 0, 0]
    cur = start
    for i in range(1, n):
        idx = ptrs[cur]
        nxt = edge_lists[cur][idx]
        ptrs[cur] = idx + 1
        out[i] = nxt
        cur = nxt
    return out


def generate_dinucleotide_shuffle(corpus: Corpus, *, seed: int = 0) -> Corpus:
    """Exact Altschul-Erickson (1985) dinucleotide-preserving shuffle per sequence.

    Each sequence is split on ambiguous (``255`` / ``N``) positions; every valid
    segment preserves its exact first base, exact last base, and all 16
    contiguous dinucleotide counts to zero integer difference.
    """
    rng = np.random.default_rng(seed)
    out_concat = corpus.concat_bases.copy()
    for i in range(corpus.n_seqs):
        o0 = int(corpus.offsets[i])
        o1 = int(corpus.offsets[i + 1])
        if o1 - o0 <= 2:
            continue
        seq = out_concat[o0:o1]
        for s, e in _valid_runs(seq):
            if e - s > 2:
                seq[s:e] = _shuffle_dinuc_segment(seq[s:e], rng)

    labels, cov, strata = _copy_meta(corpus)
    return Corpus(
        concat_bases=out_concat,
        offsets=corpus.offsets.copy(),
        seq_ids=corpus.seq_ids,
        strand_mode=corpus.strand_mode,
        labels=labels,
        covariates=cov,
        strata=strata,
    )


# ---------------------------------------------------------------------------
# 3. Synonymous codon shuffle (optional junction-dinucleotide MCMC)
# ---------------------------------------------------------------------------
def codon_junction_dinuc_counts(seq: np.ndarray) -> np.ndarray:
    """Count in-frame codon-junction dinucleotides ``(seq[3*i+2], seq[3*(i+1)])``.

    Returns an ``int64`` array of shape ``(4, 4)``. Only junctions where both
    bases are valid (``< 4``) are counted.
    """
    arr = np.asarray(seq, dtype=np.uint8)
    n_codons = len(arr) // 3
    out = np.zeros((ALPHABET_SIZE, ALPHABET_SIZE), dtype=np.int64)
    if n_codons < 2:
        return out
    left = arr[2 : 3 * (n_codons - 1) : 3]
    right = arr[3 : 3 * n_codons : 3]
    valid = (left < ALPHABET_SIZE) & (right < ALPHABET_SIZE)
    if valid.any():
        codes = (left[valid].astype(np.int64) << 2) | right[valid].astype(np.int64)
        out = np.bincount(codes, minlength=16).reshape(ALPHABET_SIZE, ALPHABET_SIZE)
    return out


def _shuffle_codons_seq(
    seq: np.ndarray,
    *,
    preserve_junction_dinuc: bool,
    n_mcmc_steps: int,
    rng: np.random.Generator,
) -> np.ndarray:
    out = seq.copy()
    n_codons = len(out) // 3
    if n_codons < 2:
        return out

    triplets = out[: 3 * n_codons].reshape(n_codons, 3)
    valid_codon = (triplets < ALPHABET_SIZE).all(axis=1)
    if int(np.count_nonzero(valid_codon)) < 2:
        return out

    # Track exact junction-facing bases (even for partially invalid codons).
    target_junc = codon_junction_dinuc_counts(out) if preserve_junction_dinuc else None

    valid_idx = np.flatnonzero(valid_codon)
    codes = (
        (triplets[valid_idx, 0].astype(np.int64) << 4)
        | (triplets[valid_idx, 1].astype(np.int64) << 2)
        | triplets[valid_idx, 2].astype(np.int64)
    )
    codon_arr = np.full(n_codons, -1, dtype=np.int64)
    codon_arr[valid_idx] = codes

    # Group valid positions by amino acid class.
    aa_groups: dict[int, list[int]] = {}
    for pos, code in zip(valid_idx.tolist(), codes.tolist()):
        aa = int(CODON_TO_AA[code])
        aa_groups.setdefault(aa, []).append(pos)

    # Step 1: exact random permutation of synonymous codons within each AA class.
    for pos_list in aa_groups.values():
        if len(pos_list) <= 1:
            continue
        pos_np = np.asarray(pos_list, dtype=np.int64)
        orig_c = codon_arr[pos_np]
        if np.all(orig_c == orig_c[0]):
            continue
        codon_arr[pos_np] = rng.permutation(orig_c)

    # Step 2: optional zero-temperature Metropolis/swap MCMC on codon junctions.
    if preserve_junction_dinuc and n_mcmc_steps > 0:
        assert target_junc is not None
        swappable: list[np.ndarray] = []
        for pos_list in aa_groups.values():
            if len(pos_list) <= 1:
                continue
            pos_np = np.asarray(pos_list, dtype=np.int64)
            vals = codon_arr[pos_np]
            if not np.all(vals == vals[0]):
                swappable.append(pos_np)

        if swappable:
            # Working junction-facing bases per codon slot (255 if invalid).
            first_b = triplets[:, 0].astype(np.int64).copy()
            last_b = triplets[:, 2].astype(np.int64).copy()
            for pos in valid_idx.tolist():
                c = int(codon_arr[pos])
                first_b[pos] = (c >> 4) & 0b11
                last_b[pos] = c & 0b11
            first_list = first_b.tolist()
            last_list = last_b.tolist()
            c_list = codon_arr.tolist()

            # Compute current junction dinucleotide table and diff vs target.
            cur_junc = np.zeros(16, dtype=np.int64)
            for k in range(n_codons - 1):
                lb = last_list[k]
                rb = first_list[k + 1]
                if lb < 4 and rb < 4:
                    cur_junc[(lb << 2) | rb] += 1
            diff = (cur_junc - target_junc.ravel()).tolist()
            l1 = sum(abs(d) for d in diff)

            n_junc = n_codons - 1
            n_swap_cls = len(swappable)
            swap_lists = [a.tolist() for a in swappable]
            swap_lens = [len(a) for a in swap_lists]

            for _ in range(n_mcmc_steps):
                if l1 == 0:
                    break
                cls_idx = int(rng.integers(n_swap_cls))
                pos_l = swap_lists[cls_idx]
                plen = swap_lens[cls_idx]
                i_rel = int(rng.integers(plen))
                j_rel = int(rng.integers(plen - 1))
                if j_rel >= i_rel:
                    j_rel += 1
                pi = pos_l[i_rel]
                pj = pos_l[j_rel]
                ci = c_list[pi]
                cj = c_list[pj]
                if ci == cj:
                    continue

                # Collect unique affected junctions.
                j_set = set()
                for k in (pi - 1, pi, pj - 1, pj):
                    if 0 <= k < n_junc:
                        j_set.add(k)

                # Old bases at affected junctions.
                old_counts: dict[int, int] = {}
                for k in j_set:
                    lb = last_list[k]
                    rb = first_list[k + 1]
                    if lb < 4 and rb < 4:
                        code = (lb << 2) | rb
                        old_counts[code] = old_counts.get(code, 0) - 1

                # Tentatively swap.
                fi, li = first_list[pi], last_list[pi]
                fj, lj = first_list[pj], last_list[pj]
                first_list[pi], last_list[pi] = fj, lj
                first_list[pj], last_list[pj] = fi, li

                for k in j_set:
                    lb = last_list[k]
                    rb = first_list[k + 1]
                    if lb < 4 and rb < 4:
                        code = (lb << 2) | rb
                        old_counts[code] = old_counts.get(code, 0) + 1

                # Compute exact L1 change.
                dl1 = 0
                for code, delta in old_counts.items():
                    if delta != 0:
                        d_old = diff[code]
                        dl1 += abs(d_old + delta) - abs(d_old)

                if dl1 <= 0:
                    c_list[pi], c_list[pj] = cj, ci
                    for code, delta in old_counts.items():
                        diff[code] += delta
                    l1 += dl1
                else:
                    # Revert swap.
                    first_list[pi], last_list[pi] = fi, li
                    first_list[pj], last_list[pj] = fj, lj

            codon_arr[valid_idx] = np.asarray([c_list[p] for p in valid_idx.tolist()], dtype=np.int64)

    # Write permuted codons back into output array (leaving trailing and invalid codons intact).
    final_c = codon_arr[valid_idx]
    triplets[valid_idx, 0] = ((final_c >> 4) & 0b11).astype(np.uint8)
    triplets[valid_idx, 1] = ((final_c >> 2) & 0b11).astype(np.uint8)
    triplets[valid_idx, 2] = (final_c & 0b11).astype(np.uint8)
    return out


def generate_synonymous_codon_shuffle(
    cds_corpus: Corpus,
    *,
    preserve_junction_dinuc: bool = False,
    n_mcmc_steps: int = 20_000,
    seed: int = 0,
) -> Corpus:
    """Shuffle synonymous codons within each 5'->3' in-frame coding sequence.

    Uses the standard genetic code (including stop codons ``*``). Leaves any
    trailing ``len % 3`` bases and any codon containing an ambiguous base
    (``255`` / ``N``) untouched. Always preserves exact amino-acid sequence and
    exact per-sequence codon counts. When ``preserve_junction_dinuc=True``,
    runs deterministic swap MCMC (default ``20_000`` steps, no greedy repair;
    Audit F S3) accepting moves that preserve or strictly lower L1 error
    against the original codon-junction dinucleotide counts, **stopping at the
    first ``L1 == 0`` hit** (not uniform over exact-junction shuffles).
    """
    steps = _check_pos_int(n_mcmc_steps, "n_mcmc_steps", min_val=0)
    rng = np.random.default_rng(seed)
    out_concat = cds_corpus.concat_bases.copy()
    for i in range(cds_corpus.n_seqs):
        o0 = int(cds_corpus.offsets[i])
        o1 = int(cds_corpus.offsets[i + 1])
        if o1 - o0 < 6:
            continue
        out_concat[o0:o1] = _shuffle_codons_seq(
            out_concat[o0:o1],
            preserve_junction_dinuc=preserve_junction_dinuc,
            n_mcmc_steps=steps,
            rng=rng,
        )

    labels, cov, strata = _copy_meta(cds_corpus)
    return Corpus(
        concat_bases=out_concat,
        offsets=cds_corpus.offsets.copy(),
        seq_ids=cds_corpus.seq_ids,
        strand_mode=cds_corpus.strand_mode,
        labels=labels,
        covariates=cov,
        strata=strata,
    )


# ---------------------------------------------------------------------------
# 4. Without-replacement Gumbel-max spike-in generator (P4-B20)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SpikeInResult:
    """Disjoint background + without-replacement Gumbel-max foreground spike-in."""

    foreground: Corpus
    background: Corpus
    realised_epsilon: float  # Empirical (mean_score_fg - mean_score_bg)
    n_unique_fg: int

    def combined_corpus(self) -> Corpus:
        """Return labeled ``Corpus`` (``0`` = background, ``1`` = foreground)."""
        bg, fg = self.background, self.foreground
        n_bg, n_fg = bg.n_seqs, fg.n_seqs
        concat = np.ascontiguousarray(
            np.concatenate([bg.concat_bases, fg.concat_bases]), dtype=np.uint8
        )
        offs = np.zeros(n_bg + n_fg + 1, dtype=np.int64)
        if n_bg > 0:
            offs[1 : n_bg + 1] = bg.offsets[1:]
        if n_fg > 0:
            offs[n_bg + 1 :] = bg.offsets[-1] + fg.offsets[1:]
        labels = np.array([0] * n_bg + [1] * n_fg, dtype=np.int32)
        strata_out: np.ndarray | None = None
        if bg.strata is not None and fg.strata is not None:
            strata_out = np.concatenate([np.asarray(bg.strata), np.asarray(fg.strata)])
        cov_out: np.ndarray | None = None
        if bg.covariates is not None and fg.covariates is not None:
            cov_out = np.concatenate([np.asarray(bg.covariates), np.asarray(fg.covariates)], axis=0)
        return Corpus(
            concat_bases=concat,
            offsets=offs,
            seq_ids=bg.seq_ids + fg.seq_ids,
            strand_mode=bg.strand_mode,
            labels=labels,
            covariates=cov_out,
            strata=strata_out,
        )


def _mean_seq_mask_scores(
    corpus: Corpus,
    mask: Mask,
    score_fn: Callable[[np.ndarray], np.ndarray],
) -> np.ndarray:
    n_in = corpus.n_seqs
    scores = np.zeros(n_in, dtype=np.float64)
    if n_in == 0:
        return scores
    seq_offsets, word_codes = extract_sparse_seq_windows(corpus, mask)
    n_total = len(word_codes)
    if n_total == 0:
        return scores
    r = mask.order
    shifts = np.arange(r - 1, -1, -1, dtype=np.uint64) * 2
    win_bases = ((word_codes[:, None].astype(np.uint64) >> shifts[None, :]) & 0b11).astype(
        np.uint8
    )
    win_scores = np.asarray(score_fn(win_bases), dtype=np.float64)
    if win_scores.shape != (n_total,):
        raise ValueError(
            f"score_fn must return shape ({n_total},), got {win_scores.shape}"
        )
    if not np.all(np.isfinite(win_scores)):
        raise ValueError("score_fn returned non-finite values")
    csum = np.empty(n_total + 1, dtype=np.float64)
    csum[0] = 0.0
    np.cumsum(win_scores, dtype=np.float64, out=csum[1:])
    sums = csum[seq_offsets[1:]] - csum[seq_offsets[:-1]]
    counts = np.diff(seq_offsets)
    nz = counts > 0
    scores[nz] = sums[nz] / counts[nz]
    return scores


def generate_importance_resampled_spike_in(
    bg_corpus: Corpus,
    mask: Mask,
    score_fn: Callable[[np.ndarray], np.ndarray],
    epsilon: float,
    *,
    n_seqs: int | None = None,
    seed: int = 0,
) -> SpikeInResult:
    """Split ``bg_corpus`` into disjoint halves and draw a Gumbel-max top-``k`` foreground.

    Because the background and foreground come from **disjoint** halves and the
    foreground is drawn **without replacement** (Gumbel-max trick over mean
    per-window scores), ``epsilon == 0.0`` is an exact null with zero duplicate
    inflation (``P4-B20``).
    """
    if not math.isfinite(epsilon):
        raise ValueError(f"epsilon must be finite, got {epsilon}")

    n_in = bg_corpus.n_seqs
    if n_in < 2:
        empty = _pack_chunks_to_corpus([], [], bg_corpus.strand_mode)
        return SpikeInResult(foreground=empty, background=empty, realised_epsilon=0.0, n_unique_fg=0)

    pool_bg, pool_fg = split_corpus_halves(bg_corpus, by="sequence", seed=seed)
    target_n = (
        max(1, pool_fg.n_seqs // 2)
        if n_seqs is None
        else _check_pos_int(n_seqs, "n_seqs", min_val=0)
    )
    k = min(target_n, pool_fg.n_seqs)
    if k == 0:
        empty = _pack_chunks_to_corpus([], [], bg_corpus.strand_mode)
        return SpikeInResult(foreground=empty, background=pool_bg, realised_epsilon=0.0, n_unique_fg=0)
    if k >= pool_fg.n_seqs and abs(float(epsilon)) > 0.0:
        raise ValueError(
            f"Requested foreground size k={k} equals the entire foreground pool "
            f"({pool_fg.n_seqs}); importance resampling with epsilon={epsilon} != 0 "
            "requires k < pool_fg.n_seqs (P4R-1 / P4-B20)."
        )

    rng = np.random.default_rng(seed + 1)
    scores_fg = _mean_seq_mask_scores(pool_fg, mask, score_fn)
    scores_bg = _mean_seq_mask_scores(pool_bg, mask, score_fn)

    # Without-replacement weighted top-k via Gumbel-max perturbation.
    u = rng.uniform(1e-12, 1.0 - 1e-12, size=pool_fg.n_seqs)
    gumbel = -np.log(-np.log(u))
    keys = float(epsilon) * scores_fg + gumbel
    chosen = np.sort(np.argsort(keys)[-k:])
    fg_sub = pool_fg.take(chosen, keep_strata=True)
    realised_eps = float(np.mean(scores_fg[chosen]) - np.mean(scores_bg))
    return SpikeInResult(
        foreground=fg_sub,
        background=pool_bg,
        realised_epsilon=realised_eps,
        n_unique_fg=int(fg_sub.n_seqs),
    )


# ---------------------------------------------------------------------------
# 5. Split-sample confirmation halves (DC-A7; group_duplicates=True)
# ---------------------------------------------------------------------------
def _stratified_half_split(
    groups: np.ndarray | None,
    n_items: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
    if n_items == 0:
        empty = np.empty(0, dtype=np.int64)
        return empty, empty
    if groups is None:
        perm = rng.permutation(n_items)
        mid = n_items // 2
        return np.sort(perm[:mid]), np.sort(perm[mid:])

    part_a: list[np.ndarray] = []
    part_b: list[np.ndarray] = []
    flip = False
    for g in np.unique(groups):
        idx = np.flatnonzero(groups == g)
        perm = rng.permutation(idx)
        n_g = len(perm)
        mid = (n_g + 1) // 2 if (n_g % 2 == 1 and flip) else n_g // 2
        if n_g % 2 == 1:
            flip = not flip
        part_a.append(perm[:mid])
        part_b.append(perm[mid:])

    idx_a = np.sort(np.concatenate(part_a)) if part_a else np.empty(0, dtype=np.int64)
    idx_b = np.sort(np.concatenate(part_b)) if part_b else np.empty(0, dtype=np.int64)
    return idx_a, idx_b


def split_corpus_halves(
    corpus: Corpus,
    *,
    by: Literal["block", "sequence"] = "block",
    block_bp: int = 50_000,
    group_duplicates: bool = True,
    seed: int = 0,
) -> tuple[Corpus, Corpus]:
    """Deterministically split ``corpus`` into two disjoint halves.

    Returns ``(discovery_corpus, estimation_corpus)`` preserving ``strand_mode``,
    ``labels``, ``covariates``, and ``strata``. When ``group_duplicates=True``
    (default), identical sequences (by raw byte content) are kept together in
    the same half so duplicate families cannot leak across halves (Audit F).
    """
    if by not in ("block", "sequence"):
        raise ValueError(f"by must be 'block' or 'sequence', got {by!r}")
    bsize = _check_pos_int(block_bp, "block_bp", min_val=1)
    rng = np.random.default_rng(seed)

    if by == "sequence":
        if group_duplicates and corpus.n_seqs > 0:
            key_to_idxs: dict[bytes, list[int]] = {}
            for i in range(corpus.n_seqs):
                key_to_idxs.setdefault(corpus.seq_view(i).tobytes(), []).append(i)
            fam_lists = list(key_to_idxs.values())
            fam_grp: np.ndarray | None = None
            if corpus.labels is not None:
                fam_grp = np.array([int(corpus.labels[fl[0]]) for fl in fam_lists], dtype=np.int64)
            elif corpus.strata is not None:
                fam_grp = np.array([int(corpus.strata[fl[0]]) for fl in fam_lists], dtype=np.int64)
            fa, fb = _stratified_half_split(fam_grp, len(fam_lists), rng)
            idx_a = np.sort(np.array([i for k in fa.tolist() for i in fam_lists[k]], dtype=np.int64))
            idx_b = np.sort(np.array([i for k in fb.tolist() for i in fam_lists[k]], dtype=np.int64))
        else:
            group_arr = corpus.labels if corpus.labels is not None else corpus.strata
            idx_a, idx_b = _stratified_half_split(group_arr, corpus.n_seqs, rng)
        return (corpus.take(idx_a, keep_strata=True), corpus.take(idx_b, keep_strata=True))

    # by == "block": partition each sequence into non-overlapping block_bp chunks.
    chunked, parent_idx = corpus.chunk(bsize)
    if chunked.labels is not None:
        chunk_groups: np.ndarray | None = chunked.labels
    elif chunked.strata is not None:
        chunk_groups = chunked.strata
    else:
        chunk_groups = None

    if group_duplicates and chunked.n_seqs > 0:
        key_to_c: dict[bytes, list[int]] = {}
        for i in range(chunked.n_seqs):
            key_to_c.setdefault(chunked.seq_view(i).tobytes(), []).append(i)
        flists = list(key_to_c.values())
        fgrp = (
            None
            if chunk_groups is None
            else np.array([int(chunk_groups[fl[0]]) for fl in flists], dtype=np.int64)
        )
        fa, fb = _stratified_half_split(fgrp, len(flists), rng)
        idx_a = np.sort(np.array([i for k in fa.tolist() for i in flists[k]], dtype=np.int64))
        idx_b = np.sort(np.array([i for k in fb.tolist() for i in flists[k]], dtype=np.int64))
    else:
        idx_a, idx_b = _stratified_half_split(chunk_groups, chunked.n_seqs, rng)
    return (chunked.take(idx_a, keep_strata=True), chunked.take(idx_b, keep_strata=True))


# ---------------------------------------------------------------------------
# 6. External lsgkm single hold-out Mann-Whitney benchmark wrapper (P4-B21)
# ---------------------------------------------------------------------------
def _write_fasta_subset(corpus: Corpus, indices: np.ndarray, path: Path) -> None:
    lines: list[str] = []
    for idx in indices:
        seq = corpus.seq_view(int(idx))
        ascii_seq = _BASE_TO_ASCII_LUT[seq].tobytes().decode("ascii")
        lines.append(f">s{int(idx)}\n{ascii_seq}\n")
    path.write_text("".join(lines), encoding="ascii")


def _locate_gkm_binary(name: str, gkm_bin_dir: str | None) -> str | None:
    if gkm_bin_dir is not None:
        candidate = Path(gkm_bin_dir) / name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
        return None
    return shutil.which(name)


def _seq_kmer_set(seq: np.ndarray, k_seed: int, *, canonical: bool) -> set[int]:
    """Extract set of valid ``k_seed``-mer integer codes (canonical if double-strand)."""
    if seq.size < k_seed:
        return set()
    shifts = (np.arange(k_seed - 1, -1, -1, dtype=np.int64) * 2)
    n_w = int(seq.size) - k_seed + 1
    idx = np.arange(n_w, dtype=np.int64)[:, None] + np.arange(k_seed, dtype=np.int64)[None, :]
    vals = seq[idx].astype(np.int64)
    valid = np.all(vals < ALPHABET_SIZE, axis=1)
    if not np.any(valid):
        return set()
    vv = vals[valid]
    fwd = np.sum(vv << shifts[None, :], axis=1)
    if not canonical:
        return set(fwd.tolist())
    rc_v = (ALPHABET_SIZE - 1) - vv[:, ::-1]
    rev = np.sum(rc_v << shifts[None, :], axis=1)
    return set(np.minimum(fwd, rev).tolist())


def _cluster_similar_sequences(
    corpus: Corpus,
    *,
    jaccard_threshold: float = 0.20,
) -> list[list[int]]:
    """Cluster exact and near-duplicate sequences via k-mer Jaccard similarity (P4R-4).

    Uses an inverted index over non-ubiquitous k-mers and Union-Find so homologous
    or mutated-copy families stay in the same train/test split (eliminating
    near-duplicate leakage in ``lsgkm_two_sample_test``).
    """
    n = corpus.n_seqs
    if n == 0:
        return []
    canonical = corpus.strand_mode == "both"
    min_len = int(np.min(corpus.lengths))
    parent = list(range(n))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    # Canonical exact dedup first so identical (or exact-RC) sequences share a single rep.
    seen_exact: dict[bytes, int] = {}
    unique_reps: list[int] = []
    for i in range(n):
        sv = corpus.seq_view(i)
        b_fwd = sv.tobytes()
        if canonical:
            rc_arr = np.where(sv < ALPHABET_SIZE, (ALPHABET_SIZE - 1) - sv, sv)[::-1].astype(np.uint8)
            b_rev = rc_arr.tobytes()
            key = b_fwd if b_fwd <= b_rev else b_rev
        else:
            key = b_fwd
        prev = seen_exact.get(key)
        if prev is not None:
            ri, rp = _find(i), _find(prev)
            if ri != rp:
                parent[ri] = rp
        else:
            seen_exact[key] = i
            unique_reps.append(i)

    # On ultra-short motif windows (< 15 bp), near-duplicate chaining percolates into
    # one giant connected component (even exact Hamming<=1 on 9-bp 5'SS), so return
    # canonical exact-dedup clusters only.
    if min_len < 15:
        groups_s: dict[int, list[int]] = {}
        for i in range(n):
            groups_s.setdefault(_find(i), []).append(i)
        return [sorted(v) for _, v in sorted(groups_s.items())]

    k_seed = min(11, max(6, min_len // 3))
    kmer_sets = {i: _seq_kmer_set(corpus.seq_view(i), k_seed, canonical=canonical) for i in unique_reps}
    inv: dict[int, list[int]] = {}
    for i in unique_reps:
        for km in kmer_sets[i]:
            inv.setdefault(km, []).append(i)

    max_freq = max(50, int(0.20 * len(unique_reps)))
    max_local_reps = 32
    checked: set[tuple[int, int]] = set()
    for idxs in inv.values():
        if len(idxs) < 2:
            continue
        if len(idxs) <= max_freq:
            for a_i in range(len(idxs)):
                u = idxs[a_i]
                su = kmer_sets[u]
                if not su:
                    continue
                for b_i in range(a_i + 1, len(idxs)):
                    v = idxs[b_i]
                    ru, rv = _find(u), _find(v)
                    if ru == rv:
                        continue
                    pair = (u, v) if u < v else (v, u)
                    if pair in checked:
                        continue
                    checked.add(pair)
                    sv = kmer_sets[v]
                    if not sv:
                        continue
                    inter = len(su & sv)
                    union = len(su) + len(sv) - inter
                    if union > 0 and (float(inter) / float(union)) >= jaccard_threshold:
                        parent[rv] = ru
        else:
            # Representative-anchored linear pass avoids O(m^2) blowup on ubiquitous
            # k-mers while still collapsing arbitrarily large near-duplicate families.
            local_reps: list[int] = []
            for v in idxs:
                sv = kmer_sets[v]
                if not sv:
                    continue
                matched = False
                for rep in local_reps:
                    rv, rr = _find(v), _find(rep)
                    if rv == rr:
                        matched = True
                        break
                    sr = kmer_sets[rep]
                    inter = len(sv & sr)
                    union = len(sv) + len(sr) - inter
                    if union > 0 and (float(inter) / float(union)) >= jaccard_threshold:
                        parent[rv] = rr
                        matched = True
                        break
                if not matched and len(local_reps) < max_local_reps:
                    local_reps.append(v)

    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(_find(i), []).append(i)
    return [sorted(v) for _, v in sorted(groups.items())]


def lsgkm_two_sample_test(
    corpus: Corpus,
    *,
    l: int = 8,
    k: int = 5,
    seed: int = 0,
    gkm_bin_dir: str | None = None,
    timeout_sec: int = 120,
    jaccard_threshold: float = 0.20,
    cluster_ids: Sequence[int | str] | None = None,
    dedup_mode: Literal["auto", "exact", "kmer_jaccard"] = "auto",
    allow_high_drop: bool = False,
) -> dict[str, object]:
    """Run similarity-cluster-split 50/50 hold-out ``lsgkm`` + Mann-Whitney U test (P4-B21, P4R-4).

    - Clusters exact and near-duplicate sequences via k-mer Jaccard similarity
      (default ``0.20``), dropping any cluster spanning both classes so zero
      near-duplicate leakage can occur across train/test splits. Note: k-mer
      Jaccard clustering does not catch families with >= ~5% sequence divergence
      (DMK-S13); supply ``cluster_ids`` directly when family/gene/chrom IDs are known.
    - When ``dedup_mode="auto"`` (default), short random/SELEX libraries and
      motif windows (``min_seq_len <= 25``) use canonical exact deduplication
      because k-mer Jaccard chaining collapses unrelated short reads (DMK-S9).
    - Raises ``ValueError`` if mixed-class clusters drop > 50% of sequences
      unless ``allow_high_drop=True``.
    - Splits pure-class clusters 50/50 and runs exact two-sided
      ``scipy.stats.mannwhitneyu`` on **per-cluster mean scores**.
    - Raises ``ValueError`` if any predicted score or AUC is non-finite / ``NaN``.
    - Locates ``gkmtrain`` / ``gkmpredict`` via ``gkm_bin_dir`` (if supplied) or
      ``PATH`` (no hard-coded home directory). Returns ``{"available": False, ...}``
      if absent.
    """
    if dedup_mode not in ("auto", "exact", "kmer_jaccard"):
        raise ValueError(f"dedup_mode must be 'auto', 'exact', or 'kmer_jaccard', got {dedup_mode!r}")
    gkmtrain_path = _locate_gkm_binary("gkmtrain", gkm_bin_dir)
    gkmpredict_path = _locate_gkm_binary("gkmpredict", gkm_bin_dir)
    if gkmtrain_path is None or gkmpredict_path is None:
        return {
            "auc": float("nan"),
            "p_value": float("nan"),
            "n_train": 0,
            "n_test": 0,
            "n_clusters_train": 0,
            "n_clusters_test": 0,
            "n_dedup_dropped": 0,
            "frac_dedup_dropped": 0.0,
            "clustering_mode": "unavailable",
            "available": False,
            "backend": "lsgkm",
        }

    li = _check_pos_int(l, "l", min_val=3)
    ki = _check_pos_int(k, "k", min_val=1)
    if li > 12:
        raise ValueError(f"lsgkm requires 3 <= l <= 12, got l={li}")
    if ki > li:
        raise ValueError(f"lsgkm requires k <= l, got k={ki}, l={li}")
    to = _check_pos_int(timeout_sec, "timeout_sec", min_val=1)

    if corpus.labels is None:
        raise ValueError("lsgkm_two_sample_test requires corpus.labels with two classes")
    uniq = np.unique(corpus.labels)
    if len(uniq) != 2:
        raise ValueError(f"lsgkm_two_sample_test requires exactly 2 label classes, got {uniq}")
    y_raw = (corpus.labels == uniq[1]).astype(np.int8)

    # Cluster exact and near-duplicate sequences; drop mixed-class clusters (P4R-4, DMK-S9, DMK-S13).
    min_seq_len = int(np.min(corpus.lengths))
    if cluster_ids is not None:
        if len(cluster_ids) != corpus.n_seqs:
            raise ValueError(f"cluster_ids length {len(cluster_ids)} != corpus.n_seqs {corpus.n_seqs}")
        clustering_mode = "user_cluster_ids"
        by_cid: dict[int | str, list[int]] = {}
        for i_s, cid in enumerate(cluster_ids):
            by_cid.setdefault(cid, []).append(i_s)
        all_clusters = [sorted(v) for v in by_cid.values()]
    elif dedup_mode == "exact" or (dedup_mode == "auto" and min_seq_len <= 25):
        clustering_mode = "exact_short_seq" if dedup_mode == "auto" else "exact"
        if dedup_mode == "auto":
            import warnings
            warnings.warn(
                f"lsgkm_two_sample_test received short sequences (min_len={min_seq_len} <= 25 bp): "
                "using canonical exact deduplication only because k-mer Jaccard chaining collapses "
                "unrelated short reads/windows (DMK-S9).",
                UserWarning,
                stacklevel=2,
            )
        canonical_d = corpus.strand_mode != "single"
        groups_ex: dict[bytes, list[int]] = {}
        for i_s in range(corpus.n_seqs):
            sv = corpus.seq_view(i_s)
            b_fwd = sv.tobytes()
            if canonical_d:
                rc_sv = np.where(sv < ALPHABET_SIZE, (ALPHABET_SIZE - 1) - sv, sv).astype(np.uint8)[::-1]
                b_rc = rc_sv.tobytes()
                key_ex = b_fwd if b_fwd <= b_rc else b_rc
            else:
                key_ex = b_fwd
            groups_ex.setdefault(key_ex, []).append(i_s)
        all_clusters = [sorted(v) for v in groups_ex.values()]
    else:
        clustering_mode = "kmer_jaccard"
        all_clusters = _cluster_similar_sequences(corpus, jaccard_threshold=float(jaccard_threshold))
    pure_clusters: list[list[int]] = []
    cluster_labels_l: list[int] = []
    n_dropped_seqs = 0
    for cl in all_clusters:
        ls = {int(y_raw[i]) for i in cl}
        if len(ls) == 1:
            pure_clusters.append(cl)
            cluster_labels_l.append(next(iter(ls)))
        else:
            n_dropped_seqs += len(cl)

    frac_dropped = float(n_dropped_seqs) / float(max(corpus.n_seqs, 1))
    if frac_dropped > 0.50 and not allow_high_drop:
        raise ValueError(
            f"lsgkm_two_sample_test dropped {n_dropped_seqs}/{corpus.n_seqs} "
            f"({100.0 * frac_dropped:.1f}% > 50%) sequences in mixed-class clusters under "
            f"clustering_mode={clustering_mode!r}. Pass dedup_mode='exact' for short random/SELEX "
            "libraries, supply cluster_ids=..., or set allow_high_drop=True (DMK-S9)."
        )

    n_pure_cl = len(pure_clusters)
    if n_pure_cl < 4:
        raise ValueError(f"Too few pure similarity clusters for lsgkm hold-out: {n_pure_cl}")

    cl_y = np.asarray(cluster_labels_l, dtype=np.int8)
    n_pos_cl = int(np.count_nonzero(cl_y == 1))
    n_neg_cl = int(n_pure_cl - n_pos_cl)
    if n_pos_cl < 2 or n_neg_cl < 2:
        raise ValueError(
            f"Each class must have >= 2 pure similarity clusters for 50/50 hold-out "
            f"(n_pos_cl={n_pos_cl}, n_neg_cl={n_neg_cl})"
        )

    rng = np.random.default_rng(seed)
    tr_cl_idx, te_cl_idx = _stratified_half_split(cl_y, n_pure_cl, rng)
    # Keep all members of each assigned pure cluster intact on their side of the split;
    # evaluation uses per-cluster means.
    train_idx = np.sort(np.array([i for ci in tr_cl_idx.tolist() for i in pure_clusters[ci]], dtype=np.int64))
    test_idx = np.sort(np.array([i for ci in te_cl_idx.tolist() for i in pure_clusters[ci]], dtype=np.int64))
    pos_train = train_idx[y_raw[train_idx] == 1]
    neg_train = train_idx[y_raw[train_idx] == 0]
    single_strand = corpus.strand_mode == "single"
    d = min(3, li - ki)

    with tempfile.TemporaryDirectory(prefix="damask_lsgkm_") as tmpdir:
        tmp = Path(tmpdir)
        pos_fa = tmp / "pos.fa"
        neg_fa = tmp / "neg.fa"
        test_fa = tmp / "test.fa"
        prefix = tmp / "model"
        model_txt = tmp / "model.model.txt"
        pred_txt = tmp / "pred.txt"
        _write_fasta_subset(corpus, pos_train, pos_fa)
        _write_fasta_subset(corpus, neg_train, neg_fa)
        _write_fasta_subset(corpus, test_idx, test_fa)

        train_cmd = [gkmtrain_path, "-l", str(li), "-k", str(ki), "-d", str(d), "-v", "0"]
        if single_strand:
            train_cmd.append("-R")
        train_cmd.extend([str(pos_fa), str(neg_fa), str(prefix)])
        res_train = subprocess.run(
            train_cmd, capture_output=True, text=True, timeout=to, check=False
        )
        if res_train.returncode != 0 or not model_txt.exists():
            raise RuntimeError(f"gkmtrain failed (rc={res_train.returncode}): {res_train.stderr.strip()}")

        pred_cmd = [gkmpredict_path, "-v", "0", str(test_fa), str(model_txt), str(pred_txt)]
        res_pred = subprocess.run(
            pred_cmd, capture_output=True, text=True, timeout=to, check=False
        )
        if res_pred.returncode != 0 or not pred_txt.exists():
            raise RuntimeError(f"gkmpredict failed (rc={res_pred.returncode}): {res_pred.stderr.strip()}")

        score_map: dict[int, float] = {}
        for line in pred_txt.read_text(encoding="ascii").splitlines():
            stripped = line.strip()
            if not stripped:
                continue
            sid, score_str = stripped.split("\t")
            score_map[int(sid[1:])] = float(score_str)

    # Aggregate held-out predictions to per-cluster mean scores (independent units).
    cl_pos_scores: list[float] = []
    cl_neg_scores: list[float] = []
    for ci in te_cl_idx.tolist():
        vals = np.array([score_map.get(i, float("nan")) for i in pure_clusters[ci]], dtype=np.float64)
        if not np.all(np.isfinite(vals)):
            raise ValueError("lsgkm predicted non-finite / NaN score(s) on held-out sequences")
        mu_cl = float(np.mean(vals))
        if cl_y[ci] == 1:
            cl_pos_scores.append(mu_cl)
        else:
            cl_neg_scores.append(mu_cl)

    pos_scores = np.asarray(cl_pos_scores, dtype=np.float64)
    neg_scores = np.asarray(cl_neg_scores, dtype=np.float64)
    mw = mannwhitneyu(pos_scores, neg_scores, alternative="two-sided")
    auc = float(mw.statistic) / float(pos_scores.size * neg_scores.size)
    p_val = float(mw.pvalue)
    if not (math.isfinite(auc) and math.isfinite(p_val)):
        raise ValueError(f"lsgkm produced non-finite Mann-Whitney result: auc={auc}, p={p_val}")

    return {
        "auc": auc,
        "p_value": p_val,
        "n_train": int(train_idx.size),
        "n_test": int(test_idx.size),
        "n_clusters_train": int(tr_cl_idx.size),
        "n_clusters_test": int(te_cl_idx.size),
        "n_dedup_dropped": int(n_dropped_seqs),
        "frac_dedup_dropped": float(frac_dropped),
        "clustering_mode": clustering_mode,
        "available": True,
        "backend": "lsgkm",
    }


def generate_within_seq_base_shuffle_surrogate(
    corpus: Corpus,
    *,
    seed: int = 0,
) -> Corpus:
    """Shuffle valid A/C/G/T bases independently within each sequence (DMK-S5).

    Preserves exact per-sequence length, ``N``/ambiguous positions, exact
    per-sequence base composition, labels, covariates, and strata. Use as a
    composition-only negative control alongside every contrast or case study.
    """
    rng = np.random.default_rng(seed)
    out_concat = corpus.concat_bases.copy()
    for i in range(corpus.n_seqs):
        o0 = int(corpus.offsets[i])
        o1 = int(corpus.offsets[i + 1])
        if o1 <= o0:
            continue
        seg = out_concat[o0:o1]
        valid = seg < ALPHABET_SIZE
        if np.count_nonzero(valid) > 1:
            vals = seg[valid].copy()
            rng.shuffle(vals)
            seg[valid] = vals
    labels, cov, strata = _copy_meta(corpus)
    return Corpus(
        concat_bases=out_concat,
        offsets=corpus.offsets.copy(),
        seq_ids=corpus.seq_ids,
        strand_mode=corpus.strand_mode,
        labels=labels,
        covariates=cov,
        strata=strata,
    )


__all__ = [
    "CODON_FIRST_BASE",
    "CODON_LAST_BASE",
    "CODON_TO_AA",
    "STANDARD_GENETIC_CODE",
    "SpikeInResult",
    "codon_junction_dinuc_counts",
    "generate_dinucleotide_shuffle",
    "generate_importance_resampled_spike_in",
    "generate_local_block_markov_surrogate",
    "generate_synonymous_codon_shuffle",
    "generate_within_seq_base_shuffle_surrogate",
    "lsgkm_two_sample_test",
    "split_corpus_halves",
]
