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
import subprocess
import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import Literal

import numpy as np
from scipy.stats import rankdata

from damask.counting import extract_sparse_seq_windows
from damask.priors import fit_markov_chain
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
# 1. Local-block Markov surrogate
# ---------------------------------------------------------------------------
def _sample_block_markov(
    block: np.ndarray,
    order: int,
    rng: np.random.Generator,
    pseudocount: float = 0.5,
) -> np.ndarray:
    out = block.copy()
    runs = _valid_runs(block)
    if not runs:
        return out

    # Count single bases (for order == 0 and short-run fallback).
    valid_bases = block[block < ALPHABET_SIZE]
    counts_1 = np.bincount(valid_bases, minlength=ALPHABET_SIZE).astype(np.float64)
    p1 = counts_1 + pseudocount
    p1 /= p1.sum()

    if order == 0:
        out[block < ALPHABET_SIZE] = rng.choice(
            ALPHABET_SIZE, size=len(valid_bases), p=p1
        ).astype(np.uint8)
        return out

    if order <= 8:
        k = order + 1
        n_states = ALPHABET_SIZE ** order
        n_kmers = ALPHABET_SIZE ** k
        counts_flat = np.zeros(n_kmers, dtype=np.int64)
        has_kmer = False
        for s, e in runs:
            rlen = e - s
            if rlen < k:
                continue
            has_kmer = True
            n_starts = rlen - k + 1
            codes = np.zeros(n_starts, dtype=np.int64)
            run = block[s:e]
            for j in range(k):
                codes = (codes << 2) | run[j : j + n_starts].astype(np.int64)
            counts_flat += np.bincount(codes, minlength=n_kmers)

        if not has_kmer:
            # No run long enough for order+1: sample i.i.d. from local 1-mer distribution.
            out[block < ALPHABET_SIZE] = rng.choice(
                ALPHABET_SIZE, size=len(valid_bases), p=p1
            ).astype(np.uint8)
            return out

        counts_tensor = counts_flat.reshape((ALPHABET_SIZE,) * k)
        # Use exact stationary distribution for small state spaces; empirical smoothed
        # m-mer marginal for larger orders to keep per-block generation fast.
        pi_m, t_m = fit_markov_chain(
            counts_tensor,
            pseudocount=pseudocount,
            use_stationary=(order <= 3),
        )
        pi_flat = np.ascontiguousarray(pi_m.ravel(), dtype=np.float64)
        pi_flat /= pi_flat.sum()
        t_flat = t_m.reshape(n_states, ALPHABET_SIZE)
        cdf = np.cumsum(t_flat, axis=1)
        cdf[:, -1] = 1.0
        c0_list = cdf[:, 0].tolist()
        c1_list = cdf[:, 1].tolist()
        c2_list = cdf[:, 2].tolist()
        ctx_mask = n_states - 1

        for s, e in runs:
            rlen = e - s
            if rlen <= order:
                out[s:e] = rng.choice(ALPHABET_SIZE, size=rlen, p=p1).astype(np.uint8)
                continue
            ctx = int(rng.choice(n_states, p=pi_flat))
            # Decode initial order-mer MSB-first.
            for j in range(order):
                out[s + j] = (ctx >> (2 * (order - 1 - j))) & 0b11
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

    # Sparse fallback for high Markov orders (order > 8).
    # Center the Dirichlet pseudocount (total mass 4 * pseudocount = 2.0) on the
    # block's smoothed local 1-mer distribution p1 so unseen high-order contexts
    # preserve local GC isochores and +/- strand orientation.
    prior_mass = 4.0 * pseudocount
    prior_row = [float(p1[b]) * prior_mass for b in range(ALPHABET_SIZE)]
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

    ctx_cdfs: dict[int, tuple[float, float, float]] = {}
    for k_ctx, row in ctx_counts.items():
        tot = row[0] + row[1] + row[2] + row[3]
        ctx_cdfs[k_ctx] = (row[0] / tot, (row[0] + row[1]) / tot, (row[0] + row[1] + row[2]) / tot)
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
            if u < c0:
                b = 0
            elif u < c1:
                b = 1
            elif u < c2:
                b = 2
            else:
                b = 3
            out[s + order + idx] = b
            ctx = ((ctx << 2) | b) & ctx_mask_big
    return out


def generate_local_block_markov_surrogate(
    corpus: Corpus,
    order: int,
    *,
    block_bp: int = 5_000,
    seed: int = 0,
) -> Corpus:
    """Generate a matched-length per-block Markov-``order`` surrogate corpus.

    Each sequence is partitioned into contiguous non-overlapping ``block_bp``
    windows (including any shorter trailing block). An empirical Markov-``order``
    model (``order == 0`` for i.i.d. 1-mer) with ``0.5`` Dirichlet pseudocount
    smoothing is fit independently per block while preserving ambiguous
    (``255`` / ``N``) positions in place, retaining local GC isochores and
    local strand orientation.
    """
    m = _check_pos_int(order, "order", min_val=0)
    bsize = _check_pos_int(block_bp, "block_bp", min_val=1)
    rng = np.random.default_rng(seed)

    out_concat = corpus.concat_bases.copy()
    for i in range(corpus.n_seqs):
        o0 = int(corpus.offsets[i])
        o1 = int(corpus.offsets[i + 1])
        if o1 <= o0:
            continue
        for start in range(o0, o1, bsize):
            end = min(start + bsize, o1)
            out_concat[start:end] = _sample_block_markov(out_concat[start:end], m, rng)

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

            # Targeted greedy repair pass for small residual L1 left after random MCMC.
            if l1 > 0:
                pos_to_cls: dict[int, list[int]] = {}
                for pos_l in swap_lists:
                    for p in pos_l:
                        pos_to_cls[p] = pos_l
                max_passes = 8
                for _ in range(max_passes):
                    if l1 == 0:
                        break
                    improved = False
                    # Gather codon positions adjacent to excess junctions (diff > 0).
                    cand_pos: list[int] = []
                    seen_p: set[int] = set()
                    for k in range(n_junc):
                        lb = last_list[k]
                        rb = first_list[k + 1]
                        if lb < 4 and rb < 4 and diff[(lb << 2) | rb] > 0:
                            for p in (k, k + 1):
                                if p in pos_to_cls and p not in seen_p:
                                    seen_p.add(p)
                                    cand_pos.append(p)
                    for pi in cand_pos:
                        if l1 == 0:
                            break
                        ci = c_list[pi]
                        fi, li = first_list[pi], last_list[pi]
                        for pj in pos_to_cls[pi]:
                            if pj == pi or c_list[pj] == ci:
                                continue
                            cj = c_list[pj]
                            fj, lj = first_list[pj], last_list[pj]
                            j_set = set()
                            for k in (pi - 1, pi, pj - 1, pj):
                                if 0 <= k < n_junc:
                                    j_set.add(k)
                            old_counts = {}
                            for k in j_set:
                                lb = last_list[k]
                                rb = first_list[k + 1]
                                if lb < 4 and rb < 4:
                                    code = (lb << 2) | rb
                                    old_counts[code] = old_counts.get(code, 0) - 1
                            first_list[pi], last_list[pi] = fj, lj
                            first_list[pj], last_list[pj] = fi, li
                            for k in j_set:
                                lb = last_list[k]
                                rb = first_list[k + 1]
                                if lb < 4 and rb < 4:
                                    code = (lb << 2) | rb
                                    old_counts[code] = old_counts.get(code, 0) + 1
                            dl1 = 0
                            for code, delta in old_counts.items():
                                if delta != 0:
                                    d_old = diff[code]
                                    dl1 += abs(d_old + delta) - abs(d_old)
                            if dl1 < 0:
                                c_list[pi], c_list[pj] = cj, ci
                                for code, delta in old_counts.items():
                                    diff[code] += delta
                                l1 += dl1
                                improved = True
                                break
                            first_list[pi], last_list[pi] = fi, li
                            first_list[pj], last_list[pj] = fj, lj
                        if improved:
                            break
                    if not improved:
                        break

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
    n_mcmc_steps: int = 2000,
    seed: int = 0,
) -> Corpus:
    """Shuffle synonymous codons within each 5'->3' in-frame coding sequence.

    Uses the standard genetic code (including stop codons ``*``). Leaves any
    trailing ``len % 3`` bases and any codon containing an ambiguous base
    (``255`` / ``N``) untouched. Always preserves exact amino-acid sequence and
    exact per-sequence codon counts. When ``preserve_junction_dinuc=True``,
    runs deterministic swap MCMC accepting moves that preserve or strictly lower
    L1 error against the original codon-junction dinucleotide counts.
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
# 4. Importance-resampled spike-in generator
# ---------------------------------------------------------------------------
def generate_importance_resampled_spike_in(
    bg_corpus: Corpus,
    mask: Mask,
    score_fn: Callable[[np.ndarray], np.ndarray],
    epsilon: float,
    *,
    n_seqs: int | None = None,
    score_agg: Literal["mean", "sum"] = "mean",
    seed: int = 0,
) -> Corpus:
    """Importance-resample background sequences with softmax weights over mask scores.

    Parameters
    ----------
    bg_corpus:
        Source background ``Corpus``.
    mask:
        Sparse ``Mask`` defining valid windows (following ``bg_corpus.strand_mode``
        and Damask's frozen ``N``-in-gap rule).
    score_fn:
        Callable mapping a ``uint8`` array of shape ``(n_win, mask.order)``
        with base codes in ``{0, 1, 2, 3}`` to a 1D float array of shape
        ``(n_win,)`` containing per-window scores.
    epsilon:
        Tilt strength in ``w_i \\propto exp(epsilon * (s_i - max_s))``.
    n_seqs:
        Number of sequences to sample with replacement (default: ``bg_corpus.n_seqs``).
    score_agg:
        Aggregation of valid window scores within each sequence: ``"mean"``
        (default, length-invariant) or ``"sum"``. Sequences with zero valid
        windows receive score ``0.0``.
    seed:
        Deterministic RNG seed.
    """
    if not math.isfinite(epsilon):
        raise ValueError(f"epsilon must be finite, got {epsilon}")
    if score_agg not in ("mean", "sum"):
        raise ValueError(f"score_agg must be 'mean' or 'sum', got {score_agg!r}")

    n_in = bg_corpus.n_seqs
    target_n = n_in if n_seqs is None else _check_pos_int(n_seqs, "n_seqs", min_val=0)
    if n_in == 0 or target_n == 0:
        return _pack_chunks_to_corpus([], [], bg_corpus.strand_mode)

    rng = np.random.default_rng(seed)

    if epsilon == 0.0:
        probs = np.full(n_in, 1.0 / n_in, dtype=np.float64)
    else:
        seq_offsets, word_codes = extract_sparse_seq_windows(bg_corpus, mask)
        n_total = len(word_codes)
        scores_seq = np.zeros(n_in, dtype=np.float64)
        if n_total > 0:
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
            if score_agg == "mean":
                nz = counts > 0
                scores_seq[nz] = sums[nz] / counts[nz]
            else:
                scores_seq = sums

        scaled = float(epsilon) * scores_seq
        shifted = scaled - float(np.max(scaled))
        weights = np.exp(shifted)
        w_sum = float(np.sum(weights))
        if w_sum <= 0.0 or not math.isfinite(w_sum):
            raise RuntimeError("Degenerate softmax weights in importance resampling")
        probs = weights / w_sum

    chosen = rng.choice(n_in, size=target_n, replace=True, p=probs)
    chunks = [bg_corpus.seq_view(int(idx)).copy() for idx in chosen]
    new_ids = [f"{bg_corpus.seq_ids[int(idx)]}_rs{k}" for k, idx in enumerate(chosen)]
    return _pack_chunks_to_corpus(chunks, new_ids, bg_corpus.strand_mode)


# ---------------------------------------------------------------------------
# 5. Split-sample confirmation halves (DC-A7)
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
        if n_g % 2 == 1 and flip:
            mid = (n_g + 1) // 2
        else:
            mid = n_g // 2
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
    seed: int = 0,
) -> tuple[Corpus, Corpus]:
    """Deterministically split ``corpus`` into two disjoint halves.

    Returns ``(discovery_corpus, estimation_corpus)`` preserving ``strand_mode``,
    ``labels``, ``covariates``, and ``strata``. Stratifies by ``labels`` when
    present (else by ``strata`` when present).
    """
    if by not in ("block", "sequence"):
        raise ValueError(f"by must be 'block' or 'sequence', got {by!r}")
    bsize = _check_pos_int(block_bp, "block_bp", min_val=1)
    rng = np.random.default_rng(seed)

    if by == "sequence":
        group_arr = corpus.labels if corpus.labels is not None else corpus.strata
        idx_a, idx_b = _stratified_half_split(group_arr, corpus.n_seqs, rng)
        chunks_a = [corpus.seq_view(int(i)).copy() for i in idx_a]
        chunks_b = [corpus.seq_view(int(i)).copy() for i in idx_b]
        ids_a = [corpus.seq_ids[int(i)] for i in idx_a]
        ids_b = [corpus.seq_ids[int(i)] for i in idx_b]
        lab_a, cov_a, str_a = _copy_meta(corpus, indices=idx_a)
        lab_b, cov_b, str_b = _copy_meta(corpus, indices=idx_b)
        return (
            _pack_chunks_to_corpus(chunks_a, ids_a, corpus.strand_mode, lab_a, cov_a, str_a),
            _pack_chunks_to_corpus(chunks_b, ids_b, corpus.strand_mode, lab_b, cov_b, str_b),
        )

    # by == "block": partition each sequence into non-overlapping block_bp chunks.
    all_chunks: list[np.ndarray] = []
    all_ids: list[str] = []
    parent_idx: list[int] = []
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        s_id = corpus.seq_ids[i]
        if len(seq) == 0:
            all_chunks.append(seq.copy())
            all_ids.append(f"{s_id}__blk0")
            parent_idx.append(i)
            continue
        b_idx = 0
        for start in range(0, len(seq), bsize):
            end = min(start + bsize, len(seq))
            all_chunks.append(seq[start:end].copy())
            all_ids.append(f"{s_id}__blk{b_idx}")
            parent_idx.append(i)
            b_idx += 1

    p_arr = np.asarray(parent_idx, dtype=np.int64)
    if corpus.labels is not None:
        chunk_groups: np.ndarray | None = corpus.labels[p_arr]
    elif corpus.strata is not None:
        chunk_groups = corpus.strata[p_arr]
    else:
        chunk_groups = None

    idx_a, idx_b = _stratified_half_split(chunk_groups, len(all_chunks), rng)
    pa = p_arr[idx_a]
    pb = p_arr[idx_b]
    lab_a, cov_a, str_a = _copy_meta(corpus, indices=pa)
    lab_b, cov_b, str_b = _copy_meta(corpus, indices=pb)
    return (
        _pack_chunks_to_corpus(
            [all_chunks[int(k)] for k in idx_a],
            [all_ids[int(k)] for k in idx_a],
            corpus.strand_mode,
            lab_a,
            cov_a,
            str_a,
        ),
        _pack_chunks_to_corpus(
            [all_chunks[int(k)] for k in idx_b],
            [all_ids[int(k)] for k in idx_b],
            corpus.strand_mode,
            lab_b,
            cov_b,
            str_b,
        ),
    )


# ---------------------------------------------------------------------------
# 6. External lsgkm two-sample CV benchmark wrapper (DC-F9)
# ---------------------------------------------------------------------------
def _roc_auc_rank(y_true: np.ndarray, scores: np.ndarray) -> float:
    pos = y_true == 1
    n_pos = int(np.count_nonzero(pos))
    n_neg = int(len(y_true) - n_pos)
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores, method="average")
    u_stat = float(np.sum(ranks[pos])) - n_pos * (n_pos + 1) / 2.0
    return u_stat / (n_pos * n_neg)


def _write_fasta_subset(corpus: Corpus, indices: np.ndarray, path: Path) -> None:
    lines: list[str] = []
    for idx in indices:
        seq = corpus.seq_view(int(idx))
        ascii_seq = _BASE_TO_ASCII_LUT[seq].tobytes().decode("ascii")
        lines.append(f">s{int(idx)}\n{ascii_seq}\n")
    path.write_text("".join(lines), encoding="ascii")


def _stratified_kfold(
    y: np.ndarray,
    n_folds: int,
    rng: np.random.Generator,
) -> list[np.ndarray]:
    folds: list[list[int]] = [[] for _ in range(n_folds)]
    for cls in (0, 1):
        idx = rng.permutation(np.flatnonzero(y == cls))
        for k, i in enumerate(idx.tolist()):
            folds[k % n_folds].append(i)
    return [np.sort(np.asarray(f, dtype=np.int64)) for f in folds]


def _run_lsgkm_oof(
    corpus: Corpus,
    y: np.ndarray,
    *,
    n_folds: int,
    l: int,
    k: int,
    d: int,
    gkmtrain: str,
    gkmpredict: str,
    timeout_sec: int,
    rng: np.random.Generator,
) -> np.ndarray:
    oof = np.empty(len(y), dtype=np.float64)
    folds = _stratified_kfold(y, n_folds, rng)
    all_idx = np.arange(len(y), dtype=np.int64)
    single_strand = corpus.strand_mode == "single"

    with tempfile.TemporaryDirectory(prefix="damask_lsgkm_") as tmpdir:
        tmp = Path(tmpdir)
        for fold_id, test_idx in enumerate(folds):
            train_mask = np.ones(len(y), dtype=bool)
            train_mask[test_idx] = False
            train_idx = all_idx[train_mask]
            pos_idx = train_idx[y[train_idx] == 1]
            neg_idx = train_idx[y[train_idx] == 0]

            pos_fa = tmp / f"f{fold_id}_pos.fa"
            neg_fa = tmp / f"f{fold_id}_neg.fa"
            test_fa = tmp / f"f{fold_id}_test.fa"
            prefix = tmp / f"f{fold_id}_model"
            model_txt = tmp / f"f{fold_id}_model.model.txt"
            pred_txt = tmp / f"f{fold_id}_pred.txt"

            _write_fasta_subset(corpus, pos_idx, pos_fa)
            _write_fasta_subset(corpus, neg_idx, neg_fa)
            _write_fasta_subset(corpus, test_idx, test_fa)

            train_cmd = [
                gkmtrain,
                "-l", str(l),
                "-k", str(k),
                "-d", str(d),
                "-v", "0",
            ]
            if single_strand:
                train_cmd.append("-R")
            train_cmd.extend([str(pos_fa), str(neg_fa), str(prefix)])

            res_train = subprocess.run(
                train_cmd,
                capture_output=True,
                text=True,
                timeout=timeout_sec,
                check=False,
            )
            if res_train.returncode != 0 or not model_txt.exists():
                raise RuntimeError(
                    f"gkmtrain failed (rc={res_train.returncode}): {res_train.stderr.strip()}"
                )

            pred_cmd = [
                gkmpredict,
                "-v", "0",
                str(test_fa),
                str(model_txt),
                str(pred_txt),
            ]
            res_pred = subprocess.run(
                pred_cmd,
                capture_output=True,
                text=True,
                timeout=timeout_sec,
                check=False,
            )
            if res_pred.returncode != 0 or not pred_txt.exists():
                raise RuntimeError(
                    f"gkmpredict failed (rc={res_pred.returncode}): {res_pred.stderr.strip()}"
                )

            for line in pred_txt.read_text(encoding="ascii").splitlines():
                stripped = line.strip()
                if not stripped:
                    continue
                sid, score_str = stripped.split("\t")
                seq_idx = int(sid[1:])
                oof[seq_idx] = float(score_str)
    return oof


def lsgkm_two_sample_test(
    corpus: Corpus,
    *,
    n_folds: int = 5,
    n_perm: int = 100,
    l: int = 8,
    k: int = 5,
    seed: int = 0,
    gkm_bin_dir: str = "/home/oliver/micromamba/envs/gkm/bin",
    timeout_sec: int = 120,
    perm_mode: Literal["scores", "retrain"] = "scores",
) -> dict[str, object]:
    """Run stratified CV ``lsgkm`` (``gkmtrain`` + ``gkmpredict``) two-sample test.

    Executes entirely inside an isolated ``tempfile.TemporaryDirectory`` and
    computes exact held-out ROC AUC via ``scipy.stats.rankdata``.

    Permutation null modes:
    - ``"scores"`` (default): fast label permutation on the held-out
      out-of-fold scores (tests held-out ranking separation).
    - ``"retrain"``: full CV retraining on each permuted label assignment
      (exact training-aware null; much slower, intended for small ``n_perm``).

    If ``gkmtrain`` or ``gkmpredict`` is missing from ``gkm_bin_dir``, returns
    ``{"available": False, ...}`` without raising.
    """
    if perm_mode not in ("scores", "retrain"):
        raise ValueError(f"perm_mode must be 'scores' or 'retrain', got {perm_mode!r}")

    gkmtrain_path = Path(gkm_bin_dir) / "gkmtrain"
    gkmpredict_path = Path(gkm_bin_dir) / "gkmpredict"
    if not (
        gkmtrain_path.is_file()
        and os.access(gkmtrain_path, os.X_OK)
        and gkmpredict_path.is_file()
        and os.access(gkmpredict_path, os.X_OK)
    ):
        return {
            "auc": float("nan"),
            "p_value": float("nan"),
            "n_folds": int(n_folds),
            "n_perm": int(n_perm),
            "perm_mode": perm_mode,
            "available": False,
            "backend": "lsgkm",
        }

    nf = _check_pos_int(n_folds, "n_folds", min_val=2)
    np_ = _check_pos_int(n_perm, "n_perm", min_val=0)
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
    y = (corpus.labels == uniq[1]).astype(np.int8)
    n_pos = int(np.count_nonzero(y == 1))
    n_neg = int(len(y) - n_pos)
    if n_pos < nf or n_neg < nf:
        raise ValueError(
            f"Each class must have at least n_folds={nf} sequences (got n_pos={n_pos}, n_neg={n_neg})"
        )

    d = min(3, li - ki)
    rng = np.random.default_rng(seed)

    oof = _run_lsgkm_oof(
        corpus,
        y,
        n_folds=nf,
        l=li,
        k=ki,
        d=d,
        gkmtrain=str(gkmtrain_path),
        gkmpredict=str(gkmpredict_path),
        timeout_sec=to,
        rng=rng,
    )
    obs_auc = _roc_auc_rank(y, oof)

    if np_ == 0:
        p_val = float("nan")
    elif perm_mode == "scores":
        ge_count = 0
        for _ in range(np_):
            y_perm = rng.permutation(y)
            if _roc_auc_rank(y_perm, oof) >= obs_auc:
                ge_count += 1
        p_val = (ge_count + 1.0) / (np_ + 1.0)
    else:
        ge_count = 0
        for _ in range(np_):
            y_perm = rng.permutation(y)
            oof_perm = _run_lsgkm_oof(
                corpus,
                y_perm,
                n_folds=nf,
                l=li,
                k=ki,
                d=d,
                gkmtrain=str(gkmtrain_path),
                gkmpredict=str(gkmpredict_path),
                timeout_sec=to,
                rng=rng,
            )
            if _roc_auc_rank(y_perm, oof_perm) >= obs_auc:
                ge_count += 1
        p_val = (ge_count + 1.0) / (np_ + 1.0)

    return {
        "auc": float(obs_auc),
        "p_value": float(p_val),
        "n_folds": nf,
        "n_perm": np_,
        "perm_mode": perm_mode,
        "available": True,
        "backend": "lsgkm",
    }


__all__ = [
    "CODON_FIRST_BASE",
    "CODON_LAST_BASE",
    "CODON_TO_AA",
    "STANDARD_GENETIC_CODE",
    "codon_junction_dinuc_counts",
    "generate_dinucleotide_shuffle",
    "generate_importance_resampled_spike_in",
    "generate_local_block_markov_surrogate",
    "generate_synonymous_codon_shuffle",
    "lsgkm_two_sample_test",
    "split_corpus_halves",
]
