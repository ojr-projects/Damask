"""Synthetic sequence corpus and expected-table generators for Damask.

All generators are strictly deterministic for a fixed ``seed``, produce valid
contiguous CSR :class:`damask.types.Corpus` objects, and depend only on
``numpy``, ``damask.types``, and ``damask.masks``.
"""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np

from damask.masks import build_rc_word_perm, str_to_word_code, word_code_to_tuple
from damask.types import (
    ALPHABET_SIZE,
    BASE_A,
    BASE_C,
    BASE_G,
    BASE_T,
    Corpus,
    Mask,
    StrandMode,
)

# ---------------------------------------------------------------------------
# Realistic 3-periodic coding-sequence codon distribution (61 sense codons;
# stop codons TAA, TAG, TGA strictly 0.0). Weights follow E. coli K-12
# high-expression coding bias (RNY purine bias at pos 1, A/T bias at pos 2,
# GC bias at pos 3), producing strong frame-periodic 3-mer structure.
# ---------------------------------------------------------------------------
_CODON_WEIGHTS_MAP: dict[str, float] = {
    # Phe / Leu
    "TTT": 12.0, "TTC": 25.0, "TTA": 6.0, "TTG": 9.0,
    "CTT": 8.0, "CTC": 10.0, "CTA": 2.5, "CTG": 68.0,
    # Ile / Met
    "ATT": 24.0, "ATC": 34.0, "ATA": 2.0, "ATG": 27.0,
    # Val
    "GTT": 24.0, "GTC": 14.0, "GTA": 13.0, "GTG": 28.0,
    # Ser
    "TCT": 11.0, "TCC": 12.0, "TCA": 5.0, "TCG": 8.0,
    "AGT": 6.0, "AGC": 17.0,
    # Pro
    "CCT": 6.0, "CCC": 3.5, "CCA": 7.5, "CCG": 30.0,
    # Thr
    "ACT": 11.0, "ACC": 31.0, "ACA": 5.0, "ACG": 13.0,
    # Ala
    "GCT": 20.0, "GCC": 26.0, "GCA": 21.0, "GCG": 38.0,
    # Tyr / Stop
    "TAT": 13.0, "TAC": 17.0, "TAA": 0.0, "TAG": 0.0,
    # His / Gln
    "CAT": 10.0, "CAC": 13.0, "CAA": 12.0, "CAG": 35.0,
    # Asn / Lys
    "AAT": 13.0, "AAC": 28.0, "AAA": 42.0, "AAG": 12.0,
    # Asp / Glu
    "GAT": 31.0, "GAC": 24.0, "GAA": 48.0, "GAG": 18.0,
    # Cys / Stop / Trp
    "TGT": 4.5, "TGC": 6.5, "TGA": 0.0, "TGG": 14.0,
    # Arg
    "CGT": 29.0, "CGC": 25.0, "CGA": 2.5, "CGG": 4.0,
    "AGA": 1.5, "AGG": 1.0,
    # Gly
    "GGT": 31.0, "GGC": 35.0, "GGA": 5.5, "GGG": 9.0,
}

_CODON_PROBS: np.ndarray = np.empty(64, dtype=np.float64)
_CODON_LUT: np.ndarray = np.empty((64, 3), dtype=np.uint8)
for _code in range(64):
    _b0 = (_code >> 4) & 0b11
    _b1 = (_code >> 2) & 0b11
    _b2 = _code & 0b11
    _CODON_LUT[_code] = (_b0, _b1, _b2)
for _codon_str, _w in _CODON_WEIGHTS_MAP.items():
    _CODON_PROBS[str_to_word_code(_codon_str)] = _w
_CODON_PROBS /= _CODON_PROBS.sum()
_CODON_CDF: np.ndarray = np.cumsum(_CODON_PROBS)
_CODON_CDF[-1] = 1.0


# ---------------------------------------------------------------------------
# Internal validation & vectorized sampling helpers
# ---------------------------------------------------------------------------
def _validate_counts_and_strand(
    n_seqs: int,
    seq_len: int,
    strand_mode: StrandMode,
) -> None:
    if isinstance(n_seqs, bool) or not isinstance(n_seqs, (int, np.integer)) or n_seqs < 0:
        raise ValueError(f"n_seqs must be a non-negative integer, got {n_seqs!r}")
    if isinstance(seq_len, bool) or not isinstance(seq_len, (int, np.integer)) or seq_len < 0:
        raise ValueError(f"seq_len must be a non-negative integer, got {seq_len!r}")
    if strand_mode not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {strand_mode!r}")


def _normalize_probs_4(base_probs: Sequence[float]) -> np.ndarray:
    p = np.asarray(base_probs, dtype=np.float64)
    if p.shape != (ALPHABET_SIZE,):
        raise ValueError(f"base_probs must have length 4, got shape {p.shape}")
    if not np.all(np.isfinite(p)) or np.any(p < 0.0):
        raise ValueError(f"base_probs must be finite and non-negative, got {base_probs}")
    total = float(p.sum())
    if total <= 0.0:
        raise ValueError("base_probs must sum to a positive value")
    return p / total


def _cdf_thresholds_4(p: np.ndarray) -> tuple[float, float, float]:
    """Compute exact 3-threshold CDF (c0, c1, c2) guarding zero-prob tail bases."""
    c0 = float(p[0])
    c1 = float(p[0] + p[1])
    c2 = float(p[0] + p[1] + p[2])
    if p[3] == 0.0:
        c2 = 1.0
        if p[2] == 0.0:
            c1 = 1.0
            if p[1] == 0.0:
                c0 = 1.0
    return c0, c1, c2


def _sample_bases_iid(
    rng: np.random.Generator,
    n_bases: int,
    p: np.ndarray,
) -> np.ndarray:
    if n_bases == 0:
        return np.empty(0, dtype=np.uint8)
    if np.allclose(p, 0.25, atol=1e-15, rtol=0.0):
        return rng.integers(0, ALPHABET_SIZE, size=n_bases, dtype=np.uint8)
    c0, c1, c2 = _cdf_thresholds_4(p)
    u = rng.random(n_bases)
    out = (u >= c0).astype(np.uint8)
    out += u >= c1
    out += u >= c2
    return out


def _build_fixed_length_corpus(
    bases_1d: np.ndarray,
    n_seqs: int,
    seq_len: int,
    *,
    prefix: str = "seq",
    strand_mode: StrandMode = "both",
    labels: np.ndarray | None = None,
    covariates: np.ndarray | None = None,
    strata: np.ndarray | None = None,
) -> Corpus:
    concat = np.ascontiguousarray(bases_1d, dtype=np.uint8)
    offsets = np.arange(0, (n_seqs + 1) * seq_len, seq_len, dtype=np.int64) if seq_len > 0 else np.zeros(n_seqs + 1, dtype=np.int64)
    seq_ids = tuple(f"{prefix}_{i}" for i in range(n_seqs))
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=strand_mode,
        labels=labels,
        covariates=covariates,
        strata=strata,
    )


def _compute_stationary_markov(T_m: np.ndarray) -> np.ndarray:
    """Compute exact stationary distribution pi_m of an order-m de Bruijn chain.

    Parameters
    ----------
    T_m:
        Row-stochastic transition tensor of shape ``(4,) * (m + 1)``, where
        ``T_m[x_0, ..., x_{m-1}, x_m] = P(x_m | x_0, ..., x_{m-1})``.

    Returns
    -------
    np.ndarray
        Stationary distribution ``pi_m`` of shape ``(4,) * m`` satisfying
        ``sum_{x_0} pi_m[x_0, x_1, ..., x_{m-1}] * T_m[x_0, ..., x_m] = pi_m[x_1, ..., x_m]``.
    """
    order = T_m.ndim - 1
    n_states = ALPHABET_SIZE ** order
    tail_size = ALPHABET_SIZE ** (order - 1)
    P_flat = np.ascontiguousarray(T_m, dtype=np.float64).reshape(ALPHABET_SIZE, tail_size, ALPHABET_SIZE)

    # Lazy power iteration on the de Bruijn operator: pi <- 0.5 * (pi + P^T pi).
    # Guaranteed aperiodic on every recurrent class and O(4^(m+1)) per step.
    pi = np.full(n_states, 1.0 / n_states, dtype=np.float64)
    converged = False
    for it in range(1, 2001):
        pi_2d = pi.reshape(ALPHABET_SIZE, tail_size)
        p_pi = (pi_2d[:, :, None] * P_flat).sum(axis=0).ravel()
        if it % 8 == 0:
            err = float(np.max(np.abs(p_pi - pi)))
            if err < 1e-14:
                pi = p_pi
                converged = True
                break
        pi = 0.5 * (pi + p_pi)

    if not converged and n_states <= 1024:
        # Direct linear solve fallback for slow-mixing irreducible chains.
        M = np.zeros((n_states, n_states), dtype=np.float64)
        mask_state = n_states - 1
        T_2d = T_m.reshape(n_states, ALPHABET_SIZE)
        rows = np.arange(n_states)
        for b in range(ALPHABET_SIZE):
            cols = ((rows << 2) | b) & mask_state
            M[rows, cols] += T_2d[:, b]
        A = np.eye(n_states, dtype=np.float64) - M.T
        A[-1, :] = 1.0
        rhs = np.zeros(n_states, dtype=np.float64)
        rhs[-1] = 1.0
        try:
            sol = np.linalg.solve(A, rhs)
            if np.all(np.isfinite(sol)) and float(np.min(sol)) >= -1e-12:
                sol = np.maximum(sol, 0.0)
                s_sum = float(sol.sum())
                if s_sum > 0.0:
                    sol /= s_sum
                    if float(np.max(np.abs(M.T @ sol - sol))) < 1e-12:
                        pi = sol
                        converged = True
        except np.linalg.LinAlgError:
            pass

    if not converged:
        for it in range(1, 20001):
            pi_2d = pi.reshape(ALPHABET_SIZE, tail_size)
            p_pi = (pi_2d[:, :, None] * P_flat).sum(axis=0).ravel()
            if it % 32 == 0 and float(np.max(np.abs(p_pi - pi))) < 1e-13:
                pi = p_pi
                break
            pi = 0.5 * (pi + p_pi)

    pi = np.maximum(pi, 0.0)
    pi /= float(pi.sum())
    return pi.reshape((ALPHABET_SIZE,) * order)


def _prepare_transition_cdfs(T_m: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return exact per-state CDF threshold arrays (c0, c1, c2) of shape (4**m,)."""
    T_2d = np.ascontiguousarray(T_m, dtype=np.float64).reshape(-1, ALPHABET_SIZE)
    c0 = T_2d[:, 0].copy()
    c1 = c0 + T_2d[:, 1]
    c2 = c1 + T_2d[:, 2]
    zero3 = T_2d[:, 3] == 0.0
    zero2 = zero3 & (T_2d[:, 2] == 0.0)
    zero1 = zero2 & (T_2d[:, 1] == 0.0)
    c2[zero3] = 1.0
    c1[zero2] = 1.0
    c0[zero1] = 1.0
    return c0, c1, c2


def _sample_initial_states(
    rng: np.random.Generator,
    pi_m: np.ndarray,
    n_seqs: int,
) -> np.ndarray:
    if n_seqs == 0:
        return np.empty(0, dtype=np.int64)
    flat_pi = pi_m.ravel()
    cdf = np.cumsum(flat_pi)
    cdf[-1] = 1.0
    u = rng.random(n_seqs)
    states = np.searchsorted(cdf, u, side="right").astype(np.int64)
    np.minimum(states, len(flat_pi) - 1, out=states)
    return states


def _run_markov_scalar_tail(
    rng: np.random.Generator,
    init_state: int,
    n_steps: int,
    c0_list: list[float],
    c1_list: list[float],
    c2_list: list[float],
    mask_state: int,
) -> np.ndarray:
    """Fast scalar Python loop for long sequences when batch size is small."""
    if n_steps <= 0:
        return np.empty(0, dtype=np.uint8)
    u_list = rng.random(n_steps).tolist()
    buf = bytearray(n_steps)
    s = int(init_state)
    for idx, u in enumerate(u_list):
        if u < c0_list[s]:
            b = 0
        elif u < c1_list[s]:
            b = 1
        elif u < c2_list[s]:
            b = 2
        else:
            b = 3
        buf[idx] = b
        s = ((s << 2) | b) & mask_state
    return np.frombuffer(buf, dtype=np.uint8).copy()


def _sample_markov_fixed_length(
    rng: np.random.Generator,
    n_seqs: int,
    seq_len: int,
    order: int,
    pi_m: np.ndarray,
    T_m: np.ndarray,
) -> np.ndarray:
    """Generate C-contiguous 1D uint8 array for ``n_seqs`` Markov sequences."""
    if n_seqs == 0 or seq_len == 0:
        return np.empty(0, dtype=np.uint8)

    states = _sample_initial_states(rng, pi_m, n_seqs)
    init_k = min(order, seq_len)

    if seq_len <= order:
        seqs = np.empty((n_seqs, seq_len), dtype=np.uint8)
        for j in range(init_k):
            shift = 2 * (order - 1 - j)
            seqs[:, j] = ((states >> shift) & 0b11).astype(np.uint8)
        return np.ascontiguousarray(seqs).ravel()

    c0, c1, c2 = _prepare_transition_cdfs(T_m)
    mask_state = (1 << (2 * order)) - 1

    # For very few very long sequences, scalar loop avoids Python-per-step NumPy dispatch overhead.
    if n_seqs < 32 and seq_len > 4096:
        seqs = np.empty((n_seqs, seq_len), dtype=np.uint8)
        for j in range(order):
            shift = 2 * (order - 1 - j)
            seqs[:, j] = ((states >> shift) & 0b11).astype(np.uint8)
        c0_list = c0.tolist()
        c1_list = c1.tolist()
        c2_list = c2.tolist()
        n_steps = seq_len - order
        for i in range(n_seqs):
            seqs[i, order:] = _run_markov_scalar_tail(
                rng, int(states[i]), n_steps, c0_list, c1_list, c2_list, mask_state
            )
        return np.ascontiguousarray(seqs).ravel()

    # Vectorized time-major fill (contiguous writes per time step), transposed once at end.
    seqs_T = np.empty((seq_len, n_seqs), dtype=np.uint8)
    for j in range(order):
        shift = 2 * (order - 1 - j)
        seqs_T[j] = ((states >> shift) & 0b11).astype(np.uint8)

    # Chunk random uniform draws to bound temporary float64 RAM (~16 MB max).
    chunk_t = max(1, min(seq_len - order, 2_000_000 // max(n_seqs, 1)))
    t = order
    while t < seq_len:
        t_end = min(seq_len, t + chunk_t)
        u_block = rng.random((t_end - t, n_seqs))
        for k in range(t_end - t):
            ut = u_block[k]
            b = (ut >= c0[states]).astype(np.uint8)
            b += ut >= c1[states]
            b += ut >= c2[states]
            seqs_T[t + k] = b
            states = ((states << 2) | b) & mask_state
        t = t_end

    return np.ascontiguousarray(seqs_T.T).ravel()


def _sample_markov_variable_lengths(
    rng: np.random.Generator,
    lengths: np.ndarray,
    offsets: np.ndarray,
    order: int,
    pi_m: np.ndarray,
    T_m: np.ndarray,
) -> np.ndarray:
    """Generate C-contiguous 1D uint8 array matching arbitrary per-sequence ``lengths``."""
    n_seqs = len(lengths)
    total_bases = int(offsets[-1])
    if n_seqs == 0 or total_bases == 0:
        return np.empty(0, dtype=np.uint8)

    if np.all(lengths == lengths[0]):
        return _sample_markov_fixed_length(rng, n_seqs, int(lengths[0]), order, pi_m, T_m)

    out = np.empty(total_bases, dtype=np.uint8)
    sort_idx = np.argsort(-lengths, kind="stable")
    len_sorted = lengths[sort_idx]
    starts_sorted = offsets[sort_idx]

    # Sample initial order-mer states for all sequences.
    states = _sample_initial_states(rng, pi_m, n_seqs)
    for j in range(order):
        active = int(np.searchsorted(-len_sorted, -(j + 1), side="right"))
        if active == 0:
            break
        shift = 2 * (order - 1 - j)
        out[starts_sorted[:active] + j] = ((states[:active] >> shift) & 0b11).astype(np.uint8)

    max_len = int(len_sorted[0])
    if max_len <= order:
        return out

    c0, c1, c2 = _prepare_transition_cdfs(T_m)
    mask_state = (1 << (2 * order)) - 1

    # Vectorize across all time steps where >= 32 sequences are active.
    t_split = int(len_sorted[31]) if n_seqs >= 32 else order
    t_split = max(t_split, order)
    for t in range(order, t_split):
        active = int(np.searchsorted(-len_sorted, -(t + 1), side="right"))
        if active == 0:
            break
        st = states[:active]
        ut = rng.random(active)
        b = (ut >= c0[st]).astype(np.uint8)
        b += ut >= c1[st]
        b += ut >= c2[st]
        out[starts_sorted[:active] + t] = b
        states[:active] = ((st << 2) | b) & mask_state

    # Finish remaining (< 32) long tails via fast scalar loop.
    tail_n = int(np.searchsorted(-len_sorted, -(t_split + 1), side="right"))
    if tail_n > 0:
        c0_list = c0.tolist()
        c1_list = c1.tolist()
        c2_list = c2.tolist()
        for k in range(tail_n):
            seq_l = int(len_sorted[k])
            n_steps = seq_l - t_split
            if n_steps > 0:
                start_pos = int(starts_sorted[k]) + t_split
                out[start_pos : start_pos + n_steps] = _run_markov_scalar_tail(
                    rng, int(states[k]), n_steps, c0_list, c1_list, c2_list, mask_state
                )

    return out


# ---------------------------------------------------------------------------
# Public API — Null & structured sequence generators
# ---------------------------------------------------------------------------
def generate_iid(
    n_seqs: int,
    seq_len: int,
    base_probs: Sequence[float] = (0.25, 0.25, 0.25, 0.25),
    *,
    seed: int = 0,
    strand_mode: StrandMode = "both",
) -> Corpus:
    """Generate a deterministic i.i.d. DNA corpus."""
    _validate_counts_and_strand(n_seqs, seq_len, strand_mode)
    p = _normalize_probs_4(base_probs)
    rng = np.random.default_rng(seed)
    bases = _sample_bases_iid(rng, int(n_seqs) * int(seq_len), p)
    return _build_fixed_length_corpus(
        bases, int(n_seqs), int(seq_len), prefix="iid", strand_mode=strand_mode
    )


def generate_markov(
    n_seqs: int,
    seq_len: int,
    order: int,
    *,
    transition_probs: np.ndarray | None = None,
    dirichlet_alpha: float = 0.7,
    seed: int = 0,
    strand_mode: StrandMode = "both",
) -> tuple[Corpus, np.ndarray, np.ndarray]:
    """Generate a stationary order-``order`` Markov corpus and its exact ``(pi_m, T_m)``.

    Parameters
    ----------
    n_seqs, seq_len:
        Number of sequences and length of each sequence.
    order:
        Markov order ``m >= 1``.
    transition_probs:
        Optional transition tensor of shape ``(4,) * (order + 1)``. If ``None``,
        rows are drawn i.i.d. from ``Dirichlet(dirichlet_alpha * ones(4))``.
    dirichlet_alpha:
        Symmetric Dirichlet concentration when ``transition_probs is None``.
    seed:
        Deterministic RNG seed.
    strand_mode:
        Corpus strand metadata (``'single'`` or ``'both'``).

    Returns
    -------
    tuple[Corpus, np.ndarray, np.ndarray]
        ``(corpus, pi_m, T_m)`` where ``pi_m`` has shape ``(4,) * order`` and is
        the exact stationary distribution of ``T_m``.
    """
    _validate_counts_and_strand(n_seqs, seq_len, strand_mode)
    if isinstance(order, bool) or not isinstance(order, (int, np.integer)) or order < 1:
        raise ValueError(f"Markov order must be an integer >= 1, got {order!r}")
    order = int(order)
    if order > 8:
        raise ValueError(f"Markov order {order} exceeds supported maximum (8)")

    rng = np.random.default_rng(seed)
    expected_shape = (ALPHABET_SIZE,) * (order + 1)
    if transition_probs is None:
        if not math.isfinite(dirichlet_alpha) or dirichlet_alpha <= 0.0:
            raise ValueError(f"dirichlet_alpha must be finite and > 0, got {dirichlet_alpha}")
        T_m = rng.dirichlet(np.full(ALPHABET_SIZE, float(dirichlet_alpha)), size=(ALPHABET_SIZE,) * order)
    else:
        T_m = np.asarray(transition_probs, dtype=np.float64).copy()
        if T_m.shape != expected_shape:
            raise ValueError(f"Expected transition_probs shape {expected_shape}, got {T_m.shape}")
        if not np.all(np.isfinite(T_m)) or np.any(T_m < 0.0):
            raise ValueError("transition_probs must be finite and non-negative")
        row_sums = T_m.sum(axis=-1, keepdims=True)
        if np.any(row_sums <= 0.0):
            raise ValueError("Every row of transition_probs must sum to a positive value")
        T_m /= row_sums

    pi_m = _compute_stationary_markov(T_m)
    bases = _sample_markov_fixed_length(rng, int(n_seqs), int(seq_len), order, pi_m, T_m)
    corpus = _build_fixed_length_corpus(
        bases, int(n_seqs), int(seq_len), prefix=f"markov{order}", strand_mode=strand_mode
    )
    return corpus, pi_m, T_m


def shuffle_markov_empirical(
    corpus: Corpus,
    order: int,
    *,
    pseudocount: float = 0.5,
    seed: int = 0,
) -> Corpus:
    """Draw a matched-length corpus from the empirical order-``order`` Markov chain.

    Preserves exact per-sequence lengths, ``seq_ids``, ``labels``, ``covariates``,
    ``strata``, and ``strand_mode``. Invalid/masked bases (``>= 4``) and windows
    crossing sequence boundaries are excluded from the empirical count table.
    """
    if isinstance(order, bool) or not isinstance(order, (int, np.integer)) or order < 0:
        raise ValueError(f"order must be an integer >= 0, got {order!r}")
    order = int(order)
    if order > 8:
        raise ValueError(f"order {order} exceeds supported maximum (8)")
    if not math.isfinite(pseudocount) or pseudocount < 0.0:
        raise ValueError(f"pseudocount must be finite and >= 0, got {pseudocount}")

    rng = np.random.default_rng(seed)
    bases = corpus.concat_bases
    total_bases = len(bases)
    k = order + 1

    labels = None if corpus.labels is None else corpus.labels.copy()
    covariates = None if corpus.covariates is None else corpus.covariates.copy()
    strata = None if corpus.strata is None else corpus.strata.copy()

    if order == 0:
        valid = bases < ALPHABET_SIZE
        counts = np.bincount(bases[valid], minlength=ALPHABET_SIZE).astype(np.float64)
        counts += float(pseudocount)
        total_c = float(counts.sum())
        p = counts / total_c if total_c > 0.0 else np.full(ALPHABET_SIZE, 0.25, dtype=np.float64)
        new_bases = _sample_bases_iid(rng, total_bases, p)
        return Corpus(
            concat_bases=np.ascontiguousarray(new_bases, dtype=np.uint8),
            offsets=corpus.offsets.copy(),
            seq_ids=corpus.seq_ids,
            strand_mode=corpus.strand_mode,
            labels=labels,
            covariates=covariates,
            strata=strata,
        )

    n_cells = ALPHABET_SIZE ** k
    if total_bases >= k:
        n_win = total_bases - k + 1
        is_ok = bases < ALPHABET_SIZE
        valid_win = np.ones(n_win, dtype=bool)
        for d in range(k):
            valid_win &= is_ok[d : d + n_win]
        internal_offs = corpus.offsets[1:-1]
        for d in range(1, k):
            bad = internal_offs - d
            bad = bad[(bad >= 0) & (bad < n_win)]
            valid_win[bad] = False
        safe_bases = np.where(is_ok, bases, 0).astype(np.int64)
        codes = safe_bases[:n_win].copy()
        for d in range(1, k):
            codes = (codes << 2) | safe_bases[d : d + n_win]
        counts = np.bincount(codes[valid_win], minlength=n_cells).astype(np.float64)
    else:
        counts = np.zeros(n_cells, dtype=np.float64)

    counts = counts.reshape((ALPHABET_SIZE,) * k) + float(pseudocount)
    row_sums = counts.sum(axis=-1, keepdims=True)
    T_m = np.where(row_sums > 0.0, counts / np.where(row_sums > 0.0, row_sums, 1.0), 0.25)
    pi_m = _compute_stationary_markov(T_m)

    new_bases = _sample_markov_variable_lengths(
        rng, corpus.lengths, corpus.offsets, order, pi_m, T_m
    )
    return Corpus(
        concat_bases=np.ascontiguousarray(new_bases, dtype=np.uint8),
        offsets=corpus.offsets.copy(),
        seq_ids=corpus.seq_ids,
        strand_mode=corpus.strand_mode,
        labels=labels,
        covariates=covariates,
        strata=strata,
    )


# ---------------------------------------------------------------------------
# Stationary non-overlapping planting & exact analytical marginal frequency
# ---------------------------------------------------------------------------
def _sample_stationary_renewal_starts(
    rng: np.random.Generator,
    total_bases: int,
    span: int,
    rho: float,
) -> np.ndarray:
    """Sample strictly non-overlapping starts in ``[0, total_bases)`` at exact marginal rate ``rho``.

    Every position ``t`` has marginal start probability ``rho`` and every pair
    of starts satisfies ``|t_a - t_b| >= span``.
    """
    if total_bases < span or rho <= 0.0:
        return np.empty(0, dtype=np.int64)

    if math.isclose(rho, 1.0 / span, rel_tol=0.0, abs_tol=1e-12):
        phase = int(rng.integers(0, span))
        return np.arange(phase, total_bases - span + 1, span, dtype=np.int64)

    q = rho / (1.0 - (span - 1) * rho)
    # Exact stationary initial overshoot: with prob (span - 1) * rho, t=0 falls
    # inside a virtual block with remaining length Uniform{1, ..., span - 1}.
    if span > 1 and rng.random() < (span - 1) * rho:
        rem = int(rng.integers(1, span))
    else:
        rem = 0
    first_pos = rem + int(rng.geometric(q)) - 1
    if first_pos > total_bases - span:
        return np.empty(0, dtype=np.int64)

    chunks: list[np.ndarray] = [np.array([first_pos], dtype=np.int64)]
    cur = first_pos
    # Estimate remaining count with comfortable safety margin so usually 1 draw suffices.
    while cur <= total_bases - span:
        rem_len = (total_bases - span) - cur
        est = max(64, int(rem_len * rho * 1.25) + 32)
        steps = (span - 1) + rng.geometric(q, size=est)
        pos = cur + np.cumsum(steps, dtype=np.int64)
        cur = int(pos[-1])
        if cur > total_bases - span:
            cutoff = int(np.searchsorted(pos, total_bases - span, side="right"))
            if cutoff > 0:
                chunks.append(pos[:cutoff])
            break
        chunks.append(pos)

    return np.concatenate(chunks)


def _exact_planted_marginal_prob(
    mask: Mask,
    word: tuple[int, ...],
    rho: float,
    seq_len: int,
    *,
    query_mask: Mask | None = None,
    query_word: tuple[int, ...] | None = None,
) -> float:
    """Exact unanchored marginal frequency of ``(query_mask, query_word)`` when
    ``(mask, word)`` is planted by the stationary non-overlapping renewal process
    at rate ``rho`` onto uniform i.i.d. sequences of length ``seq_len``.

    At most two planted starts can overlap any window of span ``w``, because any
    two planted starts are separated by at least ``w`` bases. Averaging over the
    interior windows and up to ``2 * (w - 1)`` sequence-boundary windows gives
    the exact theoretical unanchored frequency to machine precision.
    """
    q_mask = mask if query_mask is None else query_mask
    q_word = word if query_word is None else query_word
    w = mask.span
    r = q_mask.order
    if seq_len < q_mask.span:
        raise ValueError(f"seq_len={seq_len} must be >= mask.span={q_mask.span}")
    if rho <= 0.0:
        return 0.25 ** r

    q_prob = 1.0 if math.isclose(rho, 1.0 / w, rel_tol=0.0, abs_tol=1e-12) else rho / (1.0 - (w - 1) * rho)
    planted_map = {pos: b for pos, b in zip(mask.positions, word)}
    q_pairs = tuple(zip(q_mask.positions, q_word))
    n_win = seq_len - q_mask.span + 1
    max_plant_start = seq_len - w  # planted starts must fit inside [0, seq_len - w]

    def _cond_prob_for_starts(starts: tuple[int, ...]) -> float:
        p_val = 1.0
        for q_pos, q_base in q_pairs:
            forced_base: int | None = None
            for st in starts:
                rel = q_pos - st
                if rel in planted_map:
                    forced_base = planted_map[rel]
                    break
            if forced_base is None:
                p_val *= 0.25
            elif forced_base != q_base:
                return 0.0
        return p_val

    def _window_prob(a_min: int, a_max: int) -> float:
        """Exact prob of query word at window t given valid planted starts in [a_min, a_max]."""
        if a_min > a_max:
            return 0.25 ** r

        # Enumerate exact probabilities of all 1-start and 2-start configurations
        # of the stationary renewal process restricted to integer interval [a_min, a_max].
        total_p = 0.0
        mass_nonempty = 0.0
        for t1 in range(a_min, a_max + 1):
            # Distance from a_min to t1 determines prob that t1 is the FIRST start in [a_min, a_max].
            gap_before = t1 - a_min
            if gap_before < w:
                p_first = rho
            else:
                p_first = rho * ((1.0 - q_prob) ** (gap_before - w + 1))

            # Second start t2 in [t1 + w, a_max] (at most one since a_max - a_min <= 2*w - 2).
            if t1 + w > a_max:
                mass_nonempty += p_first
                total_p += p_first * _cond_prob_for_starts((t1,))
            else:
                max_k = a_max - (t1 + w)
                for k in range(max_k + 1):
                    t2 = t1 + w + k
                    p_pair = p_first * ((1.0 - q_prob) ** k) * q_prob
                    mass_nonempty += p_pair
                    total_p += p_pair * _cond_prob_for_starts((t1, t2))
                p_single = p_first * ((1.0 - q_prob) ** (max_k + 1))
                mass_nonempty += p_single
                total_p += p_single * _cond_prob_for_starts((t1,))

        p_empty = max(0.0, 1.0 - mass_nonempty)
        total_p += p_empty * (0.25 ** r)
        return total_p

    # Interior window starts t where valid relative start interval is full [-(w - 1), q_span - 1].
    q_span = q_mask.span
    lo_int = w - 1
    hi_int = max_plant_start - (q_span - 1)

    if lo_int <= hi_int:
        n_int = hi_int - lo_int + 1
        total = n_int * _window_prob(-(w - 1), q_span - 1)
        for t in range(0, lo_int):
            total += _window_prob(max(-(w - 1), -t), min(q_span - 1, max_plant_start - t))
        for t in range(hi_int + 1, n_win):
            total += _window_prob(max(-(w - 1), -t), min(q_span - 1, max_plant_start - t))
        return total / n_win

    total = 0.0
    for t in range(n_win):
        total += _window_prob(max(-(w - 1), -t), min(q_span - 1, max_plant_start - t))
    return total / n_win


def plant_word(
    corpus: Corpus,
    mask: Mask,
    word_code: int,
    *,
    log_fold_lambda: float = 0.2,
    rate: float | None = None,
    seed: int = 0,
) -> Corpus:
    """Plant non-overlapping occurrences of ``(mask, word_code)`` into ``corpus``.

    If ``rate`` is ``None``, the planting density is derived from ``log_fold_lambda``
    relative to the local i.i.d. base-frequency baseline ``p0 = prod_j p(a_j)``:
    - For ``log_fold_lambda > 0``: plants at exact stationary renewal density
      ``rho = p0 * (exp(log_fold_lambda) - 1) / (1 - p0)`` so expected enrichment
      matches ``exp(log_fold_lambda)``.
    - For ``log_fold_lambda < 0``: depletes existing matches with survival
      probability ``exp(log_fold_lambda)`` by mutating one mask position.

    Leaves ``seq_ids``, ``labels``, ``covariates``, ``strata``, and ``strand_mode``
    intact and returns a new :class:`Corpus` without mutating the input.
    """
    if not isinstance(mask, Mask):
        raise TypeError(f"mask must be a Mask instance, got {type(mask).__name__}")
    word = word_code_to_tuple(word_code, mask.order)
    if not math.isfinite(log_fold_lambda):
        raise ValueError(f"log_fold_lambda must be finite, got {log_fold_lambda}")

    out_bases = corpus.concat_bases.copy()
    labels = None if corpus.labels is None else corpus.labels.copy()
    covariates = None if corpus.covariates is None else corpus.covariates.copy()
    strata = None if corpus.strata is None else corpus.strata.copy()

    def _wrap(bases_arr: np.ndarray) -> Corpus:
        return Corpus(
            concat_bases=np.ascontiguousarray(bases_arr, dtype=np.uint8),
            offsets=corpus.offsets.copy(),
            seq_ids=corpus.seq_ids,
            strand_mode=corpus.strand_mode,
            labels=labels,
            covariates=covariates,
            strata=strata,
        )

    # Estimate local base frequencies from valid bases.
    valid_bases = out_bases[out_bases < ALPHABET_SIZE]
    if len(valid_bases) > 0:
        base_counts = np.bincount(valid_bases, minlength=ALPHABET_SIZE).astype(np.float64)
        local_p = base_counts / float(base_counts.sum())
    else:
        local_p = np.full(ALPHABET_SIZE, 0.25, dtype=np.float64)

    p0 = 1.0
    for b in word:
        p0 *= float(local_p[b])
    if p0 <= 0.0:
        p0 = 0.25 ** mask.order

    span = mask.span
    rng = np.random.default_rng(seed)

    if rate is not None:
        if not math.isfinite(rate) or rate < 0.0:
            raise ValueError(f"rate must be finite and >= 0, got {rate}")
        if rate > 1.0 / span + 1e-12:
            raise ValueError(
                f"rate={rate} exceeds maximum non-overlapping density 1/span={1.0 / span:.6f}"
            )
        rho = min(float(rate), 1.0 / span)
    else:
        if log_fold_lambda == 0.0:
            return _wrap(out_bases)
        if log_fold_lambda < 0.0:
            # Deplete existing matches with survival probability exp(log_fold_lambda).
            survive = math.exp(log_fold_lambda)
            pos_arr = np.array(mask.positions, dtype=np.int64)
            word_arr = np.array(word, dtype=np.uint8)
            n_tot = len(out_bases)
            if n_tot >= span:
                n_win = n_tot - span + 1
                matches = np.ones(n_win, dtype=bool)
                for pos_off, b in zip(mask.positions, word):
                    matches &= out_bases[pos_off : pos_off + n_win] == b
                # Exclude windows crossing sequence boundaries.
                internal_offs = corpus.offsets[1:-1]
                for d in range(1, span):
                    bad = internal_offs - d
                    bad = bad[(bad >= 0) & (bad < n_win)]
                    matches[bad] = False
                hit_idx = np.flatnonzero(matches)
                if len(hit_idx) > 0:
                    drop = rng.random(len(hit_idx)) >= survive
                    drop_idx = hit_idx[drop]
                    if len(drop_idx) > 0:
                        j_pick = rng.integers(0, mask.order, size=len(drop_idx))
                        mut_pos = drop_idx + pos_arr[j_pick]
                        orig_b = word_arr[j_pick]
                        # Choose one of the other 3 bases uniformly/cleanly.
                        delta_b = rng.integers(1, ALPHABET_SIZE, size=len(drop_idx), dtype=np.uint8)
                        out_bases[mut_pos] = (orig_b + delta_b) % ALPHABET_SIZE
            return _wrap(out_bases)

        rho = p0 * (math.exp(log_fold_lambda) - 1.0) / max(1.0 - p0, 1e-12)
        if rho > 1.0 / span + 1e-12:
            raise ValueError(
                f"log_fold_lambda={log_fold_lambda} implies planting density rho={rho:.4f} > "
                f"1/span={1.0 / span:.4f} for non-overlapping mask span={span}"
            )
        rho = min(rho, 1.0 / span)

    if rho == 0.0 or len(out_bases) < span:
        return _wrap(out_bases)

    starts = _sample_stationary_renewal_starts(rng, len(out_bases), span, rho)
    if len(starts) == 0:
        return _wrap(out_bases)

    # Filter starts to lie strictly within a single sequence and on valid (non-N) mask positions.
    seq_idx = np.searchsorted(corpus.offsets, starts, side="right") - 1
    in_seq = (starts + span) <= corpus.offsets[seq_idx + 1]
    starts = starts[in_seq]
    if len(starts) == 0:
        return _wrap(out_bases)

    pos_arr = np.array(mask.positions, dtype=np.int64)
    word_arr = np.array(word, dtype=np.uint8)
    site_indices = starts[:, None] + pos_arr[None, :]
    valid_sites = np.all(out_bases[site_indices] < ALPHABET_SIZE, axis=1)
    site_indices = site_indices[valid_sites]
    if len(site_indices) > 0:
        out_bases[site_indices] = word_arr[None, :]

    return _wrap(out_bases)


def planted_table_expected(
    order: int,
    word_code: int,
    log_fold_lambda: float,
    expected_per_cell: float = 2000.0,
) -> np.ndarray:
    """Construct exact noise-free ``(4,) * order`` expected count table (Proposal Check D).

    Cell ``word_code`` carries relative weight ``exp(log_fold_lambda)`` against
    uniform weight ``1.0`` on all other cells, scaled to total count
    ``4**order * expected_per_cell``.
    """
    if isinstance(order, bool) or not isinstance(order, (int, np.integer)) or order < 1:
        raise ValueError(f"order must be an integer >= 1, got {order!r}")
    order = int(order)
    word = word_code_to_tuple(word_code, order)
    if not math.isfinite(log_fold_lambda):
        raise ValueError(f"log_fold_lambda must be finite, got {log_fold_lambda}")
    if not math.isfinite(expected_per_cell) or expected_per_cell <= 0.0:
        raise ValueError(f"expected_per_cell must be finite and > 0, got {expected_per_cell}")

    p = np.ones((ALPHABET_SIZE,) * order, dtype=np.float64)
    p[word] = math.exp(log_fold_lambda)
    p /= float(p.sum())
    total_n = float(ALPHABET_SIZE ** order) * float(expected_per_cell)
    return total_n * p


def generate_cpg_depleted(
    n_seqs: int,
    seq_len: int,
    *,
    cpg_factor: float = 0.25,
    seed: int = 0,
    strand_mode: StrandMode = "both",
) -> Corpus:
    """Generate a stationary order-1 Markov corpus with CpG depleted by ``cpg_factor``.

    For ``0 <= cpg_factor <= 3.0``, uses a doubly-stochastic, strand-symmetric
    methyl-cytosine deamination matrix (compensating depleted ``CG`` with
    enriched ``CA``/``TG`` and ``CT``/``AG``), guaranteeing exact uniform
    stationary base frequencies ``(0.25, 0.25, 0.25, 0.25)``, exact strand
    symmetry ``P(a, b) = P(rc(b), rc(a))``, and exact ``O/E(CG) == cpg_factor``.
    """
    _validate_counts_and_strand(n_seqs, seq_len, strand_mode)
    if not math.isfinite(cpg_factor) or cpg_factor < 0.0:
        raise ValueError(f"cpg_factor must be finite and >= 0, got {cpg_factor}")

    T1 = np.full((ALPHABET_SIZE, ALPHABET_SIZE), 0.25, dtype=np.float64)
    if cpg_factor <= 3.0:
        d = 0.25 * (1.0 - float(cpg_factor))
        T1[BASE_C, BASE_G] = 0.25 - d
        T1[BASE_C, BASE_A] += 0.5 * d
        T1[BASE_C, BASE_T] += 0.5 * d
        T1[BASE_T, BASE_G] += 0.5 * d
        T1[BASE_A, BASE_G] += 0.5 * d
        T1[BASE_A, BASE_A] -= 0.25 * d
        T1[BASE_A, BASE_T] -= 0.25 * d
        T1[BASE_T, BASE_A] -= 0.25 * d
        T1[BASE_T, BASE_T] -= 0.25 * d
    else:
        T1[BASE_C, BASE_G] = 0.25 * float(cpg_factor)
        T1[BASE_C, :] /= float(T1[BASE_C, :].sum())

    corpus, _, _ = generate_markov(
        n_seqs, seq_len, order=1, transition_probs=T1, seed=seed, strand_mode=strand_mode
    )
    return Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=tuple(f"cpg_{i}" for i in range(corpus.n_seqs)),
        strand_mode=corpus.strand_mode,
    )


def generate_codon_structured(
    n_seqs: int,
    seq_len: int,
    *,
    seed: int = 0,
    strand_mode: StrandMode = "both",
) -> Corpus:
    """Generate a 3-periodic coding-like corpus from realistic sense-codon usage."""
    _validate_counts_and_strand(n_seqs, seq_len, strand_mode)
    n_seqs_i = int(n_seqs)
    seq_len_i = int(seq_len)
    if n_seqs_i == 0 or seq_len_i == 0:
        return _build_fixed_length_corpus(
            np.empty(0, dtype=np.uint8),
            n_seqs_i,
            seq_len_i,
            prefix="codon",
            strand_mode=strand_mode,
        )

    rng = np.random.default_rng(seed)
    n_codons = (seq_len_i + 2) // 3
    u = rng.random((n_seqs_i, n_codons))
    codon_codes = np.searchsorted(_CODON_CDF, u, side="right")
    np.minimum(codon_codes, 63, out=codon_codes)
    seqs = _CODON_LUT[codon_codes].reshape(n_seqs_i, n_codons * 3)[:, :seq_len_i]
    return _build_fixed_length_corpus(
        np.ascontiguousarray(seqs).ravel(),
        n_seqs_i,
        seq_len_i,
        prefix="codon",
        strand_mode=strand_mode,
    )


def generate_gc_mixture(
    n_seqs: int,
    seq_len: int,
    gc_probs: Sequence[float] = (0.3, 0.7),
    weights: Sequence[float] = (0.5, 0.5),
    *,
    seed: int = 0,
    strand_mode: StrandMode = "both",
) -> Corpus:
    """Generate an i.i.d. GC-content mixture corpus with ``Corpus.strata`` populated."""
    _validate_counts_and_strand(n_seqs, seq_len, strand_mode)
    gc_arr = np.asarray(gc_probs, dtype=np.float64)
    w_arr = np.asarray(weights, dtype=np.float64)
    if gc_arr.ndim != 1 or len(gc_arr) == 0:
        raise ValueError("gc_probs must be a non-empty 1D sequence")
    if w_arr.shape != gc_arr.shape:
        raise ValueError(
            f"weights length {w_arr.shape} must match gc_probs length {gc_arr.shape}"
        )
    if not np.all(np.isfinite(gc_arr)) or np.any((gc_arr < 0.0) | (gc_arr > 1.0)):
        raise ValueError(f"gc_probs entries must lie in [0, 1], got {gc_probs}")
    if not np.all(np.isfinite(w_arr)) or np.any(w_arr < 0.0) or float(w_arr.sum()) <= 0.0:
        raise ValueError(f"weights must be non-negative with positive sum, got {weights}")

    w_norm = w_arr / float(w_arr.sum())
    n_seqs_i = int(n_seqs)
    seq_len_i = int(seq_len)
    rng = np.random.default_rng(seed)

    w_cdf = np.cumsum(w_norm)
    w_cdf[-1] = 1.0
    strata = np.searchsorted(w_cdf, rng.random(n_seqs_i), side="right").astype(np.int32)
    np.minimum(strata, len(gc_arr) - 1, out=strata)

    if n_seqs_i == 0 or seq_len_i == 0:
        return _build_fixed_length_corpus(
            np.empty(0, dtype=np.uint8),
            n_seqs_i,
            seq_len_i,
            prefix="gcmix",
            strand_mode=strand_mode,
            strata=strata,
        )

    seqs = np.empty((n_seqs_i, seq_len_i), dtype=np.uint8)
    for k, gc in enumerate(gc_arr):
        idx = np.flatnonzero(strata == k)
        if len(idx) == 0:
            continue
        p_k = np.array(
            [0.5 * (1.0 - gc), 0.5 * gc, 0.5 * gc, 0.5 * (1.0 - gc)],
            dtype=np.float64,
        )
        seqs[idx] = _sample_bases_iid(rng, len(idx) * seq_len_i, p_k).reshape(len(idx), seq_len_i)

    return _build_fixed_length_corpus(
        seqs.ravel(),
        n_seqs_i,
        seq_len_i,
        prefix="gcmix",
        strand_mode=strand_mode,
        strata=strata,
    )


def generate_with_repeats(
    n_seqs: int,
    seq_len: int,
    *,
    repeat_unit: str = "ACACAC",
    repeat_fraction: float = 0.1,
    mode: str = "tandem",
    seed: int = 0,
    strand_mode: StrandMode = "both",
) -> Corpus:
    """Generate a uniform i.i.d. corpus embedded with tandem or interspersed repeats.

    Parameters
    ----------
    repeat_unit:
        DNA/RNA repeat motif string (non-empty).
    repeat_fraction:
        Fraction of bases per sequence overwritten by repeats, in ``[0, 1]``.
    mode:
        ``'tandem'`` places non-overlapping contiguous tandem tracts (up to ~250 bp
        per tract on long sequences to create realistic macro-block clustering);
        ``'interspersed'`` scatters non-overlapping individual copies across each
        sequence via uniform stars-and-bars placement.
    """
    _validate_counts_and_strand(n_seqs, seq_len, strand_mode)
    if mode not in ("tandem", "interspersed"):
        raise ValueError(f"mode must be 'tandem' or 'interspersed', got {mode!r}")
    if not math.isfinite(repeat_fraction) or not (0.0 <= repeat_fraction <= 1.0):
        raise ValueError(f"repeat_fraction must lie in [0, 1], got {repeat_fraction}")
    if not isinstance(repeat_unit, str) or len(repeat_unit) == 0:
        raise ValueError("repeat_unit must be a non-empty DNA string")

    char_map = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3}
    unit_list: list[int] = []
    for ch in repeat_unit.upper():
        if ch not in char_map:
            raise ValueError(f"Invalid nucleotide {ch!r} in repeat_unit={repeat_unit!r}")
        unit_list.append(char_map[ch])
    unit_arr = np.array(unit_list, dtype=np.uint8)
    u_len = len(unit_arr)

    n_seqs_i = int(n_seqs)
    seq_len_i = int(seq_len)
    rng = np.random.default_rng(seed)

    if n_seqs_i == 0 or seq_len_i == 0:
        return _build_fixed_length_corpus(
            np.empty(0, dtype=np.uint8),
            n_seqs_i,
            seq_len_i,
            prefix=f"rep_{mode}",
            strand_mode=strand_mode,
        )

    seqs = rng.integers(0, ALPHABET_SIZE, size=(n_seqs_i, seq_len_i), dtype=np.uint8)
    if repeat_fraction == 0.0 or seq_len_i < u_len:
        return _build_fixed_length_corpus(
            seqs.ravel(), n_seqs_i, seq_len_i, prefix=f"rep_{mode}", strand_mode=strand_mode
        )

    if mode == "interspersed":
        n_copies = min(seq_len_i // u_len, int(round(repeat_fraction * seq_len_i / u_len)))
        if n_copies > 0:
            total_rep = n_copies * u_len
            slack = seq_len_i - total_rep
            gaps = np.sort(rng.integers(0, slack + 1, size=(n_seqs_i, n_copies)), axis=1)
            starts = gaps + (np.arange(n_copies, dtype=np.int64) * u_len)[None, :]
            # Vectorized scatter write into flat (n_seqs * seq_len) buffer.
            row_base = (np.arange(n_seqs_i, dtype=np.int64) * seq_len_i)[:, None, None]
            idx = row_base + starts[:, :, None] + np.arange(u_len, dtype=np.int64)[None, None, :]
            seqs.ravel()[idx] = unit_arr[None, None, :]
    else:
        target_bases = min(seq_len_i, int(round(repeat_fraction * seq_len_i)))
        if target_bases > 0:
            max_tract = max(4 * u_len, 250)
            if target_bases <= max_tract or target_bases == seq_len_i:
                tract_lens = np.array([target_bases], dtype=np.int64)
            else:
                n_tracts = int(math.ceil(target_bases / max_tract))
                base_len = target_bases // n_tracts
                rem = target_bases % n_tracts
                tract_lens = np.full(n_tracts, base_len, dtype=np.int64)
                tract_lens[:rem] += 1

            n_tracts = len(tract_lens)
            slack = seq_len_i - int(tract_lens.sum())
            max_len_tract = int(tract_lens.max())
            tiled_unit = np.tile(unit_arr, (max_len_tract + u_len - 1) // u_len)

            # Vectorized placement across all sequences.
            cum_lens = np.concatenate(([0], np.cumsum(tract_lens[:-1])))
            gaps = np.sort(rng.integers(0, slack + 1, size=(n_seqs_i, n_tracts)), axis=1)
            starts = gaps + cum_lens[None, :]
            flat = seqs.ravel()
            row_offs = np.arange(n_seqs_i, dtype=np.int64) * seq_len_i
            for k in range(n_tracts):
                t_len = int(tract_lens[k])
                tile = tiled_unit[:t_len]
                idx = (row_offs + starts[:, k])[:, None] + np.arange(t_len, dtype=np.int64)[None, :]
                flat[idx] = tile[None, :]

    return _build_fixed_length_corpus(
        seqs.ravel(), n_seqs_i, seq_len_i, prefix=f"rep_{mode}", strand_mode=strand_mode
    )


# ---------------------------------------------------------------------------
# S9 Adversarial Equal-Frequency Differential-Interaction Contrast
# ---------------------------------------------------------------------------
def _markov1_mask_prob(
    T1: np.ndarray,
    mask: Mask,
    word: tuple[int, ...],
    *,
    both_strands: bool = False,
) -> float:
    """Exact stationary probability of ``(mask, word)`` under order-1 Markov ``T1``."""
    pi1 = _compute_stationary_markov(T1)
    gaps = [b - a for a, b in zip(mask.positions, mask.positions[1:])]
    unique_gaps = set(gaps)
    powers = {d: np.linalg.matrix_power(T1, d) for d in unique_gaps}

    def _eval(m_gaps: list[int], w_tup: tuple[int, ...]) -> float:
        p = float(pi1[w_tup[0]])
        for d, a_prev, a_next in zip(m_gaps, w_tup, w_tup[1:]):
            p *= float(powers[d][a_prev, a_next])
        return p

    p_fwd = _eval(gaps, word)
    if not both_strands:
        return p_fwd
    rc_word = tuple(3 - b for b in reversed(word))
    mir_gaps = list(reversed(gaps))
    p_rev = _eval(mir_gaps, rc_word)
    return 0.5 * (p_fwd + p_rev)


def _sinkhorn_doubly_stochastic(M: np.ndarray, n_iter: int = 80) -> np.ndarray:
    """Scale positive square matrix to doubly-stochastic form."""
    A = np.maximum(M.astype(np.float64, copy=True), 1e-12)
    for _ in range(n_iter):
        A /= A.sum(axis=1, keepdims=True)
        A /= A.sum(axis=0, keepdims=True)
    A /= A.sum(axis=1, keepdims=True)
    return A


def _build_markov1_target_for_word(
    mask: Mask,
    word: tuple[int, ...],
    *,
    strand_symmetric: bool = False,
) -> np.ndarray:
    """Construct a high-word-probability order-1 transition matrix ``Q`` for ``(mask, word)``."""
    gaps = [b - a for a, b in zip(mask.positions, mask.positions[1:])]
    Q_dir = np.zeros((ALPHABET_SIZE, ALPHABET_SIZE), dtype=np.float64)
    for u, v in zip(word, word[1:]):
        Q_dir[u, v] += 1.0
    # Close the loop from last base back to first base to keep all visited states recurrent.
    Q_dir[word[-1], word[0]] += 0.5
    # Ensure every base has positive outgoing transition.
    row_empty = Q_dir.sum(axis=1) == 0.0
    Q_dir[row_empty, :] = 0.25
    Q_dir /= Q_dir.sum(axis=1, keepdims=True)

    mean_gap = float(np.mean(gaps))
    if mean_gap > 1.0 + 1e-12:
        alpha = 1.0 / mean_gap
        Q = (1.0 - alpha) * np.eye(ALPHABET_SIZE, dtype=np.float64) + alpha * Q_dir
    else:
        Q = Q_dir

    if strand_symmetric:
        # Enforce P(a, b) == P(rc(b), rc(a)) with uniform stationary distribution.
        # Under uniform pi, this equals Q[a, b] == Q[3 - b, 3 - a].
        Q_rc = Q[::-1, ::-1].T
        Q = _sinkhorn_doubly_stochastic(0.5 * (Q + Q_rc))
    return Q


def _solve_bg_generator_equal_freq(
    mask: Mask,
    word: tuple[int, ...],
    target_prob: float,
    strand_mode: StrandMode,
) -> tuple[str, np.ndarray]:
    """Solve for a zero-top-order-interaction background law matching ``target_prob``.

    Returns
    -------
    tuple[str, np.ndarray]
        Either ``('iid', base_probs_4)`` or ``('markov1', T1_4x4)``.
    """
    r = mask.order
    p_unif = 0.25 ** r
    if math.isclose(target_prob, p_unif, rel_tol=0.0, abs_tol=1e-14):
        return "iid", np.full(ALPHABET_SIZE, 0.25, dtype=np.float64)

    both = strand_mode == "both"
    counts = np.bincount(np.array(word, dtype=np.int64), minlength=ALPHABET_SIZE)

    if not both:
        # Case 1 (single-strand i.i.d.): exact u_S(log p_bg) == 0 identically.
        if target_prob > p_unif:
            q_opt = counts.astype(np.float64) / float(r)
            p_max_iid = 1.0
            for b in range(ALPHABET_SIZE):
                if counts[b] > 0:
                    p_max_iid *= float(q_opt[b]) ** int(counts[b])
            cap = 0.999 * p_max_iid if r == 2 else 0.95 * p_max_iid
            if target_prob <= cap:
                lo, hi = 0.0, 1.0
                for _ in range(70):
                    mid = 0.5 * (lo + hi)
                    q = (1.0 - mid) * 0.25 + mid * q_opt
                    val = 1.0
                    for b in range(ALPHABET_SIZE):
                        if counts[b] > 0:
                            val *= float(q[b]) ** int(counts[b])
                    if val < target_prob:
                        lo = mid
                    else:
                        hi = mid
                q_sol = (1.0 - 0.5 * (lo + hi)) * 0.25 + 0.5 * (lo + hi) * q_opt
                return "iid", q_sol / float(q_sol.sum())
        else:
            # Depletion: reduce the most frequent base in word toward 0.
            b_star = int(np.argmax(counts))
            lo, hi = 0.0, 1.0
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                q_b = (1.0 - mid) * 0.25
                q_o = (1.0 - q_b) / 3.0
                q = np.full(ALPHABET_SIZE, q_o, dtype=np.float64)
                q[b_star] = q_b
                val = 1.0
                for b in range(ALPHABET_SIZE):
                    if counts[b] > 0:
                        val *= float(q[b]) ** int(counts[b])
                if val > target_prob:
                    lo = mid
                else:
                    hi = mid
            t_sol = 0.5 * (lo + hi)
            q_b = (1.0 - t_sol) * 0.25
            q_o = (1.0 - q_b) / 3.0
            q_sol = np.full(ALPHABET_SIZE, q_o, dtype=np.float64)
            q_sol[b_star] = q_b
            return "iid", q_sol / float(q_sol.sum())
    else:
        # Both-strand i.i.d. must be Chargaff-symmetric (q_A=q_T, q_C=q_G) so that
        # p_fwd == p_rc and the both-strand average remains a pure product (u_S == 0).
        n_gc = int(counts[BASE_C] + counts[BASE_G])
        n_at = r - n_gc
        if target_prob > p_unif and n_gc != n_at:
            g_opt = n_gc / float(r)
            p_max_cg = ((0.5 * g_opt) ** n_gc) * ((0.5 * (1.0 - g_opt)) ** n_at)
            cap = 0.999 * p_max_cg if r == 2 else 0.95 * p_max_cg
            if target_prob <= cap:
                lo, hi = 0.5, g_opt
                for _ in range(70):
                    mid = 0.5 * (lo + hi)
                    val = ((0.5 * mid) ** n_gc) * ((0.5 * (1.0 - mid)) ** n_at)
                    if val < target_prob:
                        lo = mid
                    else:
                        hi = mid
                g_sol = 0.5 * (lo + hi)
                return "iid", np.array(
                    [0.5 * (1.0 - g_sol), 0.5 * g_sol, 0.5 * g_sol, 0.5 * (1.0 - g_sol)],
                    dtype=np.float64,
                )
        elif target_prob < p_unif:
            # Push GC away from 0.5 toward the direction that lowers p(word).
            g_dir = 0.0 if n_gc >= n_at else 1.0
            lo, hi = 0.5, g_dir
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                val = ((0.5 * mid) ** n_gc) * ((0.5 * (1.0 - mid)) ** n_at)
                if val > target_prob:
                    lo = mid
                else:
                    hi = mid
            g_sol = 0.5 * (lo + hi)
            return "iid", np.array(
                [0.5 * (1.0 - g_sol), 0.5 * g_sol, 0.5 * g_sol, 0.5 * (1.0 - g_sol)],
                dtype=np.float64,
            )

    # Case 2 (r >= 3): stationary order-1 Markov chain.
    # For ANY mask S of order r >= 3 (contiguous or gapped), an order-1 Markov
    # chain factorizes as pi(x_0) * prod_{j=0}^{r-2} (T^{d_j})_{x_j, x_{j+1}},
    # so log P_S is a sum of pairwise terms and u_S(log P_S) == 0 identically!
    if r < 3:
        raise ValueError(
            f"Cannot match equal marginal frequency target_prob={target_prob:.5f} "
            f"with a stationary zero-interaction order-2 background for word={word}."
        )

    Q = _build_markov1_target_for_word(mask, word, strand_symmetric=both)
    U = np.full((ALPHABET_SIZE, ALPHABET_SIZE), 0.25, dtype=np.float64)
    t_hi = 1.0 - 1e-5
    T_hi = (1.0 - t_hi) * U + t_hi * Q
    p_hi = _markov1_mask_prob(T_hi, mask, word, both_strands=both)
    if p_hi < target_prob:
        raise ValueError(
            f"interaction_delta implies target_prob={target_prob:.5f} exceeding "
            f"achievable zero-interaction Markov-1 bound {p_hi:.5f} for mask={mask.positions}, word={word}."
        )

    lo, hi = 0.0, t_hi
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        T_mid = (1.0 - mid) * U + mid * Q
        val = _markov1_mask_prob(T_mid, mask, word, both_strands=both)
        if val < target_prob:
            lo = mid
        else:
            hi = mid
    t_sol = 0.5 * (lo + hi)
    T_sol = (1.0 - t_sol) * U + t_sol * Q
    return "markov1", T_sol


def generate_equal_freq_contrast(
    n_seqs_per_group: int,
    seq_len: int,
    mask: Mask,
    word_code: int,
    *,
    interaction_delta: float = 0.6,
    seed: int = 0,
    strand_mode: StrandMode = "single",
) -> Corpus:
    """Generate the S9 adversarial equal-frequency, differential-interaction contrast corpus.

    Mathematical construction
    -------------------------
    Populates ``Corpus.labels`` with ``0 = bg`` (first ``n_seqs_per_group``
    sequences) and ``1 = fg`` (next ``n_seqs_per_group`` sequences) such that:

    1. **Foreground (``label = 1``)** starts from uniform i.i.d. sequences and
       plants non-overlapping occurrences of ``(mask, word_code)`` via the
       stationary renewal process at rate corresponding to ``interaction_delta``.
       This injects a genuine top-order log-linear interaction ``u_S(log p_fg) != 0``
       concentrated on ``word_code`` (effective cell-indicator shift ``~interaction_delta``).
    2. **Approximate foreground marginal frequency ``p*``** is computed analytically
       from the renewal planting rate (including finite-length and up-to-2-site
       self-overlap contributions). Note: for depletion (``interaction_delta < 0``)
       or strong enrichment, the analytic ``p*`` approximation can differ slightly
       (up to ~5–6%) from the realised empirical foreground frequency (``DMK-S9-7``).
    3. **Background (``label = 0``)** is drawn from a stationary sequence law
       with **identically zero top-order interaction** ``u_S(log p_bg) == 0``
       whose exact unanchored marginal frequency of ``(mask, word_code)`` equals
       ``p*`` to machine precision:
       - *Case 1 (i.i.d. composition shift)*: whenever ``p*`` is achievable by
         an i.i.d. base distribution ``q`` (or Chargaff-symmetric ``q`` in
         ``both``-strand mode), ``q`` is solved by bisection so
         ``prod_j q(a_j) == p*`` while all interactions of order ``>= 2`` vanish.
       - *Case 2 (order-1 Markov shift, ``r >= 3``)*: when all 4 bases occur in
         ``word_code`` (e.g. ``ACGT`` where AM-GM caps i.i.d. probability at
         ``4**-4``), a strictly positive order-1 Markov transition matrix
         ``T(t) = (1 - t) U + t Q`` is solved by bisection so
         ``pi(a_0) * prod_j (T^{d_j})_{a_j, a_{j+1}} == p*``. Because an
         order-1 Markov marginal on *any* mask of order ``r >= 3`` (contiguous
         or gapped) factors strictly into pairwise terms, ``u_S(log p_bg) == 0``
         holds identically to machine precision.

    Consequently, a naive Rung-1 Fisher test sees ~0 differential frequency
    between ``fg`` and ``bg``, whereas Damask ``C1`` detects the strong
    differential top-order interaction ``u_S(fg) - u_S(bg)``.
    """
    _validate_counts_and_strand(n_seqs_per_group, seq_len, strand_mode)
    if n_seqs_per_group < 1:
        raise ValueError(f"n_seqs_per_group must be >= 1, got {n_seqs_per_group}")
    if not isinstance(mask, Mask):
        raise TypeError(f"mask must be a Mask instance, got {type(mask).__name__}")
    if seq_len < mask.span:
        raise ValueError(f"seq_len={seq_len} must be >= mask.span={mask.span}")
    word = word_code_to_tuple(word_code, mask.order)
    if not math.isfinite(interaction_delta):
        raise ValueError(f"interaction_delta must be finite, got {interaction_delta}")

    ss = np.random.SeedSequence(seed)
    seed_fg_bg, seed_fg_plant, seed_bg = [int(s.generate_state(1)[0]) for s in ss.spawn(3)]

    # 1. Foreground: uniform i.i.d. + planted (mask, word_code).
    fg_base = generate_iid(
        n_seqs_per_group, seq_len, seed=seed_fg_bg, strand_mode=strand_mode
    )
    fg = plant_word(
        fg_base, mask, word_code, log_fold_lambda=interaction_delta, seed=seed_fg_plant
    )

    # 2. Exact analytical foreground marginal frequency p*.
    p0 = 0.25 ** mask.order
    if interaction_delta > 0.0:
        rho = p0 * (math.exp(interaction_delta) - 1.0) / (1.0 - p0)
        p_fwd = _exact_planted_marginal_prob(mask, word, rho, seq_len)
        if strand_mode == "both":
            rc_perm = build_rc_word_perm(mask.order)
            rc_word = word_code_to_tuple(int(rc_perm[word_code]), mask.order)
            p_rev = _exact_planted_marginal_prob(
                mask, word, rho, seq_len, query_mask=mask.mirror(), query_word=rc_word
            )
            p_star = 0.5 * (p_fwd + p_rev)
        else:
            p_star = p_fwd
    elif interaction_delta == 0.0:
        p_star = p0
    else:
        # Depletion: each forward match survives with probability exp(interaction_delta).
        survive = math.exp(interaction_delta)
        p_fwd = p0 * survive
        if strand_mode == "both":
            rc_perm = build_rc_word_perm(mask.order)
            rc_code = int(rc_perm[word_code])
            if mask.is_palindromic and rc_code == word_code:
                # Self-conjugate word on a palindromic mask: mutating one base at a
                # locus destroys BOTH forward- and reverse-strand matches simultaneously.
                p_rev = p_fwd
            elif mask.is_palindromic:
                rc_word = word_code_to_tuple(rc_code, mask.order)
                hamming = sum(a != b for a, b in zip(word, rc_word))
                if hamming == 1:
                    # Single-base mutation of a forward match converts into rc(word)
                    # with prob (1 - survive) / (3 * order).
                    p_rev = p0 + p0 * (1.0 - survive) / (3.0 * mask.order)
                else:
                    p_rev = p0
            else:
                p_rev = p0
            p_star = 0.5 * (p_fwd + p_rev)
        else:
            p_star = p_fwd

    # 3. Background: exact zero top-order interaction matching p*.
    bg_kind, bg_param = _solve_bg_generator_equal_freq(mask, word, p_star, strand_mode)
    if bg_kind == "iid":
        bg = generate_iid(
            n_seqs_per_group,
            seq_len,
            base_probs=bg_param,
            seed=seed_bg,
            strand_mode=strand_mode,
        )
    else:
        bg, _, _ = generate_markov(
            n_seqs_per_group,
            seq_len,
            order=1,
            transition_probs=bg_param,
            seed=seed_bg,
            strand_mode=strand_mode,
        )

    # 4. Assemble combined CSR Corpus with labels: 0 = bg, 1 = fg.
    concat = np.ascontiguousarray(
        np.concatenate([bg.concat_bases, fg.concat_bases]), dtype=np.uint8
    )
    n_total = 2 * int(n_seqs_per_group)
    offsets = np.arange(0, (n_total + 1) * int(seq_len), int(seq_len), dtype=np.int64)
    seq_ids = tuple(f"bg_{i}" for i in range(n_seqs_per_group)) + tuple(
        f"fg_{i}" for i in range(n_seqs_per_group)
    )
    labels = np.empty(n_total, dtype=np.int32)
    labels[:n_seqs_per_group] = 0
    labels[n_seqs_per_group:] = 1

    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=strand_mode,
        labels=labels,
    )
