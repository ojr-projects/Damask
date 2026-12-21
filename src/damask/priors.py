"""Prior distributions for Damask I-projection tests (``E2``, ``E3``, and ``C2``).

Strict acyclic DAG invariant: this module MUST NOT import ``damask.counting``.
Callers pass pre-counted contiguous ``k``-mer or mask count arrays directly.
"""

from __future__ import annotations

import math

import numpy as np

from damask.masks import build_rc_word_perm
from damask.types import ALPHABET_SIZE, Mask, StrandMode


def uniform_prior(order: int, alphabet_size: int = ALPHABET_SIZE) -> np.ndarray:
    """Return normalized uniform prior tensor of shape ``(alphabet_size,) * order``."""
    if order < 1:
        raise ValueError(f"order must be >= 1, got {order}")
    if alphabet_size < 2:
        raise ValueError(f"alphabet_size must be >= 2, got {alphabet_size}")
    n_cells = alphabet_size ** order
    return np.full((alphabet_size,) * order, 1.0 / n_cells, dtype=np.float64)


def markov_order_for_mask(mask: Mask) -> int:
    """Return the E3 contiguous Markov order ``m = min(r - 1, span - 2)``.

    - Contiguous masks receive ``m = r - 2`` (``m = 0`` for contiguous ``r = 2``).
    - Gapped masks receive ``m = r - 1``, letting denser contiguous words up to
      order ``r`` explain gap-induced interactions on ``mask``.
    """
    return min(mask.order - 1, mask.span - 2)


def _stationary_distribution(t_mat: np.ndarray, init_pi: np.ndarray) -> np.ndarray:
    """Compute stationary distribution ``pi_m`` of an order-``m`` de Bruijn Markov chain.

    ``t_mat`` has shape ``(A,) * (m + 1)`` where ``t_mat[x_0, ..., x_{m-1}, x_m]``
    equals ``P(x_m | x_0, ..., x_{m-1})``.
    """
    m = t_mat.ndim - 1
    alphabet = t_mat.shape[0]
    n_states = alphabet ** m

    if n_states <= 256:
        # Build exact (n_states x n_states) de Bruijn transition matrix M
        # State s = (x_0, ..., x_{m-1}) transitions to ((s % A^{m-1}) * A + x_m).
        mod_base = alphabet ** (m - 1)
        m_mat = np.zeros((n_states, n_states), dtype=np.float64)
        t_flat = t_mat.reshape(n_states, alphabet)
        src = np.arange(n_states, dtype=np.int64)
        shift = (src % mod_base) * alphabet
        for b in range(alphabet):
            m_mat[src, shift + b] = t_flat[:, b]

        # Solve (M^T - I) pi = 0 with sum(pi) = 1
        a_sys = m_mat.T - np.eye(n_states, dtype=np.float64)
        a_sys[-1, :] = 1.0
        rhs = np.zeros(n_states, dtype=np.float64)
        rhs[-1] = 1.0
        try:
            pi_flat = np.linalg.solve(a_sys, rhs)
            if (
                np.all(np.isfinite(pi_flat))
                and np.min(pi_flat) >= -1e-12
                and float(np.sum(np.maximum(pi_flat, 0.0))) > 0.0
            ):
                pi_flat = np.maximum(pi_flat, 0.0)
                pi_flat /= pi_flat.sum()
                # Verify residual; if numerically poor (reducible/near-singular), fall through
                resid = float(np.max(np.abs(pi_flat @ m_mat - pi_flat)))
                if resid < 1e-10:
                    return pi_flat.reshape((alphabet,) * m)
        except np.linalg.LinAlgError:
            pass

    # Tensor power iteration fallback (handles reducible chains and large m without A^m x A^m matrix)
    pi = np.asarray(init_pi, dtype=np.float64).copy()
    pi_sum = float(pi.sum())
    if pi_sum <= 0.0:
        pi = np.full((alphabet,) * m, 1.0 / n_states, dtype=np.float64)
    else:
        pi /= pi_sum

    for _ in range(5000):
        pi_next = (pi[..., None] * t_mat).sum(axis=0)
        s = float(pi_next.sum())
        if s > 0.0:
            pi_next /= s
        if float(np.max(np.abs(pi_next - pi))) <= 1e-14:
            pi = pi_next
            break
        pi = pi_next
    return pi


def fit_markov_chain(
    kmer_counts: np.ndarray,
    pseudocount: float = 0.5,
    use_stationary: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit a contiguous order-``m`` Markov chain from ``(m + 1)``-mer counts.

    Parameters
    ----------
    kmer_counts:
        Count tensor of shape ``(4,) * (m + 1)`` (with ``m >= 1``; ``m = 0``
        returns ``(np.array(1.0), p_1)``).
    pseudocount:
        Non-negative Dirichlet/Jeffreys pseudocount added to every cell before
        normalisation (default ``0.5`` ensures strictly positive prior support).
    use_stationary:
        If True (default), compute the exact stationary ``m``-mer distribution
        ``pi_m`` of ``T_m``; otherwise use the smoothed empirical ``m``-mer marginal.

    Returns
    -------
    tuple[np.ndarray, np.ndarray]
        ``(pi_m, T_m)`` with shapes ``(4,) * m`` and ``(4,) * (m + 1)``.
    """
    if pseudocount < 0.0 or not math.isfinite(pseudocount):
        raise ValueError(f"pseudocount must be >= 0 and finite, got {pseudocount}")

    counts = np.asarray(kmer_counts, dtype=np.float64)
    if counts.ndim < 1:
        raise ValueError(f"kmer_counts must have ndim >= 1, got shape {counts.shape}")
    alphabet = counts.shape[0]
    if alphabet < 2 or any(dim != alphabet for dim in counts.shape):
        raise ValueError(
            f"kmer_counts must be hypercubic (A,)*(m+1) with A>=2, got shape {counts.shape}"
        )
    if not np.all(np.isfinite(counts)) or np.any(counts < 0.0):
        raise ValueError("kmer_counts must be finite and non-negative")

    smoothed = counts + pseudocount
    m = counts.ndim - 1
    if m == 0:
        total = float(smoothed.sum())
        if total <= 0.0:
            t_0 = np.full((alphabet,), 1.0 / alphabet, dtype=np.float64)
        else:
            t_0 = smoothed / total
        return np.array(1.0, dtype=np.float64), t_0

    row_sums = smoothed.sum(axis=-1, keepdims=True)
    zero_rows = row_sums <= 0.0
    safe_sums = np.where(zero_rows, 1.0, row_sums)
    t_m = np.where(zero_rows, 1.0 / alphabet, smoothed / safe_sums)

    emp_m = row_sums.squeeze(axis=-1)
    emp_total = float(emp_m.sum())
    if emp_total <= 0.0:
        emp_pi = np.full((alphabet,) * m, 1.0 / (alphabet ** m), dtype=np.float64)
    else:
        emp_pi = emp_m / emp_total

    if use_stationary:
        pi_m = _stationary_distribution(t_m, emp_pi)
    else:
        pi_m = emp_pi

    return pi_m, t_m


def _symmetrize_palindromic_prior(q: np.ndarray, order: int) -> np.ndarray:
    """Symmetrise a prior tensor under reverse complement on a palindromic mask."""
    rc_perm = build_rc_word_perm(order)
    q_flat = np.ascontiguousarray(q, dtype=np.float64).ravel()
    q_sym = 0.5 * (q_flat + q_flat[rc_perm])
    q_sym /= q_sym.sum()
    return q_sym.reshape(q.shape)


def markov_prior_for_mask(
    mask: Mask,
    kmer_counts: np.ndarray | None,
    pseudocount: float = 0.5,
    strand_mode: StrandMode = "both",
    use_stationary: bool = True,
) -> np.ndarray:
    """Compute exact ``E3`` Markov-marginalised prior ``q_S`` via forward DP.

    Uses Markov order ``m = markov_order_for_mask(mask) = min(r - 1, span - 2)``.
    - When ``m == 0`` (contiguous ``r = 2``), returns ``uniform_prior(mask.order)``
      immediately (``kmer_counts`` may be ``None``).
    - When ``m >= 1``, starts from ``pi_m(x_0, ..., x_{m-1})``, steps
      ``t = m - 1 .. s_{r-1} - 1`` multiplying by ``T_m(x_{t+1} | x_{t-m+1..t})``
      and summing out axis ``(t - m + 1)`` iff ``(t - m + 1) not in mask.positions``,
      then sums out remaining trailing non-``S`` axes.
    - Under ``strand_mode == "both"`` on a palindromic mask (``mask.is_palindromic``),
      symmetrises ``q_S = 0.5 * (q_S + tau(q_S))`` so reverse-complement invariance
      holds exactly even with finite-read edge asymmetry.
    """
    if strand_mode not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {strand_mode}")

    m = markov_order_for_mask(mask)
    if m == 0:
        return uniform_prior(mask.order, ALPHABET_SIZE)

    if kmer_counts is None:
        raise ValueError(
            f"kmer_counts of shape {(ALPHABET_SIZE,) * (m + 1)} is required for "
            f"mask {mask.positions} (Markov order m={m})"
        )
    expected_shape = (ALPHABET_SIZE,) * (m + 1)
    if kmer_counts.shape != expected_shape:
        raise ValueError(
            f"Expected kmer_counts shape {expected_shape} for Markov order m={m}, "
            f"got {kmer_counts.shape}"
        )

    pi_m, t_m = fit_markov_chain(
        kmer_counts, pseudocount=pseudocount, use_stationary=use_stationary
    )

    pos_set = set(mask.positions)
    s_last = mask.positions[-1]

    # Invariant: at the start of step t, axes_pos is strictly increasing, its
    # last m entries are [t - m + 1, ..., t], and all earlier entries lie in S.
    tensor = pi_m.copy()
    axes_pos = list(range(m))
    alphabet = ALPHABET_SIZE
    w_size = alphabet ** (m - 1)
    t_mat_grouped = np.transpose(t_m.reshape(alphabet, w_size, alphabet), (1, 0, 2))

    for t in range(m - 1, s_last):
        drop_pos = t - m + 1
        next_pos = t + 1
        k_prefix = len(axes_pos) - m

        if drop_pos in pos_set:
            # Keep drop_pos in the prefix and append next_pos
            tensor = tensor[..., None] * t_m
            axes_pos.append(next_pos)
        else:
            # Fuse multiply by T_m and sum over drop_pos (axis k_prefix)
            prefix_shape = tensor.shape[:k_prefix]
            p_size = int(np.prod(prefix_shape)) if k_prefix > 0 else 1
            a_grouped = np.transpose(
                tensor.reshape(p_size, alphabet, w_size), (2, 0, 1)
            )
            contracted = np.matmul(a_grouped, t_mat_grouped)  # (W, P, A)
            tensor = np.transpose(contracted, (1, 0, 2)).reshape(
                prefix_shape + (alphabet,) * m
            )
            axes_pos.pop(k_prefix)
            axes_pos.append(next_pos)

    # Sum out any remaining trailing non-S positions
    drop_axes = tuple(idx for idx, pos in enumerate(axes_pos) if pos not in pos_set)
    if drop_axes:
        tensor = tensor.sum(axis=drop_axes)

    q_s = np.ascontiguousarray(tensor, dtype=np.float64)
    total = float(q_s.sum())
    if total <= 0.0 or not math.isfinite(total):
        raise RuntimeError(f"Degenerate Markov prior total={total} for mask {mask.positions}")
    q_s /= total

    if strand_mode == "both" and mask.is_palindromic:
        q_s = _symmetrize_palindromic_prior(q_s, mask.order)

    return q_s


def markov_mixture_prior_for_mask(
    mask: Mask,
    kmer_counts_single: np.ndarray | None,
    pseudocount: float = 0.5,
    strand_mode: StrandMode = "both",
    use_stationary: bool = True,
) -> np.ndarray:
    """Compute strand-mixture-aware ``E3`` Markov prior from single-strand ``(m+1)``-mers.

    Under ``strand_mode == "both"``, a double-stranded sequence corpus is an equal
    50/50 mixture of a forward Markov-``m`` chain and its reverse complement. Fitting
    a single Markov chain to *pooled* both-strand ``k``-mers yields a misspecified
    prior whenever the chain is not strand-symmetric (``P3-M2``). Instead, this
    helper fits the forward chain on ``kmer_counts_single`` and computes:

        ``q_S^both(x) = 0.5 * (q_S^fwd(x) + q_{mirror(S)}^fwd(rc(x)))``

    When ``strand_mode == "single"``, this reduces directly to
    ``markov_prior_for_mask(mask, kmer_counts_single, ..., strand_mode="single")``.
    On strand-symmetric chains, ``q_S^both`` matches the pooled prior identically.
    """
    if strand_mode not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {strand_mode}")

    m = markov_order_for_mask(mask)
    if m == 0:
        return uniform_prior(mask.order, ALPHABET_SIZE)

    if strand_mode == "single":
        return markov_prior_for_mask(
            mask,
            kmer_counts_single,
            pseudocount=pseudocount,
            strand_mode="single",
            use_stationary=use_stationary,
        )

    q_fwd = markov_prior_for_mask(
        mask,
        kmer_counts_single,
        pseudocount=pseudocount,
        strand_mode="single",
        use_stationary=use_stationary,
    )
    mirror_mask = mask.mirror()
    q_mir_fwd = markov_prior_for_mask(
        mirror_mask,
        kmer_counts_single,
        pseudocount=pseudocount,
        strand_mode="single",
        use_stationary=use_stationary,
    )
    rc_perm = build_rc_word_perm(mask.order)
    q_mix = 0.5 * (q_fwd.ravel() + q_mir_fwd.ravel()[rc_perm])
    total = float(q_mix.sum())
    if total <= 0.0 or not math.isfinite(total):
        raise RuntimeError(f"Degenerate mixture Markov prior total={total} for mask {mask.positions}")
    q_mix /= total
    return np.ascontiguousarray(q_mix.reshape(q_fwd.shape), dtype=np.float64)


def reference_corpus_prior(
    ref_counts: np.ndarray,
    pseudocount: float = 0.5,
    mask: Mask | None = None,
    strand_mode: StrandMode = "single",
) -> np.ndarray:
    """Build a smoothed ``C2`` reference-corpus prior ``q`` normalized to sum 1.

    Adds ``pseudocount`` (default ``0.5``) to every cell so ``supp(n) <= supp(q)``
    holds cleanly. When ``strand_mode == "both"`` and ``mask`` is provided and
    palindromic, symmetrises ``q = 0.5 * (q + tau(q))``.
    """
    if pseudocount < 0.0 or not math.isfinite(pseudocount):
        raise ValueError(f"pseudocount must be >= 0 and finite, got {pseudocount}")
    if strand_mode not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {strand_mode}")

    arr = np.asarray(ref_counts, dtype=np.float64)
    if arr.ndim < 1:
        raise ValueError(f"ref_counts must have ndim >= 1, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)) or np.any(arr < 0.0):
        raise ValueError("ref_counts must be finite and non-negative")

    if mask is not None:
        expected_shape = (ALPHABET_SIZE,) * mask.order
        if arr.shape != expected_shape:
            raise ValueError(
                f"ref_counts shape {arr.shape} does not match mask order shape {expected_shape}"
            )

    q = arr + pseudocount
    total = float(q.sum())
    if total <= 0.0:
        raise ValueError("reference_corpus_prior received all-zero counts with pseudocount=0")
    q = q / total

    if strand_mode == "both" and mask is not None and mask.is_palindromic:
        q = _symmetrize_palindromic_prior(q, mask.order)

    return np.ascontiguousarray(q, dtype=np.float64)
