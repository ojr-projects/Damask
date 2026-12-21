"""Independent Phase-1 Fresh-Context Verifier Test Suite (`verifier-p1`).

Exclusive verifier test file auditing:
1. End-to-end C++ vs NumPy parity (< 1e-10 / 0 integer error) on all kernels:
   counting (direct, w<=12 tree, blocks, contiguous, sparse windows, span=32,
   N-in-gap/N-in-mask, double-strand equivalence), IPF (single & batch, skewed
   prior, boundary/face zeros, multi-cell blanking, warm-start, K=3 fibre
   blanking, custom Rung 1-2 margins), and 1D fibre (collapse_2r, exact_fibre_1d,
   exact_fibre_batch, scipy parity, brute-force d=3 & 2^2x2, symmetric ties,
   extreme N=10^7, Tarone p_min <= p_value, mid_p guard).
2. Independent Poisson log-linear GLM (BFGS with exact analytical gradient) and
   primal pinv(X_+^T W_+ X_+) verification of G^2_1, delta_hat, se_delta, and
   NullSpaceFisher (including multi-blanked, boundary-zero, and K=3 tables).
3. Palindromic double-strand involution ([CRITICAL-1]) across T1, T2b, T2a,
   T2c, and sequential orbit peeling.
4. E3 forward-DP parity vs brute-force 4^span marginalisation & S9 contrast
   end-to-end pipeline verification.
5. C++ .noconvert() enforcement on all 12 _core bindings, OpenMP thread
   invariance (OMP_NUM_THREADS=1 vs 4 bit-identical), and C++ edge cases.
"""

from __future__ import annotations

import itertools
import math
import os
import subprocess
import sys
from decimal import Decimal, getcontext

import numpy as np
import pytest
from scipy import optimize, stats as sp_stats

from damask import _core
from damask.counting import (
    count_contiguous_kmer_blocks,
    count_contiguous_kmers,
    count_mask,
    count_mask_blocks,
    count_masks,
    extract_sparse_seq_windows,
)
from damask.fibre import collapse_2r, exact_fibre_1d, exact_fibre_batch, wald_2r
from damask.io import corpus_from_sequences
from damask.ipf import g2_statistic, ipf, ipf_batch, top_interaction
from damask.masks import (
    build_canonical_mask_map,
    build_rc_word_perm,
    enumerate_masks,
    palindromic_sym_df,
    str_to_word_code,
    word_code_to_tuple,
)
from damask.priors import (
    fit_markov_chain,
    markov_order_for_mask,
    markov_prior_for_mask,
    reference_corpus_prior,
    uniform_prior,
)
from damask.stats import (
    build_null_space_fisher,
    contrast_basis_shape,
    scan_mask_with_peeling,
    score_words_t2b,
    test_mask_t1,
    test_word_t2a,
)
from damask.synth import (
    generate_equal_freq_contrast,
    generate_iid,
    generate_markov,
    plant_word,
    planted_table_expected,
)
from damask.types import BASE_INVALID, Corpus, Mask, MaskCountTable


# ===========================================================================
# Helper oracles (independent of damask.stats / damask.ipf / damask.priors)
# ===========================================================================
def _revcomp_array(seq: np.ndarray) -> np.ndarray:
    """Exact reverse complement of an encoded uint8 sequence preserving invalid bases."""
    rev = seq[::-1].copy()
    valid = rev < 4
    rev[valid] = 3 - rev[valid]
    return rev


def _revcomp_corpus(corpus: Corpus, strand_mode: str = "single") -> Corpus:
    seqs = [_revcomp_array(corpus.seq_view(i)) for i in range(corpus.n_seqs)]
    return corpus_from_sequences(seqs, seq_ids=corpus.seq_ids, strand_mode=strand_mode)


def _primal_design_matrix(
    shape: tuple[int, ...],
    margins: list[tuple[int, ...]] | None = None,
) -> np.ndarray:
    """Build full primal log-linear design matrix X (all lower-order interaction columns)."""
    ndim = len(shape)
    if margins is None:
        margins = [tuple(ax for ax in range(ndim) if ax != drop) for drop in range(ndim)]
    margin_masks = [sum(1 << ax for ax in g) for g in margins]

    # Use orthogonal Helmert + constant factors for numerical conditioning
    def _factor(s: int) -> tuple[np.ndarray, np.ndarray]:
        u = np.full((s, 1), 1.0 / math.sqrt(s), dtype=np.float64)
        c = np.zeros((s, s - 1), dtype=np.float64)
        for k in range(1, s):
            c[:k, k - 1] = 1.0
            c[k, k - 1] = -float(k)
            c[:, k - 1] /= math.sqrt(float(k * (k + 1)))
        return u, c

    factors = [_factor(s) for s in shape]
    cols: list[np.ndarray] = []
    for h in range(1 << ndim):
        if any((h & gm) == h for gm in margin_masks):
            mat = np.array([[1.0]], dtype=np.float64)
            for ax in range(ndim):
                u, c = factors[ax]
                mat = np.kron(mat, c if ((h >> ax) & 1) else u)
            cols.append(mat)
    return np.concatenate(cols, axis=1)


def _fit_independent_poisson_glm(
    counts: np.ndarray,
    prior: np.ndarray,
    design_x: np.ndarray,
    active_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Independent Poisson GLM MLE via exact damped Newton-Raphson (IRLS).

    Fits log(m) = log(prior) + X @ beta on active cells.
    Returns (beta_hat, m_full_extrap, deviance_on_active).
    """
    n_flat = np.asarray(counts, dtype=np.float64).ravel()
    log_q = np.log(np.asarray(prior, dtype=np.float64).ravel())
    if active_mask is None:
        act = np.ones(n_flat.size, dtype=bool)
    else:
        act = np.asarray(active_mask, dtype=bool).ravel()

    x_act = design_x[act]
    n_act = n_flat[act]
    lq_act = log_q[act]

    # Project design onto full column rank via SVD so Newton Hessian is strictly PD
    u_svd, s_svd, vt_svd = np.linalg.svd(x_act, full_matrices=False)
    rank = int(np.sum(s_svd > 1e-12 * max(1.0, float(s_svd[0]))))
    x_red = u_svd[:, :rank]  # orthonormal columns, shape (|S_+|, rank)

    y0 = np.log(np.maximum(n_act, 0.5)) - lq_act
    theta = x_red.T @ y0

    def _obj(th: np.ndarray) -> float:
        eta = lq_act + x_red @ th
        return float(np.sum(np.exp(np.clip(eta, -500.0, 500.0)) - n_act * eta))

    converged = False
    for _ in range(100):
        eta = lq_act + x_red @ theta
        mu = np.exp(np.clip(eta, -500.0, 500.0))
        grad = x_red.T @ (mu - n_act)
        if float(np.max(np.abs(grad))) < 1e-11:
            converged = True
            break
        hess = x_red.T @ (mu[:, None] * x_red)
        step = np.linalg.solve(hess, grad)
        cur_val = _obj(theta)
        alpha = 1.0
        while alpha > 1e-12:
            cand = theta - alpha * step
            if _obj(cand) <= cur_val + 1e-12 * abs(cur_val):
                theta = cand
                break
            alpha *= 0.5

    assert converged, "Independent Poisson GLM Newton-Raphson did not converge"

    beta = vt_svd[:rank].T @ (theta / s_svd[:rank])
    m_extrap = np.exp(log_q + design_x @ beta)
    m_act = m_extrap[act]
    pos = n_act > 0.0
    dev = float(
        2.0 * np.sum(np.where(pos, n_act * np.log(np.where(pos, n_act / m_act, 1.0)), 0.0) - (n_act - m_act))
    )
    return beta, m_extrap.reshape(counts.shape), max(0.0, dev)


def _brute_force_fibre_1d(
    table: np.ndarray,
    *,
    alternative: str = "two-sided",
    two_sided_method: str = "minlike",
    mid_p: bool = False,
) -> dict[str, float | int]:
    """Exact integer-factorial brute-force enumeration of a (2,)*d 1D fibre."""
    arr = np.asarray(table, dtype=np.int64)
    d = arr.ndim
    flat = arr.ravel()
    signs = [1 if ((idx.bit_count() & 1) == (d & 1)) else -1 for idx in range(flat.size)]
    pos = [int(flat[i]) for i, s in enumerate(signs) if s == 1]
    neg = [int(flat[i]) for i, s in enumerate(signs) if s == -1]
    t_min = -min(pos)
    t_max = min(neg)

    ts = list(range(t_min, t_max + 1))
    log_ws = []
    for t in ts:
        lw = 0.0
        for p in pos:
            lw -= math.lgamma(p + t + 1)
        for n in neg:
            lw -= math.lgamma(n - t + 1)
        log_ws.append(lw)

    max_lw = max(log_ws)
    # Match rightmost mode convention on exact ties
    t_mode = ts[max(i for i, lw in enumerate(log_ws) if lw >= max_lw - 1e-14)]
    ws = [math.exp(lw - max_lw) for lw in log_ws]
    z = sum(ws)
    ps = [w / z for w in ws]

    def p_for_t(t_q: int) -> float:
        qi = t_q - t_min
        lw_q = log_ws[qi]
        if alternative == "greater":
            tail = sum(ps[i] for i in range(qi, len(ts)))
            return tail - (0.5 * ps[qi] if mid_p else 0.0)
        if alternative == "less":
            tail = sum(ps[i] for i in range(0, qi + 1))
            return tail - (0.5 * ps[qi] if mid_p else 0.0)
        if two_sided_method == "doubled":
            pg = sum(ps[i] for i in range(qi, len(ts))) - (0.5 * ps[qi] if mid_p else 0.0)
            pl = sum(ps[i] for i in range(0, qi + 1)) - (0.5 * ps[qi] if mid_p else 0.0)
            return min(1.0, 2.0 * min(pg, pl))
        p_le = sum(ps[i] for i, lw in enumerate(log_ws) if lw <= lw_q + 1e-12)
        if mid_p:
            p_lt = sum(ps[i] for i, lw in enumerate(log_ws) if lw <= lw_q - 1e-12)
            return 0.5 * (p_le + p_lt)
        return min(1.0, p_le)

    obs_idx = 0 - t_min
    p_val = p_for_t(0)
    p_min = min(p_for_t(t_min), p_for_t(t_max))
    return {
        "p_value": p_val,
        "p_min_tarone": p_min,
        "t_min": t_min,
        "t_max": t_max,
        "t_mode": t_mode,
        "log_p_obs": log_ws[obs_idx] - (max_lw + math.log(z)),
    }


def _brute_force_markov_marginal(
    pi_m: np.ndarray,
    t_m: np.ndarray,
    mask: Mask,
) -> np.ndarray:
    """Brute-force 4^span joint distribution marginalisation for E3 verification."""
    m = pi_m.ndim
    span = mask.span
    assert span <= 6, "Brute force only for span <= 6"
    # Build full joint P(x_0, ..., x_{span-1})
    joint = pi_m.copy()
    for t in range(m - 1, span - 1):
        # Multiply by T(x_{t+1} | x_{t-m+1 .. t})
        joint = joint[..., None] * t_m
    drop_axes = tuple(ax for ax in range(span) if ax not in set(mask.positions))
    marg = joint.sum(axis=drop_axes) if drop_axes else joint
    return marg / marg.sum()


# ===========================================================================
# 1. End-to-end C++ vs NumPy Parity on ALL Kernels
# ===========================================================================
class TestCountingCppVsNumpyParity:
    def _make_tricky_corpus(self, strand_mode: str = "both") -> Corpus:
        rng = np.random.default_rng(12345)
        seqs: list[np.ndarray] = []
        # Include 0-len, len=1, shorter-than-span, all-N, dense N-in-gap/mask, and long seqs
        seqs.append(np.empty(0, dtype=np.uint8))
        seqs.append(np.array([0], dtype=np.uint8))
        seqs.append(np.array([0, 1, 2, 3, 0], dtype=np.uint8))
        seqs.append(np.full(50, BASE_INVALID, dtype=np.uint8))
        for length in (11, 12, 13, 31, 32, 33, 250, 2000):
            arr = rng.integers(0, 4, size=length, dtype=np.uint8)
            # Inject 12% invalid bases to heavily exercise N-in-gap and N-in-mask
            n_mask = rng.random(length) < 0.12
            arr[n_mask] = BASE_INVALID
            seqs.append(arr)
        # Add a long clean + dirty sequence > 65536 to force multi-slice OpenMP path
        long_seq = rng.integers(0, 4, size=140_000, dtype=np.uint8)
        long_seq[1000:1010] = BASE_INVALID
        long_seq[65530:65540] = BASE_INVALID  # crosses 65536 slice boundary!
        long_seq[130_000] = BASE_INVALID
        seqs.append(long_seq)
        return corpus_from_sequences(seqs, strand_mode=strand_mode)

    @pytest.mark.parametrize("strand_mode", ["single", "both"])
    def test_count_mask_parity_and_span32(self, strand_mode: str) -> None:
        corpus = self._make_tricky_corpus(strand_mode=strand_mode)
        masks = [
            Mask((0, 1)),               # contiguous palindromic even
            Mask((0, 1, 2)),            # contiguous palindromic odd
            Mask((0, 2, 4)),            # gapped palindromic odd
            Mask((0, 1, 3, 4)),         # gapped palindromic even
            Mask((0, 1, 3)),            # asymmetric odd
            Mask((0, 2, 5, 9)),         # asymmetric even
            Mask((0, 3, 7, 10, 11)),    # order 5, span 12
            Mask((0, 1, 31)),           # span=32 asymmetric (bit 31 & bit 0!)
            Mask((0, 15, 16, 31)),      # span=32 palindromic!
            Mask((0, 5, 17, 25, 31)),   # span=32 order 5
        ]
        for m in masks:
            res_cpp = count_mask(corpus, m, use_cpp=True)
            res_py = count_mask(corpus, m, use_cpp=False)
            np.testing.assert_array_equal(res_cpp.counts, res_py.counts)
            assert res_cpp.n_windows == res_py.n_windows
            assert res_cpp.n_loci == res_py.n_loci
            assert res_cpp.n_windows == int(res_cpp.counts.sum())

    @pytest.mark.parametrize("strand_mode", ["single", "both"])
    def test_double_strand_equivalence_fwd_plus_rc(self, strand_mode: str) -> None:
        """count_mask(both) MUST equal count_mask(fwd, single) + count_mask(rc(fwd), single)."""
        if strand_mode != "both":
            return
        corpus_both = self._make_tricky_corpus(strand_mode="both")
        corpus_fwd = Corpus(
            corpus_both.concat_bases,
            corpus_both.offsets,
            corpus_both.seq_ids,
            strand_mode="single",
        )
        corpus_rc = _revcomp_corpus(corpus_fwd, strand_mode="single")

        for m in [
            Mask((0, 1, 2)),        # palindromic odd
            Mask((0, 1, 3, 4)),     # palindromic even
            Mask((0, 1, 4)),        # asymmetric odd
            Mask((0, 2, 5, 9)),     # asymmetric even
            Mask((0, 7, 19, 31)),   # span=32 asymmetric
            Mask((0, 15, 16, 31)),  # span=32 palindromic
        ]:
            c_both = count_mask(corpus_both, m, use_cpp=True)
            c_fwd = count_mask(corpus_fwd, m, use_cpp=True)
            c_rc = count_mask(corpus_rc, m, use_cpp=True)
            np.testing.assert_array_equal(c_both.counts, c_fwd.counts + c_rc.counts)
            assert c_both.n_windows == c_fwd.n_windows + c_rc.n_windows

    @pytest.mark.parametrize("strand_mode", ["single", "both"])
    def test_count_masks_direct_vs_tree_vs_numpy(self, strand_mode: str) -> None:
        corpus = self._make_tricky_corpus(strand_mode=strand_mode)
        # Mixed orders and spans up to w=12 (exercises w-mer tree + dirty intervals + short tails)
        masks = [
            Mask((0, 1)),
            Mask((0, 5)),
            Mask((0, 11)),
            Mask((0, 1, 2)),
            Mask((0, 2, 4)),
            Mask((0, 1, 6)),
            Mask((0, 3, 11)),
            Mask((0, 1, 3, 4)),
            Mask((0, 2, 7, 10)),
            Mask((0, 1, 4, 8, 11)),
            Mask((0, 2, 5, 8, 10)),
        ]
        res_py = count_masks(corpus, masks, use_cpp=False)
        res_dir = count_masks(corpus, masks, use_cpp=True, _cpp_method="direct")
        res_tree = count_masks(corpus, masks, use_cpp=True, _cpp_method="tree")
        res_auto = count_masks(corpus, masks, use_cpp=True, _cpp_method="auto")

        for i in range(len(masks)):
            for res_c in (res_dir[i], res_tree[i], res_auto[i]):
                np.testing.assert_array_equal(res_c.counts, res_py[i].counts)
                assert res_c.n_windows == res_py[i].n_windows
                assert res_c.n_loci == res_py[i].n_loci

    @pytest.mark.parametrize("strand_mode", ["single", "both"])
    @pytest.mark.parametrize("block_unit", ["chunk", "sequence", "macro_block"])
    def test_count_mask_blocks_parity_and_sum_invariant(
        self, strand_mode: str, block_unit: str
    ) -> None:
        corpus = self._make_tricky_corpus(strand_mode=strand_mode)
        for m in [Mask((0, 2, 4)), Mask((0, 1, 5)), Mask((0, 7, 31))]:
            tot = count_mask(corpus, m, use_cpp=True)
            for max_blocks in (4, 256):
                blk_cpp = count_mask_blocks(
                    corpus, m, block_size=10_000, max_blocks=max_blocks,
                    block_unit=block_unit, use_cpp=True
                )
                blk_py = count_mask_blocks(
                    corpus, m, block_size=10_000, max_blocks=max_blocks,
                    block_unit=block_unit, use_cpp=False
                )
                np.testing.assert_array_equal(blk_cpp.block_counts, blk_py.block_counts)
                np.testing.assert_array_equal(blk_cpp.block_windows, blk_py.block_windows)
                assert blk_cpp.n_loci == blk_py.n_loci == tot.n_loci
                assert blk_cpp.block_unit == blk_py.block_unit
                assert blk_cpp.n_blocks <= max_blocks
                # Frozen sum invariant
                np.testing.assert_array_equal(blk_cpp.total_counts(), tot.counts)
                np.testing.assert_array_equal(
                    blk_cpp.block_counts.sum(axis=tuple(range(1, blk_cpp.block_counts.ndim)), dtype=np.int64),
                    blk_cpp.block_windows,
                )

    def test_count_contiguous_kmers_and_blocks_parity(self) -> None:
        corpus = self._make_tricky_corpus(strand_mode="both")
        for k in (1, 2, 3, 5):
            for sm in ("single", "both"):
                c_cpp = count_contiguous_kmers(corpus, k, strand_mode=sm, use_cpp=True)
                c_py = count_contiguous_kmers(corpus, k, strand_mode=sm, use_cpp=False)
                np.testing.assert_array_equal(c_cpp, c_py)

                b_cpp = count_contiguous_kmer_blocks(
                    corpus, k, block_size=12_000, max_blocks=8, strand_mode=sm, use_cpp=True
                )
                b_py = count_contiguous_kmer_blocks(
                    corpus, k, block_size=12_000, max_blocks=8, strand_mode=sm, use_cpp=False
                )
                np.testing.assert_array_equal(b_cpp, b_py)
                np.testing.assert_array_equal(b_cpp.sum(axis=0, dtype=np.int64), c_cpp)

        # Also exercise the k > 10 single-histogram branch in C++
        small_corp = generate_iid(4, 200, seed=99, strand_mode="single")
        c11_cpp = count_contiguous_kmers(small_corp, 11, strand_mode="single", use_cpp=True)
        c11_py = count_contiguous_kmers(small_corp, 11, strand_mode="single", use_cpp=False)
        np.testing.assert_array_equal(c11_cpp, c11_py)

    @pytest.mark.parametrize("strand_mode", ["single", "both"])
    def test_extract_sparse_seq_windows_parity_u16_and_u32(self, strand_mode: str) -> None:
        corpus = self._make_tricky_corpus(strand_mode=strand_mode)
        for m, expected_dtype in [
            (Mask((0, 2, 4)), np.uint16),
            (Mask((0, 1, 5, 9)), np.uint16),
            (Mask((0, 5, 19, 31)), np.uint16),
            (Mask((0, 1, 2, 3, 4, 5, 6, 7, 8)), np.uint32),  # order=9 -> uint32
        ]:
            off_c, codes_c = extract_sparse_seq_windows(corpus, m, use_cpp=True)
            off_p, codes_p = extract_sparse_seq_windows(corpus, m, use_cpp=False)
            assert codes_c.dtype == expected_dtype
            assert codes_p.dtype == expected_dtype
            np.testing.assert_array_equal(off_c, off_p)
            np.testing.assert_array_equal(codes_c, codes_p)
            if m.order <= 5:
                tot = count_mask(corpus, m, use_cpp=True)
                np.testing.assert_array_equal(
                    np.bincount(codes_c, minlength=4**m.order),
                    tot.counts.ravel(),
                )

    def test_empty_and_all_n_corpora_edge_cases(self) -> None:
        empty = corpus_from_sequences([], strand_mode="both")
        all_n = corpus_from_sequences(["NNNNNNNNNN", "", "NNN"], strand_mode="both")
        m = Mask((0, 2, 5))
        for corp in (empty, all_n):
            c_cpp = count_mask(corp, m, use_cpp=True)
            c_py = count_mask(corp, m, use_cpp=False)
            np.testing.assert_array_equal(c_cpp.counts, c_py.counts)
            assert c_cpp.n_windows == 0 and c_cpp.n_loci == 0
            b_cpp = count_mask_blocks(corp, m, use_cpp=True)
            b_py = count_mask_blocks(corp, m, use_cpp=False)
            np.testing.assert_array_equal(b_cpp.block_counts, b_py.block_counts)
            off_c, codes_c = extract_sparse_seq_windows(corp, m, use_cpp=True)
            off_p, codes_p = extract_sparse_seq_windows(corp, m, use_cpp=False)
            np.testing.assert_array_equal(off_c, off_p)
            np.testing.assert_array_equal(codes_c, codes_p)
            assert len(codes_c) == 0


class TestIPFCppVsNumpyParity:
    def test_ipf_uniform_and_skewed_prior_and_u_invariance(self) -> None:
        rng = np.random.default_rng(101)
        counts = rng.integers(5, 200, size=(4, 4, 4)).astype(np.float64)
        q = rng.dirichlet(np.ones(64)).reshape(4, 4, 4)

        for prior in (None, q):
            r_cpp = ipf(counts, prior=prior, use_cpp=True)
            r_py = ipf(counts, prior=prior, use_cpp=False)
            assert r_cpp.converged and r_py.converged
            assert r_cpp.n_iter == r_py.n_iter
            np.testing.assert_allclose(r_cpp.expected, r_py.expected, rtol=0, atol=1e-11)
            np.testing.assert_allclose(
                r_cpp.extrapolated_expected, r_py.extrapolated_expected, rtol=0, atol=1e-11
            )
            assert r_cpp.log_potentials is not None and r_py.log_potentials is not None
            for ac, ap in zip(r_cpp.log_potentials, r_py.log_potentials):
                np.testing.assert_allclose(ac, ap, rtol=0, atol=1e-11)

            if prior is not None:
                u_m = top_interaction(np.log(r_cpp.expected))
                u_q = top_interaction(np.log(q))
                assert float(np.max(np.abs(u_m - u_q))) < 1e-12
                assert r_cpp.top_u_diff is not None and r_cpp.top_u_diff < 1e-12

    def test_ipf_positive_margin_boundary_zeros_and_all_zero(self) -> None:
        # 1) Fienberg-Rinaldo 2x2x2 cube: all 12 two-way margins strictly positive (>= 10),
        # yet unique MLE has algebraic O(1/t) boundary zeros at (0,0,0) and (1,1,1).
        cube = np.array([[[0, 10], [10, 10]], [[10, 10], [10, 0]]], dtype=np.float64)
        for ax in range(3):
            assert np.all(cube.sum(axis=ax) > 0.0)
        r_cpp = ipf(cube, use_cpp=True)
        r_py = ipf(cube, use_cpp=False)
        assert r_cpp.n_iter == r_py.n_iter
        np.testing.assert_allclose(r_cpp.expected, r_py.expected, rtol=0, atol=1e-12)
        np.testing.assert_allclose(
            r_cpp.extrapolated_expected, r_py.extrapolated_expected, rtol=0, atol=1e-12
        )
        # Boundary corners decay toward 0 while non-zero cells approach 10
        assert r_cpp.expected[0, 0, 0] < 2e-3 and r_cpp.expected[1, 1, 1] < 2e-3
        assert abs(r_cpp.expected[0, 0, 1] - 10.0) < 2e-3

        # 2) Face/boundary zeros on 4x4x4 table: scale-floored stopping terminates cleanly
        rng = np.random.default_rng(155)
        tbl_face = rng.integers(10, 100, size=(4, 4, 4)).astype(np.float64)
        tbl_face[0, 0, :] = 0.0  # zero 2-margin slice -> exact face zeros
        tbl_face[1, :, 2] = 0.0
        rf_cpp = ipf(tbl_face, use_cpp=True)
        rf_py = ipf(tbl_face, use_cpp=False)
        assert rf_cpp.converged and rf_py.converged
        assert rf_cpp.has_boundary_zeros and rf_py.has_boundary_zeros
        assert rf_cpp.effective_df == rf_py.effective_df
        assert rf_cpp.effective_df < 27
        np.testing.assert_allclose(rf_cpp.expected, rf_py.expected, rtol=0, atol=1e-11)
        np.testing.assert_allclose(
            rf_cpp.extrapolated_expected, rf_py.extrapolated_expected, rtol=0, atol=1e-11
        )

        # All-zero counts
        z = np.zeros((4, 4, 4), dtype=np.float64)
        rz_cpp = ipf(z, use_cpp=True)
        rz_py = ipf(z, use_cpp=False)
        assert rz_cpp.converged and rz_py.converged
        np.testing.assert_array_equal(rz_cpp.expected, rz_py.expected)
        np.testing.assert_array_equal(rz_cpp.extrapolated_expected, rz_py.extrapolated_expected)

    def test_ipf_multi_cell_blanking_warm_start_k3_and_rungs(self) -> None:
        rng = np.random.default_rng(202)
        # 1) Multi-cell blanking + warm start from m0
        counts3 = rng.integers(10, 150, size=(4, 4, 4)).astype(np.float64)
        q3 = rng.dirichlet(np.ones(64)).reshape(4, 4, 4)
        m0 = ipf(counts3, prior=q3, use_cpp=True)

        mask_multi = np.ones((4, 4, 4), dtype=bool)
        mask_multi[0, 1, 2] = False
        mask_multi[3, 2, 1] = False
        mask_multi[1, 1, 1] = False

        cold_cpp = ipf(counts3, prior=q3, mask=mask_multi, use_cpp=True)
        cold_py = ipf(counts3, prior=q3, mask=mask_multi, use_cpp=False)
        warm_cpp = ipf(counts3, prior=q3, mask=mask_multi, init=m0.expected, use_cpp=True)
        warm_py = ipf(counts3, prior=q3, mask=mask_multi, init=m0.expected, use_cpp=False)

        assert warm_cpp.n_iter <= cold_cpp.n_iter
        for res in (cold_py, warm_cpp, warm_py):
            np.testing.assert_allclose(res.expected, cold_cpp.expected, rtol=1e-10, atol=1e-10)
            np.testing.assert_allclose(
                res.extrapolated_expected, cold_cpp.extrapolated_expected, rtol=1e-10, atol=1e-10
            )

        # 2) C1/C3 K=3 full-fibre blanking + Rung 1 & Rung 2 custom margins
        counts_k3 = rng.integers(15, 200, size=(4, 4, 3)).astype(np.float64)
        fibre_mask = np.ones((4, 4, 3), dtype=bool)
        fibre_mask[2, 1, :] = False

        for margins in (
            None,                         # Rung 3: all 2-way margins
            [(2,), (0, 1)],               # Rung 1: label total + pooled words
            [(0, 2), (1, 2), (0, 1)],     # Rung 2: per-label base comp + pooled words
        ):
            rc = ipf(counts_k3, mask=fibre_mask, margins=margins, use_cpp=True)
            rp = ipf(counts_k3, mask=fibre_mask, margins=margins, use_cpp=False)
            assert rc.converged and rp.converged
            np.testing.assert_allclose(rc.expected, rp.expected, rtol=0, atol=1e-10)
            np.testing.assert_allclose(
                rc.extrapolated_expected, rp.extrapolated_expected, rtol=0, atol=1e-10
            )

    def test_ipf_batch_parity(self) -> None:
        rng = np.random.default_rng(303)
        batch_c = rng.integers(5, 100, size=(12, 4, 4, 4)).astype(np.float64)
        batch_q = rng.dirichlet(np.ones(64), size=12).reshape(12, 4, 4, 4)
        batch_m = np.ones((12, 4, 4, 4), dtype=bool)
        for b in range(12):
            batch_m[b, b % 4, (b + 1) % 4, (b + 2) % 4] = False

        ec, xc, cc, ic = ipf_batch(
            batch_c, priors_batch=batch_q, masks_batch=batch_m, use_cpp=True
        )
        ep, xp, cp, ip = ipf_batch(
            batch_c, priors_batch=batch_q, masks_batch=batch_m, use_cpp=False
        )
        np.testing.assert_array_equal(cc, cp)
        np.testing.assert_array_equal(ic, ip)
        np.testing.assert_allclose(ec, ep, rtol=0, atol=1e-10)
        np.testing.assert_allclose(xc, xp, rtol=0, atol=1e-10)


class TestFibreCppVsNumpyAndOracles:
    def test_collapse_2r_cpp_vs_python(self) -> None:
        rng = np.random.default_rng(404)
        for r in (2, 3, 4, 5):
            tbl = rng.integers(0, 500, size=(4,) * r, dtype=np.int64)
            for code in (0, 1, (4**r) // 3, 4**r - 1):
                py_out = collapse_2r(tbl, code)
                cpp_out = np.empty(1 << r, dtype=np.int64)
                _core.collapse_2r(tbl.ravel(), r, False, int(code), cpp_out)
                np.testing.assert_array_equal(cpp_out.reshape((2,) * r), py_out)
                assert int(py_out.sum()) == int(tbl.sum())
                assert int(py_out[(1,) * r]) == int(tbl[word_code_to_tuple(code, r)])

        # Binary contrast 4^r x 2
        for r in (2, 3, 4):
            tbl_c = rng.integers(0, 500, size=(4,) * r + (2,), dtype=np.int64)
            for code in (0, 5, 4**r - 1):
                py_out = collapse_2r(tbl_c, code)
                cpp_out = np.empty(1 << (r + 1), dtype=np.int64)
                _core.collapse_2r(tbl_c.ravel(), r, True, int(code), cpp_out)
                np.testing.assert_array_equal(cpp_out.reshape((2,) * r + (2,)), py_out)
                assert int(py_out[(1,) * r + (0,)]) == int(tbl_c[word_code_to_tuple(code, r) + (0,)])
                assert int(py_out[(1,) * r + (1,)]) == int(tbl_c[word_code_to_tuple(code, r) + (1,)])

    def test_exact_fibre_d2_vs_scipy_fisher_exact(self) -> None:
        tables = [
            [[10, 5], [3, 12]],
            [[0, 10], [10, 0]],
            [[5, 5], [5, 5]],          # symmetric tie!
            [[2, 8], [8, 2]],          # symmetric non-mode tie!
            [[1, 0], [0, 1]],
            [[0, 0], [0, 0]],          # degenerate zero table
            [[50, 0], [0, 50]],
            [[100, 105], [105, 100]],
            [[3, 19], [14, 7]],
        ]
        for t in tables:
            arr = np.array(t, dtype=np.int64)
            for alt in ("two-sided", "greater", "less"):
                rc = exact_fibre_1d(arr, alternative=alt, two_sided_method="minlike", use_cpp=True)
                rp = exact_fibre_1d(arr, alternative=alt, two_sided_method="minlike", use_cpp=False)
                sp = sp_stats.fisher_exact(arr, alternative=alt)
                assert abs(rc["p_value"] - rp["p_value"]) < 1e-13
                assert abs(rc["p_min_tarone"] - rp["p_min_tarone"]) < 1e-13
                assert abs(rc["p_value"] - sp.pvalue) < 1e-11
                assert rc["p_min_tarone"] <= rc["p_value"] + 1e-15

    def test_exact_fibre_d3_and_2x2x2_vs_bruteforce_and_symmetric_ties(self) -> None:
        rng = np.random.default_rng(505)
        cases = [
            # Symmetric 2^3 table where both tails tie identically
            np.full((2, 2, 2), 6, dtype=np.int64),
            np.array([[[8, 4], [4, 8]], [[4, 8], [8, 4]]], dtype=np.int64),
            # Skewed & sparse 2^3 / 2^2 x 2 tables
            np.array([[[12, 3], [5, 9]], [[4, 11], [7, 2]]], dtype=np.int64),
            np.array([[[0, 5], [6, 3]], [[4, 2], [1, 8]]], dtype=np.int64),
            rng.integers(0, 15, size=(2, 2, 2), dtype=np.int64),
            rng.integers(0, 8, size=(2, 2, 2, 2), dtype=np.int64),  # d=4 (2^3 x 2)
        ]
        for arr in cases:
            for alt in ("two-sided", "greater", "less"):
                for ts in ("minlike", "doubled"):
                    rc = exact_fibre_1d(arr, alternative=alt, two_sided_method=ts, use_cpp=True)
                    rp = exact_fibre_1d(arr, alternative=alt, two_sided_method=ts, use_cpp=False)
                    bf = _brute_force_fibre_1d(arr, alternative=alt, two_sided_method=ts)
                    assert rc["t_min"] == rp["t_min"] == bf["t_min"]
                    assert rc["t_max"] == rp["t_max"] == bf["t_max"]
                    assert rc["t_mode"] == rp["t_mode"] == bf["t_mode"]
                    assert abs(rc["p_value"] - rp["p_value"]) < 1e-13
                    assert abs(rc["p_value"] - bf["p_value"]) < 1e-12
                    assert abs(rc["p_min_tarone"] - bf["p_min_tarone"]) < 1e-12
                    assert rc["p_min_tarone"] <= rc["p_value"] + 1e-15

                    # Also verify mid_p with compute_tarone_pmin=False
                    rc_m = exact_fibre_1d(
                        arr, alternative=alt, two_sided_method=ts,
                        mid_p=True, compute_tarone_pmin=False, use_cpp=True
                    )
                    bf_m = _brute_force_fibre_1d(arr, alternative=alt, two_sided_method=ts, mid_p=True)
                    assert math.isnan(rc_m["p_min_tarone"])
                    assert abs(rc_m["p_value"] - bf_m["p_value"]) < 1e-12

    def test_exact_fibre_extreme_n1e7_and_midp_tarone_guard(self) -> None:
        # Extreme N=10^7 stability against arbitrary-precision Decimal oracle
        getcontext().prec = 50
        arr = np.array([[10**7, 2 * 10**7], [5, 20]], dtype=np.int64)
        rc = exact_fibre_1d(arr, use_cpp=True)
        rp = exact_fibre_1d(arr, use_cpp=False)
        assert math.isfinite(rc["p_value"]) and 0.0 < rc["p_value"] < 1.0
        assert abs(rc["p_value"] - rp["p_value"]) < 1e-15
        assert rc["p_min_tarone"] <= rc["p_value"] + 1e-15

        # Large balanced N=10^7 table (all cells >= 30, exercises Stirling + wide mode window)
        arr2 = np.array([[10**7, 10**7 - 3000], [10**7 - 3000, 10**7 + 6000]], dtype=np.int64)
        rc2 = exact_fibre_1d(arr2, use_cpp=True)
        rp2 = exact_fibre_1d(arr2, use_cpp=False)
        sp2 = sp_stats.fisher_exact(arr2)
        assert abs(rc2["p_value"] - rp2["p_value"]) < 1e-14
        assert abs(rc2["p_value"] - sp2.pvalue) < 1e-9

        # mid_p=True + compute_tarone_pmin=True MUST raise ValueError in Python AND C++
        small = np.array([[5, 3], [2, 8]], dtype=np.int64)
        with pytest.raises(ValueError):
            exact_fibre_1d(small, mid_p=True, compute_tarone_pmin=True, use_cpp=True)
        with pytest.raises(ValueError):
            exact_fibre_1d(small, mid_p=True, compute_tarone_pmin=True, use_cpp=False)
        with pytest.raises(ValueError):
            _core.exact_fibre_1d(small.ravel(), 2, "two-sided", "minlike", True, True)

        tbl3 = np.full((4, 4), 10, dtype=np.int64)
        with pytest.raises(ValueError):
            exact_fibre_batch(tbl3, mid_p=True, compute_tarone_pmin=True, use_cpp=True)

        # Batch C++ vs Python parity on both 4^3 and 4^3 x 2
        rng = np.random.default_rng(606)
        c3 = rng.integers(0, 40, size=(4, 4, 4), dtype=np.int64)
        p_c, pm_c = exact_fibre_batch(c3, use_cpp=True)
        p_p, pm_p = exact_fibre_batch(c3, use_cpp=False)
        np.testing.assert_allclose(p_c, p_p, rtol=0, atol=1e-13)
        np.testing.assert_allclose(pm_c, pm_p, rtol=0, atol=1e-13)
        assert np.all(pm_c <= p_c + 1e-15)

        c3_2 = rng.integers(0, 30, size=(4, 4, 4, 2), dtype=np.int64)
        codes = np.array([0, 7, 21, 42, 63], dtype=np.int32)
        p_c2, pm_c2 = exact_fibre_batch(c3_2, word_codes=codes, use_cpp=True)
        p_p2, pm_p2 = exact_fibre_batch(c3_2, word_codes=codes, use_cpp=False)
        np.testing.assert_allclose(p_c2, p_p2, rtol=0, atol=1e-13)
        np.testing.assert_allclose(pm_c2, pm_p2, rtol=0, atol=1e-13)
        assert np.all(pm_c2 <= p_c2 + 1e-15)


# ===========================================================================
# 2. Independent Poisson GLM (BFGS) & Primal pinv(X_+^T W_+ X_+) Verification
# ===========================================================================
class TestIndependentGLMAndPrimalPinv:
    def test_4x4x4_blanked_and_multi_blanked_vs_independent_glm(self) -> None:
        rng = np.random.default_rng(707)
        counts = rng.integers(20, 250, size=(4, 4, 4)).astype(np.float64)
        counts[1, 2, 3] *= 2.1  # strong spike
        counts[0, 0, 1] *= 0.4  # strong depletion
        q = rng.dirichlet(np.ones(64) * 3.0).reshape(4, 4, 4)

        x_full = _primal_design_matrix((4, 4, 4))
        _, m0_glm, dev0_glm = _fit_independent_poisson_glm(counts, q, x_full)
        m0_ipf = ipf(counts, prior=q, tol=1e-12, use_cpp=True)
        np.testing.assert_allclose(m0_ipf.expected, m0_glm, rtol=1e-9, atol=1e-8)

        # Test single-cell blanking AND multi-cell blanking (peel_step >= 2)
        code1 = (1 << 4) | (2 << 2) | 3
        code2 = (0 << 4) | (0 << 2) | 1
        table = MaskCountTable(
            mask=Mask((0, 1, 2)),
            counts=counts,
            n_windows=int(counts.sum()),
            n_loci=int(counts.sum()),
            strand_mode="single",
        )

        # Single-cell blanking M1 for code1
        g2_1, delta_hat, se_delta, is_bnd, m1_ipf = test_word_t2a(
            table, code1, m0_ipf, prior=q, tol=1e-12
        )
        assert not is_bnd
        e1 = np.zeros((64, 1), dtype=np.float64)
        e1[code1, 0] = 1.0
        x_m1 = np.hstack([x_full, e1])
        beta_m1, m1_glm, dev1_glm = _fit_independent_poisson_glm(counts, q, x_m1)
        # In GLM, blanking cell code1 fits M0 on the other 63 cells and sets m1[code1] = n[code1]
        mask1 = np.ones((4, 4, 4), dtype=bool)
        mask1[1, 2, 3] = False
        _, m1_extrap_glm, dev1_blank_glm = _fit_independent_poisson_glm(counts, q, x_full, mask1)
        delta_glm = math.log(counts[1, 2, 3] / m1_extrap_glm[1, 2, 3])
        g2_1_glm = dev0_glm - dev1_blank_glm

        # Exact primal GLM Fisher SE for delta_1 = sqrt((X_m1^T W X_m1)^+_{last, last})
        w_m1 = m1_glm.ravel()
        cov_m1 = np.linalg.pinv(x_m1.T @ (w_m1[:, None] * x_m1))
        se_glm = math.sqrt(float(cov_m1[-1, -1]))

        assert abs(abs(g2_1) - g2_1_glm) < 1e-8
        assert abs(delta_hat - delta_glm) < 1e-8
        assert abs(se_delta - se_glm) < 1e-8
        assert abs(beta_m1[-1] - delta_hat) < 1e-8

        # Second-step blanking (peel_step = 2: code1 already blanked, now test code2)
        g2_2, delta2, se2, is_bnd2, _ = test_word_t2a(
            table, code2, m1_ipf, prior=q, blank_mask=mask1, tol=1e-12
        )
        assert not is_bnd2
        mask2 = mask1.copy()
        mask2[0, 0, 1] = False
        _, m2_extrap_glm, dev2_blank_glm = _fit_independent_poisson_glm(counts, q, x_full, mask2)
        delta2_glm = math.log(counts[0, 0, 1] / m2_extrap_glm[0, 0, 1])
        g2_2_glm = dev1_blank_glm - dev2_blank_glm
        assert abs(abs(g2_2) - g2_2_glm) < 1e-8
        assert abs(delta2 - delta2_glm) < 1e-8

    def test_c3_k3_full_fibre_blanking_vs_independent_glm(self) -> None:
        """4^2 x 3 (K=3) full-fibre blanking matches exact df=K-1=2 Poisson GLM LR & contrast."""
        rng = np.random.default_rng(808)
        counts = rng.integers(30, 300, size=(4, 4, 3)).astype(np.float64)
        # Plant a differential word interaction at word (2, 1) across K=3 classes
        counts[2, 1, 0] *= 0.6
        counts[2, 1, 2] *= 1.8
        q = np.ones((4, 4, 3), dtype=np.float64)

        x_m0 = _primal_design_matrix((4, 4, 3))
        _, m0_glm, dev0_glm = _fit_independent_poisson_glm(counts, q, x_m0)
        m0_ipf = ipf(counts, tol=1e-12, use_cpp=True)
        np.testing.assert_allclose(m0_ipf.expected, m0_glm, rtol=1e-9, atol=1e-8)

        # Full-fibre blanking: mask[2, 1, :] = False
        fibre_mask = np.ones((4, 4, 3), dtype=bool)
        fibre_mask[2, 1, :] = False
        m1_ipf = ipf(counts, mask=fibre_mask, init=m0_ipf.expected, tol=1e-12, use_cpp=True)
        g2_ipf = g2_statistic(counts, m0_ipf.expected) - g2_statistic(
            np.where(fibre_mask, counts, 0.0), m1_ipf.expected
        )

        # Independent GLM with K-1 = 2 contrast indicator columns on word (2, 1)
        ind = np.zeros((48, 2), dtype=np.float64)
        base_idx = (2 * 4 + 1) * 3
        ind[base_idx + 1, 0] = 1.0
        ind[base_idx + 2, 1] = 1.0
        x_m1 = np.hstack([x_m0, ind])
        beta_m1, _, dev1_glm = _fit_independent_poisson_glm(counts, q, x_m1)
        g2_glm = dev0_glm - dev1_glm

        assert abs(g2_ipf - g2_glm) < 1e-8
        assert m0_ipf.effective_df - m1_ipf.effective_df == 2

        # Gauge-invariant log-odds contrasts from extrapolated_expected match GLM beta_m1[-2:]!
        ext = m1_ipf.extrapolated_expected
        delta_10_ipf = math.log(counts[2, 1, 1] / counts[2, 1, 0]) - math.log(ext[2, 1, 1] / ext[2, 1, 0])
        delta_20_ipf = math.log(counts[2, 1, 2] / counts[2, 1, 0]) - math.log(ext[2, 1, 2] / ext[2, 1, 0])
        assert abs(delta_10_ipf - beta_m1[-2]) < 1e-8
        assert abs(delta_20_ipf - beta_m1[-1]) < 1e-8

    def test_null_space_fisher_vs_primal_pinv_blanked_and_boundary_zeros(self) -> None:
        """NullSpaceFisher MUST match primal W_+ - W_+ X_+ pinv(X_+^T W_+ X_+) X_+^T W_+ to < 1e-12."""
        rng = np.random.default_rng(909)
        for shape, n_blank in [((4, 4), 0), ((4, 4, 4), 0), ((4, 4, 4), 3), ((4, 4, 4), 10), ((4, 4, 3), 3)]:
            m = rng.uniform(5.0, 200.0, size=shape)
            act = np.ones(shape, dtype=bool)
            if n_blank > 0:
                flat_idx = rng.choice(m.size, size=n_blank, replace=False)
                act.ravel()[flat_idx] = False
            # Also inject a boundary zero (expected == 0 while act == True)
            if shape == (4, 4, 4) and n_blank == 3:
                m[0, 0, 0] = 0.0

            fisher = build_null_space_fisher(m, active_mask=act)
            s_plus = fisher.active_mask
            x_full = _primal_design_matrix(shape)
            x_p = x_full[s_plus]
            w_p = m.ravel()[s_plus]

            # Exact primal residual covariance Sigma_+ = W_+ - W_+ X_+ pinv(X_+^T W_+ X_+) X_+^T W_+
            xtwx_pinv = np.linalg.pinv(x_p.T @ (w_p[:, None] * x_p), rcond=1e-13)
            sigma_primal = np.diag(w_p) - (w_p[:, None] * x_p) @ xtwx_pinv @ (x_p.T * w_p[None, :])

            # Reconstruct Sigma_+ from NullSpaceFisher
            b_eff = fisher.eff_basis
            l_inv_bt = np.linalg.solve(fisher.chol_inv_fisher, b_eff.T)
            sigma_dual = l_inv_bt.T @ l_inv_bt

            np.testing.assert_allclose(sigma_dual, sigma_primal, rtol=1e-11, atol=1e-12)
            np.testing.assert_allclose(
                fisher.diag_var[s_plus], np.diag(sigma_primal), rtol=1e-11, atol=1e-12
            )
            assert np.all(fisher.diag_var[~s_plus] == 0.0)
            primal_df = int(np.count_nonzero(s_plus)) - int(np.linalg.matrix_rank(x_p, tol=1e-10))
            assert fisher.effective_df == primal_df

        # Oracle-fail check inside verifier: naive B[S_+, :] slicing fails badly under blanking!
        m3 = rng.uniform(20.0, 100.0, size=(4, 4, 4))
        act3 = np.ones((4, 4, 4), dtype=bool)
        act3[0, 0, 0] = False
        act3[0, 0, 1] = False
        f_exact = build_null_space_fisher(m3, active_mask=act3)
        b_naive = contrast_basis_shape((4, 4, 4))[act3.ravel(), :]
        w_inv = 1.0 / m3.ravel()[act3.ravel()]
        sigma_naive = b_naive @ np.linalg.inv(b_naive.T @ (w_inv[:, None] * b_naive)) @ b_naive.T
        lev_exact = f_exact.diag_var[act3.ravel()] / m3.ravel()[act3.ravel()]
        lev_naive = np.diag(sigma_naive) / m3.ravel()[act3.ravel()]
        assert float(np.max(np.abs(lev_naive - lev_exact))) > 0.1


# ===========================================================================
# 3. Palindromic Double-Strand Involution ([CRITICAL-1])
# ===========================================================================
class TestPalindromicDoubleStrandInvolution:
    def test_t1_halved_g2_and_sym_df_across_orders(self) -> None:
        expected_df = {2: 6, 3: 12, 4: 45, 5: 117}
        rng = np.random.default_rng(1010)
        for r, df_true in expected_df.items():
            assert palindromic_sym_df(r) == df_true
            rc = build_rc_word_perm(r).astype(np.intp)
            n_fwd = rng.poisson(200.0, size=4**r).astype(np.float64)
            n_both = (n_fwd + n_fwd[rc]).reshape((4,) * r)
            mask = Mask(tuple(range(r)))
            tbl = MaskCountTable(
                mask=mask, counts=n_both, n_windows=int(n_both.sum()),
                n_loci=int(n_fwd.sum()), strand_mode="both",
            )
            ir = ipf(n_both, use_cpp=True)
            fisher = build_null_space_fisher(ir.expected, is_palindromic_both_strand=True)
            t1 = test_mask_t1(tbl, ir, fisher=fisher)
            assert t1.df == df_true
            assert abs(t1.g2 - 0.5 * g2_statistic(n_both, ir.expected)) < 1e-12

        # Monte Carlo verification at r=2 and r=3: mean(T1.g2) matches d_+(r) (6 and 12)
        for r, df_true in ((2, 6), (3, 12)):
            rc = build_rc_word_perm(r).astype(np.intp)
            mask = Mask(tuple(range(r)))
            g2_vals = []
            for _ in range(150):
                nf = rng.poisson(500.0, size=4**r).astype(np.float64)
                nb = (nf + nf[rc]).reshape((4,) * r)
                ir = ipf(nb, use_cpp=True)
                tbl = MaskCountTable(mask, nb, int(nb.sum()), int(nf.sum()), "both")
                g2_vals.append(test_mask_t1(tbl, ir).g2)
            mean_g2 = float(np.mean(g2_vals))
            assert abs(mean_g2 - df_true) < 1.2, f"r={r}: mean G^2={mean_g2:.2f} vs df={df_true}"

    def test_t2b_exact_sigma_aa_plus_sigma_a_rc_and_orbit_blanked_fisher(self) -> None:
        # Uniform table analytical variance factors: 1 + (-1/3)^d_H(a, rc(a))
        for r, word_str, expected_factor in [
            (2, "AT", 2.0),           # self-conjugate, d_H = 0
            (2, "AC", 10.0 / 9.0),    # rc=GT, d_H = 2
            (3, "AAT", 2.0 / 3.0),    # rc=ATT, d_H = 1
            (3, "AAA", 26.0 / 27.0),  # rc=TTT, d_H = 3
            (4, "ACGT", 2.0),         # self-conjugate, d_H = 0
            (4, "ACGA", 10.0 / 9.0),  # rc=TCGT, d_H = 2 (positions 0 and 3 differ)
            (4, "AAAA", 82.0 / 81.0), # rc=TTTT, d_H = 4
        ]:
            m_unif = np.full((4,) * r, 1000.0, dtype=np.float64)
            f_pal = build_null_space_fisher(m_unif, is_palindromic_both_strand=True)
            f_nom = build_null_space_fisher(m_unif, is_palindromic_both_strand=False)
            code = str_to_word_code(word_str)
            ratio = f_pal.diag_var[code] / f_nom.diag_var[code]
            assert abs(ratio - expected_factor) < 1e-12

        # Non-uniform skewed palindromic table + orbit blanking vs full Sigma_nom + Sigma_nom @ P_tau
        rng = np.random.default_rng(1111)
        rc3 = build_rc_word_perm(3).astype(np.intp)
        m_fwd = rng.uniform(20.0, 200.0, size=64)
        m_sym = (m_fwd + m_fwd[rc3]).reshape(4, 4, 4)
        act = np.ones(64, dtype=bool)
        aat = str_to_word_code("AAT")
        act[aat] = False
        act[rc3[aat]] = False

        f_pal = build_null_space_fisher(m_sym, active_mask=act, is_palindromic_both_strand=True)
        f_nom = build_null_space_fisher(m_sym, active_mask=act, is_palindromic_both_strand=False)
        l_inv_bt = np.linalg.solve(f_nom.chol_inv_fisher, f_nom.eff_basis.T)
        sigma_nom_pos = l_inv_bt.T @ l_inv_bt
        sigma_nom_full = np.zeros((64, 64), dtype=np.float64)
        idx_pos = np.flatnonzero(f_nom.active_mask)
        sigma_nom_full[np.ix_(idx_pos, idx_pos)] = sigma_nom_pos
        expected_diag = np.diag(sigma_nom_full) + sigma_nom_full[np.arange(64), rc3]

        np.testing.assert_allclose(f_pal.diag_var, expected_diag, rtol=1e-12, atol=1e-12)
        assert f_pal.effective_df == 11  # 12 - 1 orbit blanked

    def test_t2a_orbit_blanking_recovers_exact_delta_and_t2c_bound(self) -> None:
        """Orbit-blanking {AAT, ATT} and {ACGT} recovers exact delta_hat and T2c <= T2a."""
        lam = 0.4
        # 1) d_H=1 pair AAT / ATT at r=3
        aat = str_to_word_code("AAT")
        att = str_to_word_code("ATT")
        p3 = np.full((4, 4, 4), 1000.0, dtype=np.float64)
        p3[word_code_to_tuple(aat, 3)] *= math.exp(lam)
        p3[word_code_to_tuple(att, 3)] *= math.exp(lam)
        tbl3 = MaskCountTable(Mask((0, 1, 2)), p3, int(round(p3.sum())), int(round(p3.sum() / 2)), "both")
        m0_3 = ipf(p3, tol=1e-12, use_cpp=True)
        g2_1, delta_hat, se_delta, is_bnd, _ = test_word_t2a(tbl3, aat, m0_3, tol=1e-12)
        assert not is_bnd
        assert abs(delta_hat - lam) < 1e-10
        assert g2_1 > 0.0

        # Verify T2c <= T2a across ALL canonical orbits on tbl3
        f3 = build_null_space_fisher(m0_3.expected, is_palindromic_both_strand=True)
        scan3 = score_words_t2b(tbl3, m0_3, f3)
        for i in range(len(scan3)):
            c = int(scan3.word_code[i])
            sg2, _, _, _, _ = test_word_t2a(tbl3, c, m0_3, tol=1e-12)
            assert scan3.deviance_bound[i] <= abs(sg2) + 1e-10

        # 2) Self-conjugate ACGT at r=4
        acgt = str_to_word_code("ACGT")
        p4 = np.full((4, 4, 4, 4), 1000.0, dtype=np.float64)
        p4[word_code_to_tuple(acgt, 4)] *= math.exp(lam)
        tbl4 = MaskCountTable(Mask((0, 1, 2, 3)), p4, int(round(p4.sum())), int(round(p4.sum() / 2)), "both")
        m0_4 = ipf(p4, tol=1e-12, use_cpp=True)
        g2_4, delta4, se4, is_bnd4, _ = test_word_t2a(tbl4, acgt, m0_4, tol=1e-12)
        assert not is_bnd4
        assert abs(delta4 - lam) < 1e-10

        # Verify self-conjugate se_delta against exact independent forward-strand GLM Fisher SE!
        # Forward-strand counts are 0.5 * p4 (symmetric); indicator on ACGT has 1 df.
        x4 = _primal_design_matrix((4, 4, 4, 4))
        rc4 = build_rc_word_perm(4).astype(np.intp)
        # Restrict design to tau-symmetric columns
        e_acgt = np.zeros((256, 1), dtype=np.float64)
        e_acgt[acgt, 0] = 1.0
        x_sym = 0.5 * (x4 + x4[rc4, :])
        x_m1 = np.hstack([x_sym, e_acgt])
        w_fwd = 0.5 * p4.ravel()
        cov_fwd = np.linalg.pinv(x_m1.T @ (w_fwd[:, None] * x_m1))
        se_fwd_glm = math.sqrt(float(cov_fwd[-1, -1]))
        assert abs(se4 - se_fwd_glm) < 1e-9

        # 3) Sequential orbit peeling with TWO uniquely identifiable planted orbits at r=3
        acg = str_to_word_code("ACG")
        cgt = str_to_word_code("CGT")
        ccc = str_to_word_code("CCC")
        ggg = str_to_word_code("GGG")
        p3_two = np.full((4, 4, 4), 1000.0, dtype=np.float64)
        p3_two[word_code_to_tuple(acg, 3)] *= math.exp(0.45)
        p3_two[word_code_to_tuple(cgt, 3)] *= math.exp(0.45)
        p3_two[word_code_to_tuple(ccc, 3)] *= math.exp(-0.5)
        p3_two[word_code_to_tuple(ggg, 3)] *= math.exp(-0.5)
        tbl3_two = MaskCountTable(
            Mask((0, 1, 2)), p3_two, int(round(p3_two.sum())), int(round(p3_two.sum() / 2)), "both"
        )
        _, peel_scan, _ = scan_mask_with_peeling(tbl3_two, peel_alpha=1e-3, t2a_screen_z=2.5)
        peeled_codes = set(peel_scan.word_code[peel_scan.peel_step > 0].tolist())
        assert peeled_codes == {min(acg, cgt), min(ccc, ggg)}
        # Unpeeled unaliased Hamming neighbours should have ~0 residual after peeling;
        # centre-palindromic 2-vs-2 pairs (AAT/ACT etc.) are flagged T2b_aliased with NaN (P3-C2).
        unpeeled = peel_scan.peel_step == 0
        unpeeled_unaliased = unpeeled & (peel_scan.alias_group < 0)
        unpeeled_aliased = unpeeled & (peel_scan.alias_group >= 0)
        assert float(np.max(np.abs(peel_scan.z_score[unpeeled_unaliased]))) < 1e-6
        assert np.all(np.isnan(peel_scan.z_score[unpeeled_aliased]))
        assert np.all(peel_scan.test_kind[unpeeled_aliased] == "T2b_aliased")


# ===========================================================================
# 4. E3 Forward-DP Parity & S9 Contrast End-to-End Check
# ===========================================================================
class TestE3ForwardDPAndS9Contrast:
    def test_e3_forward_dp_vs_bruteforce_spans_3_to_6(self) -> None:
        rng = np.random.default_rng(1212)
        # Pre-generate random asymmetric kmer_counts for m=1..4 (k=2..5)
        kmer_counts = {
            k: rng.integers(0, 500, size=(4,) * k).astype(np.float64)
            for k in (2, 3, 4, 5)
        }
        # Test EVERY mask of span 3..6 across orders 2..5 (includes overlapping windows s_{j+1}-s_j < m!)
        test_masks = [
            Mask((0, 1)),              # span=2, r=2 -> m=0 uniform
            Mask((0, 2)),              # span=3, r=2 -> m=1
            Mask((0, 1, 2)),           # span=3, r=3 -> m=1 contiguous
            Mask((0, 1, 3)),           # span=4, r=3 -> m=2 (overlap 1 < 2!)
            Mask((0, 2, 3)),           # span=4, r=3 -> m=2 (overlap 1 < 2!)
            Mask((0, 1, 2, 3)),        # span=4, r=4 -> m=2 contiguous
            Mask((0, 1, 2, 4)),        # span=5, r=4 -> m=3 (overlap!)
            Mask((0, 1, 3, 4)),        # span=5, r=4 -> m=3 palindromic overlap!
            Mask((0, 2, 4)),           # span=5, r=3 -> m=2 palindromic
            Mask((0, 1, 2, 3, 4)),     # span=5, r=5 -> m=3 contiguous
            Mask((0, 1, 3, 5)),        # span=6, r=4 -> m=3 (overlap!)
            Mask((0, 2, 3, 5)),        # span=6, r=4 -> m=3 palindromic overlap!
            Mask((0, 1, 2, 4, 5)),     # span=6, r=5 -> m=4 palindromic overlap!
            Mask((0, 1, 3, 4, 5)),     # span=6, r=5 -> m=4 asymmetric overlap!
        ]
        for mask in test_masks:
            m = markov_order_for_mask(mask)
            if m == 0:
                q_dp = markov_prior_for_mask(mask, None, strand_mode="single")
                np.testing.assert_allclose(q_dp, uniform_prior(mask.order), rtol=0, atol=1e-15)
                continue

            kc = kmer_counts[m + 1]
            pi_m, t_m = fit_markov_chain(kc, pseudocount=0.5, use_stationary=True)
            q_bf = _brute_force_markov_marginal(pi_m, t_m, mask)
            q_dp = markov_prior_for_mask(mask, kc, pseudocount=0.5, strand_mode="single")
            np.testing.assert_allclose(q_dp, q_bf, rtol=1e-13, atol=1e-14)
            assert np.all(q_dp > 0.0)

            # Double-strand palindromic symmetry even from asymmetric kc
            if mask.is_palindromic:
                q_both = markov_prior_for_mask(mask, kc, pseudocount=0.5, strand_mode="both")
                rc = build_rc_word_perm(mask.order).astype(np.intp)
                np.testing.assert_allclose(
                    q_both.ravel(), q_both.ravel()[rc], rtol=0, atol=1e-15
                )

    def test_s9_equal_freq_contrast_end_to_end(self) -> None:
        """S9 equal-frequency contrast: Rung-1 sees ~equal freq while C1 detects strong interaction."""
        # Test both Case 1 (i.i.d. bg: AAC) and Case 2 (order-1 Markov bg: ACGT)
        for mask, word_str, delta in [
            (Mask((0, 2, 4)), "AAC", 0.65),
            (Mask((0, 1, 3, 5)), "ACGT", 0.70),
        ]:
            code = str_to_word_code(word_str)
            n_per = 300
            seq_len = 800
            corp = generate_equal_freq_contrast(
                n_per, seq_len, mask, code, interaction_delta=delta, seed=42, strand_mode="single"
            )
            bg_end = int(corp.offsets[n_per])
            bg_corp = Corpus(
                corp.concat_bases[:bg_end],
                corp.offsets[: n_per + 1],
                corp.seq_ids[:n_per],
                strand_mode="single",
            )
            fg_corp = Corpus(
                corp.concat_bases[bg_end:],
                corp.offsets[n_per:] - bg_end,
                corp.seq_ids[n_per:],
                strand_mode="single",
            )
            c_bg = count_mask(bg_corp, mask, use_cpp=True)
            c_fg = count_mask(fg_corp, mask, use_cpp=True)

            # 1) Marginal word frequency is closely matched between fg and bg
            f_bg = c_bg.counts.ravel()[code] / c_bg.n_windows
            f_fg = c_fg.counts.ravel()[code] / c_fg.n_windows
            assert abs(f_fg / f_bg - 1.0) < 0.08, f"{word_str}: f_fg={f_fg:.5f}, f_bg={f_bg:.5f}"

            # 2) Build (4,)*r + (2,) C1 contrast table (0=bg, 1=fg) and test Rung 1 vs Rung 3
            c1_counts = np.stack([c_bg.counts, c_fg.counts], axis=-1).astype(np.float64)
            r = mask.order
            fibre_mask = np.ones(c1_counts.shape, dtype=bool)
            fibre_mask[word_code_to_tuple(code, r) + (slice(None),)] = False

            # Rung 1 (word frequency homogeneity)
            m0_r1 = ipf(c1_counts, margins=[(r,), tuple(range(r))], use_cpp=True)
            m1_r1 = ipf(c1_counts, mask=fibre_mask, margins=[(r,), tuple(range(r))], use_cpp=True)
            g2_r1 = g2_statistic(c1_counts, m0_r1.expected) - g2_statistic(
                np.where(fibre_mask, c1_counts, 0.0), m1_r1.expected
            )

            # Rung 3 (full C1 lattice homogeneity)
            m0_r3 = ipf(c1_counts, use_cpp=True)
            m1_r3 = ipf(c1_counts, mask=fibre_mask, init=m0_r3.expected, use_cpp=True)
            g2_r3 = g2_statistic(c1_counts, m0_r3.expected) - g2_statistic(
                np.where(fibre_mask, c1_counts, 0.0), m1_r3.expected
            )

            # Exact 2^r x 2 fibre test
            tab_2r2 = collapse_2r(c1_counts.astype(np.int64), code)
            fib_res = exact_fibre_1d(tab_2r2, alternative="greater", use_cpp=True)

            assert g2_r1 < 6.0, f"Rung 1 unexpectedly large for {word_str}: G^2={g2_r1:.2f}"
            assert g2_r3 > 50.0, f"C1 Rung 3 failed to detect {word_str}: G^2={g2_r3:.2f}"
            assert fib_res["p_value"] < 1e-10


# ===========================================================================
# 5. C++ .noconvert() Enforcement & OpenMP Thread-Invariance (1 vs 4)
# ===========================================================================
class TestCppNoConvertAndOpenMPInvariance:
    def test_noconvert_rejects_noncontiguous_on_all_12_core_functions(self) -> None:
        # 1. smoke_count_valid
        u8_nc = np.zeros(20, dtype=np.uint8)[::2]
        with pytest.raises(TypeError):
            _core.smoke_count_valid(u8_nc)

        # Common valid buffers for count_* functions
        u8 = np.zeros(10, dtype=np.uint8)
        off = np.array([0, 10], dtype=np.int64)
        off_nc = np.array([0, 0, 10, 10], dtype=np.int64)[::2]
        rc = build_rc_word_perm(2).astype(np.uint32)
        rc_nc = np.repeat(rc, 2)[::2]
        out16 = np.zeros(16, dtype=np.int64)
        out16_nc = np.zeros(32, dtype=np.int64)[::2]
        m = Mask((0, 1))

        # 2. count_mask (non-contiguous input AND non-contiguous output)
        with pytest.raises(TypeError):
            _core.count_mask(u8_nc, off, m.bitmask_2bit, m.bitmask_1bit, m.bitmask_2bit, m.bitmask_1bit, 2, 2, True, rc, False, out16)
        with pytest.raises(TypeError):
            _core.count_mask(u8, off, m.bitmask_2bit, m.bitmask_1bit, m.bitmask_2bit, m.bitmask_1bit, 2, 2, True, rc, False, out16_nc)

        # 3. count_masks_batch
        b2 = np.array([m.bitmask_2bit], dtype=np.uint64)
        b1 = np.array([m.bitmask_1bit], dtype=np.uint64)
        ords = np.array([2], dtype=np.uint32)
        sps = np.array([2], dtype=np.uint32)
        isp = np.array([True], dtype=bool)
        rc_off = np.array([0, 0, 0], dtype=np.int64)
        m_off = np.array([0], dtype=np.int64)
        out_w = np.zeros(1, dtype=np.int64)
        out_l = np.zeros(1, dtype=np.int64)
        with pytest.raises(TypeError):
            _core.count_masks_batch(u8, off_nc, b2, b1, b2, b1, ords, sps, isp, rc, rc_off, m_off, False, 1, out16, out_w, out_l)
        with pytest.raises(TypeError):
            _core.count_masks_batch(u8, off, b2, b1, b2, b1, ords, sps, isp, rc_nc, rc_off, m_off, False, 1, out16, out_w, out_l)

        # 4. count_mask_blocks
        sco = np.array([0, 1], dtype=np.int64)
        ctb = np.array([0], dtype=np.int32)
        out_bc = np.zeros((1, 16), dtype=np.int32)
        out_bc_f = np.asfortranarray(np.zeros((2, 16), dtype=np.int32))
        out_bw = np.zeros(1, dtype=np.int64)
        with pytest.raises(TypeError):
            _core.count_mask_blocks(u8, off, m.bitmask_2bit, m.bitmask_1bit, m.bitmask_2bit, m.bitmask_1bit, 2, 2, True, rc, False, sco, ctb, 0, 2, out_bc_f, np.zeros(2, dtype=np.int64))
        with pytest.raises(TypeError):
            _core.count_mask_blocks(u8_nc, off, m.bitmask_2bit, m.bitmask_1bit, m.bitmask_2bit, m.bitmask_1bit, 2, 2, True, rc, False, sco, ctb, 0, 1, out_bc, out_bw)

        # 5. count_contiguous_kmers
        with pytest.raises(TypeError):
            _core.count_contiguous_kmers(u8_nc, off, 2, rc, False, out16)
        with pytest.raises(TypeError):
            _core.count_contiguous_kmers(u8, off, 2, rc, False, out16_nc)

        # 6. count_contiguous_kmer_blocks
        with pytest.raises(TypeError):
            _core.count_contiguous_kmer_blocks(u8, off, 2, rc, False, sco, ctb, 0, 2, out_bc_f)

        # 7. extract_sparse_seq_windows
        with pytest.raises(TypeError):
            _core.extract_sparse_seq_windows(u8_nc, off, m.bitmask_2bit, m.bitmask_1bit, m.bitmask_2bit, m.bitmask_1bit, 2, 2, True, rc, False)

        # 8. ipf_single
        c16 = np.ones(16, dtype=np.float64)
        c16_nc = np.ones(32, dtype=np.float64)[::2]
        mk16 = np.ones(16, dtype=np.uint8)
        e16 = np.empty(16, dtype=np.float64)
        x16 = np.empty(16, dtype=np.float64)
        a0 = np.empty(0, dtype=np.float64)
        with pytest.raises(TypeError):
            _core.ipf_single(c16_nc, c16, mk16, [4, 4], [[0], [1]], 1e-10, 100, e16, x16, a0)
        with pytest.raises(TypeError):
            _core.ipf_single(c16, c16, mk16, [4, 4], [[0], [1]], 1e-10, 100, c16_nc, x16, a0)

        # 9. ipf_batch
        cb = np.ones((2, 16), dtype=np.float64)
        cb_f = np.asfortranarray(cb)
        mb = np.ones((1, 16), dtype=np.uint8)
        eb = np.empty((2, 16), dtype=np.float64)
        xb = np.empty((2, 16), dtype=np.float64)
        conv = np.empty(2, dtype=np.uint8)
        nit = np.empty(2, dtype=np.int32)
        with pytest.raises(TypeError):
            _core.ipf_batch(cb_f, cb, mb, [4, 4], [[0], [1]], 1e-10, 100, eb, xb, conv, nit)
        with pytest.raises(TypeError):
            _core.ipf_batch(cb, cb, mb, [4, 4], [[0], [1]], 1e-10, 100, cb_f, xb, conv, nit)

        # 10. collapse_2r
        i16 = np.ones(16, dtype=np.int64)
        i16_nc = np.ones(32, dtype=np.int64)[::2]
        o4 = np.empty(4, dtype=np.int64)
        o4_nc = np.empty(8, dtype=np.int64)[::2]
        with pytest.raises(TypeError):
            _core.collapse_2r(i16_nc, 2, False, 0, o4)
        with pytest.raises(TypeError):
            _core.collapse_2r(i16, 2, False, 0, o4_nc)

        # 11. exact_fibre_1d
        t4_nc = np.array([5, 0, 3, 0, 2, 0, 7, 0], dtype=np.int64)[::2]
        with pytest.raises(TypeError):
            _core.exact_fibre_1d(t4_nc, 2, "two-sided", "minlike", False, True)

        # 12. exact_fibre_batch
        codes = np.array([0, 1, 2], dtype=np.int32)
        codes_nc = np.array([0, 0, 1, 0, 2, 0], dtype=np.int32)[::2]
        pv = np.empty(3, dtype=np.float64)
        pm = np.empty(3, dtype=np.float64)
        with pytest.raises(TypeError):
            _core.exact_fibre_batch(i16, 2, False, codes_nc, "two-sided", "minlike", False, True, pv, pm)
        with pytest.raises(TypeError):
            _core.exact_fibre_batch(i16_nc, 2, False, codes, "two-sided", "minlike", False, True, pv, pm)

    def test_openmp_thread_invariance_1_vs_4_bit_identical(self, tmp_path) -> None:
        """Verify bit-identical outputs between OMP_NUM_THREADS=1 and OMP_NUM_THREADS=4."""
        worker_code = r"""
import sys, numpy as np
from damask.types import Mask, BASE_INVALID
from damask.io import corpus_from_sequences
from damask.counting import (
    count_mask, count_masks, count_mask_blocks,
    count_contiguous_kmers, count_contiguous_kmer_blocks, extract_sparse_seq_windows,
)
from damask.ipf import ipf_batch
from damask.fibre import exact_fibre_batch

rng = np.random.default_rng(2026)
seqs = [rng.integers(0, 4, size=150_000, dtype=np.uint8) for _ in range(3)]
seqs[0][1000:1020] = BASE_INVALID
seqs[1][65535] = BASE_INVALID
seqs.extend([rng.integers(0, 4, size=200, dtype=np.uint8) for _ in range(300)])
corp = corpus_from_sequences(seqs, strand_mode="both")

masks = [
    Mask((0, 1, 2)),
    Mask((0, 1, 4)),
    Mask((0, 2, 5, 9)),
    Mask((0, 1, 3, 6, 11)),
]
c_one = count_mask(corp, masks[-1], use_cpp=True).counts
c_dir = [t.counts for t in count_masks(corp, masks, use_cpp=True, _cpp_method="direct")]
c_tree = [t.counts for t in count_masks(corp, masks, use_cpp=True, _cpp_method="tree")]
blk = count_mask_blocks(corp, masks[-1], block_size=25_000, max_blocks=16, use_cpp=True)
ck = count_contiguous_kmers(corp, 5, use_cpp=True)
ckb = count_contiguous_kmer_blocks(corp, 5, block_size=25_000, max_blocks=16, use_cpp=True)
so, wc = extract_sparse_seq_windows(corp, masks[2], use_cpp=True)

batch_c = rng.integers(5, 200, size=(32, 4, 4, 4)).astype(np.float64)
exp_b, ext_b, conv_b, nit_b = ipf_batch(batch_c, use_cpp=True)

c4 = rng.integers(0, 80, size=(4, 4, 4, 4), dtype=np.int64)
pf, pmf = exact_fibre_batch(c4, use_cpp=True)

np.savez(
    sys.argv[1],
    c_one=c_one,
    c_dir0=c_dir[0], c_dir1=c_dir[1], c_dir2=c_dir[2], c_dir3=c_dir[3],
    c_tree0=c_tree[0], c_tree1=c_tree[1], c_tree2=c_tree[2], c_tree3=c_tree[3],
    blk_c=blk.block_counts, blk_w=blk.block_windows,
    ck=ck, ckb=ckb, so=so, wc=wc,
    exp_b=exp_b, ext_b=ext_b, conv_b=conv_b, nit_b=nit_b,
    pf=pf, pmf=pmf,
)
"""
        out1 = tmp_path / "omp1.npz"
        out4 = tmp_path / "omp4.npz"
        import damask as _dmk
        src_root = os.path.dirname(os.path.dirname(os.path.abspath(_dmk.__file__)))
        for n_threads, out_path in (("1", out1), ("4", out4)):
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = n_threads
            existing_pp = env.get("PYTHONPATH", "")
            env["PYTHONPATH"] = f"{src_root}:{existing_pp}" if existing_pp else src_root
            subprocess.run(
                [sys.executable, "-c", worker_code, str(out_path)],
                env=env,
                check=True,
            )

        d1 = np.load(out1)
        d4 = np.load(out4)
        assert set(d1.files) == set(d4.files)
        for key in d1.files:
            np.testing.assert_array_equal(d1[key], d4[key], err_msg=f"OMP 1 vs 4 mismatch on {key}")
