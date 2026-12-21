"""Comprehensive unit, brute-force DP parity, symmetry, and DAG tests for damask.priors."""

from __future__ import annotations

import ast
import pathlib

import numpy as np
import pytest

from damask.ipf import g2_statistic, ipf, top_interaction
from damask.masks import build_rc_word_perm
from damask.priors import (
    fit_markov_chain,
    markov_order_for_mask,
    markov_prior_for_mask,
    reference_corpus_prior,
    uniform_prior,
)
from damask.types import Mask


def _brute_force_markov_marginal(
    mask: Mask,
    pi_m: np.ndarray,
    t_m: np.ndarray,
) -> np.ndarray:
    """Exact O(4^span) brute-force joint marginalisation reference oracle."""
    m = t_m.ndim - 1
    span = mask.span
    joint = pi_m.copy()
    # Expand joint over positions 0 .. span-1
    for _ in range(m, span):
        # Multiply by T_m(x_t | x_{t-m..t-1}) broadcast over leading axes
        joint = joint[..., None] * t_m
    drop_axes = tuple(pos for pos in range(span) if pos not in mask.positions)
    marg = joint.sum(axis=drop_axes) if drop_axes else joint
    return marg / marg.sum()


def test_priors_strict_acyclic_dag_no_counting_import() -> None:
    """priors.py MUST NOT import damask.counting (Plan v1.2 §2.1 DAG rule)."""
    src_path = pathlib.Path(__file__).resolve().parents[1] / "src" / "damask" / "priors.py"
    tree = ast.parse(src_path.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert "counting" not in alias.name
        elif isinstance(node, ast.ImportFrom):
            if node.module is not None:
                assert "counting" not in node.module


def test_uniform_prior_and_markov_order_for_mask() -> None:
    for r in (2, 3, 4, 5):
        u = uniform_prior(r)
        assert u.shape == (4,) * r
        assert u.dtype == np.float64
        assert np.isclose(u.sum(), 1.0, atol=1e-15)
        assert np.allclose(u, 4.0 ** (-r), atol=1e-15)

    # Contiguous masks -> m = r - 2 (r=2 contiguous gives m=0)
    assert markov_order_for_mask(Mask((0, 1))) == 0
    assert markov_order_for_mask(Mask((0, 1, 2))) == 1
    assert markov_order_for_mask(Mask((0, 1, 2, 3))) == 2
    assert markov_order_for_mask(Mask((0, 1, 2, 3, 4))) == 3

    # Gapped masks -> m = r - 1
    assert markov_order_for_mask(Mask((0, 2))) == 1
    assert markov_order_for_mask(Mask((0, 1, 3))) == 2
    assert markov_order_for_mask(Mask((0, 2, 5))) == 2
    assert markov_order_for_mask(Mask((0, 1, 3, 5))) == 3
    assert markov_order_for_mask(Mask((0, 2, 4, 7, 11))) == 4


def test_fit_markov_chain_stationarity_and_pseudocounts() -> None:
    rng = np.random.default_rng(11)
    for m in (1, 2, 3, 4):
        counts = rng.integers(0, 50, size=(4,) * (m + 1)).astype(np.float64)
        # Introduce explicit zeros to test pseudocount positivity
        counts.ravel()[::7] = 0.0

        pi_m, t_m = fit_markov_chain(counts, pseudocount=0.5, use_stationary=True)
        assert pi_m.shape == (4,) * m
        assert t_m.shape == (4,) * (m + 1)
        assert np.all(pi_m > 0.0)
        assert np.all(t_m > 0.0)
        assert np.isclose(pi_m.sum(), 1.0, atol=1e-14)
        assert np.allclose(t_m.sum(axis=-1), 1.0, atol=1e-14)

        # Verify exact stationary equation: sum_{x_0} pi(x_0..x_{m-1}) T(x_0..x_m) = pi(x_1..x_m)
        pi_next = (pi_m[..., None] * t_m).sum(axis=0)
        assert np.allclose(pi_next, pi_m, rtol=1e-12, atol=1e-13)

        # Empirical non-stationary option matches smoothed m-mer marginal
        pi_emp, t_emp = fit_markov_chain(counts, pseudocount=0.5, use_stationary=False)
        assert np.allclose(t_emp, t_m, atol=1e-15)
        expected_emp = (counts + 0.5).sum(axis=-1)
        expected_emp /= expected_emp.sum()
        assert np.allclose(pi_emp, expected_emp, rtol=1e-14, atol=1e-14)


def test_e3_forward_dp_matches_bruteforce_spans_3_to_6() -> None:
    """Verify exact forward DP against brute-force 4^span joint marginalisation.

    Covers contiguous and gapped masks across spans 3–6, including overlapping
    m-mer windows where s_{j+1} - s_j < m.
    """
    rng = np.random.default_rng(2026)
    test_masks = [
        # span 3
        Mask((0, 2)),           # r=2, m=1
        Mask((0, 1, 2)),        # r=3, m=1 (contiguous)
        # span 4
        Mask((0, 3)),           # r=2, m=1
        Mask((0, 1, 3)),        # r=3, m=2 (overlapping: s1-s0=1 < m=2)
        Mask((0, 2, 3)),        # r=3, m=2 (overlapping: s2-s1=1 < m=2)
        Mask((0, 1, 2, 3)),     # r=4, m=2 (contiguous)
        # span 5
        Mask((0, 4)),           # r=2, m=1
        Mask((0, 2, 4)),        # r=3, m=2 (gap == m)
        Mask((0, 1, 2, 4)),     # r=4, m=3 (overlapping: s1-s0=1, s2-s1=1, s3-s2=2 < m=3)
        Mask((0, 1, 3, 4)),     # r=4, m=3 (overlapping palindromic)
        Mask((0, 1, 2, 3, 4)),  # r=5, m=3 (contiguous)
        # span 6
        Mask((0, 1, 5)),        # r=3, m=2 (mixed overlap + large gap)
        Mask((0, 1, 3, 5)),     # r=4, m=3 (overlapping + non-overlapping)
        Mask((0, 2, 3, 5)),     # r=4, m=3 (interior overlap)
        Mask((0, 1, 2, 3, 5)),  # r=5, m=4 (heavy overlap)
        Mask((0, 1, 3, 4, 5)),  # r=5, m=4 (split overlap)
        Mask((0, 2, 3, 4, 5)),  # r=5, m=4 (trailing overlap)
    ]

    # Cache random (m+1)-mer count tables per m
    kmer_counts_by_m = {
        m: rng.gamma(shape=1.5, scale=20.0, size=(4,) * (m + 1)) for m in (1, 2, 3, 4)
    }

    for mask in test_masks:
        m = markov_order_for_mask(mask)
        counts = kmer_counts_by_m[m]
        pi_m, t_m = fit_markov_chain(counts, pseudocount=0.5, use_stationary=True)

        q_dp = markov_prior_for_mask(
            mask, counts, pseudocount=0.5, strand_mode="single", use_stationary=True
        )
        q_bf = _brute_force_markov_marginal(mask, pi_m, t_m)

        assert q_dp.shape == (4,) * mask.order
        assert np.isclose(q_dp.sum(), 1.0, atol=1e-14)
        assert np.all(q_dp > 0.0)
        assert np.allclose(q_dp, q_bf, rtol=1e-13, atol=1e-14), (
            f"Forward DP mismatch for mask {mask.positions} (m={m})"
        )


def test_e3_m0_contiguous_r2_returns_uniform_immediately() -> None:
    mask = Mask((0, 1))
    assert markov_order_for_mask(mask) == 0
    q = markov_prior_for_mask(mask, kmer_counts=None, strand_mode="both")
    assert q.shape == (4, 4)
    assert np.allclose(q, 1.0 / 16.0, atol=1e-15)


def test_e3_large_span_and_gap_shadow_cancellation() -> None:
    """Order-1 Markov chain on large-span mask (0, 2, 5, 8, 11) matches T^d exactly."""
    rng = np.random.default_rng(101)
    t1 = rng.dirichlet(np.ones(4) * 0.8, size=4)
    # Build exact order-1 stationary 5-mer table so an order-4 fit recovers the exact order-1 chain
    pi1, _ = fit_markov_chain(t1, pseudocount=0.0, use_stationary=True)
    # Joint of 5 consecutive bases under order-1 chain
    joint5 = np.einsum("a,ab,bc,cd,de->abcde", pi1, t1, t1, t1, t1) * 1e6

    mask = Mask((0, 2, 5, 8, 11))
    assert markov_order_for_mask(mask) == 4
    q_dp = markov_prior_for_mask(
        mask, joint5, pseudocount=0.0, strand_mode="single", use_stationary=True
    )

    # Analytical marginal under order-1 chain: pi1(a) T^2(a,b) T^3(b,c) T^3(c,d) T^3(d,e)
    t2 = np.linalg.matrix_power(t1, 2)
    t3 = np.linalg.matrix_power(t1, 3)
    q_exact = np.einsum("a,ab,bc,cd,de->abcde", pi1, t2, t3, t3, t3)
    assert np.allclose(q_dp, q_exact, rtol=1e-11, atol=1e-12)

    # Gap shadow cancellation check (Claim Check B): order-2 chain on {0,1,3}
    # has non-zero G^2 under uniform E2, but ZERO G^2 under E3 prior!
    t2_raw = rng.dirichlet(np.ones(4) * 0.7, size=(4, 4))
    pi2, _ = fit_markov_chain(t2_raw, pseudocount=0.0, use_stationary=True)
    joint3 = np.einsum("ab,abc->abc", pi2, t2_raw) * 1e5
    mask_013 = Mask((0, 1, 3))
    q_e3 = markov_prior_for_mask(
        mask_013, joint3, pseudocount=0.0, strand_mode="single", use_stationary=True
    )
    n_013 = q_e3 * 1e5
    m_e2 = ipf(n_013, prior=None, use_cpp=False)
    m_e3 = ipf(n_013, prior=q_e3, use_cpp=False)
    assert g2_statistic(n_013, m_e2.expected) > 100.0
    assert g2_statistic(n_013, m_e3.expected) < 1e-10
    assert float(np.max(np.abs(top_interaction(np.log(m_e3.expected)) - top_interaction(np.log(q_e3))))) < 1e-12


def test_e3_palindromic_symmetrisation_both_vs_single() -> None:
    rng = np.random.default_rng(88)
    # Strongly strand-asymmetric counts (heavy A/C bias)
    c3 = rng.uniform(1.0, 5.0, size=(4, 4, 4))
    c3[0, :, :] *= 20.0
    c4 = rng.uniform(1.0, 5.0, size=(4, 4, 4, 4))
    c4[0, :, :, :] *= 20.0

    # Odd palindromic mask {0, 2, 4} (r=3, m=2) and even palindromic mask {0, 1, 3, 4} (r=4, m=3)
    for mask, counts in ((Mask((0, 2, 4)), c3), (Mask((0, 1, 3, 4)), c4)):
        assert mask.is_palindromic
        rc_perm = build_rc_word_perm(mask.order)

        q_single = markov_prior_for_mask(mask, counts, strand_mode="single")
        q_both = markov_prior_for_mask(mask, counts, strand_mode="both")

        # Single-strand preserves asymmetry
        assert float(np.max(np.abs(q_single.ravel() - q_single.ravel()[rc_perm]))) > 1e-3
        # Both-strand is strictly tau-invariant
        assert np.allclose(q_both.ravel(), q_both.ravel()[rc_perm], atol=1e-15)
        assert np.isclose(q_both.sum(), 1.0, atol=1e-15)

    # Asymmetric mask {0, 1, 3}: strand_mode="both" MUST NOT falsely symmetrise q_S
    asym_mask = Mask((0, 1, 3))
    assert not asym_mask.is_palindromic
    rc_perm_3 = build_rc_word_perm(3)
    q_asym_both = markov_prior_for_mask(asym_mask, c3, strand_mode="both")
    q_asym_single = markov_prior_for_mask(asym_mask, c3, strand_mode="single")
    assert np.allclose(q_asym_both, q_asym_single, atol=1e-15)
    assert float(np.max(np.abs(q_asym_both.ravel() - q_asym_both.ravel()[rc_perm_3]))) > 1e-3


def test_c2_reference_corpus_prior() -> None:
    rng = np.random.default_rng(404)
    ref_counts = rng.integers(0, 30, size=(4, 4, 4)).astype(np.float64)
    ref_counts[0, 0, 0] = 0.0  # zero cell in reference

    # Default pseudocount=0.5 guarantees strictly positive support -> finite G^2
    q = reference_corpus_prior(ref_counts, pseudocount=0.5)
    assert q.shape == (4, 4, 4)
    assert np.isclose(q.sum(), 1.0, atol=1e-15)
    assert np.all(q > 0.0)

    fg_counts = rng.integers(1, 20, size=(4, 4, 4)).astype(np.float64)
    fg_counts[0, 0, 0] = 5.0
    fit = ipf(fg_counts, prior=q, use_cpp=False)
    assert fit.converged
    assert np.isfinite(g2_statistic(fg_counts, fit.expected))

    # Palindromic symmetrisation when mask.is_palindromic and strand_mode="both"
    pal_mask = Mask((0, 2, 4))
    rc_perm = build_rc_word_perm(3)
    q_sym = reference_corpus_prior(
        ref_counts, pseudocount=0.5, mask=pal_mask, strand_mode="both"
    )
    assert np.allclose(q_sym.ravel(), q_sym.ravel()[rc_perm], atol=1e-15)
    assert np.isclose(q_sym.sum(), 1.0, atol=1e-15)

    # Error on all-zero counts with pseudocount=0
    with pytest.raises(ValueError):
        reference_corpus_prior(np.zeros((4, 4)), pseudocount=0.0)
    # Shape mismatch against mask raises
    with pytest.raises(ValueError):
        reference_corpus_prior(np.ones((4, 4)), mask=pal_mask)
