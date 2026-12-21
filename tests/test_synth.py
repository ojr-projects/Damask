"""Comprehensive tests for damask.synth synthetic sequence and table generators."""

from __future__ import annotations

import itertools
import time

import numpy as np
import pytest

from damask.masks import build_rc_word_perm, str_to_word_code, word_code_to_tuple
from damask.synth import (
    _exact_planted_marginal_prob,
    generate_codon_structured,
    generate_cpg_depleted,
    generate_equal_freq_contrast,
    generate_gc_mixture,
    generate_iid,
    generate_markov,
    generate_with_repeats,
    plant_word,
    planted_table_expected,
    shuffle_markov_empirical,
)
from damask.types import ALPHABET_SIZE, BASE_INVALID, Corpus, Mask


# ---------------------------------------------------------------------------
# Local self-contained counting & log-linear helpers (no damask.counting/ipf)
# ---------------------------------------------------------------------------
def _count_mask_table(
    corpus: Corpus,
    mask: Mask,
    *,
    seq_indices: np.ndarray | None = None,
    both_strands: bool = False,
) -> np.ndarray:
    """Count exact (4,) * r occurrences of ``mask`` across selected sequences."""
    r = mask.order
    span = mask.span
    counts = np.zeros(ALPHABET_SIZE ** r, dtype=np.int64)
    idx_iter = range(corpus.n_seqs) if seq_indices is None else seq_indices
    pos = mask.positions

    for i in idx_iter:
        seq = corpus.seq_view(int(i))
        L = len(seq)
        if L < span:
            continue
        n_win = L - span + 1
        valid = np.ones(n_win, dtype=bool)
        codes = np.zeros(n_win, dtype=np.int64)
        for p in pos:
            sl = seq[p : p + n_win]
            valid &= sl < ALPHABET_SIZE
            codes = (codes << 2) | np.where(sl < ALPHABET_SIZE, sl, 0).astype(np.int64)
        counts += np.bincount(codes[valid], minlength=ALPHABET_SIZE ** r)

        if both_strands:
            mir = mask.mirror()
            rc_perm = build_rc_word_perm(r)
            valid_m = np.ones(n_win, dtype=bool)
            codes_m = np.zeros(n_win, dtype=np.int64)
            for p in mir.positions:
                sl = seq[p : p + n_win]
                valid_m &= sl < ALPHABET_SIZE
                codes_m = (codes_m << 2) | np.where(sl < ALPHABET_SIZE, sl, 0).astype(np.int64)
            rc_codes = rc_perm[codes_m[valid_m]]
            counts += np.bincount(rc_codes, minlength=ALPHABET_SIZE ** r)

    return counts.reshape((ALPHABET_SIZE,) * r)


def _top_interaction(logp: np.ndarray) -> np.ndarray:
    """Sum-to-zero top-order log-linear interaction u_S."""
    u = logp.astype(np.float64, copy=True)
    for axis in range(u.ndim):
        u -= u.mean(axis=axis, keepdims=True)
    return u


def _simple_ipf(
    n: np.ndarray,
    iters: int = 400,
    mask: np.ndarray | None = None,
) -> np.ndarray:
    m = np.ones_like(n, dtype=np.float64)
    nn = n.astype(np.float64, copy=True)
    if mask is not None:
        m = m * mask
        nn = nn * mask
    for _ in range(iters):
        for axis in range(n.ndim):
            num = nn.sum(axis=axis, keepdims=True)
            den = m.sum(axis=axis, keepdims=True)
            m = m * np.where(den > 0.0, num / np.where(den > 0.0, den, 1.0), 0.0)
    return m


def _g2(n: np.ndarray, m: np.ndarray) -> float:
    ok = n > 0
    return float(2.0 * np.sum(n[ok] * np.log(n[ok] / m[ok])))


def _assert_valid_csr(corpus: Corpus, expected_n_seqs: int, expected_total: int) -> None:
    assert corpus.n_seqs == expected_n_seqs
    assert corpus.total_bases == expected_total
    assert corpus.concat_bases.dtype == np.uint8
    assert corpus.concat_bases.flags.c_contiguous
    assert corpus.offsets.dtype == np.int64
    assert corpus.offsets.flags.c_contiguous
    assert corpus.offsets[0] == 0
    assert corpus.offsets[-1] == expected_total
    assert np.all(corpus.concat_bases < ALPHABET_SIZE)


# ---------------------------------------------------------------------------
# 1. Determinism & CSR invariants across all generators
# ---------------------------------------------------------------------------
def test_determinism_and_csr_invariants() -> None:
    mask = Mask((0, 2, 4))
    w = str_to_word_code("ACG")

    c1 = generate_iid(20, 100, (0.1, 0.2, 0.3, 0.4), seed=42)
    c2 = generate_iid(20, 100, (0.1, 0.2, 0.3, 0.4), seed=42)
    c3 = generate_iid(20, 100, (0.1, 0.2, 0.3, 0.4), seed=43)
    _assert_valid_csr(c1, 20, 2000)
    assert np.array_equal(c1.concat_bases, c2.concat_bases)
    assert not np.array_equal(c1.concat_bases, c3.concat_bases)

    m1, pi1, T1 = generate_markov(15, 80, order=2, seed=7)
    m2, pi2, T2 = generate_markov(15, 80, order=2, seed=7)
    _assert_valid_csr(m1, 15, 1200)
    assert np.array_equal(m1.concat_bases, m2.concat_bases)
    assert np.array_equal(pi1, pi2)
    assert np.array_equal(T1, T2)

    s1 = shuffle_markov_empirical(m1, order=2, seed=11)
    s2 = shuffle_markov_empirical(m1, order=2, seed=11)
    _assert_valid_csr(s1, 15, 1200)
    assert np.array_equal(s1.concat_bases, s2.concat_bases)

    p1 = plant_word(c1, mask, w, log_fold_lambda=0.5, seed=9)
    p2 = plant_word(c1, mask, w, log_fold_lambda=0.5, seed=9)
    _assert_valid_csr(p1, 20, 2000)
    assert np.array_equal(p1.concat_bases, p2.concat_bases)

    cpg1 = generate_cpg_depleted(10, 100, seed=5)
    cpg2 = generate_cpg_depleted(10, 100, seed=5)
    _assert_valid_csr(cpg1, 10, 1000)
    assert np.array_equal(cpg1.concat_bases, cpg2.concat_bases)

    cod1 = generate_codon_structured(10, 99, seed=6)
    cod2 = generate_codon_structured(10, 99, seed=6)
    _assert_valid_csr(cod1, 10, 990)
    assert np.array_equal(cod1.concat_bases, cod2.concat_bases)

    gc1 = generate_gc_mixture(20, 100, seed=8)
    gc2 = generate_gc_mixture(20, 100, seed=8)
    _assert_valid_csr(gc1, 20, 2000)
    assert np.array_equal(gc1.concat_bases, gc2.concat_bases)
    assert gc1.strata is not None and np.array_equal(gc1.strata, gc2.strata)

    for mode in ("tandem", "interspersed"):
        r1 = generate_with_repeats(10, 120, mode=mode, seed=13)
        r2 = generate_with_repeats(10, 120, mode=mode, seed=13)
        _assert_valid_csr(r1, 10, 1200)
        assert np.array_equal(r1.concat_bases, r2.concat_bases)

    eq1 = generate_equal_freq_contrast(20, 80, mask, w, interaction_delta=0.6, seed=19)
    eq2 = generate_equal_freq_contrast(20, 80, mask, w, interaction_delta=0.6, seed=19)
    _assert_valid_csr(eq1, 40, 3200)
    assert np.array_equal(eq1.concat_bases, eq2.concat_bases)
    assert eq1.labels is not None and np.array_equal(eq1.labels, eq2.labels)


# ---------------------------------------------------------------------------
# 2. 1 Mb throughput tests (< 0.5 s)
# ---------------------------------------------------------------------------
def test_throughput_1mb() -> None:
    # i.i.d. 1 Mb
    t0 = time.perf_counter()
    c_iid = generate_iid(1000, 1000, (0.3, 0.2, 0.2, 0.3), seed=1)
    dt_iid = time.perf_counter() - t0
    assert c_iid.total_bases == 1_000_000
    assert dt_iid < 0.5, f"generate_iid 1 Mb took {dt_iid:.3f}s"

    # Markov order 2 & order 5, 1000 x 1000 (1 Mb)
    for order in (2, 5):
        t0 = time.perf_counter()
        c_m, _, _ = generate_markov(1000, 1000, order=order, seed=order)
        dt_m = time.perf_counter() - t0
        assert c_m.total_bases == 1_000_000
        assert dt_m < 0.5, f"generate_markov(order={order}, 1000x1000) took {dt_m:.3f}s"

    # Markov order 2, single 1 Mb chromosome (1 x 1_000_000)
    t0 = time.perf_counter()
    c_m1, _, _ = generate_markov(1, 1_000_000, order=2, seed=99)
    dt_m1 = time.perf_counter() - t0
    assert c_m1.total_bases == 1_000_000
    assert dt_m1 < 0.5, f"generate_markov(order=2, 1x1Mb) took {dt_m1:.3f}s"

    # Empirical shuffle 1 Mb
    t0 = time.perf_counter()
    c_shuf = shuffle_markov_empirical(c_m, order=2, seed=3)
    dt_shuf = time.perf_counter() - t0
    assert c_shuf.total_bases == 1_000_000
    assert dt_shuf < 0.5, f"shuffle_markov_empirical 1 Mb took {dt_shuf:.3f}s"

    # Plant word 1 Mb
    t0 = time.perf_counter()
    c_pl = plant_word(c_iid, Mask((0, 2, 5)), str_to_word_code("ACG"), log_fold_lambda=0.4, seed=4)
    dt_pl = time.perf_counter() - t0
    assert c_pl.total_bases == 1_000_000
    assert dt_pl < 0.5, f"plant_word 1 Mb took {dt_pl:.3f}s"

    # Codon, GC mixture, repeats 1 Mb
    t0 = time.perf_counter()
    c_cod = generate_codon_structured(1000, 1000, seed=5)
    c_gc = generate_gc_mixture(1000, 1000, seed=6)
    c_rt = generate_with_repeats(1000, 1000, mode="tandem", seed=7)
    c_ri = generate_with_repeats(1000, 1000, mode="interspersed", seed=8)
    dt_all = time.perf_counter() - t0
    assert c_cod.total_bases == c_gc.total_bases == c_rt.total_bases == c_ri.total_bases == 1_000_000
    assert dt_all < 0.5, f"4x 1 Mb structured generators took {dt_all:.3f}s"


# ---------------------------------------------------------------------------
# 3. i.i.d. empirical base frequencies & zero-prob guard
# ---------------------------------------------------------------------------
def test_generate_iid_frequencies_and_zero_prob() -> None:
    target = np.array([0.10, 0.20, 0.30, 0.40])
    corpus = generate_iid(200, 1000, base_probs=target, seed=123, strand_mode="single")
    assert corpus.strand_mode == "single"
    emp = np.bincount(corpus.concat_bases, minlength=4) / corpus.total_bases
    assert np.allclose(emp, target, atol=0.005)

    # Zero-probability tail bases must NEVER be emitted
    for probs in ((1.0, 0.0, 0.0, 0.0), (0.0, 1.0, 0.0, 0.0), (0.5, 0.5, 0.0, 0.0), (0.0, 0.0, 0.0, 1.0)):
        c = generate_iid(10, 500, base_probs=probs, seed=5)
        counts = np.bincount(c.concat_bases, minlength=4)
        for b, p_b in enumerate(probs):
            if p_b == 0.0:
                assert counts[b] == 0

    # Empty edge cases
    c_empty = generate_iid(0, 100, seed=0)
    assert c_empty.n_seqs == 0 and c_empty.total_bases == 0
    c_zero = generate_iid(5, 0, seed=0)
    assert c_zero.n_seqs == 5 and c_zero.total_bases == 0


# ---------------------------------------------------------------------------
# 4. Markov stationary distribution & transition fidelity (orders 1..5)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("order", [1, 2, 3, 4, 5])
def test_generate_markov_stationary_exactness(order: int) -> None:
    corpus, pi_m, T_m = generate_markov(50, 200, order=order, dirichlet_alpha=0.7, seed=order + 10)
    assert pi_m.shape == (4,) * order
    assert T_m.shape == (4,) * (order + 1)
    assert np.isclose(pi_m.sum(), 1.0, atol=1e-14)
    assert np.all(pi_m >= 0.0)
    assert np.allclose(T_m.sum(axis=-1), 1.0, atol=1e-14)

    # Verify exact de Bruijn stationarity: sum_{x0} pi(x0, x1..xm-1) * T(xm | x0..xm-1) == pi(x1..xm)
    joint = pi_m[..., None] * T_m
    pi_next = joint.sum(axis=0)
    assert np.max(np.abs(pi_next - pi_m)) < 1e-13
    _assert_valid_csr(corpus, 50, 10_000)


def test_generate_markov_empirical_transition_fidelity_and_periodic() -> None:
    # Order-2 empirical fidelity on 400 kb (vectorized path) and 200 kb (scalar path)
    corpus, pi_m, T_m = generate_markov(400, 1000, order=2, dirichlet_alpha=1.0, seed=42)
    tab = _count_mask_table(corpus, Mask((0, 1, 2)))
    T_emp = tab / tab.sum(axis=-1, keepdims=True)
    assert np.max(np.abs(T_emp - T_m)) < 0.02

    # Check empirical 2-mer marginal matches exact pi_m
    pi_emp = tab.sum(axis=-1) / tab.sum()
    assert np.max(np.abs(pi_emp - pi_m)) < 0.01

    # Scalar long-sequence path (n_seqs=2, seq_len=100_000)
    c_long, pi_l, T_l = generate_markov(2, 100_000, order=1, transition_probs=None, seed=7)
    tab1 = _count_mask_table(c_long, Mask((0, 1)))
    T1_emp = tab1 / tab1.sum(axis=-1, keepdims=True)
    assert np.max(np.abs(T1_emp - T_l)) < 0.015
    assert np.max(np.abs(tab1.sum(axis=-1) / tab1.sum() - pi_l)) < 0.01

    # Periodic deterministic cycle A -> C -> G -> T -> A
    T_cyc = np.zeros((4, 4), dtype=np.float64)
    T_cyc[0, 1] = T_cyc[1, 2] = T_cyc[2, 3] = T_cyc[3, 0] = 1.0
    c_cyc, pi_cyc, _ = generate_markov(10, 40, order=1, transition_probs=T_cyc, seed=1)
    assert np.allclose(pi_cyc, 0.25, atol=1e-13)
    for i in range(c_cyc.n_seqs):
        s = c_cyc.seq_view(i)
        assert np.all((s[1:] - s[:-1]) % 4 == 1)

    # Short seq_len < order
    c_short, pi_s, _ = generate_markov(100, 2, order=4, seed=3)
    _assert_valid_csr(c_short, 100, 200)
    assert pi_s.shape == (4, 4, 4, 4)


# ---------------------------------------------------------------------------
# 5. shuffle_markov_empirical
# ---------------------------------------------------------------------------
def test_shuffle_markov_empirical_preserves_metadata_lengths_and_transitions() -> None:
    # Variable-length corpus with N-bases and full metadata
    rng = np.random.default_rng(10)
    lengths = np.array([15, 0, 3, 500, 2500, 6000, 400, 120] + [300] * 40, dtype=np.int64)
    offsets = np.concatenate(([0], np.cumsum(lengths))).astype(np.int64)
    c_src, _, T_true = generate_markov(1, int(offsets[-1]), order=1, dirichlet_alpha=0.5, seed=21)
    bases = c_src.concat_bases.copy()
    bases[50:60] = BASE_INVALID  # inject Ns
    n_seqs = len(lengths)
    orig = Corpus(
        concat_bases=bases,
        offsets=offsets,
        seq_ids=tuple(f"var_{i}" for i in range(n_seqs)),
        strand_mode="single",
        labels=rng.integers(0, 2, size=n_seqs, dtype=np.int32),
        covariates=rng.normal(size=n_seqs).astype(np.float64),
        strata=rng.integers(0, 3, size=n_seqs, dtype=np.int32),
    )

    shuf = shuffle_markov_empirical(orig, order=1, pseudocount=0.5, seed=99)
    assert np.array_equal(shuf.offsets, orig.offsets)
    assert np.array_equal(shuf.lengths, orig.lengths)
    assert shuf.seq_ids == orig.seq_ids
    assert shuf.strand_mode == orig.strand_mode
    assert np.array_equal(shuf.labels, orig.labels)
    assert np.array_equal(shuf.covariates, orig.covariates)
    assert np.array_equal(shuf.strata, orig.strata)
    assert np.all(shuf.concat_bases < ALPHABET_SIZE)

    # Check empirical 1st-order transitions match original closely
    tab_orig = _count_mask_table(orig, Mask((0, 1)))
    tab_shuf = _count_mask_table(shuf, Mask((0, 1)))
    T_orig = tab_orig / tab_orig.sum(axis=-1, keepdims=True)
    T_shuf = tab_shuf / tab_shuf.sum(axis=-1, keepdims=True)
    assert np.max(np.abs(T_shuf - T_orig)) < 0.03
    assert np.max(np.abs(T_shuf - T_true)) < 0.04

    # Order-0 shuffle preserves base composition
    shuf0 = shuffle_markov_empirical(orig, order=0, pseudocount=0.5, seed=5)
    assert np.array_equal(shuf0.offsets, orig.offsets)
    assert shuf0.seq_ids == orig.seq_ids
    valid_orig = orig.concat_bases[orig.concat_bases < ALPHABET_SIZE]
    p_orig = np.bincount(valid_orig, minlength=4) / len(valid_orig)
    p_shuf0 = np.bincount(shuf0.concat_bases, minlength=4) / shuf0.total_bases
    assert np.allclose(p_shuf0, p_orig, atol=0.02)


# ---------------------------------------------------------------------------
# 6. plant_word enrichment, metadata preservation, and depletion
# ---------------------------------------------------------------------------
def test_plant_word_enrichment_gapped_and_contiguous() -> None:
    base = generate_iid(400, 1000, base_probs=(0.25, 0.25, 0.25, 0.25), seed=10, strand_mode="single")
    labels = np.arange(base.n_seqs, dtype=np.int32) % 2
    strata = np.arange(base.n_seqs, dtype=np.int32) % 3
    cov = np.linspace(0.0, 1.0, base.n_seqs)
    base_meta = Corpus(
        concat_bases=base.concat_bases.copy(),
        offsets=base.offsets.copy(),
        seq_ids=base.seq_ids,
        strand_mode="single",
        labels=labels,
        covariates=cov,
        strata=strata,
    )
    orig_copy = base_meta.concat_bases.copy()

    # Gapped mask enrichment
    mask = Mask((0, 2, 5))
    w_code = str_to_word_code("ACG")
    lam = 0.6
    planted = plant_word(base_meta, mask, w_code, log_fold_lambda=lam, seed=42)

    # Input corpus not mutated; metadata preserved intact
    assert np.array_equal(base_meta.concat_bases, orig_copy)
    assert planted.seq_ids == base_meta.seq_ids
    assert planted.strand_mode == base_meta.strand_mode
    assert np.array_equal(planted.labels, labels)
    assert np.array_equal(planted.strata, strata)
    assert np.array_equal(planted.covariates, cov)

    tab_base = _count_mask_table(base_meta, mask)
    tab_pl = _count_mask_table(planted, mask)
    w_tup = word_code_to_tuple(w_code, mask.order)
    f_base = tab_base[w_tup] / tab_base.sum()
    f_pl = tab_pl[w_tup] / tab_pl.sum()
    expected_fold = np.exp(lam)
    assert np.isclose(f_pl / f_base, expected_fold, rtol=0.08)

    # Verify exact analytical renewal formula matches empirical frequency closely!
    p0 = 0.25 ** mask.order
    rho = p0 * (np.exp(lam) - 1.0) / (1.0 - p0)
    f_exact = _exact_planted_marginal_prob(mask, w_tup, rho, seq_len=1000)
    assert np.isclose(f_pl, f_exact, atol=0.001)

    # Explicit rate mode
    planted_rate = plant_word(base_meta, mask, w_code, rate=0.05, seed=7)
    tab_r = _count_mask_table(planted_rate, mask)
    f_r = tab_r[w_tup] / tab_r.sum()
    f_r_exact = _exact_planted_marginal_prob(mask, w_tup, 0.05, seq_len=1000)
    assert np.isclose(f_r, f_r_exact, atol=0.0015)

    # Negative log_fold_lambda (depletion)
    depleted = plant_word(base_meta, mask, w_code, log_fold_lambda=-0.7, seed=11)
    tab_dep = _count_mask_table(depleted, mask)
    f_dep = tab_dep[w_tup] / tab_dep.sum()
    assert np.isclose(f_dep / f_base, np.exp(-0.7), rtol=0.08)


def test_plant_word_respects_n_mask() -> None:
    c = generate_iid(10, 200, seed=0, strand_mode="single")
    b = c.concat_bases.copy()
    b[50:150] = BASE_INVALID
    c_n = Corpus(concat_bases=b, offsets=c.offsets, seq_ids=c.seq_ids, strand_mode="single")
    out = plant_word(c_n, Mask((0, 1, 2)), str_to_word_code("ACG"), rate=0.2, seed=1)
    assert np.all(out.concat_bases[50:150] == BASE_INVALID)


# ---------------------------------------------------------------------------
# 7. planted_table_expected parity with Proposal Check D
# ---------------------------------------------------------------------------
def test_planted_table_expected_check_d_parity() -> None:
    lam = 0.2
    expected_g21 = {2: 48.80, 3: 36.22, 4: 26.77, 5: 19.81}
    expected_ratio = {2: 0.536, 3: 0.389, 4: 0.284, 5: 0.208}
    for k in (2, 3, 4, 5):
        n = planted_table_expected(k, word_code=0, log_fold_lambda=lam, expected_per_cell=2000.0)
        assert n.shape == (4,) * k
        assert np.isclose(n.sum(), (4 ** k) * 2000.0, rtol=1e-14)
        a = (0,) * k
        m0 = _simple_ipf(n, iters=300)
        mask = np.ones_like(n, dtype=bool)
        mask[a] = False
        m1 = _simple_ipf(n, iters=300, mask=mask)
        m1[a] = n[a]
        g21 = _g2(n, m0) - _g2(n, m1)
        d = float(2.0 * (n[a] * np.log(n[a] / m0[a]) - (n[a] - m0[a])))
        assert np.isclose(g21, expected_g21[k], atol=0.05)
        assert np.isclose(d / g21, expected_ratio[k], atol=0.005)

        if k == 5:
            res = (n - m0) / m0
            by_d: dict[int, list[float]] = {}
            for x in itertools.product(range(4), repeat=k):
                by_d.setdefault(sum(xi != 0 for xi in x), []).append(float(res[x]))
            means = [float(np.mean(by_d[dd])) for dd in range(6)]
            assert np.isclose(means[0], 0.0423, atol=5e-4)
            assert np.isclose(means[1], -0.0162, atol=5e-4)
            assert np.isclose(means[2], 0.0055, atol=5e-4)


# ---------------------------------------------------------------------------
# 8. CpG-depleted, codon-structured, GC mixture, repeats
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("cpg_factor", [0.25, 0.5, 1.0])
def test_generate_cpg_depleted(cpg_factor: float) -> None:
    corpus = generate_cpg_depleted(200, 1000, cpg_factor=cpg_factor, seed=17)
    tab2 = _count_mask_table(corpus, Mask((0, 1)))
    p2 = tab2 / tab2.sum()
    p1 = np.bincount(corpus.concat_bases, minlength=4) / corpus.total_bases
    # Uniform stationary base frequencies
    assert np.allclose(p1, 0.25, atol=0.01)
    # Exact CpG O/E ratio matches cpg_factor
    oe_cg = p2[1, 2] / (p1[1] * p1[2])
    assert np.isclose(oe_cg, cpg_factor, atol=0.025)
    # Strand symmetry: P(CA) == P(TG)
    assert np.isclose(p2[1, 0], p2[3, 2], atol=0.01)


def test_generate_codon_structured_3_periodicity() -> None:
    corpus = generate_codon_structured(200, 999, seed=23)
    seqs = corpus.concat_bases.reshape(200, 999)

    # Zero in-frame stop codons (TAA, TAG, TGA)
    codons = (seqs[:, 0::3].astype(np.int64) << 4) | (seqs[:, 1::3].astype(np.int64) << 2) | seqs[:, 2::3]
    for stop in ("TAA", "TAG", "TGA"):
        assert np.sum(codons == str_to_word_code(stop)) == 0

    # Distinct composition across the 3 codon frames
    f0 = np.bincount(seqs[:, 0::3].ravel(), minlength=4) / seqs[:, 0::3].size
    f1 = np.bincount(seqs[:, 1::3].ravel(), minlength=4) / seqs[:, 1::3].size
    f2 = np.bincount(seqs[:, 2::3].ravel(), minlength=4) / seqs[:, 2::3].size
    assert np.max(np.abs(f0 - f1)) > 0.10
    assert np.max(np.abs(f1 - f2)) > 0.10

    # Strong lag-3 & lag-6 base-identity periodicity: lags 3, 6 exceed non-3-multiple lags 1, 2, 4, 5
    m1 = float(np.mean(seqs[:, :-1] == seqs[:, 1:]))
    m2 = float(np.mean(seqs[:, :-2] == seqs[:, 2:]))
    m3 = float(np.mean(seqs[:, :-3] == seqs[:, 3:]))
    m4 = float(np.mean(seqs[:, :-4] == seqs[:, 4:]))
    m5 = float(np.mean(seqs[:, :-5] == seqs[:, 5:]))
    m6 = float(np.mean(seqs[:, :-6] == seqs[:, 6:]))
    non_mult3_max = max(m1, m2, m4, m5)
    assert m3 > non_mult3_max + 0.004
    assert m6 > non_mult3_max + 0.004
    assert m3 > m2 + 0.02

    # Strong 3-mer structure (far from no-3-way log-linear null)
    tab3 = _count_mask_table(corpus, Mask((0, 1, 2)))
    m0 = _simple_ipf(tab3, iters=200)
    assert _g2(tab3, m0) > 1000.0


def test_generate_gc_mixture_bimodality_and_strata() -> None:
    corpus = generate_gc_mixture(
        1000, 500, gc_probs=(0.3, 0.7), weights=(0.4, 0.6), seed=31
    )
    assert corpus.strata is not None
    assert corpus.strata.shape == (1000,)
    assert set(np.unique(corpus.strata).tolist()) == {0, 1}
    assert np.isclose(np.mean(corpus.strata == 0), 0.4, atol=0.05)

    seqs = corpus.concat_bases.reshape(1000, 500)
    per_seq_gc = np.mean((seqs == 1) | (seqs == 2), axis=1)
    gc0 = per_seq_gc[corpus.strata == 0]
    gc1 = per_seq_gc[corpus.strata == 1]
    assert np.isclose(gc0.mean(), 0.3, atol=0.01)
    assert np.isclose(gc1.mean(), 0.7, atol=0.01)
    # Cleanly bimodal separation
    assert np.percentile(gc0, 99) < 0.42
    assert np.percentile(gc1, 1) > 0.58


def test_generate_with_repeats_tandem_and_interspersed() -> None:
    unit = "ACACAC"
    unit_code = str_to_word_code(unit)
    mask6 = Mask(tuple(range(6)))

    c_tan = generate_with_repeats(
        200, 1000, repeat_unit=unit, repeat_fraction=0.15, mode="tandem", seed=41
    )
    c_int = generate_with_repeats(
        200, 1000, repeat_unit=unit, repeat_fraction=0.15, mode="interspersed", seed=41
    )

    # Count occurrences of the 6-mer 'ACACAC' via sliding window
    def _count_unit_hits(corpus: Corpus) -> tuple[int, int]:
        """Return (total_hits, adjacent_pair_hits_at_offset_6)."""
        total_hits = 0
        adj_hits = 0
        u_arr = np.array([{"A": 0, "C": 1, "G": 2, "T": 3}[ch] for ch in unit], dtype=np.uint8)
        for i in range(corpus.n_seqs):
            s = corpus.seq_view(i)
            n_win = len(s) - 6 + 1
            hit = np.ones(n_win, dtype=bool)
            for j in range(6):
                hit &= s[j : j + n_win] == u_arr[j]
            total_hits += int(hit.sum())
            adj_hits += int(np.sum(hit[:-6] & hit[6:]))
        return total_hits, adj_hits

    tan_hits, tan_adj = _count_unit_hits(c_tan)
    int_hits, int_adj = _count_unit_hits(c_int)

    # Both modes strongly enrich 'ACACAC' (i.i.d. baseline is ~200 * 995 / 4096 ≈ 49 hits)
    assert tan_hits > 10_000
    assert int_hits > 4_500
    # Tandem repeats have far higher adjacent-copy clustering than interspersed repeats
    assert tan_adj / tan_hits > 0.80
    assert int_adj / int_hits < 0.25

    # Check repeat_fraction == 1.0 tiles exact repeat_unit
    c_full = generate_with_repeats(2, 18, repeat_unit="ACG", repeat_fraction=1.0, mode="tandem", seed=0)
    expected_tile = np.tile(np.array([0, 1, 2], dtype=np.uint8), 6)
    assert np.array_equal(c_full.seq_view(0), expected_tile)
    assert np.array_equal(c_full.seq_view(1), expected_tile)
    assert mask6.order == 6 and unit_code >= 0


# ---------------------------------------------------------------------------
# 9. S9 Adversarial Equal-Frequency Contrast
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "mask, word_str, delta, strand_mode",
    [
        # Case 1: i.i.d. composition-matched bg (contiguous r=3, gapped r=3, self-overlap AAA, order-2)
        (Mask((0, 1, 2)), "ACG", 0.6, "single"),
        (Mask((0, 2, 4)), "ACG", 0.6, "single"),
        (Mask((0, 1, 2)), "AAA", 0.6, "single"),
        (Mask((0, 1)), "AC", 0.5, "single"),
        # Case 2: order-1 Markov bg (all 4 bases balanced -> AM-GM blocks i.i.d.!)
        (Mask((0, 1, 2, 3)), "ACGT", 0.7, "single"),
        (Mask((0, 2, 4, 6)), "ACGT", 0.7, "single"),
        # Both-strand mode checks (positive & negative delta, incl. self-conjugate & d_H=1)
        (Mask((0, 1, 2)), "ACG", 0.6, "both"),
        (Mask((0, 1, 2, 3)), "ACGT", 0.7, "both"),
        (Mask((0, 1, 2, 3)), "ACGT", -0.8, "both"),
        (Mask((0, 2, 4, 6)), "ACGT", -0.8, "both"),
        (Mask((0, 1, 2)), "AAT", -0.8, "both"),
        (Mask((0, 1, 2)), "ACG", -0.8, "single"),
    ],
)
def test_generate_equal_freq_contrast_s9(
    mask: Mask,
    word_str: str,
    delta: float,
    strand_mode: str,
) -> None:
    w_code = str_to_word_code(word_str)
    w_tup = word_code_to_tuple(w_code, mask.order)
    n_per_group = 600 if mask.order <= 3 else 1500
    seq_len = 300

    corpus = generate_equal_freq_contrast(
        n_per_group,
        seq_len,
        mask,
        w_code,
        interaction_delta=delta,
        seed=1234,
        strand_mode=strand_mode,  # type: ignore[arg-type]
    )
    assert corpus.labels is not None
    assert corpus.n_seqs == 2 * n_per_group
    bg_idx = np.flatnonzero(corpus.labels == 0)
    fg_idx = np.flatnonzero(corpus.labels == 1)
    assert len(bg_idx) == n_per_group and len(fg_idx) == n_per_group

    both = strand_mode == "both"
    tab_bg = _count_mask_table(corpus, mask, seq_indices=bg_idx, both_strands=both)
    tab_fg = _count_mask_table(corpus, mask, seq_indices=fg_idx, both_strands=both)

    n_bg = float(tab_bg.sum())
    n_fg = float(tab_fg.sum())
    p_bg_w = float(tab_bg[w_tup]) / n_bg
    p_fg_w = float(tab_fg[w_tup]) / n_fg

    # 1. Marginal frequency of (mask, word_code) is EQUAL between bg and fg within sampling noise!
    p_pool = (float(tab_bg[w_tup]) + float(tab_fg[w_tup])) / (n_bg + n_fg)
    # Conservative SE (note both-strand doubles counted windows for same loci -> factor sqrt(2))
    se_diff = np.sqrt(p_pool * (1.0 - p_pool) * (1.0 / n_bg + 1.0 / n_fg)) * (np.sqrt(2.0) if both else 1.0)
    z_rung1 = abs(p_fg_w - p_bg_w) / se_diff
    assert z_rung1 < 3.5, (
        f"Marginal frequencies diverged for mask={mask.positions}, word={word_str}, "
        f"strand={strand_mode}: p_bg={p_bg_w:.6f}, p_fg={p_fg_w:.6f}, z={z_rung1:.2f}"
    )

    # 2. Top-order log-linear interaction: bg ≈ 0, fg matches sign of delta, |u_S(fg) - u_S(bg)| >> 0!
    u_bg = _top_interaction(np.log(tab_bg.astype(np.float64) + 0.5))
    u_fg = _top_interaction(np.log(tab_fg.astype(np.float64) + 0.5))

    # Expected top-order interaction in fg is roughly delta * (3/4)^r (halved for non-self-conj in both-strand)
    u_diff = float(u_fg[w_tup] - u_bg[w_tup])
    assert abs(float(u_bg[w_tup])) < 0.05, f"bg top interaction should be ~0, got {u_bg[w_tup]:.4f}"
    signed_u_diff = u_diff if delta >= 0.0 else -u_diff
    assert signed_u_diff > 0.06, f"Expected strong signed u_S(fg)-u_S(bg) > 0.06, got {u_diff:.4f}"

    # 3. Verify Damask-style C1 joint blanked-fibre contrast G2 >> Rung-1 z^2!
    joint_tab = np.stack([tab_bg, tab_fg], axis=-1).astype(np.float64)
    m0 = _simple_ipf(joint_tab, iters=300)
    blank = np.ones_like(joint_tab, dtype=bool)
    blank[w_tup + (slice(None),)] = False
    if both and mask.is_palindromic:
        rc_code = int(build_rc_word_perm(mask.order)[w_code])
        if rc_code != w_code:
            blank[word_code_to_tuple(rc_code, mask.order) + (slice(None),)] = False
    m1 = _simple_ipf(joint_tab, iters=300, mask=blank)
    m1[~blank] = joint_tab[~blank]
    g2_c1 = _g2(joint_tab, m0) - _g2(joint_tab, m1)
    if both:
        g2_c1 *= 0.5
    assert g2_c1 > 25.0, f"Expected strong C1 contrast G2 > 25, got {g2_c1:.2f}"


# ---------------------------------------------------------------------------
# 10. Input validation edge cases
# ---------------------------------------------------------------------------
def test_validation_errors() -> None:
    with pytest.raises(ValueError):
        generate_iid(-1, 10)
    with pytest.raises(ValueError):
        generate_iid(10, -1)
    with pytest.raises(ValueError):
        generate_iid(10, 10, base_probs=(0.5, 0.5, 0.0))
    with pytest.raises(ValueError):
        generate_iid(10, 10, base_probs=(-0.1, 0.4, 0.4, 0.3))
    with pytest.raises(ValueError):
        generate_markov(10, 10, order=0)
    with pytest.raises(ValueError):
        generate_markov(10, 10, order=2, transition_probs=np.ones((4, 4)))
    with pytest.raises(ValueError):
        generate_cpg_depleted(10, 10, cpg_factor=-0.1)
    with pytest.raises(ValueError):
        generate_gc_mixture(10, 10, gc_probs=(0.3, 1.2), weights=(0.5, 0.5))
    with pytest.raises(ValueError):
        generate_with_repeats(10, 10, mode="invalid")
    with pytest.raises(ValueError):
        generate_with_repeats(10, 10, repeat_fraction=1.5)
    with pytest.raises(ValueError):
        generate_with_repeats(10, 10, repeat_unit="ACXZ")
    with pytest.raises(ValueError):
        planted_table_expected(0, 0, 0.2)
    with pytest.raises(ValueError):
        planted_table_expected(3, 0, 0.2, expected_per_cell=0.0)
    c = generate_iid(5, 20, seed=0)
    with pytest.raises(ValueError):
        plant_word(c, Mask((0, 1, 2, 3)), 0, rate=0.5)  # > 1/span = 0.25
    with pytest.raises(ValueError):
        generate_equal_freq_contrast(10, 2, Mask((0, 1, 2)), 0)  # seq_len < span
