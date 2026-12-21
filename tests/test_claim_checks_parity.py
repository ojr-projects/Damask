"""Automated regression tests locking Proposal Appendix A (Checks A–D)."""

from __future__ import annotations

import itertools

import numpy as np


def _ipf(
    n: np.ndarray,
    init: np.ndarray | None = None,
    iters: int = 2000,
    mask: np.ndarray | None = None,
) -> np.ndarray:
    r = n.ndim
    m = np.ones_like(n, dtype=float) if init is None else init.astype(float).copy()
    nn = n.astype(float).copy()
    if mask is not None:
        m = m * mask
        nn = nn * mask
    for _ in range(iters):
        for i in range(r):
            num = nn.sum(axis=i, keepdims=True)
            den = m.sum(axis=i, keepdims=True)
            m = m * np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)
    return m


def _g2(n: np.ndarray, m: np.ndarray) -> float:
    ok = n > 0
    return float(2.0 * np.sum(n[ok] * np.log(n[ok] / m[ok])))


def _top_interaction(logp: np.ndarray) -> np.ndarray:
    u = logp.copy()
    for i in range(u.ndim):
        u = u - u.mean(axis=i, keepdims=True)
    return u


def test_check_a_alphabet_collapse_leak() -> None:
    A, C, G, T = 0, 1, 2, 3
    k = 3
    logp = np.zeros((4,) * k)
    for x in itertools.product(range(4), repeat=k):
        v = 0.0
        if x[0] == C and x[1] == G:
            v += np.log(0.25)
        if x[1] == C and x[2] == G:
            v += np.log(0.25)
        if x[0] == C and x[2] == G:
            v += np.log(0.6)
        logp[x] = v
    p = np.exp(logp)
    p /= p.sum()
    assert np.abs(_top_interaction(np.log(p))).max() < 1e-14

    expected = {
        (A, T, A): (-0.0101, 3.75e7),
        (C, G, A): (+0.0276, 1.39e7),
        (A, C, G): (+0.0276, 1.39e7),
        (C, C, G): (0.0, np.inf),
    }
    for word, (exp_u, exp_n) in expected.items():
        t = np.zeros((2,) * k)
        for x in itertools.product(range(4), repeat=k):
            idx = tuple(int(x[i] == word[i]) for i in range(k))
            t[idx] += p[x]
        u = sum(((-1) ** (k - sum(idx))) * np.log(t[idx]) for idx in itertools.product(range(2), repeat=k))
        se2_unit = sum(1.0 / t[idx] for idx in itertools.product(range(2), repeat=k))
        n_needed = (5.3 ** 2) * se2_unit / (u ** 2) if abs(u) > 1e-12 else np.inf
        assert np.isclose(u, exp_u, atol=5e-4)
        if np.isinf(exp_n):
            assert np.isinf(n_needed)
        else:
            assert np.isclose(n_needed, exp_n, rtol=2e-2)


def test_check_b_and_c_gap_shadows_and_prior_ipf() -> None:
    rng = np.random.default_rng(0)
    T2 = rng.dirichlet(np.ones(4) * 0.7, size=(4, 4))
    M = np.zeros((16, 16))
    for a in range(4):
        for b in range(4):
            for c in range(4):
                M[a * 4 + b, b * 4 + c] = T2[a, b, c]
    w, v = np.linalg.eig(M.T)
    pi = np.real(v[:, np.argmax(np.real(w))])
    pi /= pi.sum()
    pi = pi.reshape(4, 4)
    joint4 = np.einsum("ab,abc,bcd->abcd", pi, T2, T2)

    p124 = joint4.sum(axis=2)
    m124 = _ipf(p124)
    g2_124 = _g2(p124, m124)
    assert np.isclose(g2_124, 0.03289, atol=5e-4)

    p123 = joint4.sum(axis=3)
    m123 = _ipf(p123)
    g2_123 = _g2(p123, m123)
    assert np.isclose(g2_123, 0.39927, atol=5e-4)

    T1 = rng.dirichlet(np.ones(4) * 0.7, size=4)
    w, v = np.linalg.eig(T1.T)
    s = np.real(v[:, np.argmax(np.real(w))])
    s /= s.sum()
    Tsq = T1 @ T1
    p135 = np.einsum("a,ab,bc->abc", s, Tsq, Tsq)
    assert np.abs(_top_interaction(np.log(p135))).max() < 1e-13

    p13 = np.einsum("a,ab->ab", s, Tsq)
    g2_13 = _g2(p13, np.outer(p13.sum(1), p13.sum(0)))
    assert np.isclose(g2_13, 0.13993, atol=5e-4)

    # Check C: prior-initialised IPF preserves top-order interaction
    target = rng.dirichlet(np.ones(64)).reshape(4, 4, 4)
    mq = _ipf(target, init=p124)
    assert np.abs(_top_interaction(np.log(mq)) - _top_interaction(np.log(p124))).max() < 1e-12
    assert max(np.abs(mq.sum(axis=i) - target.sum(axis=i)).max() for i in range(3)) < 1e-13


def test_check_d_single_word_attenuation_and_hamming_shadow() -> None:
    lam = 0.2
    expected_g21 = {2: 48.80, 3: 36.22, 4: 26.77, 5: 19.81}
    expected_ratio = {2: 0.536, 3: 0.389, 4: 0.284, 5: 0.208}
    for k in (2, 3, 4, 5):
        N = 4 ** k * 2000.0
        p = np.ones((4,) * k)
        a = (0,) * k
        p[a] *= np.exp(lam)
        p /= p.sum()
        n = N * p
        m0 = _ipf(n, iters=300)
        mask = np.ones_like(n, dtype=bool)
        mask[a] = False
        m1 = _ipf(n, iters=300, mask=mask)
        m1[a] = n[a]
        g21 = _g2(n, m0) - _g2(n, m1)
        d = float(2.0 * (n[a] * np.log(n[a] / m0[a]) - (n[a] - m0[a])))
        assert np.isclose(g21, expected_g21[k], atol=0.05)
        assert np.isclose(d / g21, expected_ratio[k], atol=0.005)
        assert d <= g21

        if k == 5:
            res = (n - m0) / m0
            by_d: dict[int, list[float]] = {}
            for x in itertools.product(range(4), repeat=k):
                by_d.setdefault(sum(xi != 0 for xi in x), []).append(float(res[x]))
            means = [float(np.mean(by_d[dd])) for dd in range(6)]
            # Alternating sign shadow with ratio ~ -1/3 per mismatch
            assert means[0] > 0.04 and means[1] < -0.015 and means[2] > 0.005 and means[3] < -0.001
            assert np.isclose(means[1] / means[0], -0.38, atol=0.05)
            assert np.isclose(means[2] / means[1], -0.34, atol=0.05)
