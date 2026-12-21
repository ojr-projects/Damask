"""Unit, mathematical-invariant, edge-case, and C++/Python parity tests for damask.fibre."""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from scipy.stats import fisher_exact

from damask import _core
from damask.fibre import (
    collapse_2r,
    exact_fibre_1d,
    exact_fibre_batch,
    wald_2r,
)
from damask.masks import tuple_to_word_code, word_code_to_tuple


# ---------------------------------------------------------------------------
# Independent brute-force reference helpers (test-only oracles)
# ---------------------------------------------------------------------------
def _brute_collapse_2r(counts: np.ndarray, word_code: int) -> np.ndarray:
    """Brute-force itertools.product oracle for collapse_2r."""
    if all(s == 4 for s in counts.shape):
        r = counts.ndim
        is_contrast = False
        out = np.zeros((2,) * r, dtype=np.int64 if np.issubdtype(counts.dtype, np.integer) else np.float64)
    else:
        r = counts.ndim - 1
        is_contrast = True
        out = np.zeros(
            (2,) * r + (2,),
            dtype=np.int64 if np.issubdtype(counts.dtype, np.integer) else np.float64,
        )
    word = word_code_to_tuple(word_code, r)
    for x in itertools.product(range(4), repeat=r):
        idx = tuple(int(x[j] == word[j]) for j in range(r))
        if is_contrast:
            out[idx + (0,)] += counts[x + (0,)]
            out[idx + (1,)] += counts[x + (1,)]
        else:
            out[idx] += counts[x]
    return out


def _brute_exact_fibre_1d(
    table_2r: np.ndarray,
    *,
    alternative: str = "two-sided",
    two_sided_method: str = "minlike",
    mid_p: bool = False,
    compute_tarone_pmin: bool = True,
) -> dict[str, float | int]:
    """Full-enumeration brute-force oracle for small/moderate 1D fibres."""
    d = table_2r.ndim
    tbl = np.asarray(table_2r, dtype=np.int64)
    indices = list(itertools.product((0, 1), repeat=d))
    signs = [1 if ((d - sum(idx)) % 2 == 0) else -1 for idx in indices]
    vals = [int(tbl[idx]) for idx in indices]

    t_min = max(-v for v, s in zip(vals, signs) if s == 1)
    t_max = min(v for v, s in zip(vals, signs) if s == -1)

    ts = list(range(t_min, t_max + 1))
    log_ws = [
        -sum(math.lgamma(v + s * t + 1.0) for v, s in zip(vals, signs))
        for t in ts
    ]
    max_lw = max(log_ws)
    weights = [math.exp(lw - max_lw) for lw in log_ws]
    z = sum(weights)
    log_z = max_lw + math.log(z)
    probs = [w / z for w in weights]

    obs_idx = ts.index(0)
    log_p_obs = log_ws[obs_idx] - log_z

    def eval_at(k: int) -> float:
        if alternative == "greater":
            tail = sum(probs[j] for j in range(k, len(ts)))
            return tail - 0.5 * probs[k] if mid_p else tail
        if alternative == "less":
            tail = sum(probs[j] for j in range(0, k + 1))
            return tail - 0.5 * probs[k] if mid_p else tail
        if two_sided_method == "doubled":
            pg = sum(probs[j] for j in range(k, len(ts))) - (0.5 * probs[k] if mid_p else 0.0)
            pl = sum(probs[j] for j in range(0, k + 1)) - (0.5 * probs[k] if mid_p else 0.0)
            return min(1.0, 2.0 * min(pg, pl))
        # minlike with tie tolerance 1e-12
        lw_k = log_ws[k]
        if mid_p:
            p_lt = sum(probs[j] for j in range(len(ts)) if log_ws[j] < lw_k - 1e-12)
            p_eq = sum(probs[j] for j in range(len(ts)) if abs(log_ws[j] - lw_k) <= 1e-12)
            return min(1.0, p_lt + 0.5 * p_eq)
        return min(1.0, sum(probs[j] for j in range(len(ts)) if log_ws[j] <= lw_k + 1e-12))

    p_val = eval_at(obs_idx)
    if compute_tarone_pmin:
        p_min = min(eval_at(0), eval_at(len(ts) - 1))
    else:
        p_min = float("nan")

    # Any global mode has log_w == max_lw (there may be 2 adjacent tied modes).
    mode_candidates = [ts[j] for j, lw in enumerate(log_ws) if abs(lw - max_lw) <= 1e-12]
    return {
        "p_value": p_val,
        "p_min_tarone": p_min,
        "t_min": t_min,
        "t_max": t_max,
        "mode_candidates": mode_candidates,
        "log_p_obs": log_p_obs,
    }


# ---------------------------------------------------------------------------
# 1. collapse_2r tests
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("r", [2, 3, 4])
def test_collapse_2r_background_parity_against_brute_force(r: int) -> None:
    rng = np.random.default_rng(100 + r)
    counts = rng.integers(0, 500, size=(4,) * r, dtype=np.int64)
    n_words = 4**r
    test_codes = sorted({0, 1, n_words // 3, n_words // 2, n_words - 2, n_words - 1})
    for code in test_codes:
        got = collapse_2r(counts, code)
        exp = _brute_collapse_2r(counts, code)
        assert got.shape == (2,) * r
        assert got.dtype == np.int64
        np.testing.assert_array_equal(got, exp)
        assert int(got.sum()) == int(counts.sum())
        # Cell (1, ..., 1) must equal the exact target word count.
        word = word_code_to_tuple(code, r)
        assert int(got[(1,) * r]) == int(counts[word])


@pytest.mark.parametrize("r", [1, 2, 3])
def test_collapse_2r_contrast_parity_against_brute_force(r: int) -> None:
    rng = np.random.default_rng(200 + r)
    counts = rng.integers(0, 400, size=(4,) * r + (2,), dtype=np.int64)
    n_words = 4**r
    test_codes = sorted({0, n_words // 2, n_words - 1, int(rng.integers(0, n_words))})
    for code in test_codes:
        got = collapse_2r(counts, code)
        exp = _brute_collapse_2r(counts, code)
        assert got.shape == (2,) * r + (2,)
        assert got.dtype == np.int64
        np.testing.assert_array_equal(got, exp)
        assert int(got[..., 0].sum()) == int(counts[..., 0].sum())
        assert int(got[..., 1].sum()) == int(counts[..., 1].sum())
        word = word_code_to_tuple(code, r)
        assert int(got[(1,) * r + (0,)]) == int(counts[word + (0,)])
        assert int(got[(1,) * r + (1,)]) == int(counts[word + (1,)])


def test_collapse_2r_float_probabilities_and_validation() -> None:
    rng = np.random.default_rng(7)
    probs = rng.dirichlet(np.ones(64)).reshape(4, 4, 4)
    got = collapse_2r(probs, tuple_to_word_code((1, 2, 0)))
    exp = _brute_collapse_2r(probs, tuple_to_word_code((1, 2, 0)))
    assert got.dtype == np.float64
    np.testing.assert_allclose(got, exp, atol=1e-15, rtol=1e-15)

    with pytest.raises(ValueError):
        collapse_2r(np.zeros((4, 3)), 0)
    with pytest.raises(ValueError):
        collapse_2r(np.zeros((4, 4, 3)), 0)
    with pytest.raises(ValueError):
        collapse_2r(np.zeros((4, 4)), -1)
    with pytest.raises(ValueError):
        collapse_2r(np.zeros((4, 4)), 16)
    with pytest.raises(TypeError):
        collapse_2r(np.zeros((4, 4)), True)
    with pytest.raises(ValueError):
        collapse_2r(np.full((4, 4), -1), 0)


# ---------------------------------------------------------------------------
# 2. wald_2r tests
# ---------------------------------------------------------------------------
def test_wald_2r_matches_claim_check_a_and_d() -> None:
    # Claim Check A: CpG pairwise-only 4^3 table
    A, C, G, T = 0, 1, 2, 3
    logp = np.zeros((4, 4, 4))
    for x in itertools.product(range(4), repeat=3):
        v = 0.0
        if x[0] == C and x[1] == G:
            v += math.log(0.25)
        if x[1] == C and x[2] == G:
            v += math.log(0.25)
        if x[0] == C and x[2] == G:
            v += math.log(0.6)
        logp[x] = v
    p = np.exp(logp)
    p /= p.sum()

    for word, exp_u in [((A, T, A), -0.0101), ((C, G, A), 0.0276), ((C, C, G), 0.0)]:
        tbl = collapse_2r(p, tuple_to_word_code(word))
        u_hat, se, z_score, p_val = wald_2r(tbl)
        assert math.isclose(u_hat, exp_u, abs_tol=5e-4)
        assert se > 0.0 and math.isfinite(se)
        assert math.isclose(z_score, u_hat / se, rel_tol=1e-14)
        assert 0.0 <= p_val <= 1.0

    # Claim Check D: single-word spike z^2 for r=2..5
    expected_z2 = {2: 49.43, 3: 36.42, 4: 26.83, 5: 19.83}
    for r, exp_z2 in expected_z2.items():
        n = np.ones((4,) * r)
        n[(0,) * r] *= math.exp(0.2)
        n = n / n.sum() * (4**r * 2000.0)
        tbl = collapse_2r(n, 0)
        u_hat, se, z_score, p_val = wald_2r(tbl)
        assert u_hat > 0.0
        assert z_score > 0.0
        assert math.isclose(z_score**2, exp_z2, abs_tol=0.05)
        assert 0.0 < p_val < 1e-4


def test_wald_2r_zero_cells_and_pseudocount() -> None:
    # Zero only in -1 cells -> u_hat = +inf
    u, se, z, p = wald_2r(np.array([[10, 0], [0, 10]]))
    assert math.isinf(u) and u > 0
    assert math.isinf(se)
    assert math.isnan(z) and math.isnan(p)

    # Zero only in +1 cells -> u_hat = -inf
    u, se, z, p = wald_2r(np.array([[0, 10], [10, 0]]))
    assert math.isinf(u) and u < 0
    assert math.isinf(se)
    assert math.isnan(z) and math.isnan(p)

    # Zeros in both signs -> u_hat = nan
    u, se, z, p = wald_2r(np.array([[0, 0], [10, 10]]))
    assert math.isnan(u) and math.isinf(se) and math.isnan(z) and math.isnan(p)

    # With Haldane-Anscombe pseudocount=0.5 -> finite positive z
    u, se, z, p = wald_2r(np.array([[10, 0], [0, 10]]), pseudocount=0.5)
    assert math.isfinite(u) and u > 0
    assert math.isfinite(se) and se > 0
    assert z > 0 and 0.0 < p < 1e-2


# ---------------------------------------------------------------------------
# 3. exact_fibre_1d vs scipy.stats.fisher_exact at d = 2
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "table",
    [
        [[0, 0], [0, 0]],
        [[5, 0], [0, 0]],
        [[1, 0], [0, 1]],
        [[8, 2], [1, 5]],
        [[1, 9], [11, 3]],
        [[12, 8], [8, 12]],
        [[0, 10], [10, 0]],
        [[15, 0], [0, 15]],
        [[40, 10], [15, 35]],
        [[250, 220], [190, 310]],
        [[1200, 1150], [1180, 1250]],
    ],
)
@pytest.mark.parametrize("alternative", ["two-sided", "greater", "less"])
def test_exact_fibre_d2_matches_scipy_fisher_exact(
    table: list[list[int]], alternative: str
) -> None:
    arr = np.array(table, dtype=np.int64)
    res = exact_fibre_1d(arr, alternative=alternative, two_sided_method="minlike", use_cpp=False)
    ref = fisher_exact(arr, alternative=alternative).pvalue
    assert math.isclose(res["p_value"], ref, rel_tol=1e-11, abs_tol=1e-12), (
        f"Mismatch on {table} ({alternative}): got {res['p_value']} vs scipy {ref}"
    )
    assert res["p_min_tarone"] <= res["p_value"] + 1e-15
    assert res["t_min"] <= 0 <= res["t_max"]
    assert res["t_min"] <= res["t_mode"] <= res["t_max"]
    assert res["log_p_obs"] <= 1e-15


def test_exact_fibre_d2_doubled_and_float_integer_input() -> None:
    arr = np.array([[18.0, 7.0], [11.0, 29.0]], dtype=np.float64)
    r_g = exact_fibre_1d(arr, alternative="greater", use_cpp=False)
    r_l = exact_fibre_1d(arr, alternative="less", use_cpp=False)
    r_d = exact_fibre_1d(arr, alternative="two-sided", two_sided_method="doubled", use_cpp=False)
    assert math.isclose(r_d["p_value"], min(1.0, 2.0 * min(r_g["p_value"], r_l["p_value"])), rel_tol=1e-14)
    assert math.isclose(
        r_d["p_min_tarone"],
        min(1.0, 2.0 * min(r_g["p_min_tarone"], r_l["p_min_tarone"])),
        rel_tol=1e-14,
    )

    with pytest.raises(ValueError):
        exact_fibre_1d(np.array([[1.5, 2.0], [3.0, 4.0]]))
    with pytest.raises(ValueError):
        exact_fibre_1d(np.array([[-1, 2], [3, 4]]))


# ---------------------------------------------------------------------------
# 4. Brute-force enumeration parity at d = 3 (2^3 and 2^2 x 2) and d = 4
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "alternative,two_sided_method,mid_p",
    [
        ("two-sided", "minlike", False),
        ("two-sided", "doubled", False),
        ("greater", "minlike", False),
        ("less", "minlike", False),
        ("two-sided", "minlike", True),
        ("two-sided", "doubled", True),
        ("greater", "minlike", True),
        ("less", "minlike", True),
    ],
)
def test_exact_fibre_d3_and_contrast_2x2x2_vs_brute_force(
    alternative: str, two_sided_method: str, mid_p: bool
) -> None:
    rng = np.random.default_rng(303)
    compute_tarone = not mid_p

    # Mix of random 2^3 tables, sparse zero-cell tables, and collapsed (4,4,2) contrast tables
    tables: list[np.ndarray] = [
        rng.integers(0, 25, size=(2, 2, 2), dtype=np.int64) for _ in range(12)
    ]
    # Add collapsed binary contrast 2^2 x 2 tables
    for _ in range(6):
        c_full = rng.integers(0, 8, size=(4, 4, 2), dtype=np.int64)
        tables.append(collapse_2r(c_full, int(rng.integers(0, 16))))
    # Add degenerate & boundary-zero 2^3 tables
    tables.append(np.zeros((2, 2, 2), dtype=np.int64))
    z_tbl = np.array([[[0, 5], [3, 0]], [[4, 1], [2, 6]]], dtype=np.int64)
    tables.append(z_tbl)

    for tbl in tables:
        got = exact_fibre_1d(
            tbl,
            alternative=alternative,
            two_sided_method=two_sided_method,
            mid_p=mid_p,
            compute_tarone_pmin=compute_tarone,
            use_cpp=False,
        )
        ref = _brute_exact_fibre_1d(
            tbl,
            alternative=alternative,
            two_sided_method=two_sided_method,
            mid_p=mid_p,
            compute_tarone_pmin=compute_tarone,
        )
        assert got["t_min"] == ref["t_min"]
        assert got["t_max"] == ref["t_max"]
        assert got["t_mode"] in ref["mode_candidates"]
        assert math.isclose(got["log_p_obs"], ref["log_p_obs"], rel_tol=1e-11, abs_tol=1e-12)
        assert math.isclose(got["p_value"], ref["p_value"], rel_tol=1e-11, abs_tol=1e-12)
        if compute_tarone:
            assert math.isclose(got["p_min_tarone"], ref["p_min_tarone"], rel_tol=1e-11, abs_tol=1e-12)
            assert got["p_min_tarone"] <= got["p_value"] + 1e-15
        else:
            assert math.isnan(got["p_min_tarone"])


def test_exact_fibre_d4_and_d5_vs_brute_force() -> None:
    rng = np.random.default_rng(405)
    for d in (4, 5):
        for _ in range(5):
            tbl = rng.integers(0, 15, size=(2,) * d, dtype=np.int64)
            got = exact_fibre_1d(tbl, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
            ref = _brute_exact_fibre_1d(tbl, alternative="two-sided", two_sided_method="minlike")
            assert got["t_min"] == ref["t_min"]
            assert got["t_max"] == ref["t_max"]
            assert got["t_mode"] in ref["mode_candidates"]
            assert math.isclose(got["p_value"], ref["p_value"], rel_tol=1e-11, abs_tol=1e-12)
            assert math.isclose(got["p_min_tarone"], ref["p_min_tarone"], rel_tol=1e-11, abs_tol=1e-12)


# ---------------------------------------------------------------------------
# 5. Symmetric tie test (Carbon [IMPORTANT-6]: never drop opposite tail!)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("n_base,shift", [(10, 4), (50, 15), (500, 40), (10_000, 150), (2_500_000, 3_000)])
def test_symmetric_fibre_minlike_never_drops_opposite_tail(n_base: int, shift: int) -> None:
    # Perfectly symmetric 2x2 fibre centered at n_base: t_obs = 0 is at +shift from t_mode = -shift.
    tbl_d2 = np.array(
        [[n_base + shift, n_base - shift], [n_base - shift, n_base + shift]],
        dtype=np.int64,
    )
    res_g = exact_fibre_1d(tbl_d2, alternative="greater", use_cpp=False)
    res_2 = exact_fibre_1d(tbl_d2, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
    assert res_2["t_mode"] == -shift
    assert math.isclose(res_2["p_value"], min(1.0, 2.0 * res_g["p_value"]), rel_tol=1e-11, abs_tol=1e-15)
    # Endpoints t_min and t_max are also symmetric, so minlike p_min_tarone == 2 * P(t_max).
    assert math.isclose(
        res_2["p_min_tarone"],
        min(1.0, 2.0 * res_g["p_min_tarone"]),
        rel_tol=1e-11,
        abs_tol=1e-300,
    )

    # Perfectly symmetric 2x2x2 fibre centered at n_base (all +1 cells = n_base + shift, -1 cells = n_base - shift)
    tbl_d3 = np.empty((2, 2, 2), dtype=np.int64)
    for idx in itertools.product((0, 1), repeat=3):
        s = 1 if ((3 - sum(idx)) % 2 == 0) else -1
        tbl_d3[idx] = n_base + s * shift
    r3_g = exact_fibre_1d(tbl_d3, alternative="greater", use_cpp=False)
    r3_2 = exact_fibre_1d(tbl_d3, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
    assert r3_2["t_mode"] == -shift
    assert math.isclose(r3_2["p_value"], min(1.0, 2.0 * r3_g["p_value"]), rel_tol=1e-11, abs_tol=1e-15)


def test_tied_mode_exact_and_mid_p() -> None:
    # [[1, 2], [2, 1]] has fibre t in [-1, 2] with exact probabilities [1/20, 9/20, 9/20, 1/20]
    tbl = np.array([[1, 2], [2, 1]], dtype=np.int64)
    r_exact = exact_fibre_1d(tbl, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
    r_mid = exact_fibre_1d(
        tbl,
        alternative="two-sided",
        two_sided_method="minlike",
        mid_p=True,
        compute_tarone_pmin=False,
        use_cpp=False,
    )
    assert math.isclose(r_exact["p_value"], 1.0, abs_tol=1e-15)
    assert math.isclose(r_exact["p_min_tarone"], 0.1, abs_tol=1e-15)
    assert math.isclose(r_mid["p_value"], 0.55, abs_tol=1e-15)
    assert math.isnan(r_mid["p_min_tarone"])


# ---------------------------------------------------------------------------
# 6. Extreme large-N (N = 10^7 and 10^8) stability & mode-centered truncation
# ---------------------------------------------------------------------------
def test_extreme_large_n_stability_near_null_and_deep_tail() -> None:
    from decimal import Decimal, localcontext

    # Case A: N = 10^7 near null (moderate z ~ 2.53) at d = 2
    n_base = 2_500_000
    shift = 2_000
    tbl_mod = np.array(
        [[n_base + shift, n_base - shift], [n_base - shift, n_base + shift]],
        dtype=np.int64,
    )
    res_mod = exact_fibre_1d(tbl_mod, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
    ref_mod = fisher_exact(tbl_mod, alternative="two-sided").pvalue
    _, _, _, p_wald = wald_2r(tbl_mod)

    # Independent 50-digit Decimal oracle (avoids SciPy's ~7e-10 lgamma cancellation at N=10^7)
    with localcontext() as ctx:
        ctx.prec = 50
        w = Decimal(1)
        s_total = Decimal(1)
        s_tail = Decimal(0)
        for k in range(0, 15_000):
            num = Decimal(n_base - k)
            den = Decimal(n_base + k + 1)
            w = w * (num * num) / (den * den)
            s_total += Decimal(2) * w
            if k + 1 >= shift:
                s_tail += Decimal(2) * w
            if w < Decimal("1e-30"):
                break
        exact_dec_p = float(s_tail / s_total)

    assert math.isfinite(res_mod["log_p_obs"]) and res_mod["log_p_obs"] < 0.0
    assert math.isclose(res_mod["p_value"], exact_dec_p, rel_tol=1e-13)
    assert math.isclose(res_mod["p_value"], ref_mod, rel_tol=1e-8)
    # Discrete exact vs continuous Wald differs by O(0.5 / sigma) continuity correction (~0.18%)
    assert math.isclose(res_mod["p_value"], p_wald, rel_tol=3e-3)
    assert res_mod["p_min_tarone"] <= res_mod["p_value"] + 1e-15

    # Case B: N = 10^7 deep tail (z ~ 15.8, t_obs far outside mode-centered 1e-16 window!)
    shift_deep = 12_500
    tbl_deep = np.array(
        [[n_base + shift_deep, n_base - shift_deep], [n_base - shift_deep, n_base + shift_deep]],
        dtype=np.int64,
    )
    res_deep = exact_fibre_1d(tbl_deep, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
    ref_deep = fisher_exact(tbl_deep, alternative="two-sided").pvalue
    assert math.isfinite(res_deep["log_p_obs"]) and res_deep["log_p_obs"] < -100.0
    assert res_deep["p_value"] > 0.0  # Must NOT prematurely underflow to 0.0!
    assert math.isclose(res_deep["p_value"], ref_deep, rel_tol=1e-7)
    assert res_deep["p_min_tarone"] <= res_deep["p_value"] + 1e-15

    # Case C: N = 10^7 at d = 3 (8 cells ~ 1.25e6 each)
    n3 = 1_250_000
    tbl_d3 = np.full((2, 2, 2), n3, dtype=np.int64)
    for idx in itertools.product((0, 1), repeat=3):
        s = 1 if ((3 - sum(idx)) % 2 == 0) else -1
        tbl_d3[idx] += s * 1_500
    res_d3 = exact_fibre_1d(tbl_d3, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
    res_d3_mid = exact_fibre_1d(
        tbl_d3,
        alternative="two-sided",
        two_sided_method="minlike",
        mid_p=True,
        compute_tarone_pmin=False,
        use_cpp=False,
    )
    _, _, _, p_wald_d3 = wald_2r(tbl_d3)
    assert math.isfinite(res_d3["log_p_obs"]) and res_d3["log_p_obs"] < 0.0
    # Discrete exact vs continuous Wald has O(0.5 * z / sigma) ~ 0.5% continuity offset; mid-p removes it
    assert math.isclose(res_d3["p_value"], p_wald_d3, rel_tol=1e-2)
    assert math.isclose(res_d3_mid["p_value"], p_wald_d3, rel_tol=1e-3)
    assert res_d3["p_min_tarone"] <= res_d3["p_value"] + 1e-15


def test_mixed_tiny_and_huge_deep_tail_precision() -> None:
    """Regression for [MINOR-3]: mixed tiny (<30) and huge (10^9) counts retain full precision."""
    from decimal import Decimal, localcontext

    def _decimal_exact_fibre(tbl: np.ndarray, t_mode_hint: int) -> tuple[float, float]:
        """Exact 60-digit Decimal oracle anchored near t_mode (avoids O(10^9) full-fibre loops)."""
        d = tbl.ndim
        indices = list(itertools.product((0, 1), repeat=d))
        signs = [1 if ((d - sum(idx)) % 2 == 0) else -1 for idx in indices]
        vals = [int(tbl[idx]) for idx in indices]
        t_min = max(-v for v, s in zip(vals, signs) if s == 1)
        t_max = min(v for v, s in zip(vals, signs) if s == -1)

        def step_log_r(t: int) -> Decimal:
            acc = Decimal(0)
            for v, s in zip(vals, signs):
                if s == -1:
                    acc += Decimal(v - t).ln()
                else:
                    acc -= Decimal(v + t + 1).ln()
            return acc

        with localcontext() as ctx:
            ctx.prec = 60
            # First reach t = 0 from t_mode_hint so we know obs_dlw accurately
            dlw_map: dict[int, Decimal] = {t_mode_hint: Decimal(0)}
            cur = Decimal(0)
            t = t_mode_hint
            while t < 0:
                cur += step_log_r(t)
                t += 1
                dlw_map[t] = cur
            cur = Decimal(0)
            t = t_mode_hint
            while t > 0:
                cur -= step_log_r(t - 1)
                t -= 1
                dlw_map[t] = cur
            obs_dlw = dlw_map[0]
            tail_cutoff = min(Decimal("-100"), obs_dlw - Decimal("60"))

            # Now expand both sides until well below tail_cutoff
            t = max(dlw_map)
            cur = dlw_map[t]
            while t < t_max and cur >= tail_cutoff:
                cur += step_log_r(t)
                t += 1
                dlw_map[t] = cur
            t = min(dlw_map)
            cur = dlw_map[t]
            while t > t_min and cur >= tail_cutoff:
                cur -= step_log_r(t - 1)
                t -= 1
                dlw_map[t] = cur
            max_dlw = max(dlw_map.values())
            ws = {k: (x - max_dlw).exp() for k, x in dlw_map.items()}
            z = sum(ws.values())
            obs_dlw = dlw_map[0]
            log_p_obs = float((obs_dlw - max_dlw) - z.ln())
            p_two = float(
                sum(w for k, w in ws.items() if dlw_map[k] <= obs_dlw + Decimal("1e-12")) / z
            )
            return p_two, log_p_obs

    mixed_tables = [
        # Verifier-p1 exact adversarial case and its row/col permutations (width 502):
        np.array([[10**9, 2 * 10**9], [2, 500]], dtype=np.int64),
        np.array([[10**9, 2], [2 * 10**9, 500]], dtype=np.int64),
        # Unpaired huge-pos + tiny-neg (tests single-cell Stirling + tiny LUT, width 102):
        np.array([[10**9, 2], [3, 100]], dtype=np.int64),
        # Mixed tiny (<30) and 10^9 counts at d = 3 (2^3 table, width 12):
        np.array([[[2 * 10**9, 10**9], [500, 2]], [[10, 10**8], [10**8, 300]]], dtype=np.int64),
    ]
    for tbl in mixed_tables:
        res_py = exact_fibre_1d(tbl, alternative="two-sided", two_sided_method="minlike", use_cpp=False)
        p_ref, log_p_ref = _decimal_exact_fibre(tbl, int(res_py["t_mode"]))
        assert math.isclose(res_py["log_p_obs"], log_p_ref, rel_tol=1e-12, abs_tol=1e-12)
        if p_ref > 1e-300:
            assert math.isclose(res_py["p_value"], p_ref, rel_tol=1e-12, abs_tol=1e-300)
        assert res_py["p_min_tarone"] <= res_py["p_value"] + 1e-15


# ---------------------------------------------------------------------------
# 7. Tarone p_min_tarone <= p_value invariant across 500 random tables + tightness
# ---------------------------------------------------------------------------
def test_tarone_pmin_invariant_and_tightness_500_random_tables() -> None:
    rng = np.random.default_rng(500)
    rules = [
        ("two-sided", "minlike"),
        ("two-sided", "doubled"),
        ("greater", "minlike"),
        ("less", "minlike"),
    ]
    for i in range(500):
        d = int(rng.choice([2, 3, 4, 5]))
        # Vary scale from very sparse (0..3) to medium (0..500) and skewed
        regime = i % 4
        if regime == 0:
            tbl = rng.integers(0, 4, size=(2,) * d, dtype=np.int64)
        elif regime == 1:
            tbl = rng.integers(0, 30, size=(2,) * d, dtype=np.int64)
        elif regime == 2:
            tbl = rng.integers(0, 400, size=(2,) * d, dtype=np.int64)
        else:
            tbl = rng.geometric(p=0.15, size=(2,) * d).astype(np.int64) - 1

        alt, ts_method = rules[i % len(rules)]
        res = exact_fibre_1d(
            tbl,
            alternative=alt,
            two_sided_method=ts_method,
            compute_tarone_pmin=True,
            use_cpp=False,
        )
        assert 0.0 <= res["p_value"] <= 1.0
        assert 0.0 <= res["p_min_tarone"] <= 1.0
        assert res["p_min_tarone"] <= res["p_value"] + 1e-15
        assert res["t_min"] <= 0 <= res["t_max"]
        assert res["t_min"] <= res["t_mode"] <= res["t_max"]

        # Verify tightness on the first 40 tables: shifting to endpoints achieves p_min_tarone!
        if i < 40:
            signs = np.empty((2,) * d, dtype=np.int64)
            for idx in itertools.product((0, 1), repeat=d):
                signs[idx] = 1 if ((d - sum(idx)) % 2 == 0) else -1
            tbl_at_min = tbl + signs * res["t_min"]
            tbl_at_max = tbl + signs * res["t_max"]
            p_at_min = exact_fibre_1d(tbl_at_min, alternative=alt, two_sided_method=ts_method, use_cpp=False)["p_value"]
            p_at_max = exact_fibre_1d(tbl_at_max, alternative=alt, two_sided_method=ts_method, use_cpp=False)["p_value"]
            if alt == "greater":
                expected_pmin = p_at_max
            elif alt == "less":
                expected_pmin = p_at_min
            else:
                expected_pmin = min(p_at_min, p_at_max)
            assert math.isclose(res["p_min_tarone"], expected_pmin, rel_tol=1e-11, abs_tol=1e-14)


# ---------------------------------------------------------------------------
# 8. mid_p guard tests
# ---------------------------------------------------------------------------
def test_mid_p_tarone_guard() -> None:
    tbl = np.array([[10, 5], [4, 12]], dtype=np.int64)
    with pytest.raises(ValueError, match="mid_p=True"):
        exact_fibre_1d(tbl, mid_p=True)
    with pytest.raises(ValueError, match="mid_p=True"):
        exact_fibre_1d(tbl, mid_p=True, compute_tarone_pmin=True)

    res_exact = exact_fibre_1d(tbl, mid_p=False, compute_tarone_pmin=True, use_cpp=False)
    res_mid = exact_fibre_1d(tbl, mid_p=True, compute_tarone_pmin=False, use_cpp=False)
    assert math.isnan(res_mid["p_min_tarone"])
    assert 0.0 < res_mid["p_value"] < res_exact["p_value"]

    counts = np.ones((4, 4), dtype=np.int64) * 5
    with pytest.raises(ValueError, match="mid_p=True"):
        exact_fibre_batch(counts, mid_p=True)
    p_vals, p_mins = exact_fibre_batch(counts, mid_p=True, compute_tarone_pmin=False, use_cpp=False)
    assert p_vals.shape == (16,)
    assert np.all(np.isnan(p_mins))


# ---------------------------------------------------------------------------
# 9. exact_fibre_batch tests
# ---------------------------------------------------------------------------
def test_exact_fibre_batch_background_and_contrast() -> None:
    rng = np.random.default_rng(909)
    # Background r=2 (16 words)
    counts_bg = rng.integers(0, 40, size=(4, 4), dtype=np.int64)
    p_all, pmin_all = exact_fibre_batch(counts_bg, use_cpp=False)
    assert p_all.shape == (16,) and p_all.dtype == np.float64
    assert pmin_all.shape == (16,) and pmin_all.dtype == np.float64
    for code in range(16):
        single = exact_fibre_1d(collapse_2r(counts_bg, code), use_cpp=False)
        assert math.isclose(p_all[code], single["p_value"], rel_tol=1e-14, abs_tol=1e-15)
        assert math.isclose(pmin_all[code], single["p_min_tarone"], rel_tol=1e-14, abs_tol=1e-15)

    # Subset of word codes on binary contrast (4, 4, 2) -> 2^2 x 2 (d=3)
    counts_ct = rng.integers(0, 30, size=(4, 4, 2), dtype=np.int64)
    subset = np.array([0, 5, 11, 15], dtype=np.int32)
    p_sub, pmin_sub = exact_fibre_batch(
        counts_ct,
        word_codes=subset,
        alternative="greater",
        use_cpp=False,
    )
    assert p_sub.shape == (4,)
    for i, code in enumerate(subset):
        single = exact_fibre_1d(collapse_2r(counts_ct, int(code)), alternative="greater", use_cpp=False)
        assert math.isclose(p_sub[i], single["p_value"], rel_tol=1e-14, abs_tol=1e-15)
        assert math.isclose(pmin_sub[i], single["p_min_tarone"], rel_tol=1e-14, abs_tol=1e-15)

    # Empty word_codes
    p_empty, pmin_empty = exact_fibre_batch(counts_bg, word_codes=np.array([], dtype=np.int32), use_cpp=False)
    assert p_empty.shape == (0,) and pmin_empty.shape == (0,)


# ---------------------------------------------------------------------------
# 10. Conditional C++-vs-Python (< 1e-10) parity tests
# ---------------------------------------------------------------------------
_HAS_CPP_FIBRE = (
    _core is not None
    and hasattr(_core, "exact_fibre_1d")
    and hasattr(_core, "exact_fibre_batch")
    and hasattr(_core, "collapse_2r")
)


@pytest.mark.skipif(not _HAS_CPP_FIBRE, reason="damask._core fibre kernels not yet wired/built")
def test_cpp_vs_python_exact_fibre_1d_parity() -> None:
    rng = np.random.default_rng(1234)
    cases: list[np.ndarray] = [
        np.zeros((2, 2), dtype=np.int64),
        np.array([[1, 0], [0, 1]], dtype=np.int64),
        np.array([[1, 2], [2, 1]], dtype=np.int64),
        np.array([[2_500_000 + 2_000, 2_500_000 - 2_000], [2_500_000 - 2_000, 2_500_000 + 2_000]], dtype=np.int64),
        np.array([[2_500_000 + 12_500, 2_500_000 - 12_500], [2_500_000 - 12_500, 2_500_000 + 12_500]], dtype=np.int64),
    ]
    for d in (2, 3, 4, 5, 6):
        cases.append(rng.integers(0, 35, size=(2,) * d, dtype=np.int64))
        cases.append(rng.integers(0, 5, size=(2,) * d, dtype=np.int64))

    combos = [
        ("two-sided", "minlike", False, True),
        ("two-sided", "doubled", False, True),
        ("greater", "minlike", False, True),
        ("less", "minlike", False, True),
        ("two-sided", "minlike", True, False),
        ("greater", "minlike", True, False),
    ]
    for tbl in cases:
        for alt, ts_method, mid_p, tarone in combos:
            r_cpp = exact_fibre_1d(
                tbl,
                alternative=alt,
                two_sided_method=ts_method,
                mid_p=mid_p,
                compute_tarone_pmin=tarone,
                use_cpp=True,
            )
            r_py = exact_fibre_1d(
                tbl,
                alternative=alt,
                two_sided_method=ts_method,
                mid_p=mid_p,
                compute_tarone_pmin=tarone,
                use_cpp=False,
            )
            assert r_cpp["t_min"] == r_py["t_min"]
            assert r_cpp["t_max"] == r_py["t_max"]
            assert r_cpp["t_mode"] == r_py["t_mode"]
            assert abs(r_cpp["log_p_obs"] - r_py["log_p_obs"]) < 1e-10
            assert abs(r_cpp["p_value"] - r_py["p_value"]) < 1e-10
            if tarone:
                assert abs(r_cpp["p_min_tarone"] - r_py["p_min_tarone"]) < 1e-10
            else:
                assert math.isnan(r_cpp["p_min_tarone"])


@pytest.mark.skipif(not _HAS_CPP_FIBRE, reason="damask._core fibre kernels not yet wired/built")
def test_cpp_vs_python_exact_fibre_batch_and_collapse_parity() -> None:
    rng = np.random.default_rng(5678)
    for counts in [
        rng.integers(0, 100, size=(4, 4), dtype=np.int64),
        rng.integers(0, 50, size=(4, 4, 4), dtype=np.int64),
        rng.integers(0, 40, size=(4, 4, 2), dtype=np.int64),
        rng.integers(0, 20, size=(4, 4, 4, 2), dtype=np.int64),
    ]:
        p_cpp, pmin_cpp = exact_fibre_batch(counts, use_cpp=True)
        p_py, pmin_py = exact_fibre_batch(counts, use_cpp=False)
        np.testing.assert_allclose(p_cpp, p_py, atol=1e-10, rtol=1e-10)
        np.testing.assert_allclose(pmin_cpp, pmin_py, atol=1e-10, rtol=1e-10)

    # Direct _core.collapse_2r parity check
    c3 = rng.integers(0, 100, size=(4, 4, 4, 2), dtype=np.int64)
    out = np.empty(16, dtype=np.int64)
    for code in (0, 13, 42, 63):
        _core.collapse_2r(np.ascontiguousarray(c3.ravel()), 3, True, code, out)
        np.testing.assert_array_equal(out.reshape((2, 2, 2, 2)), collapse_2r(c3, code))
