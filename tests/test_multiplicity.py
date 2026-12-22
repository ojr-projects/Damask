"""Comprehensive unit, edge-case, and Monte Carlo tests for damask.multiplicity."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats as scipy_stats

from damask.fibre import exact_fibre_1d
from damask.multiplicity import (
    bh_adjust,
    holm_adjust,
    order_budget_holm,
    tarone_fwer,
    westfall_young_max_t,
)
from damask.types import MaxTAccumulator, MultiplicitySummary


# ===========================================================================
# 1. Holm step-down FWER adjustment
# ===========================================================================
class TestHolmAdjust:
    def test_hand_verified_unsorted_and_monotone(self) -> None:
        # Unsorted p-values; sorted order is [0.005, 0.015, 0.02, 0.04, 0.5]
        # Multipliers: [5, 4, 3, 2, 1]
        # Raw products: [0.025, 0.060, 0.060, 0.080, 0.500]
        # Cummax:       [0.025, 0.060, 0.060, 0.080, 0.500]
        # At alpha=0.05: only 0.005 rejected (k*=1), cutoff = 0.05 / (5 - 1) = 0.0125
        p = np.array([0.04, 0.005, 0.5, 0.02, 0.015])
        p_adj, rej, summary = holm_adjust(p, alpha=0.05)

        expected_adj = np.array([0.08, 0.025, 0.5, 0.06, 0.06])
        expected_rej = np.array([False, True, False, False, False])
        np.testing.assert_allclose(p_adj, expected_adj, rtol=0, atol=1e-15)
        np.testing.assert_array_equal(rej, expected_rej)
        assert isinstance(summary, MultiplicitySummary)
        assert summary.family_size_raw == 5
        assert summary.family_size_tarone is None
        assert summary.bonferroni_p == pytest.approx(0.05 / 5)
        assert summary.holm_cutoff_p == pytest.approx(0.05 / 4)
        assert summary.bh_cutoff_p is None
        assert summary.order_budgets is None

    def test_step_down_cummax_monotonicity_and_ties(self) -> None:
        # Sorted: [0.01, 0.011, 0.011, 0.012]
        # Mults:  [4,    3,     2,     1    ]
        # Raw:    [0.04, 0.033, 0.022, 0.012]
        # Cummax: [0.04, 0.04,  0.04,  0.04 ] -> all 4 rejected at alpha=0.05!
        p = np.array([0.011, 0.012, 0.01, 0.011])
        p_adj, rej, summary = holm_adjust(p, alpha=0.05)

        np.testing.assert_allclose(p_adj, np.full(4, 0.04), atol=1e-15)
        np.testing.assert_array_equal(rej, np.ones(4, dtype=bool))
        # Tied inputs must receive identical adjusted p-values
        assert p_adj[0] == p_adj[3]
        assert summary.holm_cutoff_p == pytest.approx(0.05)

    def test_cutoff_exact_separation_all_regimes(self) -> None:
        rng = np.random.default_rng(123)
        for p in [
            np.array([0.2, 0.3, 0.4, 0.5]),        # k* = 0
            np.array([0.001, 0.016, 0.03, 0.5]),   # 0 < k* < m
            np.array([0.001, 0.01, 0.02, 0.04]),   # k* = m
            rng.uniform(0, 1, size=50),
        ]:
            _, rej, summary = holm_adjust(p, alpha=0.05)
            np.testing.assert_array_equal(rej, p <= summary.holm_cutoff_p)

    def test_nan_empty_single_and_boundaries(self) -> None:
        # NaN preserved and excluded from denominator
        p = np.array([np.nan, 0.02, np.nan, 0.005])
        p_adj, rej, summary = holm_adjust(p, alpha=0.05)
        assert np.isnan(p_adj[0]) and np.isnan(p_adj[2])
        assert not rej[0] and not rej[2]
        assert summary.family_size_raw == 2
        # Sorted valid: [0.005, 0.02] -> mults [2, 1] -> [0.01, 0.02]
        np.testing.assert_allclose(p_adj[[1, 3]], [0.02, 0.01], atol=1e-15)
        np.testing.assert_array_equal(rej[[1, 3]], [True, True])

        # Empty array
        p_adj_e, rej_e, sum_e = holm_adjust(np.array([]), alpha=0.05)
        assert p_adj_e.shape == (0,) and p_adj_e.dtype == np.float64
        assert rej_e.shape == (0,) and rej_e.dtype == bool
        assert sum_e.family_size_raw == 0
        assert sum_e.bonferroni_p == pytest.approx(0.05)
        assert sum_e.holm_cutoff_p == pytest.approx(0.05)

        # All-NaN array
        p_adj_n, rej_n, sum_n = holm_adjust(np.array([np.nan, np.nan]), alpha=0.05)
        assert np.all(np.isnan(p_adj_n))
        assert not np.any(rej_n)
        assert sum_n.family_size_raw == 0

        # Single element
        p_adj_s, rej_s, sum_s = holm_adjust(np.array([0.01]), alpha=0.05)
        np.testing.assert_allclose(p_adj_s, [0.01])
        np.testing.assert_array_equal(rej_s, [True])
        assert sum_s.family_size_raw == 1

        # Exact 0 and 1
        p_adj_b, rej_b, _ = holm_adjust(np.array([0.0, 1.0]), alpha=0.05)
        np.testing.assert_allclose(p_adj_b, [0.0, 1.0])
        np.testing.assert_array_equal(rej_b, [True, False])

    def test_invalid_inputs_raise(self) -> None:
        with pytest.raises(ValueError):
            holm_adjust(np.array([0.01]), alpha=0.0)
        with pytest.raises(ValueError):
            holm_adjust(np.array([0.01]), alpha=1.1)
        with pytest.raises(ValueError):
            holm_adjust(np.array([0.01]), alpha=np.nan)
        with pytest.raises(ValueError):
            holm_adjust(np.array([0.01]), alpha=True)  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            holm_adjust(np.array([-0.01, 0.5]))
        with pytest.raises(ValueError):
            holm_adjust(np.array([0.5, 1.01]))
        with pytest.raises(ValueError):
            holm_adjust(np.array([0.5, np.inf]))
        with pytest.raises(ValueError):
            holm_adjust(np.array([[0.1, 0.2]]))


# ===========================================================================
# 2. Order-budgeted Holm
# ===========================================================================
class TestOrderBudgetHolm:
    def test_equal_split_hand_verified(self) -> None:
        # Order 2 (2 words): p = [0.01, 0.2] -> within Holm: [0.02, 0.2], w_2 = 0.5
        #   global p_adj = [0.04, 0.4]; alpha_2 = 0.025 -> [True, False]
        # Order 3 (3 words): p = [0.005, 0.01, 0.5] -> within Holm: [0.015, 0.02, 0.5], w_3 = 0.5
        #   global p_adj = [0.03, 0.04, 1.0]; alpha_3 = 0.025 -> [True, True, False]
        p = np.array([0.01, 0.005, 0.2, 0.01, 0.5])
        orders = np.array([2, 3, 2, 3, 3])
        p_adj, rej, summary = order_budget_holm(p, orders, alpha=0.05)

        expected_adj = np.array([0.04, 0.03, 0.4, 0.04, 1.0])
        expected_rej = np.array([True, True, False, True, False])
        np.testing.assert_allclose(p_adj, expected_adj, atol=1e-15)
        np.testing.assert_array_equal(rej, expected_rej)
        assert summary.family_size_raw == 5
        assert summary.order_budgets == {2: pytest.approx(0.025), 3: pytest.approx(0.025)}

    def test_custom_weights_normalization_and_zero_weight(self) -> None:
        p = np.array([0.005, 0.0, 0.02])
        orders = np.array([2, 3, 4])
        # Weights {2: 1, 3: 0, 4: 3} -> normalized {2: 0.25, 3: 0.0, 4: 0.75}
        # alpha=0.08 -> budgets {2: 0.02, 3: 0.0, 4: 0.06}
        p_adj, rej, summary = order_budget_holm(
            p, orders, alpha=0.08, weights={2: 1.0, 3: 0.0, 4: 3.0}
        )
        # Order 2: 0.005 / 0.25 = 0.02 <= 0.08 -> True
        # Order 3: weight 0 -> p_adj = 1.0, rejected = False even though p=0.0!
        # Order 4: 0.02 / 0.75 = 0.026666... <= 0.08 -> True
        np.testing.assert_allclose(p_adj, [0.02, 1.0, 0.02 / 0.75], atol=1e-15)
        np.testing.assert_array_equal(rej, [True, False, True])
        assert summary.order_budgets == {
            2: pytest.approx(0.02),
            3: pytest.approx(0.0),
            4: pytest.approx(0.06),
        }

    def test_high_order_dominance_protection(self) -> None:
        # 10 order-2 words (one signal p=0.002) + 1000 order-5 null words (p=0.5)
        p = np.concatenate(([0.002], np.full(9, 0.5), np.full(1000, 0.5)))
        orders = np.concatenate((np.full(10, 2), np.full(1000, 5)))

        _, rej_global, _ = holm_adjust(p, alpha=0.05)
        _, rej_budget, summary = order_budget_holm(p, orders, alpha=0.05)

        assert not rej_global[0]  # 0.002 > 0.05 / 1010
        assert rej_budget[0]      # 0.002 <= 0.025 / 10 = 0.0025
        assert summary.order_budgets == {2: pytest.approx(0.025), 5: pytest.approx(0.025)}

    def test_single_order_matches_holm_and_edge_cases(self) -> None:
        p = np.array([0.005, np.nan, 0.03, 0.2])
        orders = np.array([3, 3, 3, 3])
        pa1, r1, s1 = holm_adjust(p, alpha=0.05)
        pa2, r2, s2 = order_budget_holm(p, orders, alpha=0.05)
        np.testing.assert_allclose(pa1, pa2, equal_nan=True, atol=1e-15)
        np.testing.assert_array_equal(r1, r2)
        assert s1.holm_cutoff_p == pytest.approx(s2.holm_cutoff_p)
        assert s2.order_budgets == {3: pytest.approx(0.05)}

        # Empty
        pa_e, r_e, s_e = order_budget_holm(np.array([]), np.array([], dtype=int))
        assert pa_e.size == 0 and r_e.size == 0 and s_e.order_budgets == {}

        # Invalid weights
        with pytest.raises(ValueError):
            order_budget_holm(np.array([0.01, 0.02]), np.array([2, 3]), weights={2: 1.0})
        with pytest.raises(ValueError):
            order_budget_holm(np.array([0.01]), np.array([2]), weights={2: -0.5})
        with pytest.raises(ValueError):
            order_budget_holm(np.array([0.01]), np.array([2]), weights={2: 0.0})
        with pytest.raises(ValueError):
            order_budget_holm(np.array([0.01, 0.02]), np.array([2]))


# ===========================================================================
# 3. Benjamini-Hochberg FDR adjustment
# ===========================================================================
class TestBHAdjust:
    def test_hand_verified_and_scipy_parity(self) -> None:
        # Sorted: [0.005, 0.01, 0.03, 0.03, 0.5], m = 5
        # p * m / k: [0.025, 0.025, 0.05, 0.0375, 0.5]
        # Reverse cummin: [0.025, 0.025, 0.0375, 0.0375, 0.5]
        p = np.array([0.03, 0.5, 0.005, 0.03, 0.01])
        p_adj, rej, summary = bh_adjust(p, alpha=0.05)

        expected_adj = np.array([0.0375, 0.5, 0.025, 0.0375, 0.025])
        expected_rej = np.array([True, False, True, True, True])
        np.testing.assert_allclose(p_adj, expected_adj, atol=1e-15)
        np.testing.assert_array_equal(rej, expected_rej)

        # Cross-check against scipy.stats.false_discovery_control
        scipy_adj = scipy_stats.false_discovery_control(p, method="bh")
        np.testing.assert_allclose(p_adj, scipy_adj, atol=1e-15)

        assert summary.family_size_raw == 5
        assert summary.bh_cutoff_p == pytest.approx(0.05 * 4 / 5)
        assert summary.bonferroni_p == pytest.approx(0.05 / 5)

    def test_monotonicity_and_cutoff_separation(self) -> None:
        rng = np.random.default_rng(77)
        p = rng.uniform(0, 1, size=80)
        p[:5] *= 0.01
        p_adj, rej, summary = bh_adjust(p, alpha=0.1)

        order = np.argsort(p)
        assert np.all(np.diff(p_adj[order]) >= -1e-15)
        assert summary.bh_cutoff_p is not None
        np.testing.assert_array_equal(rej, p <= summary.bh_cutoff_p)
        np.testing.assert_allclose(
            p_adj, scipy_stats.false_discovery_control(p, method="bh"), atol=1e-14
        )

    def test_nan_empty_all_nan_single(self) -> None:
        p = np.array([0.01, np.nan, 0.04, np.nan])
        p_adj, rej, summary = bh_adjust(p, alpha=0.05)
        assert np.isnan(p_adj[1]) and np.isnan(p_adj[3])
        assert not rej[1] and not rej[3]
        assert summary.family_size_raw == 2
        # Valid [0.01, 0.04] -> raw [0.02, 0.04] -> both <= 0.05
        np.testing.assert_allclose(p_adj[[0, 2]], [0.02, 0.04], atol=1e-15)
        np.testing.assert_array_equal(rej[[0, 2]], [True, True])

        # Empty
        pa_e, r_e, s_e = bh_adjust(np.array([]), alpha=0.05)
        assert pa_e.size == 0 and r_e.size == 0
        assert s_e.family_size_raw == 0 and s_e.bh_cutoff_p == pytest.approx(0.05)

        # All-NaN
        pa_n, r_n, s_n = bh_adjust(np.array([np.nan]), alpha=0.05)
        assert np.all(np.isnan(pa_n)) and not np.any(r_n)
        assert s_n.family_size_raw == 0

        # Single element
        pa_s, r_s, s_s = bh_adjust(np.array([0.03]), alpha=0.05)
        np.testing.assert_allclose(pa_s, [0.03])
        np.testing.assert_array_equal(r_s, [True])
        assert s_s.bh_cutoff_p == pytest.approx(0.05)


# ===========================================================================
# 4. Tarone discrete FWER pruning (single-step & step-down)
# ===========================================================================
class TestTaroneFWER:
    def test_hand_verified_single_step_vs_step_down_and_power_gain(self) -> None:
        # 5 hypotheses, alpha = 0.05:
        # p_min = [0.001, 0.01, 0.02, 0.5, 0.5]
        # k=1 (<0.05):   3 > 1
        # k=2 (<0.025):  3 > 2
        # k=3 (<0.0167): 2 <= 3  =>  R = 3, T = {0, 1}, |T| = 2 < 5
        p = np.array([0.005, 0.02, 0.02, 0.5, 0.5])
        p_min = np.array([0.001, 0.01, 0.02, 0.5, 0.5])

        # Single-step Bonferroni-Tarone: p_adj = min(1, 3 * p) on T, 1.0 outside T
        pa_ss, rej_ss, sum_ss = tarone_fwer(p, p_min, alpha=0.05, step_down=False)
        np.testing.assert_allclose(pa_ss, [0.015, 0.06, 1.0, 1.0, 1.0], atol=1e-15)
        np.testing.assert_array_equal(rej_ss, [True, False, False, False, False])
        assert sum_ss.family_size_raw == 5
        assert sum_ss.family_size_tarone == 2
        assert sum_ss.family_size_tarone < sum_ss.family_size_raw
        assert sum_ss.bonferroni_p == pytest.approx(0.05 / 3)

        # Step-down Tarone-Holm on T (|T| = 2):
        # sorted T: [0.005, 0.02] -> mults [2, 1] -> [0.01, 0.02] -> both rejected!
        pa_sd, rej_sd, sum_sd = tarone_fwer(p, p_min, alpha=0.05, step_down=True)
        np.testing.assert_allclose(pa_sd, [0.01, 0.02, 1.0, 1.0, 1.0], atol=1e-15)
        np.testing.assert_array_equal(rej_sd, [True, True, False, False, False])
        assert sum_sd.family_size_raw == 5
        assert sum_sd.family_size_tarone == 2
        assert sum_sd.bonferroni_p == pytest.approx(0.05 / 3)

        # Power gain over plain Holm when many sparse untestable hypotheses exist:
        # 1 testable signal (p=0.01, p_min=0.001) + 99 untestable sparse words (p_min=0.2)
        p_big = np.concatenate(([0.01], np.full(99, 0.5)))
        p_min_big = np.concatenate(([0.001], np.full(99, 0.2)))
        _, rej_holm, _ = holm_adjust(p_big, alpha=0.05)
        pa_t, rej_t, sum_t = tarone_fwer(p_big, p_min_big, alpha=0.05, step_down=True)
        assert not rej_holm[0]      # 0.01 > 0.05 / 100
        assert rej_t[0]             # R = 1, T = {0}, 0.01 <= 0.05
        assert pa_t[0] == pytest.approx(0.01)
        assert np.all(pa_t[1:] == 1.0)
        assert sum_t.family_size_raw == 100
        assert sum_t.family_size_tarone == 1

    def test_no_testable_hypotheses_and_edge_cases(self) -> None:
        # Case 1: all p_min >= alpha -> R = 0, family_size_tarone = 0
        p = np.array([0.1, 0.2, 0.05])
        p_min = np.array([0.1, 0.2, 0.05])
        pa, rej, summary = tarone_fwer(p, p_min, alpha=0.05)
        np.testing.assert_allclose(pa, [1.0, 1.0, 1.0])
        assert not np.any(rej)
        assert summary.family_size_raw == 3
        assert summary.family_size_tarone == 0
        assert summary.bonferroni_p == pytest.approx(0.05)

        # Case 2: p_min = [0.04, 0.04] at alpha=0.05 -> k=1 has 2>1, k=2 has 0<=2 -> T empty!
        p2 = np.array([0.04, 0.04])
        pm2 = np.array([0.04, 0.04])
        pa2, rej2, sum2 = tarone_fwer(p2, pm2, alpha=0.05)
        np.testing.assert_allclose(pa2, [1.0, 1.0])
        assert not np.any(rej2)
        assert sum2.family_size_tarone == 0

        # NaN in p_values preserved; NaN in p_min with finite p conservatively unpruned
        p3 = np.array([0.01, np.nan, 0.02, 0.5])
        pm3 = np.array([0.005, 0.001, np.nan, 0.4])
        pa3, rej3, sum3 = tarone_fwer(p3, pm3, alpha=0.05, step_down=True)
        assert np.isnan(pa3[1]) and not rej3[1]
        assert sum3.family_size_raw == 3
        assert sum3.family_size_tarone == 2  # indices 0 and 2 are testable; index 3 pruned
        assert rej3[0] and rej3[2] and not rej3[3]
        assert pa3[3] == 1.0

        # Empty & all-NaN & single element
        pa_e, r_e, s_e = tarone_fwer(np.array([]), np.array([]))
        assert pa_e.size == 0 and r_e.size == 0
        assert s_e.family_size_raw == 0 and s_e.family_size_tarone == 0

        pa_n, r_n, s_n = tarone_fwer(np.array([np.nan]), np.array([np.nan]))
        assert np.all(np.isnan(pa_n)) and not np.any(r_n)
        assert s_n.family_size_tarone == 0

        pa_s, r_s, s_s = tarone_fwer(np.array([0.02]), np.array([0.01]), alpha=0.05)
        np.testing.assert_allclose(pa_s, [0.02])
        np.testing.assert_array_equal(r_s, [True])
        assert s_s.family_size_tarone == 1

    def test_exact_mode_guards_and_asymptotic_warning(self) -> None:
        p = np.array([0.01, 0.2])
        p_min = np.array([0.005, 0.1])

        # mid_p_used=True forbidden in exact mode ([IMPORTANT-6])
        with pytest.raises(ValueError, match="mid_p_used"):
            tarone_fwer(p, p_min, alpha=0.05, mode="exact", mid_p_used=True)

        # p_min > p_values + 1e-12 forbidden in exact mode
        with pytest.raises(ValueError, match="p_min <= p_values"):
            tarone_fwer(np.array([0.01, 0.2]), np.array([0.02, 0.1]), mode="exact")

        # Tiny floating-point rounding <= 1e-12 is tolerated
        pa_tol, _, _ = tarone_fwer(
            np.array([0.01]), np.array([0.01 + 5e-13]), alpha=0.05, mode="exact"
        )
        assert np.isfinite(pa_tol[0])

        # Asymptotic mode emits UserWarning and allows mid_p_used=True
        with pytest.warns(UserWarning, match="strictly valid for conditional exact"):
            pa_asym, rej_asym, sum_asym = tarone_fwer(
                np.array([0.01, 0.2]),
                np.array([0.005, 0.1]),
                alpha=0.05,
                mode="asymptotic",
                mid_p_used=True,
            )
        assert rej_asym[0] and not rej_asym[1]
        assert sum_asym.family_size_tarone == 1
        assert pa_asym[1] == 1.0

        # Invalid mode
        with pytest.raises(ValueError):
            tarone_fwer(p, p_min, mode="invalid")  # type: ignore[arg-type]

    def test_monte_carlo_discrete_hypergeometric_fwer_control(self) -> None:
        """Verify strict FWER <= alpha for both single-step & step-down Tarone."""
        rng = np.random.default_rng(2026)
        alpha = 0.05
        n_rep = 2000

        # Mix of 40 sparse (untestable) and 20 dense (testable) hypergeometric null tests.
        # Each test has fixed margins (M=60, n=30, N_i):
        #   - sparse: N_i in {1, 2, 3}  -> p_min >= 0.06 > 0.05 (untestable)
        #   - dense:  N_i in {10, 12, 15, 20} -> p_min << 0.001 (testable)
        M_tot = 60
        n_succ = 30
        N_draws = np.concatenate(
            (
                rng.integers(1, 4, size=40),
                rng.integers(10, 22, size=20),
            )
        )
        m_hyp = len(N_draws)

        # Precompute exact one-sided upper-tail survival function S(k) = P(X >= k)
        # and exact p_min = P(X = k_max) for every hypothesis i.
        sf_tables: list[np.ndarray] = []
        p_min_vec = np.empty(m_hyp, dtype=np.float64)
        for i, N_i in enumerate(N_draws):
            k_vals = np.arange(0, int(N_i) + 1)
            # P(X >= k) = sf(k - 1)
            sf = scipy_stats.hypergeom.sf(k_vals - 1, M_tot, n_succ, int(N_i))
            sf_tables.append(sf)
            p_min_vec[i] = sf[-1]

        # Vectorized draw of (n_rep, m_hyp) independent hypergeometric nulls
        draws = np.empty((n_rep, m_hyp), dtype=np.int64)
        p_mat = np.empty((n_rep, m_hyp), dtype=np.float64)
        for i, N_i in enumerate(N_draws):
            k_draw = rng.hypergeometric(n_succ, M_tot - n_succ, int(N_i), size=n_rep)
            draws[:, i] = k_draw
            p_mat[:, i] = sf_tables[i][k_draw]

        fwer_ss = 0
        fwer_sd = 0
        tarone_sizes: list[int] = []
        for rep in range(n_rep):
            _, rej_ss, sum_ss = tarone_fwer(
                p_mat[rep], p_min_vec, alpha=alpha, mode="exact", step_down=False
            )
            _, rej_sd, sum_sd = tarone_fwer(
                p_mat[rep], p_min_vec, alpha=alpha, mode="exact", step_down=True
            )
            if np.any(rej_ss):
                fwer_ss += 1
            if np.any(rej_sd):
                fwer_sd += 1
            assert sum_ss.family_size_tarone == sum_sd.family_size_tarone
            tarone_sizes.append(int(sum_sd.family_size_tarone))

        emp_fwer_ss = fwer_ss / n_rep
        emp_fwer_sd = fwer_sd / n_rep
        # Discrete exact Tarone is strictly conservative: empirical FWER <= alpha (+3 SE)
        se_bound = 3.0 * np.sqrt(alpha * (1.0 - alpha) / n_rep)
        assert emp_fwer_ss <= alpha + se_bound
        assert emp_fwer_sd <= alpha + se_bound
        assert max(tarone_sizes) < m_hyp  # sparse hypotheses actually pruned

    def test_monte_carlo_partial_null_step_down_tarone_fwer(self) -> None:
        """Verify step-down Tarone-Holm controls FWER under partial nulls too."""
        rng = np.random.default_rng(2027)
        alpha = 0.05
        n_rep = 2000

        # 5 deterministic signal hypotheses + 15 dense null + 40 sparse untestable null
        M_tot = 60
        n_succ = 30
        N_null = np.concatenate((rng.integers(10, 22, size=15), rng.integers(1, 4, size=40)))
        n_sig = 5
        m_hyp = n_sig + len(N_null)

        p_min_vec = np.empty(m_hyp, dtype=np.float64)
        p_min_vec[:n_sig] = 1e-9
        sf_tables: list[np.ndarray] = []
        for idx, N_i in enumerate(N_null):
            k_vals = np.arange(0, int(N_i) + 1)
            sf = scipy_stats.hypergeom.sf(k_vals - 1, M_tot, n_succ, int(N_i))
            sf_tables.append(sf)
            p_min_vec[n_sig + idx] = sf[-1]

        p_mat = np.empty((n_rep, m_hyp), dtype=np.float64)
        p_mat[:, :n_sig] = 1e-9
        for idx, N_i in enumerate(N_null):
            k_draw = rng.hypergeometric(n_succ, M_tot - n_succ, int(N_i), size=n_rep)
            p_mat[:, n_sig + idx] = sf_tables[idx][k_draw]

        false_rej_reps = 0
        for rep in range(n_rep):
            _, rej_sd, sum_sd = tarone_fwer(
                p_mat[rep], p_min_vec, alpha=alpha, mode="exact", step_down=True
            )
            assert np.all(rej_sd[:n_sig])
            assert sum_sd.family_size_tarone is not None
            assert sum_sd.family_size_tarone < m_hyp
            if np.any(rej_sd[n_sig:]):
                false_rej_reps += 1

        emp_fwer = false_rej_reps / n_rep
        se_bound = 3.0 * np.sqrt(alpha * (1.0 - alpha) / n_rep)
        assert emp_fwer <= alpha + se_bound

    def test_integration_with_exact_fibre_1d(self) -> None:
        # Mix dense and sparse 2x2x2 tables from damask.fibre.exact_fibre_1d
        tables = [
            # Dense spiked table (signal)
            np.array([[[40, 10], [10, 40]], [[10, 40], [40, 10]]], dtype=np.int64),
            # Dense null-like table
            np.array([[[25, 25], [25, 25]], [[25, 25], [25, 25]]], dtype=np.int64),
            # Sparse untestable tables
            np.array([[[1, 1], [1, 1]], [[1, 1], [1, 1]]], dtype=np.int64),
            np.array([[[2, 1], [1, 2]], [[1, 2], [2, 1]]], dtype=np.int64),
            np.array([[[0, 1], [1, 1]], [[1, 1], [1, 1]]], dtype=np.int64),
        ]
        p_vals = np.empty(len(tables), dtype=np.float64)
        p_mins = np.empty(len(tables), dtype=np.float64)
        for i, tab in enumerate(tables):
            res = exact_fibre_1d(tab, compute_tarone_pmin=True, mid_p=False)
            p_vals[i] = res["p_value"]
            p_mins[i] = res["p_min_tarone"]

        p_adj, rej, summary = tarone_fwer(p_vals, p_mins, alpha=0.05, mode="exact")
        assert summary.family_size_raw == 5
        assert summary.family_size_tarone is not None
        assert summary.family_size_tarone < summary.family_size_raw
        assert rej[0]
        assert not np.any(rej[1:])
        assert np.all(p_adj[2:] == 1.0)


# ===========================================================================
# 6. Westfall-Young max-T permutation FWER control
# ===========================================================================
class TestWestfallYoungMaxT:
    def test_hand_verified_phipson_smyth_and_nan(self) -> None:
        acc = MaxTAccumulator(n_perm=99)
        # Update with two families; element-wise max gives [1, 2, ..., 99]
        acc.update(np.arange(1, 100, dtype=np.float64) - 5.0)
        acc.update(np.arange(1, 100, dtype=np.float64))

        obs = np.array([100.0, 96.0, 95.0, 50.0, np.nan])
        p_adj, rej, summary = westfall_young_max_t(obs, acc, alpha=0.05)

        # ge_count:
        #   100.0 -> 0 -> (0+1)/100 = 0.01 (<= 0.05 -> True)
        #    96.0 -> 4 -> (4+1)/100 = 0.05 (<= 0.05 -> True)
        #    95.0 -> 5 -> (5+1)/100 = 0.06 (>  0.05 -> False)
        #    50.0 -> 50 -> 51/100   = 0.51 (False)
        #     NaN -> NaN            (False)
        np.testing.assert_allclose(p_adj[:4], [0.01, 0.05, 0.06, 0.51], atol=1e-15)
        assert np.isnan(p_adj[4])
        np.testing.assert_array_equal(rej, [True, True, False, False, False])
        assert summary.family_size_raw == 4
        assert summary.family_size_tarone is None
        assert summary.bonferroni_p == pytest.approx(0.05 / 4)

    def test_empty_single_and_errors(self) -> None:
        acc = MaxTAccumulator(n_perm=19)
        with pytest.raises(RuntimeError):
            westfall_young_max_t(np.array([1.0]), acc)

        acc.update(np.arange(19, dtype=np.float64))
        pa_e, r_e, s_e = westfall_young_max_t(np.array([]), acc, alpha=0.05)
        assert pa_e.size == 0 and r_e.size == 0 and s_e.family_size_raw == 0

        pa_s, r_s, s_s = westfall_young_max_t(np.array([100.0]), acc, alpha=0.05)
        np.testing.assert_allclose(pa_s, [1.0 / 20.0])
        np.testing.assert_array_equal(r_s, [True])
        assert s_s.family_size_raw == 1

        with pytest.raises(TypeError):
            westfall_young_max_t(np.array([1.0]), "not-an-acc")  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            westfall_young_max_t(np.array([[1.0, 2.0]]), acc)

    def test_correlated_null_calibration_and_power_gain(self) -> None:
        """Under strong correlation, max-T controls FWER at alpha and beats Bonferroni."""
        rng = np.random.default_rng(999)
        m_hyp = 40
        rho = 0.9
        alpha = 0.05

        # Draw 499 null max-T replicates from equicorrelated N(0, Sigma)
        n_perm = 499
        common = rng.standard_normal((n_perm, 1))
        indiv = rng.standard_normal((n_perm, m_hyp))
        null_z = np.abs(np.sqrt(rho) * common + np.sqrt(1.0 - rho) * indiv)
        acc = MaxTAccumulator(n_perm=n_perm)
        for j in range(m_hyp):
            acc.update(null_z[:, j])

        # Check FWER on 1000 fresh correlated null draws
        n_test = 1000
        c_t = rng.standard_normal((n_test, 1))
        i_t = rng.standard_normal((n_test, m_hyp))
        test_z = np.abs(np.sqrt(rho) * c_t + np.sqrt(1.0 - rho) * i_t)
        fwer_hits = 0
        for r in range(n_test):
            _, rej, _ = westfall_young_max_t(test_z[r], acc, alpha=alpha)
            if np.any(rej):
                fwer_hits += 1
        emp_fwer = fwer_hits / n_test
        assert emp_fwer <= alpha + 0.025  # tight around 0.05

        # Threshold comparison: max-T 95th percentile is strictly below Bonferroni z
        bonf_z = float(scipy_stats.norm.isf(alpha / (2 * m_hyp)))  # ~3.23
        max_t_95 = float(np.quantile(acc.max_stats, 1.0 - alpha))
        assert max_t_95 < bonf_z
