"""Comprehensive unit, GLM-parity, palindromic, S9, C2-limit, and permutation tests for contrasts."""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import optimize, stats as sp_stats

from damask import contrasts, counting, fibre, ipf as ipf_mod, masks as masks_mod, synth
from damask.types import Corpus, Mask, MaskCountTable


# ---------------------------------------------------------------------------
# Helpers: independent Poisson GLM solver (Newton / BFGS)
# ---------------------------------------------------------------------------
def _build_all_r_margin_design(shape: tuple[int, ...]) -> np.ndarray:
    """Orthonormal basis for the design space of all (d-1)-way margins of ``shape``."""
    ndim = len(shape)
    cols: list[np.ndarray] = []
    for drop_ax in range(ndim):
        kept_shape = tuple(s for ax, s in enumerate(shape) if ax != drop_ax)
        for kept_idx in np.ndindex(*kept_shape):
            arr = np.zeros(shape, dtype=np.float64)
            full_idx: list[int | slice] = []
            k_ptr = 0
            for ax in range(ndim):
                if ax == drop_ax:
                    full_idx.append(slice(None))
                else:
                    full_idx.append(kept_idx[k_ptr])
                    k_ptr += 1
            arr[tuple(full_idx)] = 1.0
            cols.append(arr.ravel())
    x_raw = np.column_stack(cols)
    u, s, _ = np.linalg.svd(x_raw, full_matrices=False)
    return u[:, s > 1e-10]


def _fit_poisson_glm(x_mat: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float, np.ndarray]:
    """Fit Poisson log-linear GLM ``log mu = X beta`` via BFGS + Newton polish."""
    y_f = np.asarray(y, dtype=np.float64).ravel()
    p = x_mat.shape[1]

    def nll(b: np.ndarray) -> float:
        eta = x_mat @ b
        mu = np.exp(eta)
        return float(np.sum(mu - y_f * eta))

    def grad(b: np.ndarray) -> np.ndarray:
        return x_mat.T @ (np.exp(x_mat @ b) - y_f)

    def hess(b: np.ndarray) -> np.ndarray:
        mu = np.exp(x_mat @ b)
        return x_mat.T @ (mu[:, None] * x_mat)

    res = optimize.minimize(
        nll, np.zeros(p, dtype=np.float64), jac=grad, hess=hess, method="Newton-CG",
        options={"xtol": 1e-13, "maxiter": 200},
    )
    beta = res.x.copy()
    # Two exact Newton steps for machine-precision gradient (< 1e-12)
    for _ in range(4):
        g = grad(beta)
        if float(np.max(np.abs(g))) < 1e-12:
            break
        beta -= np.linalg.solve(hess(beta), g)

    mu = np.exp(x_mat @ beta)
    pos = y_f > 0.0
    g2 = float(
        2.0 * np.sum(np.where(pos, y_f * np.log(np.where(pos, y_f, 1.0) / mu) - (y_f - mu), mu))
    )
    cov = np.linalg.inv(hess(beta))
    return beta, max(0.0, g2), cov


# ---------------------------------------------------------------------------
# 1. build_contrast_table
# ---------------------------------------------------------------------------
def test_build_contrast_table_binary_and_multiclass() -> None:
    c0 = synth.generate_iid(12, 60, seed=1, strand_mode="both")
    c1 = synth.generate_iid(15, 60, seed=2, strand_mode="both")
    c2 = synth.generate_iid(10, 60, seed=3, strand_mode="both")

    # Interleave sequences and use non-contiguous integer labels {2, 5, 9}
    seqs = (
        [(c0.seq_view(i), 2, f"a_{i}") for i in range(c0.n_seqs)]
        + [(c1.seq_view(i), 5, f"b_{i}") for i in range(c1.n_seqs)]
        + [(c2.seq_view(i), 9, f"c_{i}") for i in range(c2.n_seqs)]
    )
    rng = np.random.default_rng(11)
    perm = rng.permutation(len(seqs))
    seqs = [seqs[int(i)] for i in perm]

    concat = np.concatenate([s[0] for s in seqs])
    offsets = np.zeros(len(seqs) + 1, dtype=np.int64)
    np.cumsum([len(s[0]) for s in seqs], out=offsets[1:])
    labels = np.array([s[1] for s in seqs], dtype=np.int32)
    corpus = Corpus(
        concat_bases=np.ascontiguousarray(concat, dtype=np.uint8),
        offsets=offsets,
        seq_ids=tuple(s[2] for s in seqs),
        strand_mode="both",
        labels=labels,
    )

    mask = Mask((0, 2, 3))
    tbl_cpp = contrasts.build_contrast_table(
        corpus, mask, label_levels=("low", "mid", "high"), use_cpp=True
    )
    tbl_py = contrasts.build_contrast_table(
        corpus, mask, label_levels=("low", "mid", "high"), use_cpp=False
    )
    assert tbl_cpp.counts.shape == (4, 4, 4, 3)
    assert tbl_cpp.label_levels == ("low", "mid", "high")
    assert np.array_equal(tbl_cpp.counts, tbl_py.counts)
    assert tbl_cpp.n_windows == tbl_py.n_windows
    assert tbl_cpp.n_loci == tbl_py.n_loci

    # Exact sum parity with pooled counting.count_mask and individual corpora
    pooled = counting.count_mask(corpus, mask, use_cpp=True)
    assert np.array_equal(tbl_cpp.counts.sum(axis=-1), pooled.counts)
    assert tbl_cpp.n_windows == pooled.n_windows
    assert tbl_cpp.n_loci == pooled.n_loci
    assert np.array_equal(tbl_cpp.counts[..., 0], counting.count_mask(c0, mask).counts)
    assert np.array_equal(tbl_cpp.counts[..., 1], counting.count_mask(c1, mask).counts)
    assert np.array_equal(tbl_cpp.counts[..., 2], counting.count_mask(c2, mask).counts)

    # Default label_levels uses sorted unique integer strings
    tbl_def = contrasts.build_contrast_table(corpus, mask)
    assert tbl_def.label_levels == ("2", "5", "9")


def test_build_contrast_table_validation() -> None:
    base = synth.generate_iid(10, 40, seed=5, strand_mode="single")
    mask = Mask((0, 1))
    with pytest.raises(ValueError, match="labels"):
        contrasts.build_contrast_table(base, mask)

    one_lbl = Corpus(
        concat_bases=base.concat_bases,
        offsets=base.offsets,
        seq_ids=base.seq_ids,
        strand_mode="single",
        labels=np.zeros(base.n_seqs, dtype=np.int32),
    )
    with pytest.raises(ValueError, match=">= 2"):
        contrasts.build_contrast_table(one_lbl, mask)

    neg_lbl = Corpus(
        concat_bases=base.concat_bases,
        offsets=base.offsets,
        seq_ids=base.seq_ids,
        strand_mode="single",
        labels=np.array([-1, 0, 1, 0, 1, 0, 1, 0, 1, 0], dtype=np.int32),
    )
    with pytest.raises(ValueError, match="non-negative"):
        contrasts.build_contrast_table(neg_lbl, mask)

    bin_lbl = Corpus(
        concat_bases=base.concat_bases,
        offsets=base.offsets,
        seq_ids=base.seq_ids,
        strand_mode="single",
        labels=np.array([0, 1] * 5, dtype=np.int32),
    )
    with pytest.raises(ValueError, match="label_levels"):
        contrasts.build_contrast_table(bin_lbl, mask, label_levels=("a", "b", "c"))


# ---------------------------------------------------------------------------
# 2. Independent Newton/BFGS Poisson GLM parity (< 1e-8) for C1 (K=2) & C3 (K=3)
# ---------------------------------------------------------------------------
def test_c1_k2_poisson_glm_parity() -> None:
    rng = np.random.default_rng(101)
    obs = rng.poisson(45, size=(4, 4, 2)).astype(np.int64)
    mask = Mask((0, 1))
    tbl = MaskCountTable(
        mask=mask,
        counts=obs,
        n_windows=int(obs.sum()),
        n_loci=int(obs.sum()),
        strand_mode="single",
        label_levels=("bg", "fg"),
    )

    mask_res, scan = contrasts.test_contrast_c1_mask(
        tbl, t2a_screen_z=0.0, compute_rungs=True, tol=1e-12
    )
    assert mask_res.df == 9
    assert len(scan) == 16
    assert np.all(scan.df == 1)

    x0 = _build_all_r_margin_design((4, 4, 2))
    _, g2_0_glm, _ = _fit_poisson_glm(x0, obs)
    assert abs(mask_res.g2 - g2_0_glm) < 1e-8

    # Check several words against exact Poisson GLM with indicator on (a, 1)
    for word_code in (0, 5, 11, 15):
        i, j = divmod(word_code, 4)
        c_a = np.zeros((4, 4, 2), dtype=np.float64)
        c_a[i, j, 1] = 1.0
        x1 = np.column_stack([x0, c_a.ravel()])
        beta1, g2_1_glm, cov1 = _fit_poisson_glm(x1, obs)

        lr_glm = g2_0_glm - g2_1_glm
        delta_glm = float(beta1[-1])
        se_glm = float(math.sqrt(cov1[-1, -1]))

        assert abs(scan.g2_contrast[word_code] - lr_glm) < 1e-8
        assert abs(scan.joint_delta_diff[word_code] - delta_glm) < 1e-8
        assert abs(scan.se_diff[word_code] - se_glm) < 1e-8
        assert abs(scan.rung3_p[word_code] - float(sp_stats.chi2.sf(lr_glm, 1))) < 1e-10
        # For r == 2, Rung 2 margins coincide identically with Rung 3
        assert abs(scan.rung2_p[word_code] - scan.rung3_p[word_code]) < 1e-12


def test_c3_k3_poisson_glm_parity_full_fibre_blanking() -> None:
    rng = np.random.default_rng(202)
    obs = rng.poisson(40, size=(4, 4, 3)).astype(np.int64)
    # Inject a strong 3-class differential signal on word (1, 2) -> code 6
    obs[1, 2, 0] += 35
    obs[1, 2, 2] += 70

    mask = Mask((0, 1))
    tbl = MaskCountTable(
        mask=mask,
        counts=obs,
        n_windows=int(obs.sum()),
        n_loci=int(obs.sum()),
        strand_mode="single",
        label_levels=("c0", "c1", "c2"),
    )

    mask_res, scan = contrasts.test_contrast_c1_mask(
        tbl, t2a_screen_z=0.0, compute_rungs=True, tol=1e-12
    )
    assert mask_res.df == 3 ** 2 * 2  # 18
    assert np.all(scan.df == 2)
    assert np.all(np.isnan(scan.joint_delta_diff))
    assert np.all(np.isnan(scan.delta_fg))
    assert np.all(np.isnan(scan.delta_bg))
    assert np.all(np.isnan(scan.quick_delta_diff))
    assert np.all(np.isnan(scan.se_diff))

    x0 = _build_all_r_margin_design((4, 4, 3))
    _, g2_0_glm, _ = _fit_poisson_glm(x0, obs)
    assert abs(mask_res.g2 - g2_0_glm) < 1e-8

    # Full-fibre blanking for K=3 adds df = 2 indicators: (a, 1) and (a, 2)
    for word_code in (0, 6, 13):
        i, j = divmod(word_code, 4)
        c1 = np.zeros((4, 4, 3), dtype=np.float64)
        c2 = np.zeros((4, 4, 3), dtype=np.float64)
        c1[i, j, 1] = 1.0
        c2[i, j, 2] = 1.0
        x1 = np.column_stack([x0, c1.ravel(), c2.ravel()])
        _, g2_1_glm, _ = _fit_poisson_glm(x1, obs)
        lr_glm = g2_0_glm - g2_1_glm

        assert abs(scan.g2_contrast[word_code] - lr_glm) < 1e-8
        assert abs(scan.rung3_p[word_code] - float(sp_stats.chi2.sf(lr_glm, 2))) < 1e-10


def test_rung1_and_rung2_ipf_exact_parity_r3() -> None:
    """Verify Rung 1 closed-form and Rung 2 blanked-fibre IPF match direct IPF calls."""
    rng = np.random.default_rng(303)
    obs = rng.poisson(25, size=(4, 4, 4, 3)).astype(np.int64)
    mask = Mask((0, 1, 3))
    tbl = MaskCountTable(
        mask=mask,
        counts=obs,
        n_windows=int(obs.sum()),
        n_loci=int(obs.sum()),
        strand_mode="single",
        label_levels=("g0", "g1", "g2"),
    )

    _, scan = contrasts.test_contrast_c1_mask(
        tbl, t2a_screen_z=0.0, compute_rungs=True, tol=1e-12
    )

    # Direct Rung 1 IPF: margins {(3,), (0, 1, 2)}
    margins_r1 = ((3,), (0, 1, 2))
    m0_r1 = ipf_mod.ipf(obs.astype(float), margins=margins_r1, tol=1e-12)
    g2_0_r1 = ipf_mod.g2_statistic(obs.astype(float), m0_r1.expected)

    # Direct Rung 2 IPF: margins {(0, 3), (1, 3), (2, 3), (0, 1, 2)}
    margins_r2 = ((0, 3), (1, 3), (2, 3), (0, 1, 2))
    m0_r2 = ipf_mod.ipf(obs.astype(float), margins=margins_r2, tol=1e-12)
    g2_0_r2 = ipf_mod.g2_statistic(obs.astype(float), m0_r2.expected)

    for code in (0, 17, 42, 63):
        coords = masks_mod.word_code_to_tuple(code, 3)
        bmask = np.ones((4, 4, 4, 3), dtype=bool)
        bmask[coords + (slice(None),)] = False

        m1_r1 = ipf_mod.ipf(obs.astype(float), margins=margins_r1, mask=bmask, init=m0_r1.expected, tol=1e-12)
        g2_1_r1 = ipf_mod.g2_statistic(np.where(bmask, obs.astype(float), 0.0), m1_r1.expected)
        p_r1_ref = float(sp_stats.chi2.sf(max(0.0, g2_0_r1 - g2_1_r1), 2))
        assert abs(scan.rung1_p[code] - p_r1_ref) < 1e-10

        m1_r2 = ipf_mod.ipf(obs.astype(float), margins=margins_r2, mask=bmask, init=m0_r2.expected, tol=1e-12)
        g2_1_r2 = ipf_mod.g2_statistic(np.where(bmask, obs.astype(float), 0.0), m1_r2.expected)
        p_r2_ref = float(sp_stats.chi2.sf(max(0.0, g2_0_r2 - g2_1_r2), 2))
        assert abs(scan.rung2_p[code] - p_r2_ref) < 1e-10


# ---------------------------------------------------------------------------
# 3. Palindromic double-strand C1 & C3 orbit blanking and 0.5 * G^2 (df = d_+(r)*(K-1))
# ---------------------------------------------------------------------------
def test_palindromic_both_strand_orbit_blanking_and_df() -> None:
    # Odd r=3 palindromic mask {0, 1, 2}, d_+(3) = 12, AAT / ATT is a d_H=1 conjugate pair!
    mask3 = Mask((0, 1, 2))
    assert mask3.is_palindromic
    rc3 = masks_mod.build_rc_word_perm(3)
    aat = masks_mod.str_to_word_code("AAT")
    att = int(rc3[aat])
    assert att == masks_mod.str_to_word_code("ATT")
    canon_code = min(aat, att)

    # Noise-free palindromic double-strand table with exact differential delta = 0.5 on {AAT, ATT}
    true_delta = 0.5
    base_bg = np.full(64, 500.0, dtype=np.float64)
    base_fg = np.full(64, 500.0, dtype=np.float64)
    base_fg[aat] *= math.exp(true_delta)
    base_fg[att] *= math.exp(true_delta)
    counts_pal = np.stack([base_bg, base_fg], axis=-1).reshape(4, 4, 4, 2)

    tbl = MaskCountTable(
        mask=mask3,
        counts=counts_pal,
        n_windows=int(round(counts_pal.sum())),
        n_loci=int(round(counts_pal.sum() / 2.0)),
        strand_mode="both",
        label_levels=("bg", "fg"),
    )
    mask_res, scan = contrasts.test_contrast_c1_mask(
        tbl, t2a_screen_z=0.0, compute_rungs=True, tol=1e-12
    )
    # Exact symmetric df: d_+(3) * (2 - 1) = 12, and 32 canonical orbits for r=3
    assert mask_res.df == 12
    assert len(scan) == 32

    row_idx = int(np.flatnonzero(scan.word_code == canon_code)[0])
    # Full orbit blanking recovers EXACT true_delta (zero 37% single-cell bias!)
    assert abs(scan.joint_delta_diff[row_idx] - true_delta) < 1e-10
    assert abs(scan.quick_delta_diff[row_idx] - true_delta) < 1e-10
    # And mask G^2 (0.5-scaled) equals word g2_contrast since all residual sits in orbit {AAT, ATT}!
    assert abs(mask_res.g2 - scan.g2_contrast[row_idx]) < 1e-9
    assert scan.rung3_p[row_idx] < 1e-4
    assert abs(scan.rung3_p[row_idx] - float(sp_stats.chi2.sf(scan.g2_contrast[row_idx], 1))) < 1e-12

    # Even r=4 palindromic mask {0, 1, 2, 3}, d_+(4) = 45, self-conjugate word ACGT (|O(a)| == 1)
    mask4 = Mask((0, 1, 2, 3))
    acgt = masks_mod.str_to_word_code("ACGT")
    base_bg4 = np.full(256, 400.0, dtype=np.float64)
    base_fg4 = np.full(256, 400.0, dtype=np.float64)
    base_fg4[acgt] *= math.exp(0.6)
    counts_pal4 = np.stack([base_bg4, base_fg4], axis=-1).reshape(4, 4, 4, 4, 2)
    tbl4 = MaskCountTable(
        mask=mask4,
        counts=counts_pal4,
        n_windows=int(round(counts_pal4.sum())),
        n_loci=int(round(counts_pal4.sum() / 2.0)),
        strand_mode="both",
        label_levels=("bg", "fg"),
    )
    mres4, scan4 = contrasts.test_contrast_c1_mask(
        tbl4, t2a_screen_z=2.5, compute_rungs=False, tol=1e-12
    )
    assert mres4.df == 45
    assert len(scan4) == 136  # (256 + 16) / 2
    row4 = int(np.flatnonzero(scan4.word_code == acgt)[0])
    assert abs(scan4.joint_delta_diff[row4] - 0.6) < 1e-10
    assert abs(mres4.g2 - scan4.g2_contrast[row4]) < 1e-9

    # Also verify K=3 palindromic both-strand df == d_+(2) * (3 - 1) = 12 and 10 canonical orbits
    rng = np.random.default_rng(404)
    raw2 = rng.poisson(50, size=(16, 3)).astype(np.int64)
    rc2 = masks_mod.build_rc_word_perm(2)
    pal2 = (raw2 + raw2[rc2]).reshape(4, 4, 3)
    tbl2 = MaskCountTable(
        mask=Mask((0, 1)),
        counts=pal2,
        n_windows=int(pal2.sum()),
        n_loci=int(pal2.sum() // 2),
        strand_mode="both",
        label_levels=("c0", "c1", "c2"),
    )
    mres2, scan2 = contrasts.test_contrast_c1_mask(tbl2, t2a_screen_z=0.0)
    assert mres2.df == masks_mod.palindromic_sym_df(2) * 2  # 6 * 2 = 12
    assert len(scan2) == 10
    assert np.all(scan2.df == 2)

    # Verify raw G^2 was halved vs single-strand mode on the identical numeric table
    tbl2_single = MaskCountTable(
        mask=Mask((0, 1)),
        counts=pal2,
        n_windows=int(pal2.sum()),
        n_loci=int(pal2.sum()),
        strand_mode="single",
        label_levels=("c0", "c1", "c2"),
    )
    mres2_s, scan2_s = contrasts.test_contrast_c1_mask(tbl2_single, t2a_screen_z=0.0)
    assert abs(mres2.g2 - 0.5 * mres2_s.g2) < 1e-10
    # Self-conjugate word AT (code 3) has orbit size 1 -> g2_contrast is exactly 0.5x single-strand
    at_code = masks_mod.str_to_word_code("AT")
    row_at = int(np.flatnonzero(scan2.word_code == at_code)[0])
    assert abs(scan2.g2_contrast[row_at] - 0.5 * scan2_s.g2_contrast[at_code]) < 1e-10


# ---------------------------------------------------------------------------
# 4. S9 equal-frequency differential-interaction contrast (Rungs 1-3)
# ---------------------------------------------------------------------------
def test_s9_equal_freq_contrast_rung3_irreducible() -> None:
    # Case A: r=4 word ACGT uses Markov-1 bg with UNIFORM base composition AND equal word frequency!
    # Therefore BOTH Rung 1 (window & per-seq Fisher) AND Rung 2 do NOT reject, while Rung 3 detects strongly!
    mask4 = Mask((0, 1, 2, 3))
    acgt = masks_mod.str_to_word_code("ACGT")
    corpus4 = synth.generate_equal_freq_contrast(
        n_seqs_per_group=600,
        seq_len=200,
        mask=mask4,
        word_code=acgt,
        interaction_delta=0.8,
        seed=7,
        strand_mode="single",
    )
    tbl4 = contrasts.build_contrast_table(corpus4, mask4, label_levels=("bg", "fg"))
    pres4 = contrasts.count_seq_presence_by_label(corpus4, mask4)

    # Window-level Rung 1 + Rung 2 + Rung 3
    _, scan_win = contrasts.test_contrast_c1_mask(tbl4, alpha_rung=0.05, compute_rungs=True)
    # Per-sequence Fisher Rung 1 (min(600, 600) >= 20)
    _, scan_seq = contrasts.test_contrast_c1_mask(
        tbl4, alpha_rung=0.05, compute_rungs=True, seq_presence_counts=pres4
    )

    assert scan_win.rung3_p[acgt] < 1e-6
    assert scan_win.rung1_p[acgt] > 0.05
    assert scan_win.rung2_p[acgt] > 0.05
    assert scan_win.irreducible_rung[acgt] == 3
    assert scan_win.joint_delta_diff[acgt] > 0.4

    assert scan_seq.rung3_p[acgt] < 1e-6
    assert scan_seq.rung1_p[acgt] > 0.05
    assert scan_seq.rung2_p[acgt] > 0.05
    assert scan_seq.irreducible_rung[acgt] == 3

    # Verify per-sequence Fisher Rung 1 matches scipy.stats.fisher_exact verbatim
    pres_arr, n_fg, n_bg = pres4
    _, p_exact_ref = sp_stats.fisher_exact(
        [[int(pres_arr[acgt, 1]), n_fg - int(pres_arr[acgt, 1])],
         [int(pres_arr[acgt, 0]), n_bg - int(pres_arr[acgt, 0])]],
        alternative="two-sided",
    )
    assert abs(scan_seq.rung1_p[acgt] - float(p_exact_ref)) < 1e-15

    # Small sequence count (< 20) falls back to window-level Rung 1
    small_pres = (np.zeros((256, 2), dtype=np.int64), 10, 10)
    _, scan_fb = contrasts.test_contrast_c1_mask(tbl4, seq_presence_counts=small_pres)
    assert np.allclose(scan_fb.rung1_p, scan_win.rung1_p)

    # compute_rungs=False leaves rung1_p and rung2_p as NaN
    _, scan_norung = contrasts.test_contrast_c1_mask(tbl4, compute_rungs=False)
    assert np.all(np.isnan(scan_norung.rung1_p))
    assert np.all(np.isnan(scan_norung.rung2_p))
    assert scan_norung.irreducible_rung[acgt] == 3

    # Case B: r=3 gapped mask with i.i.d. composition-shifted bg (Rung 1 blind, Rung 3 strong)
    mask3 = Mask((0, 1, 3))
    aac = masks_mod.str_to_word_code("AAC")
    corpus3 = synth.generate_equal_freq_contrast(
        n_seqs_per_group=500,
        seq_len=200,
        mask=mask3,
        word_code=aac,
        interaction_delta=0.6,
        seed=19,
        strand_mode="single",
    )
    tbl3 = contrasts.build_contrast_table(corpus3, mask3, label_levels=("bg", "fg"))
    _, scan3 = contrasts.test_contrast_c1_mask(tbl3, alpha_rung=0.05)
    assert scan3.rung1_p[aac] > 0.05
    assert scan3.rung3_p[aac] < 1e-6
    assert scan3.irreducible_rung[aac] == 3


def test_c1_boundary_zero_cell_haldane_fallback() -> None:
    """Zero cell in obs[a, 1] produces finite Haldane-Anscombe delta & SE without NaN."""
    rng = np.random.default_rng(505)
    obs = rng.poisson(30, size=(4, 4, 2)).astype(np.int64)
    obs[0, 0, 1] = 0
    tbl = MaskCountTable(
        mask=Mask((0, 2)),
        counts=obs,
        n_windows=int(obs.sum()),
        n_loci=int(obs.sum()),
        strand_mode="single",
        label_levels=("bg", "fg"),
    )
    _, scan = contrasts.test_contrast_c1_mask(tbl, t2a_screen_z=0.0)
    assert math.isfinite(scan.joint_delta_diff[0])
    assert scan.joint_delta_diff[0] < 0.0
    assert math.isfinite(scan.se_diff[0]) and scan.se_diff[0] > 0.0
    assert math.isfinite(scan.g2_contrast[0]) and scan.g2_contrast[0] > 0.0
    assert 0.0 <= scan.rung3_p[0] <= 1.0


# ---------------------------------------------------------------------------
# 5. C2 reference-corpus prior converges toward C1 when bg >> fg
# ---------------------------------------------------------------------------
def test_c2_prior_converges_to_c1_as_bg_grows() -> None:
    rng = np.random.default_rng(606)
    mask = Mask((0, 1, 3))
    # Build fg counts with a clear top-order signal on word 5, and base bg counts with different interaction
    fg_counts = rng.poisson(40, size=(4, 4, 4)).astype(np.int64)
    fg_counts[0, 1, 1] += 45  # code 5
    bg_unit = rng.poisson(40, size=(4, 4, 4)).astype(np.int64)
    bg_unit[2, 2, 1] += 25  # background-specific interaction

    fg_tbl = MaskCountTable(
        mask=mask,
        counts=fg_counts,
        n_windows=int(fg_counts.sum()),
        n_loci=int(fg_counts.sum()),
        strand_mode="single",
    )

    g2_diffs: list[float] = []
    delta_diffs: list[float] = []
    for scale in (10, 100, 1000, 10_000):
        bg_scaled = bg_unit * scale
        bg_tbl = MaskCountTable(
            mask=mask,
            counts=bg_scaled,
            n_windows=int(bg_scaled.sum()),
            n_loci=int(bg_scaled.sum()),
            strand_mode="single",
        )
        c2_mask_res, c2_scan, _ = contrasts.test_contrast_c2_prior(
            fg_tbl, bg_tbl, pseudocount=0.5, t2a_screen_z=0.0, max_peel=0
        )

        c1_counts = np.stack([bg_scaled, fg_counts], axis=-1)
        c1_tbl = MaskCountTable(
            mask=mask,
            counts=c1_counts,
            n_windows=int(c1_counts.sum()),
            n_loci=int(c1_counts.sum()),
            strand_mode="single",
            label_levels=("bg", "fg"),
        )
        c1_mask_res, c1_scan = contrasts.test_contrast_c1_mask(
            c1_tbl, t2a_screen_z=0.0, compute_rungs=False
        )

        g2_diffs.append(abs(c2_mask_res.g2 - c1_mask_res.g2))
        delta_diffs.append(abs(c2_scan.delta_hat[5] - c1_scan.joint_delta_diff[5]))

    # Monotonic convergence to C1 limit as bg >> fg
    assert g2_diffs[0] > g2_diffs[1] > g2_diffs[2] > g2_diffs[3]
    assert g2_diffs[-1] < 0.05
    assert delta_diffs[-1] < 1e-3

    # Validation checks
    with pytest.raises(ValueError, match="mask"):
        contrasts.test_contrast_c2_prior(
            fg_tbl,
            MaskCountTable(
                mask=Mask((0, 1, 2)),
                counts=bg_unit,
                n_windows=int(bg_unit.sum()),
                n_loci=int(bg_unit.sum()),
                strand_mode="single",
            ),
        )


# ---------------------------------------------------------------------------
# 6. test_contrast_c1_exact_fibre parity with fibre.exact_fibre_batch
# ---------------------------------------------------------------------------
def test_contrast_c1_exact_fibre_matches_batch() -> None:
    rng = np.random.default_rng(707)
    obs = rng.poisson(12, size=(4, 4, 2)).astype(np.int64)
    tbl = MaskCountTable(
        mask=Mask((0, 2)),
        counts=obs,
        n_windows=int(obs.sum()),
        n_loci=int(obs.sum()),
        strand_mode="single",
        label_levels=("bg", "fg"),
    )

    p_c1, pmin_c1 = contrasts.test_contrast_c1_exact_fibre(tbl)
    p_ref, pmin_ref = fibre.exact_fibre_batch(obs)
    assert np.array_equal(p_c1, p_ref)
    assert np.array_equal(pmin_c1, pmin_ref)

    subset = np.array([0, 5, 10, 15], dtype=np.int32)
    p_sub, pmin_sub = contrasts.test_contrast_c1_exact_fibre(
        tbl, word_codes=subset, alternative="greater", compute_tarone_pmin=True
    )
    p_sub_ref, pmin_sub_ref = fibre.exact_fibre_batch(
        obs, word_codes=subset, alternative="greater", compute_tarone_pmin=True
    )
    assert np.array_equal(p_sub, p_sub_ref)
    assert np.array_equal(pmin_sub, pmin_sub_ref)

    # Validation: reject K=3 and background tables
    tbl_k3 = MaskCountTable(
        mask=Mask((0, 2)),
        counts=np.ones((4, 4, 3), dtype=np.int64),
        n_windows=48,
        n_loci=48,
        strand_mode="single",
        label_levels=("a", "b", "c"),
    )
    with pytest.raises(ValueError, match="binary"):
        contrasts.test_contrast_c1_exact_fibre(tbl_k3)

    tbl_bg = MaskCountTable(
        mask=Mask((0, 2)),
        counts=np.ones((4, 4), dtype=np.int64),
        n_windows=16,
        n_loci=16,
        strand_mode="single",
    )
    with pytest.raises(ValueError, match="binary"):
        contrasts.test_contrast_c1_exact_fibre(tbl_bg)


# ---------------------------------------------------------------------------
# 7. permutation_max_t_c1: determinism, t2b/g2_mask, stratified GC mismatch
# ---------------------------------------------------------------------------
def test_permutation_max_t_c1_determinism_and_stats() -> None:
    corpus = synth.generate_equal_freq_contrast(
        n_seqs_per_group=80,
        seq_len=120,
        mask=Mask((0, 1, 2)),
        word_code=masks_mod.str_to_word_code("ACG"),
        interaction_delta=0.5,
        seed=31,
        strand_mode="both",
    )
    test_masks = [Mask((0, 1)), Mask((0, 1, 2)), Mask((0, 1, 3))]

    for stat_kind in ("t2b", "g2_mask"):
        acc1 = contrasts.permutation_max_t_c1(
            corpus, test_masks, n_perm=16, seed=123, stratified=False, stat=stat_kind
        )
        acc2 = contrasts.permutation_max_t_c1(
            corpus, test_masks, n_perm=16, seed=123, stratified=False, stat=stat_kind
        )
        acc3 = contrasts.permutation_max_t_c1(
            corpus, test_masks, n_perm=16, seed=456, stratified=False, stat=stat_kind
        )
        assert acc1.n_perm == 16
        assert acc1.n_updates == len(test_masks)
        assert np.array_equal(acc1.max_stats, acc2.max_stats)
        assert not np.array_equal(acc1.max_stats, acc3.max_stats)
        assert np.all(np.isfinite(acc1.max_stats))
        assert np.all(acc1.max_stats >= 0.0)

        # Verify empirical_p works cleanly
        p_emp = acc1.empirical_p(np.array([0.0, 1e6]))
        assert p_emp[0] == 1.0
        assert math.isclose(p_emp[1], 1.0 / 17.0, rel_tol=1e-12)

    # Empty mask sequence returns clean accumulator with 0 updates
    acc_empty = contrasts.permutation_max_t_c1(corpus, [], n_perm=8, seed=0)
    assert acc_empty.n_perm == 8
    assert acc_empty.n_updates == 0


def test_permutation_max_t_c1_sparse_zero_cells_and_exact_stat_parity() -> None:
    """Verify sparse zero-cell fallback and exact statistic match against test_contrast_c1_mask."""
    # Short corpus at r=4 creates zero cells in 4^4 x 2 table (triggers NullSpaceFisher fallback)
    corpus = synth.generate_equal_freq_contrast(
        n_seqs_per_group=10,
        seq_len=35,
        mask=Mask((0, 1, 2, 3)),
        word_code=masks_mod.str_to_word_code("ACGT"),
        interaction_delta=0.4,
        seed=55,
        strand_mode="both",
    )
    masks_list = [Mask((0, 1, 2, 3)), Mask((0, 1, 2, 4))]
    for stat_kind in ("t2b", "g2_mask"):
        acc = contrasts.permutation_max_t_c1(
            corpus, masks_list, n_perm=10, seed=5, stratified=False, stat=stat_kind
        )
        assert acc.n_updates == 2
        assert np.all(np.isfinite(acc.max_stats))
        assert np.all(acc.max_stats >= 0.0)

    # Verify exact numerical parity between permutation_max_t_c1 and test_contrast_c1_mask
    # by constructing a corpus with one fixed stratum per label (stratified perm == identity!).
    c_par = synth.generate_equal_freq_contrast(
        n_seqs_per_group=30,
        seq_len=100,
        mask=Mask((0, 1, 2)),
        word_code=masks_mod.str_to_word_code("ACG"),
        interaction_delta=0.5,
        seed=77,
        strand_mode="both",
    )
    c_id = Corpus(
        concat_bases=c_par.concat_bases,
        offsets=c_par.offsets,
        seq_ids=c_par.seq_ids,
        strand_mode=c_par.strand_mode,
        labels=c_par.labels,
        strata=c_par.labels.copy(),  # each stratum is pure-0 or pure-1 => stratified perm is identity!
    )
    for m in (Mask((0, 1, 2)), Mask((0, 1, 3))):  # palindromic + asymmetric both-strand
        tbl = contrasts.build_contrast_table(c_id, m)
        # t2a_screen_z=1e9 forces pure T2b score in g2_contrast (== z_a^2)
        mres, scan_t2b = contrasts.test_contrast_c1_mask(
            tbl, t2a_screen_z=1e9, compute_rungs=False
        )
        acc_g2 = contrasts.permutation_max_t_c1(
            c_id, [m], n_perm=2, seed=0, stratified=True, stat="g2_mask"
        )
        acc_z = contrasts.permutation_max_t_c1(
            c_id, [m], n_perm=2, seed=0, stratified=True, stat="t2b"
        )
        assert abs(acc_g2.max_stats[0] - mres.g2) < 1e-10
        assert abs(acc_z.max_stats[0] - float(np.sqrt(np.max(scan_t2b.g2_contrast)))) < 1e-10


def test_permutation_max_t_c1_stratified_vs_unstratified_gc_mismatch() -> None:
    """Under asymmetric GC-heterogeneity confounding, stratified permutation preserves strata and calibrates null."""
    # 3 strata, all i.i.d. within each stratum (zero true within-stratum interaction):
    # - Stratum 0 (GC=0.20): 45 bg, 5 fg
    # - Stratum 1 (GC=0.80): 45 bg, 5 fg
    # - Stratum 2 (GC=0.50): 10 bg, 90 fg
    # Thus bg is a 50/50 extreme GC mixture (strong Simpson's-paradox 2-way correlation) while
    # fg is mostly homogeneous GC=0.50 -> large spurious differential u_2 between bg and fg!
    seq_len = 150
    c0 = synth.generate_iid(
        50, seq_len, base_probs=(0.40, 0.10, 0.10, 0.40), seed=10, strand_mode="single"
    )
    c1 = synth.generate_iid(
        50, seq_len, base_probs=(0.10, 0.40, 0.40, 0.10), seed=20, strand_mode="single"
    )
    c2 = synth.generate_iid(
        100, seq_len, base_probs=(0.25, 0.25, 0.25, 0.25), seed=30, strand_mode="single"
    )
    concat = np.ascontiguousarray(
        np.concatenate([c0.concat_bases, c1.concat_bases, c2.concat_bases]), dtype=np.uint8
    )
    n_tot = 200
    offsets = np.arange(0, (n_tot + 1) * seq_len, seq_len, dtype=np.int64)
    strata = np.empty(n_tot, dtype=np.int32)
    strata[0:50] = 0
    strata[50:100] = 1
    strata[100:200] = 2

    labels = np.zeros(n_tot, dtype=np.int32)
    labels[45:50] = 1     # 5 fg in stratum 0
    labels[95:100] = 1    # 5 fg in stratum 1
    labels[110:200] = 1   # 90 fg in stratum 2

    corpus = Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=tuple(f"s_{i}" for i in range(n_tot)),
        strand_mode="single",
        labels=labels,
        strata=strata,
    )

    # 1. Verify _draw_binary_permutations preserves exact per-stratum fg counts when stratified=True
    perm_strat = contrasts._draw_binary_permutations(
        labels, n_perm=64, seed=42, strata=strata, stratified=True
    )
    perm_unstrat = contrasts._draw_binary_permutations(
        labels, n_perm=64, seed=42, strata=strata, stratified=False
    )
    assert np.all(perm_strat[strata == 0].sum(axis=0) == 5)
    assert np.all(perm_strat[strata == 1].sum(axis=0) == 5)
    assert np.all(perm_strat[strata == 2].sum(axis=0) == 90)
    assert not np.all(perm_unstrat[strata == 0].sum(axis=0) == 5)

    # 2. Run permutation_max_t_c1 with both stratified=True and stratified=False
    masks_list = [Mask((0, 1)), Mask((0, 2))]
    obs_g2 = max(
        contrasts.test_contrast_c1_mask(
            contrasts.build_contrast_table(corpus, m), compute_rungs=False
        )[0].g2
        for m in masks_list
    )
    acc_strat = contrasts.permutation_max_t_c1(
        corpus, masks_list, n_perm=40, seed=7, stratified=True, stat="g2_mask"
    )
    acc_unstrat = contrasts.permutation_max_t_c1(
        corpus, masks_list, n_perm=40, seed=7, stratified=False, stat="g2_mask"
    )
    assert np.all(np.isfinite(acc_strat.max_stats))
    assert np.all(np.isfinite(acc_unstrat.max_stats))
    # Stratified permutation captures the huge GC-variance confound; unstratified misses it!
    assert float(np.median(acc_strat.max_stats)) > 3.0 * float(np.median(acc_unstrat.max_stats))
    p_strat = float(acc_strat.empirical_p(np.array([obs_g2]))[0])
    p_unstrat = float(acc_unstrat.empirical_p(np.array([obs_g2]))[0])
    assert p_strat > 0.1
    assert p_unstrat < 0.05


# ---------------------------------------------------------------------------
# 8. Quick import & smoke test of bench/bench_kernels.py
# ---------------------------------------------------------------------------
def test_bench_kernels_quick_smoke(capsys: pytest.CaptureFixture[str]) -> None:
    import sys

    bench_path = Path(__file__).resolve().parents[1] / "bench" / "bench_kernels.py"
    assert bench_path.exists()
    spec = importlib.util.spec_from_file_location("bench_kernels", bench_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    try:
        spec.loader.exec_module(mod)
        rc = mod.main(["--quick", "--compare-threads"])
    finally:
        sys.modules.pop(spec.name, None)
    assert rc == 0
    captured = capsys.readouterr()
    assert "Damask Kernel Benchmark Summary" in captured.out
    assert "parity_ok=True" in captured.out
