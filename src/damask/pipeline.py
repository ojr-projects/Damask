"""End-to-end background and contrast scan orchestrators for Damask.

Wires together mask canonicalisation, counting, priors, IPF, core statistical
tests, calibration, multiplicity control, and contrast ladders into two
high-level entry points (:func:`run_background_scan`,
:func:`run_contrast_scan`) plus the strictly descriptive post-scan
:func:`annotate_lowest_irreducible_order` annotator.
"""

from __future__ import annotations

import dataclasses
import itertools
import math
import time
import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy import special, stats as scipy_stats

from damask import (
    calibration,
    contrasts,
    counting,
    decomposition as decomp_mod,
    fibre,
    ipf,
    multiplicity,
    priors,
    stats,
)
from damask._utils import _validate_alpha
from damask.masks import build_canonical_mask_map, build_rc_word_perm
from damask.types import (
    ALPHABET_SIZE,
    BlockCountTables,
    ContrastScanTable,
    Corpus,
    DecompositionConfig,
    GeometryFamilySummary,
    Mask,
    MaskCountTable,
    MaskDecompositionCard,
    MaskTestResult,
    MultiplicitySummary,
    ScanConfig,
    StrandMode,
    WordScanTable,
)

CalibrationMode = Literal["none", "block_jackknife", "gc_cmh", "gc_block_jackknife"]
BackgroundMultiplicityMode = Literal["holm", "bh", "tarone"]
ContrastMode = Literal["C1"]
ContrastMultiplicityMode = Literal["holm", "bh", "tarone", "max_t"]

_INV_SQRT2: float = 1.0 / math.sqrt(2.0)


# ---------------------------------------------------------------------------
# Result dataclasses
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class BackgroundScanResult:
    """Complete result of a Damask background scan.

    ``rejected`` strictly reflects each word's own multiplicity-adjusted
    ``p_adj`` against the active word-level alpha (never propagated across
    alias groups; ``DMK-S17``). For balanced 2-vs-2 groups
    (``T2a_alias_group`` / ``T2b_alias_group``), ``alias_group_rejected`` is
    ``True`` for every member of a group in which at least one member is
    rejected on its own ``p_adj`` (``False`` outside 2-vs-2 groups).
    ``alias_group_z`` and ``alias_group_p`` are descriptive only (no
    family-wise adjustment).

    At least one rejected word means this mask departs from its lower-order
    expectation. Rejected words, and members of a rejected group, are leads,
    not identified motifs.
    """

    config: ScanConfig
    masks: tuple[Mask, ...]
    mask_results: tuple[MaskTestResult, ...]
    words: WordScanTable
    p_adj: np.ndarray
    rejected: np.ndarray
    multiplicity: MultiplicitySummary
    lowest_irreducible_order: np.ndarray
    calibration_applied: str
    elapsed_sec: float
    decomposition_cards: tuple[MaskDecompositionCard, ...] | None = None
    geometry_summaries: tuple[GeometryFamilySummary, ...] | None = None
    bh_q: np.ndarray | None = None
    n_ipf_nonconverged: int = 0
    alias_group_rejected: np.ndarray | None = None


@dataclass(frozen=True)
class ContrastScanResult:
    """Complete result of a Damask ``C1`` / ``C3`` extra-coordinate contrast scan."""

    config: ScanConfig
    masks: tuple[Mask, ...]
    mask_results: tuple[MaskTestResult, ...]
    contrasts: ContrastScanTable
    p_adj: np.ndarray
    rejected: np.ndarray
    multiplicity: MultiplicitySummary
    elapsed_sec: float
    decomposition_cards: tuple[MaskDecompositionCard, ...] | None = None
    geometry_summaries: tuple[GeometryFamilySummary, ...] | None = None
    suppressed_diffuse_mask: np.ndarray | None = None
    n_ipf_nonconverged: int = 0


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------
def _validate_nonneg_int(val: int, name: str) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)) or int(val) < 0:
        raise ValueError(f"{name} must be a non-negative integer, got {val!r}")
    return int(val)


def _corpus_with_strand(corpus: Corpus, strand_mode: StrandMode) -> Corpus:
    if corpus.strand_mode == strand_mode:
        return corpus
    return Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode=strand_mode,
        labels=corpus.labels,
        covariates=corpus.covariates,
        strata=corpus.strata,
    )


def _subset_corpus(corpus: Corpus, seq_indices: np.ndarray) -> Corpus:
    """Build a contiguous CSR sub-``Corpus`` for ``seq_indices`` (without strata)."""
    return corpus.take(seq_indices, keep_strata=False)


def _resolve_masks(
    config: ScanConfig,
    masks: Sequence[Mask] | None,
) -> tuple[Mask, ...]:
    if masks is not None:
        seen: set[Mask] = set()
        resolved: list[Mask] = []
        for m in masks:
            if not isinstance(m, Mask):
                raise TypeError(f"All entries in masks must be Mask instances, got {type(m).__name__}")
            mir = m.mirror()
            canon = mir if (config.strand_mode == "both" and mir.positions < m.positions) else m
            if canon not in seen:
                seen.add(canon)
                resolved.append(canon)
        return tuple(resolved)

    out: list[Mask] = []
    for r in config.orders:
        cmap = build_canonical_mask_map(config.max_span, r, strand_mode=config.strand_mode)
        out.extend(cmap.canonical_masks)
    return tuple(out)


def _empty_word_scan_table() -> WordScanTable:
    return WordScanTable(
        mask_idx=np.empty(0, dtype=np.int32),
        order=np.empty(0, dtype=np.uint8),
        word_code=np.empty(0, dtype=np.uint16),
        obs=np.empty(0, dtype=np.float64),
        exp=np.empty(0, dtype=np.float64),
        delta_hat=np.empty(0, dtype=np.float64),
        delta_is_boundary=np.empty(0, dtype=bool),
        se_delta=np.empty(0, dtype=np.float64),
        kirkwood_log_ratio=np.empty(0, dtype=np.float64),
        z_score=np.empty(0, dtype=np.float64),
        g2_1=np.empty(0, dtype=np.float64),
        deviance_bound=np.empty(0, dtype=np.float64),
        leverage_1_minus_h=np.empty(0, dtype=np.float64),
        p_value=np.empty(0, dtype=np.float64),
        p_min_tarone=np.empty(0, dtype=np.float64),
        peel_step=np.empty(0, dtype=np.int16),
        is_self_conjugate=np.empty(0, dtype=bool),
        test_kind=np.empty(0, dtype=object),
        alias_group=np.empty(0, dtype=np.int32),
        alias_group_rejected=np.empty(0, dtype=bool),
    )


def _concat_word_scan_tables(tables: Sequence[WordScanTable]) -> WordScanTable:
    if not tables:
        return _empty_word_scan_table()
    if len(tables) == 1:
        t0 = tables[0]
        if t0.alias_group is None:
            return WordScanTable(
                mask_idx=t0.mask_idx,
                order=t0.order,
                word_code=t0.word_code,
                obs=t0.obs,
                exp=t0.exp,
                delta_hat=t0.delta_hat,
                delta_is_boundary=t0.delta_is_boundary,
                se_delta=t0.se_delta,
                kirkwood_log_ratio=t0.kirkwood_log_ratio,
                z_score=t0.z_score,
                g2_1=t0.g2_1,
                deviance_bound=t0.deviance_bound,
                leverage_1_minus_h=t0.leverage_1_minus_h,
                p_value=t0.p_value,
                p_min_tarone=t0.p_min_tarone,
                peel_step=t0.peel_step,
                is_self_conjugate=t0.is_self_conjugate,
                test_kind=t0.test_kind,
                alias_group=np.full(len(t0), -1, dtype=np.int32),
                unpeeled_delta_hat=t0.unpeeled_delta_hat,
                unpeeled_z_score=t0.unpeeled_z_score,
                alias_group_z=t0.alias_group_z,
                alias_group_p=t0.alias_group_p,
                alias_group_rejected=t0.alias_group_rejected,
            )
        return t0
    alias_parts: list[np.ndarray] = []
    next_alias_offset = 0
    for t in tables:
        if t.alias_group is None:
            alias_parts.append(np.full(len(t), -1, dtype=np.int32))
        else:
            ag = np.asarray(t.alias_group, dtype=np.int32).copy()
            pos = ag >= 0
            if np.any(pos):
                ag[pos] += next_alias_offset
                next_alias_offset = int(np.max(ag[pos])) + 1
            alias_parts.append(ag)
    has_unp_d = any(t.unpeeled_delta_hat is not None for t in tables)
    has_unp_z = any(t.unpeeled_z_score is not None for t in tables)
    unp_d = (
        np.concatenate(
            [
                (
                    np.asarray(t.unpeeled_delta_hat, dtype=np.float64)
                    if t.unpeeled_delta_hat is not None
                    else np.full(len(t), np.nan, dtype=np.float64)
                )
                for t in tables
            ]
        )
        if has_unp_d
        else None
    )
    unp_z = (
        np.concatenate(
            [
                (
                    np.asarray(t.unpeeled_z_score, dtype=np.float64)
                    if t.unpeeled_z_score is not None
                    else np.full(len(t), np.nan, dtype=np.float64)
                )
                for t in tables
            ]
        )
        if has_unp_z
        else None
    )
    has_ag_z = any(t.alias_group_z is not None for t in tables)
    has_ag_p = any(t.alias_group_p is not None for t in tables)
    has_ag_rej = any(t.alias_group_rejected is not None for t in tables)
    ag_z = (
        np.concatenate(
            [
                (
                    np.asarray(t.alias_group_z, dtype=np.float64)
                    if t.alias_group_z is not None
                    else np.full(len(t), np.nan, dtype=np.float64)
                )
                for t in tables
            ]
        )
        if has_ag_z
        else None
    )
    ag_p = (
        np.concatenate(
            [
                (
                    np.asarray(t.alias_group_p, dtype=np.float64)
                    if t.alias_group_p is not None
                    else np.full(len(t), np.nan, dtype=np.float64)
                )
                for t in tables
            ]
        )
        if has_ag_p
        else None
    )
    ag_rej = (
        np.concatenate(
            [
                (
                    np.asarray(t.alias_group_rejected, dtype=bool)
                    if t.alias_group_rejected is not None
                    else np.zeros(len(t), dtype=bool)
                )
                for t in tables
            ]
        )
        if has_ag_rej
        else None
    )
    return WordScanTable(
        mask_idx=np.concatenate([t.mask_idx for t in tables]),
        order=np.concatenate([t.order for t in tables]),
        word_code=np.concatenate([t.word_code for t in tables]),
        obs=np.concatenate([t.obs for t in tables]),
        exp=np.concatenate([t.exp for t in tables]),
        delta_hat=np.concatenate([t.delta_hat for t in tables]),
        delta_is_boundary=np.concatenate([t.delta_is_boundary for t in tables]),
        se_delta=np.concatenate([t.se_delta for t in tables]),
        kirkwood_log_ratio=np.concatenate([t.kirkwood_log_ratio for t in tables]),
        z_score=np.concatenate([t.z_score for t in tables]),
        g2_1=np.concatenate([t.g2_1 for t in tables]),
        deviance_bound=np.concatenate([t.deviance_bound for t in tables]),
        leverage_1_minus_h=np.concatenate([t.leverage_1_minus_h for t in tables]),
        p_value=np.concatenate([t.p_value for t in tables]),
        p_min_tarone=np.concatenate([t.p_min_tarone for t in tables]),
        peel_step=np.concatenate([t.peel_step for t in tables]),
        is_self_conjugate=np.concatenate([t.is_self_conjugate for t in tables]),
        test_kind=np.concatenate([t.test_kind for t in tables]),
        alias_group=np.concatenate(alias_parts),
        unpeeled_delta_hat=unp_d,
        unpeeled_z_score=unp_z,
        alias_group_z=ag_z,
        alias_group_p=ag_p,
        alias_group_rejected=ag_rej,
    )


def _empty_contrast_scan_table() -> ContrastScanTable:
    return ContrastScanTable(
        mask_idx=np.empty(0, dtype=np.int32),
        order=np.empty(0, dtype=np.uint8),
        word_code=np.empty(0, dtype=np.uint16),
        rung1_p=np.empty(0, dtype=np.float64),
        rung2_p=np.empty(0, dtype=np.float64),
        rung3_p=np.empty(0, dtype=np.float64),
        delta_fg=np.empty(0, dtype=np.float64),
        delta_bg=np.empty(0, dtype=np.float64),
        joint_delta_diff=np.empty(0, dtype=np.float64),
        quick_delta_diff=np.empty(0, dtype=np.float64),
        se_diff=np.empty(0, dtype=np.float64),
        g2_contrast=np.empty(0, dtype=np.float64),
        df=np.empty(0, dtype=np.int16),
        irreducible_rung=np.empty(0, dtype=np.int8),
    )


def _concat_contrast_scan_tables(tables: Sequence[ContrastScanTable]) -> ContrastScanTable:
    if not tables:
        return _empty_contrast_scan_table()
    if len(tables) == 1:
        return tables[0]
    return ContrastScanTable(
        mask_idx=np.concatenate([t.mask_idx for t in tables]),
        order=np.concatenate([t.order for t in tables]),
        word_code=np.concatenate([t.word_code for t in tables]),
        rung1_p=np.concatenate([t.rung1_p for t in tables]),
        rung2_p=np.concatenate([t.rung2_p for t in tables]),
        rung3_p=np.concatenate([t.rung3_p for t in tables]),
        delta_fg=np.concatenate([t.delta_fg for t in tables]),
        delta_bg=np.concatenate([t.delta_bg for t in tables]),
        joint_delta_diff=np.concatenate([t.joint_delta_diff for t in tables]),
        quick_delta_diff=np.concatenate([t.quick_delta_diff for t in tables]),
        se_diff=np.concatenate([t.se_diff for t in tables]),
        g2_contrast=np.concatenate([t.g2_contrast for t in tables]),
        df=np.concatenate([t.df for t in tables]),
        irreducible_rung=np.concatenate([t.irreducible_rung for t in tables]),
    )


def _scan_e1_mask(
    table: MaskCountTable,
    *,
    mask_idx: int,
    tol: float,
    max_iter: int,
) -> tuple[MaskTestResult, WordScanTable, bool]:
    """Run ``E1`` exact 1D fibre + closed-form ``2^r`` Wald test on a single mask."""
    m = table.mask
    r = m.order
    n_cells = ALPHABET_SIZE ** r
    is_pal_both = bool(m.is_palindromic and table.strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)
    codes_all = np.arange(n_cells, dtype=np.intp)
    is_self_conj_all = rc_perm == codes_all
    sel = np.flatnonzero(codes_all <= rc_perm) if is_pal_both else codes_all
    n_rows = int(sel.size)

    # Mask-level T1 summary via uniform-prior M0 IPF (supports Meinshausen & diagnostics).
    m0_res = ipf.ipf(
        table.counts,
        prior=None,
        tol=tol,
        max_iter=max_iter,
        return_log_potentials=False,
        compute_diagnostics=False,
    )
    mask_res = stats.test_mask_t1(table, m0_res)

    # Exact 1D fibre p-values; Tarone p_min only populated when strictly exact
    # (single-strand or asymmetric both-strand masks).
    compute_pmin = not is_pal_both
    p_values, p_min_tarone = fibre.exact_fibre_batch(
        table.counts,
        word_codes=sel,
        compute_tarone_pmin=compute_pmin,
    )

    obs_flat = np.asarray(table.counts, dtype=np.float64).ravel()
    exp_flat = np.asarray(m0_res.expected, dtype=np.float64).ravel()
    kirkwood_sel = stats.kirkwood_log_ratio_all(table.counts, pseudocount=0.5).ravel()[sel].copy()

    delta_hat = np.empty(n_rows, dtype=np.float64)
    delta_is_boundary = np.zeros(n_rows, dtype=bool)
    se_delta = np.empty(n_rows, dtype=np.float64)
    z_score = np.empty(n_rows, dtype=np.float64)

    for i, code in enumerate(sel.tolist()):
        t2r = fibre.collapse_2r(table.counts, code)
        u_hat, se, z_val, _ = fibre.wald_2r(t2r, pseudocount=0.0)
        if not math.isfinite(u_hat) or not math.isfinite(se) or not math.isfinite(z_val):
            delta_is_boundary[i] = True
            u_reg, se_reg, z_reg, _ = fibre.wald_2r(t2r, pseudocount=0.5)
            delta_hat[i] = u_reg
            se_delta[i] = se_reg
            z_score[i] = z_reg
        else:
            delta_hat[i] = u_hat
            se_delta[i] = se
            z_score[i] = z_val

    # Cell deviance bound from M0 fit (halved orbit sum on palindromic both-strand).
    active_all = exp_flat > 0.0
    d_cell = stats._cell_deviance(obs_flat, exp_flat, active_all)
    if is_pal_both:
        d_bound_all = np.where(
            is_self_conj_all,
            0.5 * d_cell,
            0.5 * (d_cell + d_cell[rc_perm]),
        )
    else:
        d_bound_all = d_cell

    word_dtype = np.uint16 if r <= 8 else np.uint32
    kind_label = "E1_fibre_approx" if is_pal_both else "E1_fibre"

    word_tbl = WordScanTable(
        mask_idx=np.full(n_rows, int(mask_idx), dtype=np.int32),
        order=np.full(n_rows, r, dtype=np.uint8),
        word_code=sel.astype(word_dtype),
        obs=obs_flat[sel].copy(),
        exp=exp_flat[sel].copy(),
        delta_hat=delta_hat,
        delta_is_boundary=delta_is_boundary,
        se_delta=se_delta,
        kirkwood_log_ratio=kirkwood_sel,
        z_score=z_score,
        g2_1=np.full(n_rows, np.nan, dtype=np.float64),
        deviance_bound=d_bound_all[sel].copy(),
        leverage_1_minus_h=np.full(n_rows, np.nan, dtype=np.float64),
        p_value=p_values,
        p_min_tarone=p_min_tarone,
        peel_step=np.zeros(n_rows, dtype=np.int16),
        is_self_conjugate=is_self_conj_all[sel].copy(),
        test_kind=np.full(n_rows, kind_label, dtype=object),
        alias_group=np.full(n_rows, -1, dtype=np.int32),
    )
    return mask_res, word_tbl, is_pal_both


def _apply_block_jackknife_to_word_table(
    word_tbl: WordScanTable,
    bvar: calibration.BlockVarianceResult,
) -> None:
    """Update ``se_delta``, ``z_score``, and ``p_value`` in-place via block-jackknife design effect.

    Uses finite-sample Student-t reference ``t_{df_t}`` (``df_t = max(B_eff - 1, 1)``)
    for both unpeeled and peeled rows (``P3-C1``). Non-identifiable rows stay
    ``NaN``; aliased/grouped rows are jackknife-calibrated and harmonized.
    """
    n_rows = len(word_tbl)
    if n_rows == 0:
        return
    no_peels = not bool(np.any(word_tbl.peel_step > 0))
    codes = word_tbl.word_code.astype(np.intp)
    df_t = float(bvar.df_t) if bvar.df_t is not None else max(float(bvar.effective_blocks) - 1.0, 1.0)

    for i in range(n_rows):
        kind_i = str(word_tbl.test_kind[i])
        if kind_i == "non_identifiable":
            continue
        c = int(codes[i])
        v_nom = float(bvar.var_nom[c])
        if v_nom <= 0.0:
            continue
        v_emp = float(bvar.var_emp[c])
        if v_emp <= 0.0:
            word_tbl.se_delta[i] = np.nan
            word_tbl.z_score[i] = np.nan
            word_tbl.p_value[i] = np.nan
            continue

        deff = float(bvar.design_effect[c])
        sqrt_deff = math.sqrt(deff)
        if np.isfinite(word_tbl.se_delta[i]):
            word_tbl.se_delta[i] = float(word_tbl.se_delta[i]) * sqrt_deff

        if no_peels:
            z_cal = float(bvar.z_calibrated[c])
            word_tbl.z_score[i] = z_cal
            word_tbl.p_value[i] = float(bvar.p_calibrated[c])
        else:
            z_cal = float(word_tbl.z_score[i]) / sqrt_deff
            word_tbl.z_score[i] = z_cal
            if math.isfinite(z_cal):
                word_tbl.p_value[i] = float(2.0 * scipy_stats.t.sf(abs(z_cal), df=df_t))

    # Reconcile alias groups after jackknife scaling (Pass 13 [CRITICAL], DMK-S17).
    if word_tbl.alias_group is not None:
        uniq_gids = np.unique(word_tbl.alias_group[word_tbl.alias_group >= 0])
        for gid in uniq_gids.tolist():
            grp_rows = np.flatnonzero(word_tbl.alias_group == gid)
            if grp_rows.size == 0:
                continue
            kinds_g = {str(word_tbl.test_kind[r_i]) for r_i in grp_rows.tolist()}
            if kinds_g & {"T2a_alias_group", "T2b_alias_group"}:
                deffs_g = [
                    float(bvar.design_effect[int(codes[r_i])])
                    for r_i in grp_rows.tolist()
                    if float(bvar.var_nom[int(codes[r_i])]) > 0.0
                    and math.isfinite(float(bvar.design_effect[int(codes[r_i])]))
                ]
                med_deff = max(1.0, float(np.median(deffs_g))) if deffs_g else 1.0
                ord_g = int(word_tbl.order[grp_rows[0]])
                if word_tbl.alias_group_z is not None:
                    new_ag_z = word_tbl.alias_group_z[grp_rows] / math.sqrt(med_deff)
                    word_tbl.alias_group_z[grp_rows] = new_ag_z
                    if word_tbl.alias_group_p is not None:
                        new_ag_p = np.array(
                            [
                                min(1.0, float(3 * ord_g) * float(2.0 * scipy_stats.t.sf(abs(zv), df=df_t)))
                                if math.isfinite(zv)
                                else float("nan")
                                for zv in new_ag_z.tolist()
                            ],
                            dtype=np.float64,
                        )
                        word_tbl.alias_group_p[grp_rows] = new_ag_p
                # Enforce DMK-S17 JK departure + 2+/2- sign gate on unpeeled post-peel groups.
                if np.all(word_tbl.peel_step[grp_rows] == 0):
                    zg = word_tbl.z_score[grp_rows]
                    n_pos = int(np.count_nonzero(np.isfinite(zg) & (zg > 0.0)))
                    n_neg = int(np.count_nonzero(np.isfinite(zg) & (zg < 0.0)))
                    if (
                        grp_rows.size != 4
                        or not np.all(np.isfinite(zg))
                        or float(np.min(np.abs(zg))) < 1.50
                        or n_pos != 2
                        or n_neg != 2
                    ):
                        word_tbl.alias_group[grp_rows] = -1
                        if word_tbl.alias_group_z is not None:
                            word_tbl.alias_group_z[grp_rows] = np.nan
                        if word_tbl.alias_group_p is not None:
                            word_tbl.alias_group_p[grp_rows] = np.nan
                        word_tbl.test_kind[grp_rows] = "T2b"
            elif kinds_g & {"T2a_aliased", "T2b_aliased"}:
                fin_p = [
                    float(word_tbl.p_value[r_i])
                    for r_i in grp_rows.tolist()
                    if math.isfinite(float(word_tbl.p_value[r_i]))
                ]
                shared_p = max(fin_p) if fin_p else float("nan")
                word_tbl.p_value[grp_rows] = shared_p
                if word_tbl.alias_group_p is not None:
                    word_tbl.alias_group_p[grp_rows] = shared_p
                if word_tbl.alias_group_z is not None:
                    word_tbl.alias_group_z[grp_rows] = word_tbl.z_score[grp_rows]


def _apply_background_multiplicity(
    words: WordScanTable,
    mask_results: Sequence[MaskTestResult],
    *,
    multiplicity_mode: BackgroundMultiplicityMode,
    alpha: float,
    tarone_exact: bool,
) -> tuple[np.ndarray, np.ndarray, MultiplicitySummary]:
    if multiplicity_mode == "holm":
        return multiplicity.holm_adjust(words.p_value, alpha=alpha)
    if multiplicity_mode == "bh":
        return multiplicity.bh_adjust(words.p_value, alpha=alpha)
    if multiplicity_mode == "tarone":
        t_mode: Literal["exact", "asymptotic"] = "exact" if tarone_exact else "asymptotic"
        return multiplicity.tarone_fwer(
            words.p_value,
            words.p_min_tarone,
            alpha=alpha,
            mode=t_mode,
        )
    raise ValueError(
        f"Invalid multiplicity_mode={multiplicity_mode!r}; expected one of "
        "'holm', 'bh', 'tarone'"
    )


# ---------------------------------------------------------------------------
# Strictly descriptive post-scan lowest_irreducible_order annotator
# ---------------------------------------------------------------------------
def annotate_lowest_irreducible_order(
    masks: Sequence[Mask],
    words: WordScanTable,
    rejected: np.ndarray,
    *,
    strand_mode: StrandMode | None = None,
) -> np.ndarray:
    """Annotate each rejected sparse word with its lowest rejected sub-word order.

    **Strictly descriptive post-scan annotation:** never gates testing of order
    ``r`` on rejections at order ``r - 1``.

    For every rejected row ``(mask S, word a)`` of order ``r``:

    - Inspects all proper sub-masks ``S' subset S`` of size ``2 <= r' < r``,
      shifted to anchor at ``0`` (``s'_0 = 0``), together with the induced
      sub-word ``a_{S'}``.
    - If any anchored proper sub-word is present and rejected in ``words``,
      assigns the smallest such order ``r'``; otherwise assigns ``r``.
    - Non-rejected rows receive ``0``.

    Handles double-strand canonicalised tables cleanly: when ``strand_mode == "both"``,
    or when ``strand_mode is None`` and ``(S', a_{S'})`` is absent from ``words``
    (e.g. mirrored asymmetric sub-mask or non-canonical palindromic orbit), also
    checks ``(mirror(S'), rc(a_{S'}))``.

    Returns
    -------
    np.ndarray
        ``int8`` array of length ``len(words)``.
    """
    if strand_mode is not None and strand_mode not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {strand_mode!r}")

    n_rows = len(words)
    rej = np.asarray(rejected, dtype=bool)
    if rej.ndim != 1 or len(rej) != n_rows:
        raise ValueError(
            f"rejected must be a 1D boolean array of length len(words)={n_rows}, got shape={rej.shape}"
        )

    out = np.zeros(n_rows, dtype=np.int8)
    if n_rows == 0 or not np.any(rej):
        return out

    mask_list = list(masks)
    n_masks = len(mask_list)
    mask_positions = [m.positions for m in mask_list]

    mask_idx_arr = words.mask_idx
    word_code_arr = words.word_code
    order_arr = words.order

    if n_rows > 0 and (int(mask_idx_arr.min()) < 0 or int(mask_idx_arr.max()) >= n_masks):
        raise ValueError(
            f"words.mask_idx entries must lie in [0, {n_masks}), "
            f"got range [{int(mask_idx_arr.min())}, {int(mask_idx_arr.max())}]"
        )

    # Index all present and all rejected (anchored_mask_positions, word_code) pairs.
    present_pairs: set[tuple[tuple[int, ...], int]] = set()
    rejected_pairs: set[tuple[tuple[int, ...], int]] = set()
    for i in range(n_rows):
        pair = (mask_positions[int(mask_idx_arr[i])], int(word_code_arr[i]))
        present_pairs.add(pair)
        if rej[i]:
            rejected_pairs.add(pair)

    rej_indices = np.flatnonzero(rej)
    for i in rej_indices.tolist():
        m_pos = mask_positions[int(mask_idx_arr[i])]
        r = int(order_arr[i])
        code = int(word_code_arr[i])

        if r <= 2:
            out[i] = r
            continue

        bases = [(code >> (2 * (r - 1 - j))) & 0b11 for j in range(r)]
        found_order = r

        for sub_r in range(2, r):
            matched = False
            for idx_tuple in itertools.combinations(range(r), sub_r):
                anchor = m_pos[idx_tuple[0]]
                sub_pos = tuple(m_pos[j] - anchor for j in idx_tuple)
                sub_code = 0
                for j in idx_tuple:
                    sub_code = (sub_code << 2) | bases[j]

                sub_pair = (sub_pos, sub_code)
                if sub_pair in rejected_pairs:
                    matched = True
                    break

                # Double-strand canonical lookup: mirrored mask + reverse-complement sub-word.
                if strand_mode == "both" or (
                    strand_mode is None and sub_pair not in present_pairs
                ):
                    last = sub_pos[-1]
                    mir_pos = tuple(last - p for p in reversed(sub_pos))
                    rc_code = 0
                    for j in reversed(idx_tuple):
                        rc_code = (rc_code << 2) | (3 - bases[j])
                    if (mir_pos, rc_code) in rejected_pairs:
                        matched = True
                        break

            if matched:
                found_order = sub_r
                break

        out[i] = found_order

    return out


# ---------------------------------------------------------------------------
# Background scan orchestrator
# ---------------------------------------------------------------------------
def run_background_scan(
    corpus: Corpus,
    config: ScanConfig | None = None,
    *,
    masks: Sequence[Mask] | None = None,
    calibration_mode: CalibrationMode | None = None,
    multiplicity_mode: BackgroundMultiplicityMode = "holm",
    alpha: float = 0.05,
    rao_scott: bool = False,
    compute_exact_fibre: bool = False,
    max_peel: int = 8,
    n_strata: int = 8,
    gc_window_bp: int | None = 1_000,
    decomposition: DecompositionConfig | None = None,
) -> BackgroundScanResult:
    """Run a full Damask background scan across canonical masks and orders.

    Supports all four explainers (``E1``, ``E2``, ``E3``, ``E4``), calibration
    modes (``"none"``, ``"block_jackknife"``, ``"gc_cmh"``,
    ``"gc_block_jackknife"``), optional Wishart-safe Rao–Scott / studentized
    Rademacher wild-bootstrap scaling of mask-level ``T1``, minimum-effect null
    testing (``config.min_effect_delta0 > 0``), multiplicity controllers
    (``"holm"``, ``"bh"``, ``"tarone"``), and post-scan
    ``lowest_irreducible_order`` annotation.
    """
    t0 = time.perf_counter()

    if not isinstance(corpus, Corpus):
        raise TypeError(f"corpus must be a Corpus instance, got {type(corpus).__name__}")
    if config is None:
        cfg = ScanConfig(strand_mode=corpus.strand_mode)
    else:
        if not isinstance(config, ScanConfig):
            raise TypeError(f"config must be a ScanConfig instance or None, got {type(config).__name__}")
        cfg = dataclasses.replace(config, strand_mode=corpus.strand_mode) if config.strand_mode is None else config

    if cfg.explainer == "E1":
        warnings.warn(
            "Explainer 'E1' exact 1D fibre test is uncalibrated on overlapping/correlated or "
            "palindromic sequences (DMK-S4). Use explainer='E2', 'E3', or 'E4' for calibrated scans.",
            UserWarning,
            stacklevel=2,
        )

    if calibration_mode is None:
        calibration_mode = "none" if cfg.explainer == "E1" else "gc_block_jackknife"

    if calibration_mode not in ("none", "block_jackknife", "gc_cmh", "gc_block_jackknife"):
        raise ValueError(
            f"Invalid calibration_mode={calibration_mode!r}; expected 'none', 'block_jackknife', 'gc_cmh', or 'gc_block_jackknife'"
        )
    if multiplicity_mode not in ("holm", "bh", "tarone"):
        raise ValueError(
            f"Invalid multiplicity_mode={multiplicity_mode!r}; expected one of "
            "'holm', 'bh', 'tarone'"
        )
    if decomposition is not None and cfg.explainer == "E1":
        raise ValueError("decomposition is not supported with explainer='E1' (exact 1D fibre)")
    a = _validate_alpha(alpha)
    max_peel_i = _validate_nonneg_int(max_peel, "max_peel")

    if calibration_mode in ("gc_cmh", "gc_block_jackknife") and cfg.explainer not in ("E2", "E3", "E4"):
        raise ValueError(
            f"calibration_mode={calibration_mode!r} supports explainer 'E2', 'E3', or 'E4', got {cfg.explainer!r}"
        )
    if calibration_mode == "block_jackknife" and cfg.explainer not in ("E2", "E3"):
        raise ValueError(
            f"calibration_mode='block_jackknife' supports explainer 'E2' or 'E3', got {cfg.explainer!r}"
        )
    if rao_scott and cfg.explainer not in ("E2", "E3", "E4"):
        raise ValueError(
            f"rao_scott=True supports explainer 'E2', 'E3', or 'E4', got {cfg.explainer!r}"
        )

    work_corpus = _corpus_with_strand(corpus, cfg.strand_mode)
    resolved_masks = _resolve_masks(cfg, masks)

    if cfg.explainer == "E4":
        for m in resolved_masks:
            if m.span > cfg.e4_max_span:
                raise ValueError(
                    f"mask {m.positions} has span={m.span} exceeding config.e4_max_span={cfg.e4_max_span}; "
                    "use explainer='E3' for larger spans"
                )

    if calibration_mode == "gc_block_jackknife":
        cal_label = "gc_block_jackknife+rao_scott"
    elif calibration_mode == "block_jackknife":
        cal_label = "block_jackknife+rao_scott" if rao_scott else "block_jackknife"
    elif calibration_mode == "gc_cmh":
        cal_label = "gc_cmh+rao_scott" if rao_scott else "gc_cmh"
    else:
        cal_label = "rao_scott" if rao_scott else "none"

    if not resolved_masks:
        empty_words = _empty_word_scan_table()
        p_adj, rejected, mult_summary = _apply_background_multiplicity(
            empty_words,
            (),
            multiplicity_mode=multiplicity_mode,
            alpha=a,
            tarone_exact=(cfg.explainer == "E1" and cfg.min_effect_delta0 == 0.0),
        )
        return BackgroundScanResult(
            config=cfg,
            masks=(),
            mask_results=(),
            words=empty_words,
            p_adj=p_adj,
            rejected=rejected,
            multiplicity=mult_summary,
            lowest_irreducible_order=np.empty(0, dtype=np.int8),
            calibration_applied=cal_label,
            elapsed_sec=float(time.perf_counter() - t0),
        )

    # Batch-count all masks once (used across E1, E2, E3, and mask-level T1 for E4/gc_cmh).
    count_tables = counting.count_masks(work_corpus, resolved_masks)

    # Pre-count needed contiguous single-strand (m + 1)-mers once for mixture-aware E3 (P3-M2).
    kmer_counts_by_k: dict[int, np.ndarray] = {}
    if cfg.explainer == "E3":
        single_corpus = _corpus_with_strand(work_corpus, "single")
        needed_ks = sorted(
            {
                priors.markov_order_for_mask(m) + 1
                for m in resolved_masks
                if priors.markov_order_for_mask(m) >= 1
            }
        )
        for k in needed_ks:
            kmer_counts_by_k[k] = counting.count_contiguous_kmers(single_corpus, k)

    need_pmin_non_e1 = (cfg.explainer != "E1") and (
        compute_exact_fibre or multiplicity_mode == "tarone"
    )

    mask_results_list: list[MaskTestResult] = []
    word_tables_list: list[WordScanTable] = []
    word_df_t_list: list[np.ndarray] = []
    raw_decomp_cards: list[MaskDecompositionCard] = []
    e1_pal_both_warned = False
    sparse_warned = False
    r2_gc_warned = False
    n_sparse_masked_total = 0
    n_ipf_nc_total = 0
    any_insufficient_blocks = False

    # Adaptive Besag-Clifford MC cap so multi-mask decomposition FWER is never
    # starved by a 5e-4 floor (CRITICAL-2).
    decomp_max_boot: int | None = None
    if decomposition is not None and resolved_masks:
        _ord_counts: dict[int, int] = {}
        _skip_r2 = (calibration_mode in ("gc_cmh", "gc_block_jackknife")) and (cfg.min_effect_delta0 == 0.0)
        for _m_b in resolved_masks:
            if _skip_r2 and _m_b.order == 2:
                continue
            _ord_counts[_m_b.order] = _ord_counts.get(_m_b.order, 0) + 1
        if _ord_counts:
            _eff_a_d = a * (
                float(decomposition.joint_fwer_split[1])
                if decomposition.joint_fwer_split is not None
                else 1.0
            )
            _min_w_m = 1.0 / (float(len(_ord_counts)) * float(max(_ord_counts.values())))
            _p_target = max(_eff_a_d * _min_w_m, 1e-6)
            decomp_max_boot = min(200_000, max(1999, int(math.ceil(25.0 / _p_target))))

    for idx, (m, tbl) in enumerate(zip(resolved_masks, count_tables)):
        is_pal_both = bool(m.is_palindromic and cfg.strand_mode == "both")
        cur_df_t = np.full(0, np.inf, dtype=np.float64)

        if cfg.explainer == "E1":
            m_res, w_tbl, used_pal_both = _scan_e1_mask(
                tbl,
                mask_idx=idx,
                tol=cfg.ipf_tol,
                max_iter=cfg.ipf_max_iter,
            )
            if used_pal_both and not e1_pal_both_warned:
                warnings.warn(
                    "Explainer 'E1' exact 1D fibre inference is not strictly exact on palindromic "
                    "double-strand masks (S == mirror(S), strand_mode='both'); rows are marked "
                    "'E1_fibre_approx' and p_min_tarone is left NaN.",
                    UserWarning,
                    stacklevel=2,
                )
                e1_pal_both_warned = True
            mask_results_list.append(m_res)
            word_tables_list.append(w_tbl)
            word_df_t_list.append(np.full(len(w_tbl), np.inf, dtype=np.float64))
            continue

        use_unified_cmh = (cfg.explainer == "E4") or (calibration_mode in ("gc_cmh", "gc_block_jackknife"))
        is_r2_desc_gc = False
        mask_insufficient_blocks = False
        if use_unified_cmh:
            use_gc = calibration_mode in ("gc_cmh", "gc_block_jackknife")
            use_e4 = cfg.explainer == "E4"
            cmh_mode: Literal["gc_cmh", "e4", "e4_gc_cmh"] = (
                "e4_gc_cmh" if (use_e4 and use_gc) else ("e4" if use_e4 else "gc_cmh")
            )
            want_blocks = (calibration_mode == "gc_block_jackknife") or rao_scott
            cmh_res = calibration.stratified_cmh_core(
                work_corpus,
                m,
                mode=cmh_mode,
                n_strata=int(n_strata) if use_gc else 1,
                gc_window_bp=gc_window_bp if use_gc else None,
                prior_mode="E3" if cfg.explainer == "E3" else "E2",
                pseudocount=cfg.prior_pseudocount,
                e4_max_span=cfg.e4_max_span,
                min_expected_cell=cfg.min_expected_cell,
                block_size=cfg.block_size if want_blocks else None,
                max_blocks=cfg.max_blocks,
                mask_idx=idx,
                tol=cfg.ipf_tol,
                max_iter=cfg.ipf_max_iter,
                compute_blocks=want_blocks,
                max_peel=max_peel_i,
                peel_alpha=cfg.peel_alpha,
                use_jk_peel_gate=(calibration_mode == "gc_block_jackknife"),
                max_boot=decomp_max_boot,
                seed=cfg.seed,
            )
            w_tbl = cmh_res.word_table
            m_res = cmh_res.mask_result
            n_ipf_nc_total += int(getattr(cmh_res, "n_ipf_nonconverged", 0))
            if bool(getattr(cmh_res, "insufficient_blocks", False)):
                mask_insufficient_blocks = True
                any_insufficient_blocks = True
            if calibration_mode == "gc_block_jackknife" and cmh_res.word_p_jk is not None and cmh_res.word_z_jk is not None:
                w_tbl.z_score[:] = cmh_res.word_z_jk
                w_tbl.p_value[:] = cmh_res.word_p_jk
                if cmh_res.word_se_jk is not None:
                    w_tbl.se_delta[:] = cmh_res.word_se_jk
                df_t_val = float(cmh_res.df_t) if cmh_res.df_t is not None else np.inf
                cur_df_t = np.full(len(w_tbl), df_t_val, dtype=np.float64)
            else:
                cur_df_t = np.full(len(w_tbl), np.inf, dtype=np.float64)

            # P4-B4: unaligned isochore boundaries bias r==2 under GC stratification.
            if use_gc and m.order == 2 and cfg.min_effect_delta0 == 0.0 and len(w_tbl) > 0:
                is_r2_desc_gc = True
                if not r2_gc_warned:
                    warnings.warn(
                        "Under GC stratification with min_effect_delta0=0, r=2 masks are "
                        "reported as descriptive (p_value=NaN, excluded from FWER family) "
                        "because unaligned isochore edges bias GC-stratified windows (P4-B4). Set "
                        "min_effect_delta0 > 0 to test r=2 against a minimum effect.",
                        UserWarning,
                        stacklevel=2,
                    )
                    r2_gc_warned = True
                w_tbl.p_value[:] = np.nan
                w_tbl.test_kind[:] = "descriptive_r2_gc"
                m_res = MaskTestResult(
                    mask=m_res.mask,
                    g2=m_res.g2,
                    df=m_res.df,
                    p_value=float(np.nan),
                    rs_scale=m_res.rs_scale,
                    df_eff=m_res.df_eff,
                    ipf=m_res.ipf,
                )
        else:
            # E2 or E3 primary scan with orbit peeling (mixture-aware E3 for both-strand).
            if cfg.explainer == "E3":
                m_ord = priors.markov_order_for_mask(m)
                k_arr = None if m_ord == 0 else kmer_counts_by_k[m_ord + 1]
                q_prior = priors.markov_mixture_prior_for_mask(
                    m,
                    k_arr,
                    pseudocount=cfg.prior_pseudocount,
                    strand_mode=cfg.strand_mode,
                )
            else:
                q_prior = None

            block_tbl: BlockCountTables | None = None
            bvar: calibration.BlockVarianceResult | None = None
            if (calibration_mode == "block_jackknife" or rao_scott) and tbl.n_windows > 0:
                eff_bs_nc, _ = calibration._resolve_block_and_gc_sizes(
                    work_corpus, m, cfg.block_size, None
                )
                block_tbl = counting.count_mask_blocks(
                    work_corpus,
                    m,
                    block_size=int(eff_bs_nc if eff_bs_nc is not None else cfg.block_size),
                    max_blocks=cfg.max_blocks,
                )

            if calibration_mode == "block_jackknife" and block_tbl is not None and block_tbl.n_blocks >= 2:
                m_res0, w_tbl0, fisher0 = stats.scan_mask_with_peeling(
                    tbl,
                    prior=q_prior,
                    mask_idx=idx,
                    t2a_screen_z=cfg.t2a_screen_z,
                    peel_alpha=cfg.peel_alpha,
                    max_peel=0,
                    tol=cfg.ipf_tol,
                    max_iter=cfg.ipf_max_iter,
                )
                bvar = calibration.block_jackknife_variance(
                    tbl, block_tbl, m_res0.ipf, fisher0, min_expected_cell=cfg.min_expected_cell
                )
                df_t_b = (
                    float(bvar.df_t)
                    if bvar.df_t is not None
                    else max(float(bvar.effective_blocks) - 1.0, 1.0)
                )
                cur_df_t = np.full(len(w_tbl0), df_t_b, dtype=np.float64)
                valid_p = bvar.p_calibrated[np.isfinite(bvar.p_calibrated)]
                has_cal_peel = bool(
                    max_peel_i > 0 and valid_p.size > 0 and np.any(valid_p < cfg.peel_alpha)
                )
                if has_cal_peel:
                    valid_deff = bvar.design_effect[
                        np.isfinite(bvar.design_effect) & (bvar.var_nom > 0.0)
                    ]
                    deff_scale = (
                        max(1.0, float(np.median(valid_deff))) if valid_deff.size > 0 else 1.0
                    )
                    t_peel_crit = float(scipy_stats.t.isf(0.5 * cfg.peel_alpha, df=df_t_b))
                    peel_alpha_cal = float(
                        special.erfc(t_peel_crit * math.sqrt(deff_scale) * _INV_SQRT2)
                    )
                    peel_alpha_cal = min(cfg.peel_alpha, max(peel_alpha_cal, 1e-300))
                    m_res, w_tbl, fisher0 = stats.scan_mask_with_peeling(
                        tbl,
                        prior=q_prior,
                        mask_idx=idx,
                        t2a_screen_z=cfg.t2a_screen_z,
                        peel_alpha=peel_alpha_cal,
                        max_peel=max_peel_i,
                        tol=cfg.ipf_tol,
                        max_iter=cfg.ipf_max_iter,
                    )
                else:
                    m_res, w_tbl = m_res0, w_tbl0
                if m_res0.ipf is not None and not m_res0.ipf.converged:
                    n_ipf_nc_total += 1
                if has_cal_peel and m_res.ipf is not None and not m_res.ipf.converged:
                    n_ipf_nc_total += 1
                _apply_block_jackknife_to_word_table(w_tbl, bvar)
                # DMK-S21: keep fail-closed NaN after jackknife scaling if any solve did not converge.
                if (m_res0.ipf is not None and not m_res0.ipf.converged) or (
                    has_cal_peel and m_res.ipf is not None and not m_res.ipf.converged
                ):
                    w_tbl.p_value[:] = np.nan
                    w_tbl.z_score[:] = np.nan
                    m_res = MaskTestResult(
                        mask=m_res.mask, g2=m_res.g2, df=m_res.df, p_value=float("nan"),
                        rs_scale=m_res.rs_scale, df_eff=m_res.df_eff, ipf=m_res.ipf,
                    )
            else:
                m_res, w_tbl, fisher0 = stats.scan_mask_with_peeling(
                    tbl,
                    prior=q_prior,
                    mask_idx=idx,
                    t2a_screen_z=cfg.t2a_screen_z,
                    peel_alpha=cfg.peel_alpha,
                    max_peel=max_peel_i,
                    tol=cfg.ipf_tol,
                    max_iter=cfg.ipf_max_iter,
                )
                if m_res.ipf is not None and not m_res.ipf.converged:
                    n_ipf_nc_total += 1
                cur_df_t = np.full(len(w_tbl), np.inf, dtype=np.float64)

            if rao_scott and block_tbl is not None and block_tbl.n_blocks >= 2:
                m_res = calibration.rao_scott_scale_t1(
                    m_res, tbl, block_tbl, fisher0, max_boot=decomp_max_boot
                )
            if m_res.ipf is not None and not m_res.ipf.converged:
                w_tbl.p_value[:] = np.nan
                w_tbl.z_score[:] = np.nan
                m_res = MaskTestResult(
                    mask=m_res.mask, g2=m_res.g2, df=m_res.df, p_value=float("nan"),
                    rs_scale=m_res.rs_scale, df_eff=m_res.df_eff, ipf=m_res.ipf,
                )
            b_eff_nc = 0.0
            if block_tbl is not None and block_tbl.n_blocks > 0:
                _bw = block_tbl.block_windows.astype(np.float64)
                _bt = float(_bw.sum())
                _bsq = float(np.sum(_bw * _bw))
                b_eff_nc = (_bt * _bt) / _bsq if _bsq > 0.0 else 0.0
            if calibration_mode == "block_jackknife" and (block_tbl is None or block_tbl.n_blocks < 4 or b_eff_nc < 4.0):
                # DMK-S3: fail closed on insufficient effective blocks for non-CMH block jackknife too.
                mask_insufficient_blocks = True
                any_insufficient_blocks = True
                w_tbl.p_value[:] = np.nan
                w_tbl.z_score[:] = np.nan
                m_res = MaskTestResult(
                    mask=m_res.mask, g2=m_res.g2, df=m_res.df, p_value=float("nan"),
                    rs_scale=m_res.rs_scale, df_eff=m_res.df_eff, ipf=m_res.ipf,
                )
                warnings.warn(
                    f"Too few effective jackknife blocks (n_blk={0 if block_tbl is None else block_tbl.n_blocks}, "
                    f"b_eff={b_eff_nc:.2f} < 4) for mask {m.positions}; returning NaN p-values (DMK-S3).",
                    UserWarning,
                    stacklevel=2,
                )
            # DMK-S7: per-cell floor on non-CMH mask omnibus test.
            if (
                cfg.min_expected_cell > 0.0
                and cfg.sparse_policy != "none"
                and m_res.ipf is not None
                and float(np.min(m_res.ipf.expected)) < float(cfg.min_expected_cell)
            ):
                m_res = MaskTestResult(
                    mask=m_res.mask, g2=m_res.g2, df=m_res.df, p_value=float("nan"),
                    rs_scale=m_res.rs_scale, df_eff=m_res.df_eff, ipf=m_res.ipf,
                )

        # Sparse-cell guard for asymptotic E2/E3/E4 scans (P3-C3, P4-B9).
        # If the whole mask violates Cochran's mean-cell-count floor (n_windows / 4^r
        # < min_expected_cell), guard ALL rows of the mask to prevent selection bias
        # where large obs pulls exp just above the threshold on a sparse table.
        if (
            cfg.explainer in ("E2", "E3", "E4")
            and cfg.min_expected_cell > 0.0
            and cfg.sparse_policy != "none"
            and len(w_tbl) > 0
        ):
            n_cells_m = ALPHABET_SIZE ** m.order
            mask_is_sparse = (float(tbl.n_windows) / float(n_cells_m)) < float(cfg.min_expected_cell)
            not_r2_desc = w_tbl.test_kind != "descriptive_r2_gc"
            if use_unified_cmh:
                if mask_is_sparse:
                    sparse_rows = np.flatnonzero(not_r2_desc)
                else:
                    sparse_rows = np.flatnonzero(
                        not_r2_desc
                        & (w_tbl.test_kind != "non_identifiable")
                        & (w_tbl.exp < float(cfg.min_expected_cell))
                    )
                if sparse_rows.size > 0:
                    w_tbl.z_score[sparse_rows] = np.nan
                    w_tbl.p_value[sparse_rows] = np.nan
                    w_tbl.test_kind[sparse_rows] = "sparse_untested"
                    n_sparse_masked_total += int(sparse_rows.size)
                    sparse_warned = True
                elif cmh_res.n_strata_dropped_sparse > 0 and mask_is_sparse:
                    sparse_warned = True
            else:
                if mask_is_sparse:
                    sparse_rows = np.flatnonzero(np.isfinite(w_tbl.p_value))
                else:
                    sparse_rows = np.flatnonzero(
                        np.isfinite(w_tbl.p_value) & (w_tbl.exp < float(cfg.min_expected_cell))
                    )
                if sparse_rows.size > 0:
                    w_tbl.z_score[sparse_rows] = np.nan
                    w_tbl.p_value[sparse_rows] = np.nan
                    w_tbl.test_kind[sparse_rows] = "sparse_untested"
                    n_sparse_masked_total += int(sparse_rows.size)
                    sparse_warned = True

        # Optional exact 1D fibre Tarone p_min population on single-strand / asymmetric masks.
        if need_pmin_non_e1 and not is_pal_both and len(w_tbl) > 0:
            _, p_min = fibre.exact_fibre_batch(
                tbl.counts,
                word_codes=w_tbl.word_code,
                compute_tarone_pmin=True,
            )
            w_tbl.p_min_tarone[:] = p_min

        # Phase 4A: optional mask-level diffuse/focal decomposition card (P4-B1, B16, X1).
        if decomposition is not None:
            is_calibrated_bg = bool(
                (calibration_mode in ("block_jackknife", "gc_cmh", "gc_block_jackknife") or rao_scott)
                and not mask_insufficient_blocks
            )
            overrides_bg: dict[str, bool | None] = {
                "calibrated": is_calibrated_bg,
            }
            if use_unified_cmh:
                d_base_m = (
                    decomp_mod.palindromic_sym_df(m.order)
                    if is_pal_both
                    else (3 ** m.order)
                )
                k_max_d = decomp_mod._default_k_max(d_base_m, decomposition.k_max_cap)
                rc_w_d = build_rc_word_perm(m.order).astype(np.intp)
                n_orbits_d = (
                    int(np.count_nonzero(np.arange(ALPHABET_SIZE ** m.order) <= rc_w_d))
                    if is_pal_both
                    else (ALPHABET_SIZE ** m.order)
                )
                gate_alpha_d = min(
                    float(decomposition.peel_alpha_decomp), 0.05 / max(1, n_orbits_d)
                )
                cmh_decomp = calibration.stratified_cmh_core(
                    work_corpus,
                    m,
                    mode=cmh_mode,
                    n_strata=int(n_strata) if use_gc else 1,
                    gc_window_bp=gc_window_bp if use_gc else None,
                    prior_mode="E3" if cfg.explainer == "E3" else "E2",
                    pseudocount=cfg.prior_pseudocount,
                    e4_max_span=cfg.e4_max_span,
                    min_expected_cell=cfg.min_expected_cell,
                    block_size=cfg.block_size if want_blocks else None,
                    max_blocks=cfg.max_blocks,
                    mask_idx=idx,
                    tol=cfg.ipf_tol,
                    max_iter=cfg.ipf_max_iter,
                    compute_blocks=want_blocks,
                    max_peel=0 if is_r2_desc_gc else k_max_d,
                    peel_alpha=gate_alpha_d,
                    use_jk_peel_gate=(calibration_mode == "gc_block_jackknife"),
                    stop_half_df=True,
                    max_boot=decomp_max_boot,
                    seed=cfg.seed,
                )
                if is_r2_desc_gc:
                    cmh_decomp = dataclasses.replace(
                        cmh_decomp,
                        mask_result=MaskTestResult(
                            mask=cmh_decomp.mask_result.mask,
                            g2=cmh_decomp.mask_result.g2,
                            df=cmh_decomp.mask_result.df,
                            p_value=float(np.nan),
                            rs_scale=cmh_decomp.mask_result.rs_scale,
                            df_eff=cmh_decomp.mask_result.df_eff,
                            ipf=cmh_decomp.mask_result.ipf,
                        ),
                    )
                card = decomp_mod.decompose_background_mask(
                    tbl,
                    cmh_result=cmh_decomp,
                    config=decomposition,
                    alpha=a,
                    admissibility_overrides=overrides_bg,
                    tol=cfg.ipf_tol,
                    max_iter=cfg.ipf_max_iter,
                    max_boot=decomp_max_boot,
                )
            else:
                d_blk: BlockCountTables | None = (
                    block_tbl
                    if (block_tbl is not None and block_tbl.n_blocks >= 2)
                    else None
                )
                post_peel_fn = None
                if (
                    block_tbl is not None
                    and block_tbl.n_blocks >= 4
                    and b_eff_nc >= 4.0
                    and (calibration_mode == "block_jackknife" or rao_scott)
                ):
                    _tbl_c = tbl
                    _blk_c = block_tbl
                    _prior_c = q_prior
                    _is_pal_c = is_pal_both
                    _rc_c = build_rc_word_perm(m.order).astype(np.intp) if is_pal_both else None
                    _tol_c = cfg.ipf_tol
                    _max_iter_c = cfg.ipf_max_iter
                    _min_exp_c = float(cfg.min_expected_cell)
                    _sp_pol_c = cfg.sparse_policy
                    _max_boot_c = decomp_max_boot

                    def _post_peel_nc(blank_mask: np.ndarray) -> MaskTestResult:
                        ipf_p = ipf.ipf(
                            _tbl_c.counts,
                            prior=_prior_c,
                            mask=blank_mask,
                            tol=_tol_c,
                            max_iter=_max_iter_c,
                            compute_diagnostics=False,
                        )
                        tot_p = float(np.sum(_tbl_c.counts))
                        zero_tol_p = (
                            1e-11 * tot_p / float(max(1, int(np.size(_tbl_c.counts))))
                            if (ipf_p.has_boundary_zeros and tot_p > 0.0)
                            else 0.0
                        )
                        f_p = stats.build_null_space_fisher(
                            ipf_p.expected,
                            active_mask=blank_mask,
                            is_palindromic_both_strand=_is_pal_c,
                            rc_word_perm=_rc_c,
                            zero_tol=zero_tol_p,
                        )
                        t1_p = stats.test_mask_t1(_tbl_c, ipf_p, fisher=f_p)
                        if f_p.effective_df > 0:
                            t1_p = calibration.rao_scott_scale_t1(
                                t1_p, _tbl_c, _blk_c, f_p, max_boot=_max_boot_c
                            )
                        active_exp_p = np.asarray(ipf_p.expected, dtype=np.float64).ravel()[
                            np.asarray(blank_mask, dtype=bool).ravel()
                        ]
                        if (
                            _min_exp_c > 0.0
                            and _sp_pol_c != "none"
                            and (active_exp_p.size == 0 or float(np.min(active_exp_p)) < _min_exp_c)
                        ):
                            t1_p = MaskTestResult(
                                mask=t1_p.mask,
                                g2=t1_p.g2,
                                df=t1_p.df,
                                p_value=float("nan"),
                                rs_scale=t1_p.rs_scale,
                                df_eff=t1_p.df_eff,
                                ipf=t1_p.ipf,
                            )
                        return t1_p

                    post_peel_fn = _post_peel_nc

                card = decomp_mod.decompose_background_mask(
                    tbl,
                    prior=q_prior,
                    block_tables=d_blk,
                    omnibus_result=m_res,
                    post_peel_omnibus_fn=post_peel_fn,
                    config=decomposition,
                    alpha=a,
                    admissibility_overrides=overrides_bg,
                    tol=cfg.ipf_tol,
                    max_iter=cfg.ipf_max_iter,
                    max_boot=decomp_max_boot,
                )
            raw_decomp_cards.append(card)

        mask_results_list.append(m_res)
        word_tables_list.append(w_tbl)
        word_df_t_list.append(cur_df_t)

    if sparse_warned:
        warnings.warn(
            f"Masked {n_sparse_masked_total} sparse word test(s) with expected count "
            f"< min_expected_cell={cfg.min_expected_cell} under explainer={cfg.explainer!r} "
            "(excluded from multiplicity family). Set min_expected_cell=0.0 to disable "
            "(or collect more sequence data; DMK-S4/DMK-S7).",
            UserWarning,
            stacklevel=2,
        )

    words = _concat_word_scan_tables(word_tables_list)
    word_df_t_all = (
        np.concatenate(word_df_t_list)
        if word_df_t_list
        else np.empty(0, dtype=np.float64)
    )

    # Optional minimum-effect null H_0: |delta| <= delta0 using jackknife t_{df_t} (P4-B5).
    if cfg.min_effect_delta0 > 0.0 and len(words) > 0:
        keep_nan = np.isnan(words.p_value) | np.isnan(words.delta_hat)
        z_me, p_me = calibration.minimum_effect_test(
            words.delta_hat,
            words.se_delta,
            cfg.min_effect_delta0,
            delta_is_boundary=words.delta_is_boundary,
            df_t=word_df_t_all,
        )
        z_me[keep_nan] = np.nan
        p_me[keep_nan] = np.nan
        words.z_score = z_me
        words.p_value = p_me

    alpha_word = (
        a * float(decomposition.joint_fwer_split[0])
        if (decomposition is not None and decomposition.joint_fwer_split is not None)
        else a
    )
    tarone_exact = (cfg.explainer == "E1") and (cfg.min_effect_delta0 == 0.0)
    p_adj, rejected, mult_summary = _apply_background_multiplicity(
        words,
        mask_results_list,
        multiplicity_mode=multiplicity_mode,
        alpha=alpha_word,
        tarone_exact=tarone_exact,
    )
    # DMK-S17: ``rejected`` strictly follows each word's own ``p_adj``.
    # Record 2-vs-2 group-level rejection status separately in
    # ``alias_group_rejected`` without mutating ``rejected``.
    alias_group_rejected = np.zeros(len(words), dtype=bool)
    if words.alias_group is not None and len(words) > 0:
        is_grp_2v2 = np.isin(words.test_kind, ("T2b_alias_group", "T2a_alias_group")) & (words.alias_group >= 0)
        if np.any(is_grp_2v2 & rejected):
            rej_gids = np.unique(words.alias_group[is_grp_2v2 & rejected])
            alias_group_rejected = is_grp_2v2 & np.isin(words.alias_group, rej_gids)
    words.alias_group_rejected = alias_group_rejected
    bh_q_bg, _, _ = (
        multiplicity.bh_adjust(words.p_value, alpha=a)
        if len(words) > 0
        else (np.empty(0, dtype=np.float64), np.empty(0, dtype=bool), mult_summary)
    )

    decomp_cards_out: tuple[MaskDecompositionCard, ...] | None = None
    geom_summaries_out: tuple[GeometryFamilySummary, ...] | None = None
    if decomposition is not None and raw_decomp_cards:
        decomp_cards_out = decomp_mod.apply_decomposition_fwer(
            raw_decomp_cards,
            alpha=a,
            joint_fwer_split=decomposition.joint_fwer_split,
        )
        geom_summaries_out = decomp_mod.aggregate_geometry_families(decomp_cards_out)
        if decomposition.suppress_diffuse_words and len(words) > 0:
            diffuse_idxs = {
                idx_c for idx_c, c in enumerate(decomp_cards_out) if c.regime == "diffuse"
            }
            supp = np.array(
                [int(mi) in diffuse_idxs for mi in words.mask_idx.tolist()], dtype=bool
            )
            # Flag-only (P4-B17): never mutate rejected.
            words.suppressed_diffuse_mask = supp

    lowest_order = annotate_lowest_irreducible_order(
        resolved_masks,
        words,
        rejected,
        strand_mode=cfg.strand_mode,
    )

    if n_ipf_nc_total > 0:
        warnings.warn(
            f"IPF failed to converge in {n_ipf_nc_total} solve(s) during background scan (DMK-S16).",
            UserWarning,
            stacklevel=2,
        )

    if any_insufficient_blocks:
        cal_label = "insufficient_blocks"

    return BackgroundScanResult(
        config=cfg,
        masks=resolved_masks,
        mask_results=tuple(mask_results_list),
        words=words,
        p_adj=p_adj,
        rejected=rejected,
        multiplicity=mult_summary,
        lowest_irreducible_order=lowest_order,
        calibration_applied=cal_label,
        elapsed_sec=float(time.perf_counter() - t0),
        decomposition_cards=decomp_cards_out,
        geometry_summaries=geom_summaries_out,
        bh_q=bh_q_bg,
        n_ipf_nonconverged=n_ipf_nc_total,
        alias_group_rejected=alias_group_rejected,
    )


# ---------------------------------------------------------------------------
# Contrast scan orchestrator (C1 / C3)
# ---------------------------------------------------------------------------
def run_contrast_scan(
    corpus: Corpus,
    config: ScanConfig | None = None,
    *,
    masks: Sequence[Mask] | None = None,
    mode: ContrastMode = "C1",
    multiplicity_mode: ContrastMultiplicityMode | None = None,
    alpha: float = 0.05,
    compute_rungs: bool = True,
    n_perm: int = 0,
    stratified_perm: bool = True,
    n_strata: int = 8,
    max_peel: int | None = None,
    decomposition: DecompositionConfig | None = None,
    allow_r2_inference: bool = False,
) -> ContrastScanResult:
    """Run a full Damask extra-coordinate contrast scan (``C1`` / ``C3``).

    Builds ``(4,)*r + (K,)`` contrast count tables via
    :func:`damask.contrasts.build_contrast_table` and tests every canonical
    mask via :func:`damask.contrasts.test_contrast_c1_mask`, supporting
    ``"holm"``, ``"bh"``, ``"tarone"`` (``K = 2``), and ``"max_t"`` (default
    one-pass Westfall–Young permutation max-T via
    :func:`damask.contrasts.permutation_max_t_c1`). Returns
    :class:`ContrastScanResult`.
    """
    t0 = time.perf_counter()

    if not isinstance(corpus, Corpus):
        raise TypeError(f"corpus must be a Corpus instance, got {type(corpus).__name__}")
    if config is None:
        cfg = ScanConfig(strand_mode=corpus.strand_mode)
    else:
        if not isinstance(config, ScanConfig):
            raise TypeError(f"config must be a ScanConfig instance or None, got {type(config).__name__}")
        cfg = dataclasses.replace(config, strand_mode=corpus.strand_mode) if config.strand_mode is None else config

    if mode != "C1":
        raise ValueError(f"Invalid contrast mode={mode!r}; only 'C1' is supported (C2 removed per P4-X4)")
    if max_peel is not None:
        warnings.warn(
            f"max_peel={max_peel} is unused in run_contrast_scan and deprecated (DMK-S16).",
            UserWarning,
            stacklevel=2,
        )
    if cfg.min_effect_delta0 > 0.0:
        raise ValueError(
            "run_contrast_scan does not support min_effect_delta0 > 0 (P4-W1); "
            "set min_effect_delta0=0.0"
        )
    a = _validate_alpha(alpha)
    n_perm_i = _validate_nonneg_int(n_perm, "n_perm")
    if max_peel is not None:
        _validate_nonneg_int(max_peel, "max_peel")

    if corpus.labels is None:
        raise ValueError("corpus.labels must not be None for run_contrast_scan")
    labels_arr = np.asarray(corpus.labels)
    if labels_arr.dtype == np.bool_ or not np.issubdtype(labels_arr.dtype, np.integer):
        raise TypeError(f"corpus.labels must have an integer dtype, got {labels_arr.dtype}")
    if labels_arr.size == 0 or int(labels_arr.min()) < 0:
        raise ValueError("corpus.labels must be non-empty and contain non-negative integers")

    unique_labels = np.unique(labels_arr)
    k_levels = int(unique_labels.size)
    if k_levels < 2:
        raise ValueError(
            f"run_contrast_scan requires >= 2 distinct labels in corpus.labels, got {unique_labels.tolist()}"
        )
    is_binary_01 = bool(np.array_equal(unique_labels, np.array([0, 1], dtype=unique_labels.dtype)))

    # Default ALL K>=2 C1 contrasts to GC-stratified one-pass permutation max-T (P4-B11).
    if multiplicity_mode is None:
        multiplicity_mode = "max_t"
        if n_perm_i == 0:
            n_perm_i = 500

    if multiplicity_mode not in ("holm", "bh", "tarone", "max_t"):
        raise ValueError(
            f"Invalid multiplicity_mode={multiplicity_mode!r}; expected one of "
            "'holm', 'bh', 'tarone', 'max_t'"
        )

    work_corpus = _corpus_with_strand(corpus, cfg.strand_mode)
    resolved_masks = _resolve_masks(cfg, masks)

    # ------------------------------------------------------------------
    # C1 / C3: Extra-coordinate contrast scan
    # ------------------------------------------------------------------
    if multiplicity_mode == "tarone" and k_levels != 2:
        raise ValueError(
            f"multiplicity_mode='tarone' in C1 requires binary labels (K=2), got K={k_levels}"
        )
    if multiplicity_mode == "max_t":
        if n_perm_i < 1:
            raise ValueError(f"multiplicity_mode='max_t' requires n_perm >= 1, got {n_perm_i}")
    if cfg.explainer == "E1":
        raise ValueError(
            "explainer='E1' is a background-only exact mode (P4-W1); "
            "use explainer='E3' (or 'E4') with multiplicity_mode='tarone' for exact C1 fibres"
        )
    if cfg.explainer == "E4" and k_levels != 2:
        raise ValueError(
            f"explainer='E4' in run_contrast_scan requires binary labels (K=2), got K={k_levels}"
        )
    if decomposition is not None and k_levels != 2:
        raise ValueError(
            f"decomposition in run_contrast_scan currently supports binary labels (K=2) only, "
            f"got K={k_levels}"
        )
    e4_work_corpus: Corpus | None = None
    if cfg.explainer == "E4":
        warnings.warn(
            "explainer='E4' in run_contrast_scan applies gap-stratified CMH to mask_results only; "
            "word-level contrast statistics remain unstratified C1 (or permutation max_t).",
            UserWarning,
            stacklevel=2,
        )
        if is_binary_01:
            e4_work_corpus = work_corpus
        else:
            _, labels_01 = np.unique(labels_arr, return_inverse=True)
            e4_work_corpus = Corpus(
                concat_bases=work_corpus.concat_bases,
                offsets=work_corpus.offsets,
                seq_ids=work_corpus.seq_ids,
                strand_mode=work_corpus.strand_mode,
                labels=labels_01.astype(np.int64),
                covariates=work_corpus.covariates,
                strata=work_corpus.strata,
            )

    if not resolved_masks:
        empty_contrasts = _empty_contrast_scan_table()
        if multiplicity_mode == "max_t":
            empty_summary = MultiplicitySummary(
                family_size_raw=0,
                family_size_tarone=None,
                bonferroni_p=a,
                holm_cutoff_p=a,
                bh_cutoff_p=None,
                order_budgets=None,
            )
            p_adj = np.empty(0, dtype=np.float64)
            rejected = np.empty(0, dtype=bool)
        elif multiplicity_mode == "tarone":
            p_adj, rejected, empty_summary = multiplicity.tarone_fwer(
                empty_contrasts.rung3_p,
                np.empty(0, dtype=np.float64),
                alpha=a,
                mode="asymptotic",
            )
        elif multiplicity_mode == "bh":
            p_adj, rejected, empty_summary = multiplicity.bh_adjust(
                empty_contrasts.rung3_p,
                alpha=a,
            )
        else:
            p_adj, rejected, empty_summary = multiplicity.holm_adjust(
                empty_contrasts.rung3_p,
                alpha=a,
            )
        return ContrastScanResult(
            config=cfg,
            masks=(),
            mask_results=(),
            contrasts=empty_contrasts,
            p_adj=p_adj,
            rejected=rejected,
            multiplicity=empty_summary,
            elapsed_sec=float(time.perf_counter() - t0),
        )

    alpha_rung = min(a, 1.0 - 1e-12) if a >= 1.0 else a

    mask_results_c1: list[MaskTestResult] = []
    contrast_tables_list: list[ContrastScanTable] = []
    contrast_raw_tables: list[MaskCountTable] = []
    p_min_parts: list[np.ndarray] = []
    c1_sparse_warned = False
    c1_sparse_masked = 0

    n_ipf_nc_c1 = 0
    for idx, m in enumerate(resolved_masks):
        if cfg.explainer == "E4" and m.span > cfg.e4_max_span:
            raise ValueError(
                f"mask.span={m.span} exceeds e4_max_span={cfg.e4_max_span} in run_contrast_scan(explainer='E4')"
            )
        ctbl = contrasts.build_contrast_table(work_corpus, m)
        if decomposition is not None:
            contrast_raw_tables.append(ctbl)
        m_res, c_tbl = contrasts.test_contrast_c1_mask(
            ctbl,
            mask_idx=idx,
            t2a_screen_z=cfg.t2a_screen_z,
            alpha_rung=alpha_rung,
            compute_rungs=compute_rungs,
            tol=cfg.ipf_tol,
            max_iter=cfg.ipf_max_iter,
        )
        if m_res.ipf is not None and not m_res.ipf.converged:
            n_ipf_nc_c1 += 1
        if cfg.explainer == "E4" and e4_work_corpus is not None:
            m_res = contrasts.e4_gap_stratified_contrast_c1(
                e4_work_corpus,
                m,
                e4_max_span=cfg.e4_max_span,
                gc_strata_n=int(n_strata) if stratified_perm else None,
                tol=cfg.ipf_tol,
                max_iter=cfg.ipf_max_iter,
            )
            if m_res.ipf is not None and not m_res.ipf.converged:
                n_ipf_nc_c1 += 1

        # Honor min_expected_cell on non-max_t asymptotic C1 paths (P4-W1).
        if (
            multiplicity_mode != "max_t"
            and cfg.min_expected_cell > 0.0
            and cfg.sparse_policy != "none"
            and len(c_tbl) > 0
        ):
            n_cells_c1 = float(k_levels * (ALPHABET_SIZE ** m.order))
            mask_is_sparse_c1 = (float(ctbl.n_windows) / n_cells_c1) < float(cfg.min_expected_cell)
            if mask_is_sparse_c1:
                sp_c1 = np.flatnonzero(np.isfinite(c_tbl.rung3_p))
            elif m_res.ipf is not None and m_res.ipf.expected.ndim == m.order + 1:
                min_exp = np.min(m_res.ipf.expected, axis=-1).ravel()[c_tbl.word_code.astype(np.intp)]
                sp_c1 = np.flatnonzero(
                    np.isfinite(c_tbl.rung3_p) & (min_exp < float(cfg.min_expected_cell))
                )
            else:
                sp_c1 = np.empty(0, dtype=np.intp)
            if sp_c1.size > 0:
                c_tbl.rung3_p[sp_c1] = np.nan
                c1_sparse_masked += int(sp_c1.size)
                c1_sparse_warned = True

        mask_results_c1.append(m_res)
        contrast_tables_list.append(c_tbl)

        if multiplicity_mode == "tarone":
            is_pal_both = bool(m.is_palindromic and cfg.strand_mode == "both")
            if is_pal_both or len(c_tbl) == 0:
                p_min_parts.append(np.full(len(c_tbl), np.nan, dtype=np.float64))
            else:
                _, p_min = contrasts.test_contrast_c1_exact_fibre(
                    ctbl,
                    word_codes=c_tbl.word_code,
                    compute_tarone_pmin=True,
                )
                p_min_parts.append(p_min)

    if c1_sparse_warned:
        warnings.warn(
            f"Masked {c1_sparse_masked} sparse contrast test(s) with expected count "
            f"< min_expected_cell={cfg.min_expected_cell} under multiplicity_mode={multiplicity_mode!r}. "
            "Use multiplicity_mode='max_t' or min_expected_cell=0.0 to disable.",
            UserWarning,
            stacklevel=2,
        )

    contrasts_table = _concat_contrast_scan_tables(contrast_tables_list)

    alpha_word_c1 = (
        a * float(decomposition.joint_fwer_split[0])
        if (decomposition is not None and decomposition.joint_fwer_split is not None)
        else a
    )
    perm_res: contrasts.PermutationContrastResult | None = None
    if multiplicity_mode == "holm":
        p_adj, rejected, mult_summary = multiplicity.holm_adjust(
            contrasts_table.rung3_p, alpha=alpha_word_c1
        )
    elif multiplicity_mode == "bh":
        p_adj, rejected, mult_summary = multiplicity.bh_adjust(
            contrasts_table.rung3_p, alpha=alpha_word_c1
        )
    elif multiplicity_mode == "tarone":
        p_min_all = (
            np.concatenate(p_min_parts)
            if p_min_parts
            else np.empty(0, dtype=np.float64)
        )
        p_adj, rejected, mult_summary = multiplicity.tarone_fwer(
            contrasts_table.rung3_p,
            p_min_all,
            alpha=alpha_word_c1,
            mode="asymptotic",
        )
    else:
        # multiplicity_mode == "max_t": single-pass K>=2 permutation engine (P4-X3).
        perm_corpus = work_corpus
        if stratified_perm and perm_corpus.strata is None and perm_corpus.n_seqs > 0:
            eff_strata = min(int(n_strata), max(1, perm_corpus.n_seqs // 20))
            gc_vals = calibration._sequence_gc_fractions(perm_corpus)
            auto_strata = calibration._equal_width_gc_bins(gc_vals, eff_strata)
            perm_corpus = Corpus(
                concat_bases=perm_corpus.concat_bases,
                offsets=perm_corpus.offsets,
                seq_ids=perm_corpus.seq_ids,
                strand_mode=perm_corpus.strand_mode,
                labels=perm_corpus.labels,
                covariates=perm_corpus.covariates,
                strata=auto_strata,
            )
        perm_res = contrasts.permutation_max_t_c1(
            perm_corpus,
            resolved_masks,
            n_perm=n_perm_i,
            seed=cfg.seed,
            stratified=stratified_perm,
            tol=cfg.ipf_tol,
            max_iter=cfg.ipf_max_iter,
            min_expected_cell=cfg.min_expected_cell,
            allow_r2_inference=allow_r2_inference,
            alpha=a,
        )
        p_adj = (
            np.concatenate(perm_res.word_p_adj)
            if perm_res.word_p_adj
            else np.empty(0, dtype=np.float64)
        )
        valid_w = ~np.isnan(p_adj)
        m_w = int(valid_w.sum())
        rejected = np.zeros(p_adj.shape, dtype=bool)
        rejected[valid_w] = p_adj[valid_w] <= alpha_word_c1
        mult_summary = MultiplicitySummary(
            family_size_raw=m_w,
            family_size_tarone=None,
            bonferroni_p=alpha_word_c1 / max(m_w, 1),
            holm_cutoff_p=alpha_word_c1,
            bh_cutoff_p=None,
            order_budgets=None,
        )

    c1_decomp_cards: tuple[MaskDecompositionCard, ...] | None = None
    c1_geom_summaries: tuple[GeometryFamilySummary, ...] | None = None
    c1_supp_mask: np.ndarray | None = None
    if decomposition is not None and contrast_raw_tables:
        raw_c1_cards = [
            decomp_mod.decompose_contrast_mask(
                ctbl_i,
                cal_scale=(
                    float(perm_res.mask_c_bf[i_c])
                    if (perm_res is not None and math.isfinite(float(perm_res.mask_c_bf[i_c])))
                    else None
                ),
                config=decomposition,
                alpha=a,
                admissibility_overrides={
                    "calibrated": bool(perm_res is not None),
                    "behrens_fisher_flag": (
                        bool(perm_res.mask_bf_flag[i_c]) if perm_res is not None else None
                    ),
                },
                tol=cfg.ipf_tol,
                max_iter=cfg.ipf_max_iter,
            )
            for i_c, ctbl_i in enumerate(contrast_raw_tables)
        ]
        # Use joint one-pass Westfall-Young max-T Level-1 p-values directly (P4-B2, P4-X3).
        p_overrides_c1: list[float] | None = None
        if perm_res is not None:
            p_overrides_c1 = [
                float("nan")
                if bool(perm_res.mask_excluded_sparse[i_c]) or not math.isfinite(float(perm_res.mask_p_adj[i_c]))
                else float(perm_res.mask_p_adj[i_c])
                for i_c in range(len(raw_c1_cards))
            ]
        c1_decomp_cards = decomp_mod.apply_decomposition_fwer(
            raw_c1_cards,
            alpha=a,
            joint_fwer_split=decomposition.joint_fwer_split,
            p_mask_adj_overrides=p_overrides_c1,
        )
        c1_geom_summaries = decomp_mod.aggregate_geometry_families(c1_decomp_cards)
        if decomposition.suppress_diffuse_words and len(contrasts_table) > 0:
            diff_idxs = {
                i_c for i_c, c in enumerate(c1_decomp_cards) if c.regime == "diffuse"
            }
            c1_supp_mask = np.array(
                [int(mi) in diff_idxs for mi in contrasts_table.mask_idx.tolist()],
                dtype=bool,
            )
            # Flag-only (P4-B17): never mutate rejected!
            contrasts_table.suppressed_diffuse_mask = c1_supp_mask

    if perm_res is not None:
        # DMK-S2: export permutation FWER-calibrated mask p-values directly in mask_results.
        mask_results_c1 = [
            MaskTestResult(
                mask=mr.mask,
                g2=mr.g2,
                df=mr.df,
                p_value=(
                    float("nan")
                    if bool(perm_res.mask_excluded_sparse[i_m])
                    or not math.isfinite(float(perm_res.mask_p_adj[i_m]))
                    else float(perm_res.mask_p_adj[i_m])
                ),
                rs_scale=(
                    float(perm_res.mask_c_bf[i_m])
                    if math.isfinite(float(perm_res.mask_c_bf[i_m]))
                    else None
                ),
                df_eff=mr.df_eff,
                ipf=mr.ipf,
            )
            for i_m, mr in enumerate(mask_results_c1)
        ]

    if n_ipf_nc_c1 > 0:
        warnings.warn(
            f"IPF failed to converge in {n_ipf_nc_c1} solve(s) during contrast scan (DMK-S16).",
            UserWarning,
            stacklevel=2,
        )

    return ContrastScanResult(
        config=cfg,
        masks=resolved_masks,
        mask_results=tuple(mask_results_c1),
        contrasts=contrasts_table,
        p_adj=p_adj,
        rejected=rejected,
        multiplicity=mult_summary,
        elapsed_sec=float(time.perf_counter() - t0),
        decomposition_cards=c1_decomp_cards,
        geometry_summaries=c1_geom_summaries,
        suppressed_diffuse_mask=c1_supp_mask,
        n_ipf_nonconverged=n_ipf_nc_c1,
    )


# ---------------------------------------------------------------------------
# Clean 3-call public API (P4-X6)
# ---------------------------------------------------------------------------
def scan_background(
    corpus: Corpus,
    config: ScanConfig | None = None,
    *,
    masks: Sequence[Mask] | None = None,
    alpha: float = 0.05,
    gc_stratify: bool = True,
    n_strata: int = 8,
    gc_window_bp: int | None = 1_000,
    max_peel: int = 8,
    decomposition: DecompositionConfig | None = None,
) -> BackgroundScanResult:
    """Calibrated background scan (default GC-stratified block jackknife + Holm FWER)."""
    cfg = (
        ScanConfig(strand_mode=corpus.strand_mode)
        if config is None
        else (dataclasses.replace(config, strand_mode=corpus.strand_mode) if config.strand_mode is None else config)
    )
    if cfg.explainer == "E1":
        raise ValueError(
            "explainer='E1' is uncalibrated on overlapping/correlated or palindromic sequences "
            "and is not permitted in scan_background() (DMK-S4). Use explainer='E2', 'E3', or 'E4' "
            "for calibrated scans, or explore() / damask.fibre for diagnostic exact 1D fibre output."
        )
    cal_mode: CalibrationMode = "gc_block_jackknife" if gc_stratify else "block_jackknife"
    mult_mode: BackgroundMultiplicityMode = "holm"
    return run_background_scan(
        corpus,
        cfg,
        masks=masks,
        calibration_mode=cal_mode,
        multiplicity_mode=mult_mode,
        alpha=alpha,
        rao_scott=True,
        max_peel=max_peel,
        n_strata=n_strata,
        gc_window_bp=gc_window_bp,
        decomposition=decomposition,
    )


def scan_contrast(
    corpus: Corpus,
    config: ScanConfig | None = None,
    *,
    masks: Sequence[Mask] | None = None,
    alpha: float = 0.05,
    n_perm: int = 500,
    stratified: bool = True,
    n_strata: int = 8,
    max_peel: int | None = None,
    decomposition: DecompositionConfig | None = None,
    compute_rungs: bool = False,
    allow_r2_inference: bool = False,
) -> ContrastScanResult:
    """Calibrated K>=2 contrast scan (default one-pass Westfall-Young max-T permutation)."""
    return run_contrast_scan(
        corpus,
        config,
        masks=masks,
        mode="C1",
        multiplicity_mode="max_t",
        alpha=alpha,
        n_perm=n_perm,
        stratified_perm=stratified,
        n_strata=n_strata,
        max_peel=max_peel,
        compute_rungs=compute_rungs,
        decomposition=decomposition,
        allow_r2_inference=allow_r2_inference,
    )


def explore(
    corpus: Corpus,
    config: ScanConfig | None = None,
    *,
    masks: Sequence[Mask] | None = None,
    alpha: float = 0.05,
    max_peel: int = 8,
    decomposition: DecompositionConfig | None = None,
) -> BackgroundScanResult:
    """Explicitly uncalibrated nominal background scan for exploratory inspection."""
    res = run_background_scan(
        corpus,
        config,
        masks=masks,
        calibration_mode="none",
        multiplicity_mode="bh",
        alpha=alpha,
        rao_scott=False,
        max_peel=max_peel,
        decomposition=decomposition,
    )
    return BackgroundScanResult(
        config=res.config,
        masks=res.masks,
        mask_results=res.mask_results,
        words=res.words,
        p_adj=res.p_adj,
        rejected=res.rejected,
        multiplicity=res.multiplicity,
        lowest_irreducible_order=res.lowest_irreducible_order,
        calibration_applied="nominal_uncalibrated",
        elapsed_sec=res.elapsed_sec,
        decomposition_cards=res.decomposition_cards,
        geometry_summaries=res.geometry_summaries,
        bh_q=res.bh_q,
        n_ipf_nonconverged=res.n_ipf_nonconverged,
        alias_group_rejected=res.alias_group_rejected,
    )


def scan_trend(
    corpus: Corpus,
    config: ScanConfig | None = None,
    *,
    masks: Sequence[Mask] | None = None,
    covariates: np.ndarray | Sequence[float] | None = None,
    n_perm: int = 500,
    stratified: bool = True,
    n_strata: int = 8,
    min_expected_cell: float | None = None,
    allow_r2_inference: bool = False,
) -> contrasts.TrendContrastResult:
    """Calibrated 1-df trend contrast scan for continuous covariates (``C5``) or rounds (``C9``).

    At ``r >= 3``, ``permutation_trend_c5`` subtracts each sequence's exact
    analytic within-sequence base-shuffle expectation. Neighbouring-base
    (dinucleotide) shifts still leak (``DMK-S20``, ``DMK-S24``): the ``8.5%``
    rate (``134/1600`` masks, ``140/1600`` words vs ``76/1600`` and ``78/1600``
    random) was measured on a small corpus and grows with size to ``729/1000``
    masks and ``914/1000`` words at ``1,000 × 500 nt`` under full CpG depletion
    (``8/100`` under a moderate shift at that size; ``r = 4`` did not leak).
    Absence from *one* dinucleotide-shuffled control does not clear a hit;
    compare against **many** shuffles generated by
    :func:`damask.surrogates.generate_dinucleotide_shuffle` (keeping each
    sequence's covariate). Mask p-values also run at ~10% when the covariate is
    strongly skewed and composition follows it.
    """
    cfg = (
        ScanConfig(strand_mode=corpus.strand_mode)
        if config is None
        else (dataclasses.replace(config, strand_mode=corpus.strand_mode) if config.strand_mode is None else config)
    )
    work_corpus = _corpus_with_strand(corpus, cfg.strand_mode)
    resolved_masks = _resolve_masks(cfg, masks)
    return contrasts.permutation_trend_c5(
        work_corpus,
        resolved_masks,
        covariates=covariates,
        n_perm=n_perm,
        seed=cfg.seed,
        stratified=stratified,
        auto_gc_strata=stratified,
        n_gc_strata=n_strata,
        tol=cfg.ipf_tol,
        max_iter=cfg.ipf_max_iter,
        min_expected_cell=cfg.min_expected_cell if min_expected_cell is None else min_expected_cell,
        allow_r2_inference=allow_r2_inference,
    )


def scan_within_sequence(
    corpus: Corpus,
    config: ScanConfig | None = None,
    *,
    masks: Sequence[Mask] | None = None,
    mode: Literal["C6_bins", "C7_strand"] = "C7_strand",
    n_bins: int = 4,
    bin_scores: Sequence[float] | np.ndarray | None = None,
    n_boot: int = 500,
    min_expected_cell: float | None = None,
    alpha: float = 0.05,
    allow_r2_inference: bool = False,
) -> contrasts.WithinSequenceResult:
    """Calibrated within-sequence contrast scan for position bins (``C6``) or strand (``C7``).

    Both modes require ``strand_mode='single'`` and exclude ``r = 2`` masks by
    default (``NaN`` + warning; ``DMK-S22``). Pass ``allow_r2_inference=True``
    only alongside a within-sequence base-shuffled control. For ``C6_bins``,
    pooled-bin exchangeability is assumed: heterogeneous *between-sequence* GC
    variance across position bins can cause pooled Simpson's-paradox inflation
    (especially at ``r=2``).
    """
    cfg = (
        ScanConfig(strand_mode=corpus.strand_mode)
        if config is None
        else (dataclasses.replace(config, strand_mode=corpus.strand_mode) if config.strand_mode is None else config)
    )
    work_corpus = _corpus_with_strand(corpus, cfg.strand_mode)
    resolved_masks = _resolve_masks(cfg, masks)
    me = cfg.min_expected_cell if min_expected_cell is None else min_expected_cell
    if mode == "C7_strand":
        return contrasts.within_sequence_strand_c7(
            work_corpus,
            resolved_masks,
            block_size=cfg.block_size,
            max_blocks=cfg.max_blocks,
            n_boot=n_boot,
            seed=cfg.seed,
            tol=cfg.ipf_tol,
            max_iter=cfg.ipf_max_iter,
            min_expected_cell=me,
            alpha=alpha,
            allow_r2_inference=allow_r2_inference,
        )
    if mode == "C6_bins":
        return contrasts.within_sequence_bins_c6(
            work_corpus,
            resolved_masks,
            n_bins=n_bins,
            bin_scores=bin_scores,
            n_boot=n_boot,
            seed=cfg.seed,
            tol=cfg.ipf_tol,
            max_iter=cfg.ipf_max_iter,
            min_expected_cell=me,
            alpha=alpha,
            allow_r2_inference=allow_r2_inference,
        )
    raise ValueError(f"mode must be 'C6_bins' or 'C7_strand', got {mode!r}")


__all__ = [
    "BackgroundMultiplicityMode",
    "BackgroundScanResult",
    "CalibrationMode",
    "ContrastMode",
    "ContrastMultiplicityMode",
    "ContrastScanResult",
    "annotate_lowest_irreducible_order",
    "explore",
    "run_background_scan",
    "run_contrast_scan",
    "scan_background",
    "scan_contrast",
    "scan_trend",
    "scan_within_sequence",
]
