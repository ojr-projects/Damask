"""Exploration view and attempt ledger for Damask v1.0 (Spec §4).

Returns ranked word leads and indistinguishable word groups from excess
signatures, with no false-positive promise. Every output carries the mandatory
caution:

    "Leads, not findings. Trying several masks, controls or groupings makes the
    p-values optimistic. Confirm on data you have not used."
"""

from __future__ import annotations

import itertools
import json
import math
from collections.abc import Hashable, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Literal

import numpy as np
from scipy import stats as sp_stats

from damask import multiplicity
from damask.masks import build_rc_word_perm, format_sparse_word
from damask.signature import (
    DEFAULT_COMPOSITION_WINDOW_BP,
    DEFAULT_MIN_CELL_COUNT,
    DEFAULT_N_COMPOSITION_SHUFFLES,
    EXPLORATION_CAUTION,
    ControlKind,
    ControlSpec,
    FrozenSignature,
    SignatureKind,
    SignatureMaskEntry,
    _sanitize_json,
    build_signature,
)
from damask.types import ALPHABET_SIZE, Corpus, Mask

LEDGER_SCHEMA_VERSION = "damask.exploration_ledger.v1"
_COLLINEAR_TOL = 1e-6
_MAG_TIE_RTOL = 1e-6
_MAG_TIE_ATOL = 1e-12


@dataclass(frozen=True)
class WordLead:
    """One ranked word or indistinguishable word group (never names a single culprit inside a group)."""

    mask: Mask
    words: tuple[str, ...]
    word_codes: tuple[int, ...]
    is_group: bool
    group_reasons: tuple[str, ...]
    effect_size: float
    signed_effect: float | None
    se: float
    t_stat: float
    p_value: float
    reproducibility: float
    rank_score: float
    reproducibility_status: Literal["measured", "missing"] = "measured"
    caution: str = EXPLORATION_CAUTION

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "mask": list(self.mask.positions),
                "words": list(self.words),
                "word_codes": list(self.word_codes),
                "is_group": self.is_group,
                "group_reasons": list(self.group_reasons),
                "effect_size": self.effect_size,
                "signed_effect": self.signed_effect,
                "se": self.se,
                "t_stat": self.t_stat,
                "p_value": self.p_value,
                "reproducibility": self.reproducibility,
                "reproducibility_status": self.reproducibility_status,
                "rank_score": self.rank_score,
                "caution": self.caution,
            }
        )


@dataclass(frozen=True)
class MaskExploration:
    """Per-mask exploration summary alongside its ranked word leads."""

    mask: Mask
    status: Literal["tested", "untested"]
    untested_reason: str | None
    excess_norm: float
    omnibus_stat: float
    omnibus_p: float
    reproducibility: float
    n_groups: int
    leads: tuple[WordLead, ...]
    reproducibility_status: Literal["measured", "missing"] = "measured"
    caution: str = EXPLORATION_CAUTION

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "mask": list(self.mask.positions),
                "status": self.status,
                "untested_reason": self.untested_reason,
                "excess_norm": self.excess_norm,
                "omnibus_stat": self.omnibus_stat,
                "omnibus_p": self.omnibus_p,
                "reproducibility": self.reproducibility,
                "reproducibility_status": self.reproducibility_status,
                "n_groups": self.n_groups,
                "leads": [ld.to_dict() for ld in self.leads],
                "caution": self.caution,
            }
        )


@dataclass(frozen=True)
class ExplorationResult:
    """Top-level exploration output with mandatory caution (Spec §4)."""

    source_name: str
    kind: SignatureKind
    control_kind: ControlKind
    calibration_label: str
    input_hash: str
    masks: tuple[MaskExploration, ...]
    ranked_leads: tuple[WordLead, ...]
    caution: str = EXPLORATION_CAUTION

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "source_name": self.source_name,
                "kind": self.kind,
                "control_kind": self.control_kind,
                "calibration_label": self.calibration_label,
                "input_hash": self.input_hash,
                "caution": self.caution,
                "masks": [m.to_dict() for m in self.masks],
                "ranked_leads": [ld.to_dict() for ld in self.ranked_leads],
            }
        )


class _UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))
        self.reasons: dict[int, set[str]] = {}

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int, reason: str) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            self.reasons.setdefault(ra, set()).add(reason)
            return
        if ra > rb:
            ra, rb = rb, ra
        self.parent[rb] = ra
        merged = self.reasons.setdefault(ra, set())
        merged.update(self.reasons.pop(rb, set()))
        merged.add(reason)


def _group_indistinguishable_words(
    entry: SignatureMaskEntry,
    *,
    kind: SignatureKind,
    strand_mode: str,
    se: np.ndarray,
    t_stat: np.ndarray,
) -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], tuple[str, ...]]]:
    """Group indistinguishable words (RC conjugates, collinear, 2-vs-2 lines, magnitude ties)."""
    order = entry.order
    u = entry.excess_vector
    n_words = u.size
    uf = _UnionFind(n_words)

    # 1) Exact RC conjugate pairs on palindromic strand/activity/both-strand masks.
    if entry.is_palindromic and (kind in ("strand", "activity") or strand_mode == "both"):
        rc_perm = build_rc_word_perm(order)
        for i in range(n_words):
            j = int(rc_perm[i])
            if j > i:
                if abs(u[i] + u[j]) <= _MAG_TIE_ATOL + _MAG_TIE_RTOL * max(abs(u[i]), abs(u[j])) or (
                    abs(u[i] - u[j]) <= _MAG_TIE_ATOL + _MAG_TIE_RTOL * max(abs(u[i]), abs(u[j]))
                ):
                    uf.union(i, j, "rc_conjugate")

    # 2) Collinear words in excess covariance matrix (|corr| >= 1 - 1e-6).
    if entry.covariance is not None:
        cov = entry.covariance
        std = np.sqrt(np.maximum(np.diag(cov), 0.0))
        active = np.flatnonzero(std > 1e-15)
        if active.size > 1:
            sub_cov = cov[np.ix_(active, active)]
            sub_std = std[active]
            corr = sub_cov / np.outer(sub_std, sub_std)
            hi = np.argwhere(np.abs(corr) >= (1.0 - _COLLINEAR_TOL))
            for a_idx, b_idx in hi:
                if b_idx > a_idx:
                    uf.union(int(active[a_idx]), int(active[b_idx]), "collinear_covariance")

    # 3) Balanced 2-vs-2 degenerate motif lines (4 words differing at 1 position).
    if entry.covariance is not None and order >= 2:
        cov = entry.covariance
        shape = (ALPHABET_SIZE,) * order
        strides = np.array([ALPHABET_SIZE ** (order - 1 - ax) for ax in range(order)], dtype=np.int64)
        for ax in range(order):
            other_axes = [a for a in range(order) if a != ax]
            for prefix in itertools.product(range(ALPHABET_SIZE), repeat=order - 1):
                base = 0
                for a_i, val in zip(other_axes, prefix):
                    base += val * int(strides[a_i])
                codes = [base + b * int(strides[ax]) for b in range(ALPHABET_SIZE)]
                ts = t_stat[codes]
                if not np.all(np.isfinite(ts)):
                    continue
                if np.all(np.abs(ts) >= 1.5):
                    pos_idx = [k for k in range(4) if ts[k] > 0.0]
                    neg_idx = [k for k in range(4) if ts[k] < 0.0]
                    if len(pos_idx) == 2 and len(neg_idx) == 2:
                        c_vec = np.zeros(n_words, dtype=np.float64)
                        for k in pos_idx:
                            c_vec[codes[k]] = 0.5
                        for k in neg_idx:
                            c_vec[codes[k]] = -0.5
                        num = float(np.dot(c_vec, u))
                        var_c = float(c_vec @ cov @ c_vec)
                        if var_c > 1e-30:
                            z_2v2 = abs(num) / math.sqrt(var_c)
                            if z_2v2 >= 1.05 * float(np.max(np.abs(ts))):
                                for c_other in codes[1:]:
                                    uf.union(codes[0], c_other, "balanced_2v2_line")

    # 4) Exact magnitude ties (e.g., symmetric degenerate pair with identical excess effect).
    abs_u = np.abs(u)
    nonzero_idx = np.flatnonzero(np.isfinite(abs_u) & (abs_u > _MAG_TIE_ATOL))
    if nonzero_idx.size > 1:
        order_idx = nonzero_idx[np.argsort(abs_u[nonzero_idx])]
        for k in range(order_idx.size - 1):
            i, j = int(order_idx[k]), int(order_idx[k + 1])
            if abs(abs_u[j] - abs_u[i]) <= _MAG_TIE_ATOL + _MAG_TIE_RTOL * max(abs_u[i], abs_u[j]):
                uf.union(i, j, "effect_magnitude_tie")

    groups_map: dict[int, list[int]] = {}
    for i in range(n_words):
        groups_map.setdefault(uf.find(i), []).append(i)

    groups: list[tuple[int, ...]] = []
    reasons_map: dict[tuple[int, ...], tuple[str, ...]] = {}
    for root, members in groups_map.items():
        mt = tuple(sorted(members))
        groups.append(mt)
        reasons_map[mt] = tuple(sorted(uf.reasons.get(root, set())))
    return groups, reasons_map


def _lead_sort_key(ld: WordLead) -> tuple[int, float, float, float]:
    """Sort measured leads strictly before missing-reproducibility leads (DMK-S48)."""
    p_key = ld.p_value if math.isfinite(ld.p_value) else 1.0
    eff_key = -ld.effect_size if math.isfinite(ld.effect_size) else float("inf")
    if ld.reproducibility_status == "measured" and math.isfinite(ld.rank_score):
        return (0, -ld.rank_score, eff_key, p_key)
    return (1, 0.0, eff_key, p_key)


def _explore_entry(
    entry: SignatureMaskEntry,
    *,
    kind: SignatureKind,
    strand_mode: str,
    top_k: int | None = None,
) -> MaskExploration:
    repro = (
        entry.antisymmetric_split_half_cosine_median
        if (entry.is_palindromic and entry.order >= 3 and kind in ("strand", "activity") and entry.antisymmetric_split_half_cosine_median is not None)
        else entry.split_half_cosine_median
    )
    if entry.status != "tested":
        return MaskExploration(
            mask=entry.mask, status="untested", untested_reason=entry.untested_reason,
            excess_norm=float("nan"), omnibus_stat=float("nan"), omnibus_p=float("nan"),
            reproducibility=float("nan"), n_groups=0, leads=(),
            reproducibility_status="missing", caution=EXPLORATION_CAUTION,
        )

    u = entry.excess_vector
    if entry.covariance is not None:
        se = np.sqrt(np.maximum(np.diag(entry.covariance), 0.0))
    else:
        se = np.full(u.shape, np.nan, dtype=np.float64)
    df_val = max(1.0, float(entry.df_units))
    t_stat = np.where((np.isfinite(se)) & (se > 1e-15), u / se, np.nan)
    p_vals = np.where(np.isfinite(t_stat), 2.0 * sp_stats.t.sf(np.abs(t_stat), df=df_val), np.nan)

    groups, reasons_map = _group_indistinguishable_words(
        entry, kind=kind, strand_mode=strand_mode, se=se, t_stat=t_stat
    )

    has_repro = (repro is not None) and math.isfinite(float(repro))
    repro_val = float(repro) if has_repro else float("nan")
    repro_status: Literal["measured", "missing"] = "measured" if has_repro else "missing"
    repro_w = max(0.0, repro_val) if has_repro else None
    leads: list[WordLead] = []
    for grp in groups:
        is_grp = len(grp) > 1
        words = tuple(format_sparse_word(entry.mask, int(c)) for c in grp)
        eff_arr = np.abs(u[list(grp)])
        eff = float(np.max(eff_arr)) if eff_arr.size > 0 else float("nan")
        signed_eff = None if is_grp else float(u[grp[0]])
        se_g = float(np.max(se[list(grp)])) if np.any(np.isfinite(se[list(grp)])) else float("nan")
        fin_p = p_vals[list(grp)]
        fin_p = fin_p[np.isfinite(fin_p)]
        p_g = float(np.max(fin_p)) if fin_p.size > 0 else float("nan")
        fin_t = np.abs(t_stat[list(grp)])
        fin_t = fin_t[np.isfinite(fin_t)]
        t_g = (float(t_stat[grp[0]]) if (not is_grp and math.isfinite(t_stat[grp[0]])) else (float(np.min(fin_t)) if fin_t.size > 0 else float("nan")))
        if repro_w is None:
            score = float("nan")
        else:
            score = eff * repro_w if math.isfinite(eff) else float("-inf")
        leads.append(
            WordLead(
                mask=entry.mask,
                words=words,
                word_codes=grp,
                is_group=is_grp,
                group_reasons=reasons_map.get(grp, ()),
                effect_size=eff,
                signed_effect=signed_eff,
                se=se_g,
                t_stat=t_g,
                p_value=p_g,
                reproducibility=repro_val,
                rank_score=score,
                reproducibility_status=repro_status,
                caution=EXPLORATION_CAUTION,
            )
        )

    leads.sort(key=_lead_sort_key)
    if top_k is not None:
        leads = leads[: int(top_k)]
    n_groups = sum(1 for ld in leads if ld.is_group)
    return MaskExploration(
        mask=entry.mask, status="tested", untested_reason=None,
        excess_norm=float(entry.norm), omnibus_stat=float(entry.omnibus_stat),
        omnibus_p=float(entry.omnibus_p), reproducibility=repro_val,
        n_groups=n_groups, leads=tuple(leads),
        reproducibility_status=repro_status, caution=EXPLORATION_CAUTION,
    )


def explore_signature(
    source: FrozenSignature | Corpus,
    *,
    masks: Sequence[Mask] | None = None,
    name: str = "explore",
    kind: SignatureKind = "strand",
    control: ControlSpec | ControlKind | None = "builtin",
    unit_ids: Sequence[Hashable] | None = None,
    labels: np.ndarray | Sequence[int] | None = None,
    label_x: int = 1,
    label_y: int = 0,
    composition_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    top_k_per_mask: int | None = 12,
    top_k_overall: int | None = 30,
    seed: int = 0,
) -> ExplorationResult:
    """Rank excess words and indistinguishable word groups with mandatory caution (Spec §4)."""
    if isinstance(source, FrozenSignature):
        source.verify_integrity()
        sig = source
    else:
        if masks is None or len(masks) == 0:
            raise ValueError("masks must be provided when exploring a Corpus")
        sig = build_signature(
            source,
            masks,
            name=name,
            kind=kind,
            control=control,
            composition_window_bp=composition_window_bp,
            n_composition_shuffles=n_composition_shuffles,
            unit_ids=unit_ids,
            labels=labels,
            label_x=label_x,
            label_y=label_y,
            min_cell_count=min_cell_count,
            n_decoys=0,
            seed=seed,
        )

    mask_set = None if masks is None else set(masks)
    mask_exps: list[MaskExploration] = []
    all_leads: list[WordLead] = []
    for entry in sig.entries:
        if mask_set is not None and entry.mask not in mask_set:
            continue
        me = _explore_entry(entry, kind=sig.kind, strand_mode=sig.strand_mode, top_k=top_k_per_mask)
        mask_exps.append(me)
        all_leads.extend(me.leads)

    all_leads.sort(key=_lead_sort_key)
    if top_k_overall is not None:
        all_leads = all_leads[: int(top_k_overall)]
    return ExplorationResult(
        source_name=sig.name,
        kind=sig.kind,
        control_kind=sig.control_kind,
        calibration_label=sig.calibration_label,
        input_hash=sig.input_hash,
        masks=tuple(mask_exps),
        ranked_leads=tuple(all_leads),
        caution=EXPLORATION_CAUTION,
    )


class ExplorationLedger:
    """Persistent ledger tracking exploratory attempts with BH FDR across logged rows (Spec §4)."""

    def __init__(self, rows: list[dict[str, Any]] | None = None) -> None:
        self._rows: list[dict[str, Any]] = [] if rows is None else list(rows)

    @property
    def rows(self) -> tuple[dict[str, Any], ...]:
        return tuple(self._rows)

    def record(
        self,
        result: ExplorationResult,
        *,
        dataset_name: str = "",
        notes: str = "",
    ) -> list[dict[str, Any]]:
        """Append one ledger row per mask in ``result``."""
        ts = datetime.now(timezone.utc).isoformat()
        added: list[dict[str, Any]] = []
        for me in result.masks:
            top = me.leads[0] if me.leads else None
            row = _sanitize_json(
                {
                    "timestamp": ts,
                    "dataset_name": dataset_name or result.source_name,
                    "source_name": result.source_name,
                    "kind": result.kind,
                    "control_kind": result.control_kind,
                    "calibration_label": result.calibration_label,
                    "mask": list(me.mask.positions),
                    "status": me.status,
                    "excess_norm": me.excess_norm,
                    "omnibus_stat": me.omnibus_stat,
                    "omnibus_p": me.omnibus_p,
                    "reproducibility": me.reproducibility,
                    "reproducibility_status": me.reproducibility_status,
                    "top_lead_words": None if top is None else list(top.words),
                    "top_lead_is_group": None if top is None else bool(top.is_group),
                    "top_lead_effect": None if top is None else top.effect_size,
                    "input_hash": result.input_hash,
                    "notes": notes,
                    "caution": EXPLORATION_CAUTION,
                }
            )
            self._rows.append(row)
            added.append(row)
        return added

    def fdr_table(self, alpha: float = 0.05) -> dict[str, Any]:
        """Apply BH FDR across all logged rows' ``omnibus_p`` values."""
        p_vals = np.array(
            [float("nan") if r["omnibus_p"] is None else float(r["omnibus_p"]) for r in self._rows],
            dtype=np.float64,
        )
        p_bh, rej_bh, _ = multiplicity.bh_adjust(p_vals, alpha=alpha)
        out_rows: list[dict[str, Any]] = []
        for i, r in enumerate(self._rows):
            d = dict(r)
            pb = float(p_bh[i])
            d["p_adj_bh"] = pb if math.isfinite(pb) else None
            d["rejected_bh"] = bool(rej_bh[i])
            d["caution"] = EXPLORATION_CAUTION
            out_rows.append(d)
        return _sanitize_json(
            {
                "schema_version": LEDGER_SCHEMA_VERSION,
                "alpha": float(alpha),
                "n_rows": len(out_rows),
                "n_tested": int(np.count_nonzero(np.isfinite(p_vals))),
                "caution": EXPLORATION_CAUTION,
                "rows": out_rows,
            }
        )

    def save(self, path: str | Path) -> Path:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        payload = _sanitize_json(
            {
                "schema_version": LEDGER_SCHEMA_VERSION,
                "caution": EXPLORATION_CAUTION,
                "rows": self._rows,
            }
        )
        p.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
        return p

    @classmethod
    def load(cls, path: str | Path) -> ExplorationLedger:
        p = Path(path)

        def _reject_const(tok: str) -> None:
            raise ValueError(f"Non-RFC-8259 constant {tok!r} in ledger JSON {p}")

        raw = json.loads(p.read_text(encoding="utf-8"), parse_constant=_reject_const)
        if raw.get("schema_version") != LEDGER_SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported ledger schema_version {raw.get('schema_version')!r}; "
                f"expected {LEDGER_SCHEMA_VERSION!r}"
            )
        return cls(rows=list(raw.get("rows", [])))


__all__ = [
    "EXPLORATION_CAUTION",
    "LEDGER_SCHEMA_VERSION",
    "ExplorationLedger",
    "ExplorationResult",
    "MaskExploration",
    "WordLead",
    "explore_signature",
]
