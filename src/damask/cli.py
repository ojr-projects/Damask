"""Command-line interface for Damask.

Subcommands:
  info        Print package version and C++20/OpenMP kernel metadata.
  background  Run a calibrated background scan (or uncalibrated --explore).
  contrast    Run a binary C1, multi-class C3, or matched-pair C4 contrast scan.
  trend       Run a 1-df C5/C9 trend contrast against continuous covariates/rounds.
  within      Run a within-sequence C6 (position bins) or C7 (strand) contrast.
  surrogate   Generate local-block Markov, dinucleotide, or codon-shuffled FASTA.
  windows     Build clean, matched contrast windows from a genome and annotation.
  signature   Build and freeze a versioned top-order signature JSON.
  project     Project frozen signature(s) onto a target corpus with decoy ranking.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np

import damask
from damask import io, masks as masks_mod, pipeline, regions, surrogates
from damask.masks import word_code_to_str
from damask.types import (
    ALPHABET_SIZE,
    Corpus,
    DecompositionConfig,
    Mask,
    MaskDecompositionCard,
    MaskTestResult,
    ScanConfig,
)

_BASE_ALPHA = np.array(["A", "C", "G", "T"], dtype="<U1")


# ---------------------------------------------------------------------------
# Helpers: parsing, JSON sanitization, and TSV / Parquet / JSON table export
# ---------------------------------------------------------------------------
def _parse_orders(raw: str) -> tuple[int, ...]:
    parts = [p.strip() for p in raw.split(",") if p.strip()]
    if not parts:
        raise ValueError("--orders must contain at least one integer (e.g. 2,3,4)")
    orders = tuple(int(p) for p in parts)
    if min(orders) < 2:
        raise ValueError(f"All orders must be >= 2, got {orders}")
    return orders


def _sanitize_json(obj: Any) -> Any:
    """Recursively convert numpy types and non-finite floats to RFC 8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        fv = float(obj)
        return fv if math.isfinite(fv) else None
    if isinstance(obj, Mask):
        return list(obj.positions)
    return obj


def _write_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(_sanitize_json(payload), indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return path


def _fmt_tsv_val(val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, (bool, np.bool_)):
        return "true" if bool(val) else "false"
    if isinstance(val, (float, np.floating)):
        fv = float(val)
        return "nan" if math.isnan(fv) else ("inf" if fv == math.inf else ("-inf" if fv == -math.inf else f"{fv:.10g}"))
    if isinstance(val, (list, tuple)):
        return ",".join(str(x) for x in val)
    if isinstance(val, dict):
        return json.dumps(_sanitize_json(val), separators=(",", ":"), allow_nan=False)
    return str(val)


def _write_table(columns: dict[str, Sequence[Any] | np.ndarray], stem: Path, fmt: str) -> Path:
    stem.parent.mkdir(parents=True, exist_ok=True)
    col_names = list(columns.keys())
    n_rows = len(columns[col_names[0]]) if col_names else 0
    for k, v in columns.items():
        if len(v) != n_rows:
            raise ValueError(f"Column {k!r} has length {len(v)} != {n_rows}")

    if fmt == "tsv":
        out = stem.with_suffix(".tsv")
        with open(out, "wt", encoding="utf-8", newline="\n") as fh:
            fh.write("\t".join(col_names) + "\n")
            cols_list = [columns[k] for k in col_names]
            for i in range(n_rows):
                fh.write("\t".join(_fmt_tsv_val(c[i]) for c in cols_list) + "\n")
        return out

    if fmt == "json":
        out = stem.with_suffix(".json")
        cols_list = [columns[k] for k in col_names]
        records = [
            {k: _sanitize_json(c[i]) for k, c in zip(col_names, cols_list)}
            for i in range(n_rows)
        ]
        return _write_json(out, records)

    if fmt == "parquet":
        try:
            import pyarrow as pa
            import pyarrow.parquet as pq
        except ImportError as exc:
            raise ImportError(
                "Install optional dependency 'pyarrow' for Parquet export (pip install 'damask[parquet]')."
            ) from exc
        arrays: dict[str, Any] = {}
        for k, v in columns.items():
            if isinstance(v, np.ndarray) and v.dtype != object:
                arrays[k] = pa.array(v)
            else:
                coerced = [
                    (json.dumps(_sanitize_json(x), separators=(",", ":"), allow_nan=False) if isinstance(x, (list, tuple, dict)) else (None if x is None else x))
                    for x in v
                ]
                arrays[k] = pa.array(coerced)
        out = stem.with_suffix(".parquet")
        pq.write_table(pa.table(arrays), out)
        return out

    raise ValueError(f"Unsupported output format: {fmt!r}")


def _read_seq_annotations(
    path: Path,
    seq_ids: Sequence[str],
    *,
    kind: str,
) -> np.ndarray:
    """Load 1-column (positional) or 2-column (seq_id\\tvalue) TSV annotations."""
    lines: list[str] = []
    with open(path, "rt", encoding="utf-8") as fh:
        for raw in fh:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            lines.append(s)
    if not lines:
        raise ValueError(f"Annotation file is empty: {path}")

    seq_id_set = set(seq_ids)
    first_parts = lines[0].split("\t")
    two_col_first = len(first_parts) >= 2
    start_idx = 0
    if two_col_first:
        id0 = first_parts[0].strip()
        if id0 not in seq_id_set:
            if kind == "float":
                try:
                    float(first_parts[1])
                except ValueError:
                    start_idx = 1
            else:
                start_idx = 1
    else:
        if len(lines) == len(seq_ids) + 1:
            if kind == "float":
                try:
                    float(first_parts[0])
                except ValueError:
                    start_idx = 1
            else:
                start_idx = 1
    data_lines = lines[start_idx:]
    if not data_lines:
        raise ValueError(f"Annotation file contains no data rows: {path}")

    two_col = len(data_lines[0].split("\t")) >= 2
    if two_col:
        mapping: dict[str, str] = {}
        for line in data_lines:
            parts = line.split("\t")
            if len(parts) < 2:
                raise ValueError(f"Expected >= 2 tab-separated columns in {path}: {line!r}")
            sid_k = parts[0].strip()
            if sid_k in mapping:
                raise ValueError(f"Duplicate sequence ID {sid_k!r} in annotation file {path}")
            mapping[sid_k] = parts[1].strip()
        raw_vals: list[str] = []
        missing: list[str] = []
        for sid in seq_ids:
            if sid not in mapping:
                missing.append(sid)
            else:
                raw_vals.append(mapping[sid])
        if missing:
            raise ValueError(
                f"Annotation file {path} missing {len(missing)} sequence ID(s), e.g. {missing[0]!r}"
            )
    else:
        raw_vals = [line.split("\t")[0].strip() for line in data_lines]
        if len(raw_vals) != len(seq_ids):
            raise ValueError(
                f"Positional annotation file {path} has {len(raw_vals)} row(s) != {len(seq_ids)} sequence(s)"
            )

    if kind == "float":
        arr = np.array([float(x) for x in raw_vals], dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"Non-finite covariate value(s) in {path}")
        return arr

    # Integer (or categorical string mapped deterministically to sorted ints).
    # Reject float-formatted strings like "1.0" rather than sorting lexicographically.
    try:
        return np.array([int(x) for x in raw_vals], dtype=np.int32)
    except ValueError:
        for x in raw_vals:
            try:
                float(x)
            except ValueError:
                continue
            raise ValueError(
                f"Expected integer or categorical labels in {path}, got numeric non-integer {x!r}"
            )
        uniq = sorted(set(raw_vals))
        lut = {k: idx for idx, k in enumerate(uniq)}
        return np.array([lut[x] for x in raw_vals], dtype=np.int32)


def _masks_table_dict(masks: Sequence[Mask], mask_results: Sequence[MaskTestResult]) -> dict[str, list[Any]]:
    return {
        "mask_idx": list(range(len(masks))),
        "mask": [",".join(str(p) for p in m.positions) for m in masks],
        "order": [int(m.order) for m in masks],
        "span": [int(m.span) for m in masks],
        "g2": [float(r.g2) for r in mask_results],
        "df": [int(r.df) for r in mask_results],
        "rs_scale": [None if r.rs_scale is None else float(r.rs_scale) for r in mask_results],
        "df_eff": [None if r.df_eff is None else float(r.df_eff) for r in mask_results],
        "p_value": [float(r.p_value) for r in mask_results],
    }


def _cards_table_dict(cards: Sequence[MaskDecompositionCard]) -> dict[str, list[Any]]:
    dicts = [c.to_dict() for c in cards]
    if not dicts:
        return {"mask": []}
    keys = list(dicts[0].keys())
    return {k: [d[k] for d in dicts] for k in keys}


def _decode_words(codes: np.ndarray, orders: np.ndarray) -> np.ndarray:
    return np.array(
        [word_code_to_str(int(c), int(r)) for c, r in zip(codes, orders)],
        dtype=object,
    )


def _write_fasta(corpus: Corpus, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "wt", encoding="utf-8", newline="\n") as fh:
        for i in range(corpus.n_seqs):
            sv = corpus.seq_view(i)
            chars = np.full(sv.size, "N", dtype="<U1")
            valid = sv < ALPHABET_SIZE
            if np.any(valid):
                chars[valid] = _BASE_ALPHA[sv[valid]]
            fh.write(f">{corpus.seq_ids[i]}\n{''.join(chars.tolist())}\n")


def _add_common_scan_args(p: argparse.ArgumentParser, *, allow_both_strand: bool = True) -> None:
    p.add_argument("--orders", default="2,3,4,5", help="Comma-separated mask orders (default: 2,3,4,5).")
    p.add_argument("--max-span", type=int, default=12, help="Maximum mask span w (default: 12).")
    if allow_both_strand:
        p.add_argument("--strand", choices=("both", "single"), default="both", help="Strand mode (default: both).")
    else:
        p.add_argument("--strand", choices=("single",), default="single", help="Strand mode (within-sequence tests require single).")
    p.add_argument("--lowercase", choices=("upper", "mask"), default="upper", help="Soft-mask handling (default: upper).")
    p.add_argument("--dedup", action="store_true", help="Deduplicate exact sequences on load.")
    p.add_argument("--alpha", type=float, default=0.05, help="Family-wise significance threshold (default: 0.05).")
    p.add_argument("--seed", type=int, default=0, help="Random seed (default: 0).")
    p.add_argument("--out-dir", type=Path, required=True, help="Output directory for tables and summary.json.")
    p.add_argument("--format", dest="fmt", choices=("tsv", "parquet", "json"), default="tsv", help="Table output format (default: tsv).")


# ---------------------------------------------------------------------------
# Subcommand handlers
# ---------------------------------------------------------------------------
def _cmd_info(args: argparse.Namespace) -> int:
    info = {
        "version": damask.__version__,
        "core_available": damask.core_available(),
        "core_info": damask.core_info(),
    }
    if args.json:
        print(json.dumps(_sanitize_json(info), indent=2, allow_nan=False))
    else:
        print(f"damask {info['version']}")
        print(f"core_available: {info['core_available']}")
        for k, v in info["core_info"].items():
            print(f"  {k}: {v}")
    return 0


def _cmd_background(args: argparse.Namespace) -> int:
    t0 = time.perf_counter()
    orders = _parse_orders(args.orders)
    corp = io.load_corpus(
        args.fasta,
        strand_mode=args.strand,
        lowercase_policy=args.lowercase,
        dedup_sequences=args.dedup,
    )
    cfg = ScanConfig(
        max_span=args.max_span,
        orders=orders,
        explainer=args.explainer,
        strand_mode=args.strand,
        block_size=args.block_size,
        peel_alpha=args.peel_alpha,
        min_effect_delta0=args.min_effect,
        seed=args.seed,
    )
    dcfg = (
        DecompositionConfig(min_effect_mask_delta0=args.min_effect_mask, peel_alpha_decomp=args.peel_alpha)
        if args.decompose
        else None
    )
    if args.explore:
        res = pipeline.explore(corp, cfg, alpha=args.alpha, max_peel=args.max_peel, decomposition=dcfg)
    else:
        if cfg.explainer == "E1":
            raise ValueError(
                "explainer='E1' is uncalibrated on overlapping/correlated or palindromic sequences "
                "and is forbidden in calibrated `damask background` (DMK-S4). Pass --explore for "
                "diagnostic E1 output, or use --explainer E2/E3/E4."
            )
        cal_mode = args.calibration
        mult_mode = "holm"
        res = pipeline.run_background_scan(
            corp,
            cfg,
            calibration_mode=cal_mode,
            multiplicity_mode=mult_mode,
            alpha=args.alpha,
            rao_scott=(cal_mode != "none"),
            max_peel=args.max_peel,
            n_strata=args.n_strata,
            gc_window_bp=args.gc_window_bp,
            decomposition=dcfg,
        )

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    w_dict = res.words.to_dict()
    if "alias_group_rejected" not in w_dict and res.alias_group_rejected is not None:
        w_dict["alias_group_rejected"] = res.alias_group_rejected
    w_cols: dict[str, Any] = {
        "mask": np.array([",".join(str(p) for p in res.masks[int(i)].positions) for i in w_dict["mask_idx"]], dtype=object),
        "word": _decode_words(w_dict["word_code"], w_dict["order"]),
        **w_dict,
        "p_adj": res.p_adj,
        "rejected": res.rejected,
        "lowest_irreducible_order": res.lowest_irreducible_order,
    }
    written = [str(_write_table(w_cols, out_dir / "words", args.fmt))]
    written.append(str(_write_table(_masks_table_dict(res.masks, res.mask_results), out_dir / "masks", args.fmt)))
    if res.decomposition_cards is not None:
        written.append(str(_write_table(_cards_table_dict(res.decomposition_cards), out_dir / "decomposition", args.fmt)))

    _write_json(
        out_dir / "summary.json",
        {
            "command": "background",
            "version": damask.__version__,
            "input": str(args.fasta),
            "explore": bool(args.explore),
            "n_seqs": corp.n_seqs,
            "total_bases": corp.total_bases,
            "n_masks": len(res.masks),
            "n_words": len(res.words),
            "n_rejected": int(np.sum(res.rejected)),
            "calibration_applied": res.calibration_applied,
            "explainer": cfg.explainer,
            "strand_mode": cfg.strand_mode,
            "orders": list(orders),
            "max_span": cfg.max_span,
            "alpha": args.alpha,
            "n_ipf_nonconverged": int(getattr(res, "n_ipf_nonconverged", 0)),
            "elapsed_sec": time.perf_counter() - t0,
            "files": written,
        },
    )
    return 0


def _cmd_contrast(args: argparse.Namespace) -> int:
    t0 = time.perf_counter()
    orders = _parse_orders(args.orders)
    has_pair = args.fg is not None or args.bg is not None
    has_single = args.fasta is not None or args.labels is not None
    if has_pair == has_single:
        raise ValueError("Provide either (--fg and --bg) OR (--fasta and --labels).")
    if has_pair and (args.fg is None or args.bg is None):
        raise ValueError("Both --fg and --bg are required for two-file binary contrast.")
    if has_single and (args.fasta is None or args.labels is None):
        raise ValueError("Both --fasta and --labels are required for labeled contrast.")

    if has_pair:
        if args.strata is not None:
            raise ValueError("--strata requires --fasta and --labels (single-file mode).")
        c_fg = io.load_corpus(args.fg, strand_mode=args.strand, lowercase_policy=args.lowercase, dedup_sequences=args.dedup)
        c_bg = io.load_corpus(args.bg, strand_mode=args.strand, lowercase_policy=args.lowercase, dedup_sequences=args.dedup)
        seqs = [c_bg.seq_view(i) for i in range(c_bg.n_seqs)] + [c_fg.seq_view(i) for i in range(c_fg.n_seqs)]
        ids = list(c_bg.seq_ids) + list(c_fg.seq_ids)
        labels = np.array([0] * c_bg.n_seqs + [1] * c_fg.n_seqs, dtype=np.int32)
        corp = io.corpus_from_sequences(seqs, seq_ids=ids, strand_mode=args.strand, labels=labels)
        input_desc: dict[str, Any] = {"fg": str(args.fg), "bg": str(args.bg)}
    else:
        base_c = io.load_corpus(args.fasta, strand_mode=args.strand, lowercase_policy=args.lowercase, dedup_sequences=args.dedup)
        labels = _read_seq_annotations(args.labels, base_c.seq_ids, kind="int")
        strata = _read_seq_annotations(args.strata, base_c.seq_ids, kind="int") if args.strata is not None else None
        corp = Corpus(
            concat_bases=base_c.concat_bases,
            offsets=base_c.offsets,
            seq_ids=base_c.seq_ids,
            strand_mode=base_c.strand_mode,
            labels=labels,
            strata=strata,
        )
        input_desc = {"fasta": str(args.fasta), "labels": str(args.labels), "strata": None if args.strata is None else str(args.strata)}

    cfg = ScanConfig(
        max_span=args.max_span,
        orders=orders,
        strand_mode=args.strand,
        peel_alpha=args.peel_alpha,
        seed=args.seed,
    )
    dcfg = (
        DecompositionConfig(min_effect_mask_delta0=args.min_effect_mask, peel_alpha_decomp=args.peel_alpha)
        if args.decompose
        else None
    )
    res = pipeline.scan_contrast(
        corp,
        cfg,
        alpha=args.alpha,
        n_perm=args.n_perm,
        stratified=not args.unstratified,
        n_strata=args.n_strata,
        decomposition=dcfg,
        compute_rungs=args.compute_rungs,
        allow_r2_inference=args.allow_r2,
    )

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    c_dict = res.contrasts.to_dict()
    if "rung3_p" in c_dict:
        # DMK-S19: label uncalibrated asymptotic diagnostic explicitly in CLI outputs.
        c_dict = {("rung3_p_nominal" if k == "rung3_p" else k): v for k, v in c_dict.items()}
    c_cols: dict[str, Any] = {
        "mask": np.array([",".join(str(p) for p in res.masks[int(i)].positions) for i in c_dict["mask_idx"]], dtype=object),
        "word": _decode_words(c_dict["word_code"], c_dict["order"]),
        **c_dict,
        "p_adj": res.p_adj,
        "rejected": res.rejected,
    }
    written = [str(_write_table(c_cols, out_dir / "contrasts", args.fmt))]
    written.append(str(_write_table(_masks_table_dict(res.masks, res.mask_results), out_dir / "masks", args.fmt)))
    if res.decomposition_cards is not None:
        written.append(str(_write_table(_cards_table_dict(res.decomposition_cards), out_dir / "decomposition", args.fmt)))

    _write_json(
        out_dir / "summary.json",
        {
            "command": "contrast",
            "version": damask.__version__,
            **input_desc,
            "n_seqs": corp.n_seqs,
            "n_levels": int(len(np.unique(labels))),
            "total_bases": corp.total_bases,
            "n_masks": len(res.masks),
            "n_words": len(res.contrasts),
            "n_rejected": int(np.sum(res.rejected)),
            "n_perm": args.n_perm,
            "stratified": not args.unstratified,
            "strand_mode": cfg.strand_mode,
            "orders": list(orders),
            "max_span": cfg.max_span,
            "alpha": args.alpha,
            "n_ipf_nonconverged": int(getattr(res, "n_ipf_nonconverged", 0)),
            "elapsed_sec": time.perf_counter() - t0,
            "files": written,
        },
    )
    return 0


def _cmd_trend(args: argparse.Namespace) -> int:
    t0 = time.perf_counter()
    damask._utils._validate_alpha(args.alpha)
    orders = _parse_orders(args.orders)
    base_c = io.load_corpus(args.fasta, strand_mode=args.strand, lowercase_policy=args.lowercase, dedup_sequences=args.dedup)
    cov = _read_seq_annotations(args.covariates, base_c.seq_ids, kind="float")
    strata = _read_seq_annotations(args.strata, base_c.seq_ids, kind="int") if args.strata is not None else None
    corp = Corpus(
        concat_bases=base_c.concat_bases,
        offsets=base_c.offsets,
        seq_ids=base_c.seq_ids,
        strand_mode=base_c.strand_mode,
        covariates=cov,
        strata=strata,
    )
    cfg = ScanConfig(max_span=args.max_span, orders=orders, strand_mode=args.strand, seed=args.seed)
    res = pipeline.scan_trend(
        corp,
        cfg,
        n_perm=args.n_perm,
        stratified=not args.unstratified,
        n_strata=args.n_strata,
        allow_r2_inference=args.allow_r2,
    )

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    m_col: list[str] = []
    o_col: list[int] = []
    c_col: list[int] = []
    w_col: list[str] = []
    t_col: list[float] = []
    p_col: list[float] = []
    rej_col: list[bool] = []
    for m, codes, obs_t, p_adj in zip(res.masks, res.word_codes, res.word_obs_t, res.word_p_adj):
        ms = ",".join(str(p) for p in m.positions)
        r = m.order
        for cd, tv, pv in zip(codes.tolist(), obs_t.tolist(), p_adj.tolist()):
            m_col.append(ms)
            o_col.append(r)
            c_col.append(int(cd))
            w_col.append(word_code_to_str(int(cd), r))
            t_col.append(float(tv))
            p_col.append(float(pv))
            rej_col.append(bool(math.isfinite(pv) and pv <= args.alpha))

    written = [
        str(_write_table(
            {"mask": m_col, "order": o_col, "word_code": c_col, "word": w_col, "t_stat": t_col, "p_adj": p_col, "rejected": rej_col},
            out_dir / "words",
            args.fmt,
        )),
        str(_write_table(
            {
                "mask": [",".join(str(p) for p in m.positions) for m in res.masks],
                "order": [m.order for m in res.masks],
                "obs_stat": res.mask_obs_stat,
                "p_marginal": res.mask_p_marginal,
                "p_adj": res.mask_p_adj,
                "excluded_sparse": res.mask_excluded_sparse,
            },
            out_dir / "masks",
            args.fmt,
        )),
    ]
    _write_json(
        out_dir / "summary.json",
        {
            "command": "trend",
            "version": damask.__version__,
            "fasta": str(args.fasta),
            "covariates": str(args.covariates),
            "strata": None if args.strata is None else str(args.strata),
            "n_seqs": corp.n_seqs,
            "total_bases": corp.total_bases,
            "n_masks": len(res.masks),
            "n_rejected_words": int(sum(rej_col)),
            "n_rejected_masks": int(np.sum(np.isfinite(res.mask_p_adj) & (res.mask_p_adj <= args.alpha))),
            "n_perm": args.n_perm,
            "stratified": not args.unstratified,
            "alpha": args.alpha,
            "elapsed_sec": time.perf_counter() - t0,
            "files": written,
        },
    )
    return 0


def _cmd_within(args: argparse.Namespace) -> int:
    t0 = time.perf_counter()
    damask._utils._validate_alpha(args.alpha)
    orders = _parse_orders(args.orders)
    corp = io.load_corpus(
        args.fasta,
        strand_mode="single",
        lowercase_policy=args.lowercase,
        dedup_sequences=args.dedup,
    )
    cfg = ScanConfig(max_span=args.max_span, orders=orders, strand_mode="single", block_size=args.block_size, seed=args.seed)
    res = pipeline.scan_within_sequence(
        corp,
        cfg,
        mode=args.mode,
        n_bins=args.n_bins,
        n_boot=args.n_boot,
        alpha=args.alpha,
        allow_r2_inference=args.allow_r2,
    )

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    m_col: list[str] = []
    o_col: list[int] = []
    c_col: list[int] = []
    w_col: list[str] = []
    t_col: list[float] = []
    p_col: list[float] = []
    rej_col: list[bool] = []
    for m, codes, obs_t, p_adj in zip(res.masks, res.word_codes, res.word_obs_t, res.word_p_adj):
        ms = ",".join(str(p) for p in m.positions)
        r = m.order
        for cd, tv, pv in zip(codes.tolist(), obs_t.tolist(), p_adj.tolist()):
            m_col.append(ms)
            o_col.append(r)
            c_col.append(int(cd))
            w_col.append(word_code_to_str(int(cd), r))
            t_col.append(float(tv))
            p_col.append(float(pv))
            rej_col.append(bool(math.isfinite(pv) and pv <= args.alpha))

    written = [
        str(_write_table(
            {"mask": m_col, "order": o_col, "word_code": c_col, "word": w_col, "t_stat": t_col, "p_adj": p_col, "rejected": rej_col},
            out_dir / "words",
            args.fmt,
        )),
        str(_write_table(
            {
                "mask": [",".join(str(p) for p in m.positions) for m in res.masks],
                "order": [m.order for m in res.masks],
                "g2_obs": res.mask_g2_obs,
                "p_marginal": res.mask_p_marginal,
                "p_adj": res.mask_p_adj,
                "excluded_sparse": res.mask_excluded_sparse,
            },
            out_dir / "masks",
            args.fmt,
        )),
    ]
    _write_json(
        out_dir / "summary.json",
        {
            "command": "within",
            "mode": res.mode,
            "version": damask.__version__,
            "fasta": str(args.fasta),
            "n_seqs": corp.n_seqs,
            "total_bases": corp.total_bases,
            "n_masks": len(res.masks),
            "n_rejected_words": int(sum(rej_col)),
            "n_rejected_masks": int(np.sum(np.isfinite(res.mask_p_adj) & (res.mask_p_adj <= args.alpha))),
            "n_boot": args.n_boot,
            "alpha": args.alpha,
            "elapsed_sec": time.perf_counter() - t0,
            "files": written,
        },
    )
    return 0


def _cmd_surrogate(args: argparse.Namespace) -> int:
    t0 = time.perf_counter()
    corp = io.load_corpus(
        args.fasta,
        strand_mode=args.strand,
        lowercase_policy=args.lowercase,
        dedup_sequences=False,
    )
    if args.method == "markov":
        block_bp = None if args.block_bp <= 0 else int(args.block_bp)
        surr = surrogates.generate_local_block_markov_surrogate(corp, order=args.order, block_bp=block_bp, seed=args.seed)
    elif args.method == "dinuc":
        surr = surrogates.generate_dinucleotide_shuffle(corp, seed=args.seed)
    elif args.method == "codon":
        surr = surrogates.generate_synonymous_codon_shuffle(
            corp, preserve_junction_dinuc=args.preserve_junctions, seed=args.seed
        )
    else:
        raise ValueError(f"Unsupported surrogate method: {args.method!r}")

    _write_fasta(surr, args.out)
    print(json.dumps({
        "command": "surrogate",
        "method": args.method,
        "input": str(args.fasta),
        "output": str(args.out),
        "n_seqs": surr.n_seqs,
        "total_bases": surr.total_bases,
        "elapsed_sec": round(time.perf_counter() - t0, 4),
    }))
    return 0


_WINDOWS_KNOWN_LIMITS = """\
Known limits:
  - Prefer words of three letters or more (r >= 3). Two-letter (r = 2)
    contrasts are confounded by base composition.
  - GC and CpG matching does not match everything. A shuffled-base control
    is still needed to rule out residual composition effects.
  - Transposon copies are relatives of each other. Do not contrast repeat
    families this way.
"""


def _read_unit_ids(path: Path, seq_ids: Sequence[str]) -> list[str]:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
    if not lines:
        raise ValueError(f"Empty unit-ids file: {path}")
    first = lines[0].split("\t")
    if len(first) == 1:
        if len(lines) != len(seq_ids):
            raise ValueError(f"unit-ids length {len(lines)} != n_seqs {len(seq_ids)}")
        return [ln.strip() for ln in lines]
    start = 1 if first[0].lower() in ("seq_id", "id", "sequence_id") else 0
    mapping: dict[str, str] = {}
    for ln in lines[start:]:
        parts = ln.split("\t")
        if len(parts) < 2:
            raise ValueError(f"Malformed unit-ids line: {ln!r}")
        if parts[0] in mapping:
            raise ValueError(f"Duplicate seq_id {parts[0]!r} in {path}")
        mapping[parts[0]] = parts[1]
    out: list[str] = []
    for sid in seq_ids:
        if sid not in mapping:
            raise ValueError(f"Missing seq_id {sid!r} in {path}")
        out.append(mapping[sid])
    return out


def _parse_masks_arg(raw: str | None, orders: tuple[int, ...], max_span: int) -> list[Mask]:
    if raw is None:
        return masks_mod.enumerate_masks(max_span, orders)
    out: list[Mask] = []
    for tok in raw.split(";"):
        tok = tok.strip()
        if not tok:
            continue
        pos = tuple(int(x.strip()) for x in tok.split(",") if x.strip() != "")
        out.append(Mask(pos))
    if not out:
        raise ValueError("No valid masks parsed from --masks")
    return out


def _build_control_spec(args: argparse.Namespace) -> Any:
    from damask import signature as sig_mod

    c_kind = getattr(args, "control", "builtin")
    c_fa = getattr(args, "control_fasta", None)
    if c_kind in ("matched", "unmatched"):
        if c_fa is None:
            raise ValueError(f"--control {c_kind} requires --control-fasta")
        c_base = io.load_corpus(c_fa, strand_mode=args.strand, lowercase_policy=args.lowercase)
        c_lbl_p = getattr(args, "control_labels", None)
        c_labels = (
            _read_seq_annotations(c_lbl_p, c_base.seq_ids, kind="int")
            if c_lbl_p is not None
            else None
        )
        c_uid_p = getattr(args, "control_units", None)
        c_uids = _read_unit_ids(c_uid_p, c_base.seq_ids) if c_uid_p is not None else None
        c_corp = Corpus(
            concat_bases=c_base.concat_bases,
            offsets=c_base.offsets,
            seq_ids=c_base.seq_ids,
            strand_mode=c_base.strand_mode,
            labels=c_labels,
        )
        return sig_mod.ControlSpec(
            kind=c_kind,
            corpus=c_corp,
            unit_ids=c_uids,
            labels=c_labels,
            window_bp=getattr(args, "composition_window_bp", 100),
            n_shuffles=getattr(args, "n_composition_shuffles", 5),
        )
    return sig_mod.ControlSpec(
        kind=c_kind,
        window_bp=getattr(args, "composition_window_bp", 100),
        n_shuffles=getattr(args, "n_composition_shuffles", 5),
    )


def _cmd_signature(args: argparse.Namespace) -> int:
    from damask import signature as sig_mod

    orders = _parse_orders(args.orders)
    mlist = _parse_masks_arg(args.masks, orders, args.max_span)
    base_c = io.load_corpus(args.fasta, strand_mode=args.strand, lowercase_policy=args.lowercase)
    labels = _read_seq_annotations(args.labels, base_c.seq_ids, kind="int") if args.labels is not None else None
    unit_ids = _read_unit_ids(args.units, base_c.seq_ids) if args.units is not None else None
    corp = Corpus(
        concat_bases=base_c.concat_bases,
        offsets=base_c.offsets,
        seq_ids=base_c.seq_ids,
        strand_mode=base_c.strand_mode,
        labels=labels,
    )
    ctrl = _build_control_spec(args)
    sig = sig_mod.build_signature(
        corp,
        mlist,
        name=args.name,
        kind=args.kind,
        control=ctrl,
        unit_kind=args.unit_kind,
        unit_ids=unit_ids,
        unit_mode=args.unit_mode,
        block_size=args.block_size,
        label_x=args.label_x,
        label_y=args.label_y,
        min_cell_count=args.min_cell_count,
        n_omnibus_boot=args.n_omnibus_boot,
        n_decoys=args.n_decoys,
        aligned=args.aligned,
        seed=args.seed,
    )
    out_p = sig_mod.save_signature(sig, args.out)
    _write_json(
        out_p.with_suffix(".summary.json"),
        {
            "name": sig.name,
            "kind": sig.kind,
            "control_kind": sig.control_kind,
            "calibration_label": sig.calibration_label,
            "scope_reasons": list(sig.scope_reasons),
            "warnings": list(sig.warnings),
            "out": str(out_p),
            "content_hash": sig.content_hash,
            "n_masks": len(sig.entries),
            "n_tested": sum(1 for e in sig.entries if e.status == "tested"),
        },
    )
    return 0


def _cmd_project(args: argparse.Namespace) -> int:
    from damask import signature as sig_mod

    sigs = [sig_mod.load_signature(p) for p in args.signatures]
    unrelated = [sig_mod.load_signature(p) for p in (args.unrelated or ())]
    base_c = io.load_corpus(args.fasta, strand_mode=args.strand, lowercase_policy=args.lowercase)
    labels = _read_seq_annotations(args.labels, base_c.seq_ids, kind="int") if args.labels is not None else None
    unit_ids = _read_unit_ids(args.units, base_c.seq_ids) if args.units is not None else None
    corp = Corpus(
        concat_bases=base_c.concat_bases,
        offsets=base_c.offsets,
        seq_ids=base_c.seq_ids,
        strand_mode=base_c.strand_mode,
        labels=labels,
    )
    ctrl = _build_control_spec(args)
    results = sig_mod.project_signatures(
        sigs,
        corp,
        target_kind=args.target_kind,
        control=ctrl,
        unit_ids=unit_ids,
        unit_mode=args.unit_mode,
        block_size=args.block_size,
        label_x=args.label_x,
        label_y=args.label_y,
        unrelated_decoys=unrelated,
        n_random_decoys=args.n_random_decoys,
        required_n_permuted_decoys=args.required_n_permuted_decoys,
        required_n_unrelated_decoys=args.required_n_unrelated_decoys,
        composition_window_bp=args.composition_window_bp,
        n_composition_shuffles=args.n_composition_shuffles,
        rank_stat=args.rank_stat,
        alpha=args.alpha,
        min_cell_count=args.min_cell_count,
        n_omnibus_boot=args.n_omnibus_boot,
        n_strand_flips=args.n_strand_flips,
        seed=args.seed,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    _write_json(args.out, [r.to_dict() for r in results])
    return 0


def _cmd_detect(args: argparse.Namespace) -> int:
    from damask import signature as sig_mod

    orders = _parse_orders(args.orders)
    mlist = _parse_masks_arg(args.masks, orders, args.max_span)
    base_c = io.load_corpus(args.fasta, strand_mode=args.strand, lowercase_policy=args.lowercase)
    labels = _read_seq_annotations(args.labels, base_c.seq_ids, kind="int") if getattr(args, "labels", None) is not None else None
    unit_ids = _read_unit_ids(args.units, base_c.seq_ids) if args.units is not None else None
    corp = Corpus(
        concat_bases=base_c.concat_bases,
        offsets=base_c.offsets,
        seq_ids=base_c.seq_ids,
        strand_mode=base_c.strand_mode,
        labels=labels,
    )
    ctrl = _build_control_spec(args)
    sig = sig_mod.load_signature(args.signature) if args.signature is not None else None
    if args.detector_kind == "strand":
        res = sig_mod.detect_strand(
            corp, mlist, signature=sig, unit_ids=unit_ids, control=ctrl,
            min_cell_count=args.min_cell_count, n_omnibus_boot=args.n_omnibus_boot,
            n_strand_flips=args.n_strand_flips, alpha=args.alpha, seed=args.seed,
        )
    else:
        res = sig_mod.detect_activity(
            corp, mlist, signature=sig, labels=labels, label_x=args.label_x, label_y=args.label_y,
            unit_ids=unit_ids, control=ctrl, min_cell_count=args.min_cell_count,
            n_omnibus_boot=args.n_omnibus_boot, n_strand_flips=args.n_strand_flips,
            alpha=args.alpha, seed=args.seed,
        )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    _write_json(args.out, [r.to_dict() for r in res])
    return 0


def _cmd_explore_signature(args: argparse.Namespace) -> int:
    from damask import signature as sig_mod
    from damask import signature_explore as exp_mod

    if args.input.suffix.lower() == ".json":
        src = sig_mod.load_signature(args.input)
        mlist = _parse_masks_arg(args.masks, _parse_orders(args.orders), args.max_span) if args.masks else None
        res = exp_mod.explore_signature(src, masks=mlist, top_k_per_mask=args.top_k, top_k_overall=args.top_k)
    else:
        orders = _parse_orders(args.orders)
        mlist = _parse_masks_arg(args.masks, orders, args.max_span)
        base_c = io.load_corpus(args.input, strand_mode=args.strand, lowercase_policy=args.lowercase)
        labels = _read_seq_annotations(args.labels, base_c.seq_ids, kind="int") if args.labels is not None else None
        unit_ids = _read_unit_ids(args.units, base_c.seq_ids) if args.units is not None else None
        corp = Corpus(
            concat_bases=base_c.concat_bases,
            offsets=base_c.offsets,
            seq_ids=base_c.seq_ids,
            strand_mode=base_c.strand_mode,
            labels=labels,
        )
        ctrl = _build_control_spec(args)
        res = exp_mod.explore_signature(
            corp, masks=mlist, name=args.input.stem, kind=args.kind, control=ctrl,
            unit_ids=unit_ids, labels=labels, min_cell_count=args.min_cell_count,
            top_k_per_mask=args.top_k, top_k_overall=args.top_k, seed=args.seed,
        )
    if args.ledger is not None:
        ledger = exp_mod.ExplorationLedger.load(args.ledger) if args.ledger.exists() else exp_mod.ExplorationLedger()
        ledger.record(res, dataset_name=args.input.stem)
        ledger.save(args.ledger)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    _write_json(args.out, res.to_dict())
    return 0


def _cmd_batch_project(args: argparse.Namespace) -> int:
    from damask import signature as sig_mod

    sigs = [sig_mod.load_signature(p) for p in args.signatures]
    manifest = json.loads(args.targets_manifest.read_text(encoding="utf-8"))
    tspecs: list[Any] = []
    for item in manifest:
        fa = Path(item["fasta"])
        c_base = io.load_corpus(fa, strand_mode=item.get("strand", "single"), lowercase_policy=item.get("lowercase", "upper"))
        lbl_p = Path(item["labels"]) if item.get("labels") else None
        labels = _read_seq_annotations(lbl_p, c_base.seq_ids, kind="int") if lbl_p is not None else None
        uid_p = Path(item["units"]) if item.get("units") else None
        uids = _read_unit_ids(uid_p, c_base.seq_ids) if uid_p is not None else None
        corp = Corpus(
            concat_bases=c_base.concat_bases, offsets=c_base.offsets, seq_ids=c_base.seq_ids,
            strand_mode=c_base.strand_mode, labels=labels,
        )
        tspecs.append(
            sig_mod.TargetSpec(
                name=str(item["name"]),
                corpus=corp,
                target_kind=item["target_kind"],
                unit_ids=uids,
                labels=labels,
                label_x=int(item.get("label_x", 1)),
                label_y=int(item.get("label_y", 0)),
                control=item.get("control", "builtin"),
            )
        )
    tbl = sig_mod.batch_project(
        sigs, tspecs, mode=args.mode, alpha=args.alpha,
        min_cell_count=args.min_cell_count,
        composition_window_bp=args.composition_window_bp,
        n_composition_shuffles=args.n_composition_shuffles,
        n_omnibus_boot=args.n_omnibus_boot,
        seed=args.seed,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    _write_json(args.out, tbl.to_dict())
    return 0


def _cmd_windows(args: argparse.Namespace) -> int:
    hold_out = [c.strip() for c in args.hold_out.split(",") if c.strip()] if args.hold_out else None
    if args.per_gene > 1:
        print(
            f"damask windows notice: --per-gene {args.per_gene} > 1 keeps multiple windows "
            "per gene, which are not independent and can inflate contrast false positives; "
            "use --per-gene 1 for calibrated FWER.",
            file=sys.stderr,
        )
    regions.windows_from_annotation(
        args.genome,
        args.annotation,
        class_a=args.class_a,
        class_b=args.class_b,
        hold_out=hold_out,
        window_len=args.window_len,
        per_gene=args.per_gene,
        keep_repeats=args.keep_repeats,
        min_windows=args.min_windows,
        word_order=args.word_order,
        seed=args.seed,
        out_dir=args.out_dir,
    )
    return 0


# ---------------------------------------------------------------------------
# Parser & entrypoint
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="damask",
        description="Lattice-residual statistical tests for sparse (gapped) k-mers on unanchored sequences.",
    )
    parser.add_argument("--version", action="version", version=f"damask {damask.__version__}")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_info = sub.add_parser("info", help="Print package version and compiled kernel metadata.")
    p_info.add_argument("--json", action="store_true", help="Emit JSON output.")
    p_info.set_defaults(handler=_cmd_info)

    p_bg = sub.add_parser("background", help="Run a background-only sparse k-mer scan.")
    p_bg.add_argument("fasta", type=Path, help="Input FASTA/FASTQ/text sequence file (.gz supported).")
    _add_common_scan_args(p_bg)
    p_bg.add_argument("--explainer", choices=("E1", "E2", "E3", "E4"), default="E3", help="Null explainer (default: E3).")
    p_bg.add_argument("--calibration", choices=("gc_block_jackknife", "gc_cmh", "block_jackknife", "none"), default="gc_block_jackknife", help="Calibration mode (default: gc_block_jackknife).")
    p_bg.add_argument("--block-size", type=int, default=50_000, help="Block size in bp for jackknife/Rao-Scott (auto-scaled on short corpora; default: 50000).")
    p_bg.add_argument("--n-strata", type=int, default=8, help="Number of GC strata (default: 8).")
    p_bg.add_argument("--gc-window-bp", type=int, default=1_000, help="GC stratification window in bp (default: 1000).")
    p_bg.add_argument("--min-effect", type=float, default=0.0, help="Word-level minimum log-odds effect delta0 (default: 0.0).")
    p_bg.add_argument("--max-peel", type=int, default=8, help="Maximum sequential peel depth (default: 8).")
    p_bg.add_argument("--peel-alpha", type=float, default=1e-4, help="Sequential peeling alpha (default: 1e-4).")
    p_bg.add_argument("--decompose", action="store_true", help="Compute mask-level concentrated/diffuse decomposition cards.")
    p_bg.add_argument("--min-effect-mask", type=float, default=0.0, help="Mask-level RMS minimum effect delta0 (default: 0.0).")
    p_bg.add_argument("--explore", action="store_true", help="Run explicitly uncalibrated nominal exploratory scan (allows E1).")
    p_bg.set_defaults(handler=_cmd_background)

    p_ct = sub.add_parser("contrast", help="Run a C1/C3/C4 extra-coordinate contrast scan.")
    p_ct.add_argument("--fg", type=Path, default=None, help="Foreground sequence file (binary C1).")
    p_ct.add_argument("--bg", type=Path, default=None, help="Background sequence file (binary C1).")
    p_ct.add_argument("--fasta", type=Path, default=None, help="Single sequence file (requires --labels).")
    p_ct.add_argument("--labels", type=Path, default=None, help="TSV labels (1-col positional or seq_id<TAB>label).")
    p_ct.add_argument("--strata", type=Path, default=None, help="Optional TSV strata/pair IDs for C4 matched pairs.")
    _add_common_scan_args(p_ct)
    p_ct.add_argument("--n-perm", type=int, default=500, help="Westfall-Young max-T permutations (default: 500).")
    p_ct.add_argument("--unstratified", action="store_true", help="Disable GC/strata-restricted permutation.")
    p_ct.add_argument("--n-strata", type=int, default=8, help="Number of auto GC strata (default: 8).")
    p_ct.add_argument("--compute-rungs", action="store_true", help="Compute Rung 1/2 comparison p-values.")
    p_ct.add_argument("--allow-r2", action="store_true", help="Opt in to inferential p-values on r=2 contrast masks (use with shuffled-base control).")
    p_ct.add_argument("--peel-alpha", type=float, default=1e-4, help="Sequential peeling alpha for --decompose (default: 1e-4).")
    p_ct.add_argument("--decompose", action="store_true", help="Compute mask-level concentrated/diffuse decomposition cards.")
    p_ct.add_argument("--min-effect-mask", type=float, default=0.0, help="Mask-level RMS minimum effect delta0 (default: 0.0).")
    p_ct.set_defaults(handler=_cmd_contrast)

    p_tr = sub.add_parser("trend", help="Run a 1-df C5/C9 trend contrast against continuous covariates or rounds.")
    p_tr.add_argument("fasta", type=Path, help="Input sequence file.")
    p_tr.add_argument("--covariates", type=Path, required=True, help="TSV covariates/rounds (1-col positional or seq_id<TAB>value).")
    p_tr.add_argument("--strata", type=Path, default=None, help="Optional TSV strata IDs.")
    p_tr.add_argument("--n-perm", type=int, default=500, help="Permutations (default: 500).")
    p_tr.add_argument("--unstratified", action="store_true", help="Disable GC/strata-restricted permutation.")
    p_tr.add_argument("--n-strata", type=int, default=8, help="Number of auto GC strata (default: 8).")
    p_tr.add_argument("--allow-r2", action="store_true", help="Opt in to inferential p-values on r=2 trend masks (use with shuffled-base control).")
    _add_common_scan_args(p_tr)
    p_tr.set_defaults(handler=_cmd_trend)

    p_wi = sub.add_parser("within", help="Run a within-sequence C6 (position bins) or C7 (strand) contrast.")
    p_wi.add_argument("fasta", type=Path, help="Input oriented single-strand sequence file.")
    p_wi.add_argument("--mode", choices=("C7_strand", "C6_bins"), default="C7_strand", help="Within-sequence mode (default: C7_strand).")
    p_wi.add_argument("--n-bins", type=int, default=4, help="Number of relative position bins for C6_bins (default: 4).")
    p_wi.add_argument("--n-boot", type=int, default=500, help="Rademacher wild-bootstrap draws (default: 500).")
    p_wi.add_argument("--block-size", type=int, default=50_000, help="Block size in bp for long C7 contigs (default: 50000).")
    p_wi.add_argument("--allow-r2", action="store_true", help="Opt in to inferential p-values on r=2 within-sequence masks (use with shuffled-base control).")
    _add_common_scan_args(p_wi, allow_both_strand=False)
    p_wi.set_defaults(handler=_cmd_within)

    p_su = sub.add_parser("surrogate", help="Generate composition/codon-matched surrogate FASTA sequences.")
    p_su.add_argument("fasta", type=Path, help="Input sequence file.")
    p_su.add_argument("--method", choices=("markov", "dinuc", "codon"), required=True, help="Surrogate generator.")
    p_su.add_argument("--out", type=Path, required=True, help="Output FASTA path.")
    p_su.add_argument("--order", type=int, default=2, help="Markov order m for --method markov (default: 2).")
    p_su.add_argument("--block-bp", type=int, default=5_000, help="Local block length in bp for Markov (0 = pooled; default: 5000).")
    p_su.add_argument("--preserve-junctions", action="store_true", help="Preserve codon-junction dinucleotides for --method codon.")
    p_su.add_argument("--strand", choices=("both", "single"), default="single", help="Strand mode (default: single).")
    p_su.add_argument("--lowercase", choices=("upper", "mask"), default="upper", help="Soft-mask handling (default: upper).")
    p_su.add_argument("--seed", type=int, default=0, help="Random seed (default: 0).")
    p_su.set_defaults(handler=_cmd_surrogate)

    p_win = sub.add_parser(
        "windows",
        help="Extract clean, GC/CpG-matched contrast windows from a genome FASTA and GFF3/GTF/BED annotation.",
        description=(
            "Stream a reference genome FASTA one chromosome at a time and cut clean, "
            "non-overlapping, GC+CpG-matched windows for two annotation classes "
            "(class A -> label 1, class B -> label 0)."
        ),
        epilog=_WINDOWS_KNOWN_LIMITS,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p_win.add_argument("genome", type=Path, help="Reference genome FASTA (.fa/.fna/.fasta, plain or .gz).")
    p_win.add_argument("annotation", type=Path, help="Annotation file (GFF3, GTF, or BED, plain or .gz).")
    p_win.add_argument(
        "--a",
        dest="class_a",
        required=True,
        help=(
            "Class A (foreground, label 1): any GFF3/GTF feature type or BED name, "
            "or a derived class (intron, first_intron, utr5, utr3, intergenic, upstream:N)."
        ),
    )
    p_win.add_argument(
        "--b",
        dest="class_b",
        required=True,
        help=(
            "Class B (background, label 0): any GFF3/GTF feature type or BED name, "
            "or a derived class (intron, first_intron, utr5, utr3, intergenic, upstream:N)."
        ),
    )
    p_win.add_argument(
        "--hold-out",
        default=None,
        help="Comma-separated chromosome names to hold out into held_out.* (e.g. chr17,chr21).",
    )
    p_win.add_argument("--window-len", type=int, default=200, help="Fixed window length in nt (default: 200).")
    p_win.add_argument(
        "--per-gene",
        type=int,
        default=1,
        help="Max windows per gene or intergenic gap per class (default: 1; >1 prints a warning).",
    )
    p_win.add_argument(
        "--keep-repeats",
        action="store_true",
        help="Keep windows containing soft-masked lowercase repeat bases (default: drop them).",
    )
    p_win.add_argument(
        "--min-windows",
        type=int,
        default=20,
        help="Minimum matched windows required per class per split (default: 20).",
    )
    p_win.add_argument(
        "--word-order",
        type=int,
        default=None,
        help="Optional target word order r >= 2 to enforce enough windows for 4^r cells.",
    )
    p_win.add_argument("--seed", type=int, default=0, help="Deterministic RNG seed (default: 0).")
    p_win.add_argument(
        "--out-dir",
        type=Path,
        required=True,
        help="Output directory for discovery.*, optional held_out.*, windows.tsv, and report.json.",
    )
    p_win.set_defaults(handler=_cmd_windows)

    p_sig = sub.add_parser("signature", help="Build and freeze a versioned excess signature JSON (v3).")
    p_sig.add_argument("fasta", type=Path, help="Input sequence file.")
    p_sig.add_argument("--name", required=True, help="Signature identifier.")
    p_sig.add_argument("--kind", choices=("state", "contrast", "strand", "activity"), required=True, help="Signature kind.")
    p_sig.add_argument("--labels", type=Path, default=None, help="TSV labels (required for contrast/activity).")
    p_sig.add_argument("--units", type=Path, default=None, help="Optional TSV unit IDs (gene/construct/block).")
    p_sig.add_argument("--unit-kind", default=None, help="Descriptive name for resampling unit (default: 'block' if --unit-mode block, else 'sequence').")
    p_sig.add_argument("--unit-mode", choices=("sequence", "block"), default="sequence", help="Unit mode (default: sequence).")
    p_sig.add_argument("--block-size", type=int, default=50_000, help="Block size for --unit-mode block (default: 50000).")
    p_sig.add_argument("--label-x", type=int, default=1, help="Label integer for class X (default: 1).")
    p_sig.add_argument("--label-y", type=int, default=0, help="Label integer for class Y (default: 0).")
    p_sig.add_argument("--control", choices=("builtin", "matched", "unmatched", "none"), default="builtin", help="Control type (default: builtin).")
    p_sig.add_argument("--control-fasta", type=Path, default=None, help="Control FASTA for matched/unmatched control.")
    p_sig.add_argument("--control-units", type=Path, default=None, help="Optional TSV unit IDs for control FASTA.")
    p_sig.add_argument("--control-labels", type=Path, default=None, help="Optional TSV labels for control FASTA.")
    p_sig.add_argument("--composition-window-bp", type=int, default=100, help="Window length (bp) for control/shuffle (default: 100).")
    p_sig.add_argument("--n-composition-shuffles", type=int, default=5, help="Dinucleotide shuffles per window for builtin control (default: 5).")
    p_sig.add_argument("--masks", default=None, help="Explicit semicolon-separated masks, e.g. '0,1,2;0,1,3'.")
    p_sig.add_argument("--orders", default="3", help="Orders when --masks omitted (default: 3).")
    p_sig.add_argument("--max-span", type=int, default=4, help="Max span when --masks omitted (default: 4).")
    p_sig.add_argument("--strand", choices=("single", "both"), default="single", help="Strand mode (default: single).")
    p_sig.add_argument("--lowercase", choices=("upper", "mask"), default="upper", help="Soft-mask handling.")
    p_sig.add_argument("--min-cell-count", type=int, default=15, help="Minimum cell count floor (no pseudocounts; default: 15).")
    p_sig.add_argument("--n-omnibus-boot", type=int, default=999, help="Wild-bootstrap draws for omnibus test (default: 999).")
    p_sig.add_argument("--n-decoys", type=int, default=99, help="Number of source-permuted decoys (default: 99).")
    p_sig.add_argument("--aligned", action="store_true", help="Use within-class column permutation for aligned equal-length libraries.")
    p_sig.add_argument("--seed", type=int, default=0, help="Random seed (default: 0).")
    p_sig.add_argument("--out", type=Path, required=True, help="Output frozen signature JSON path.")
    p_sig.set_defaults(handler=_cmd_signature)

    p_proj = sub.add_parser("project", help="Project frozen signature(s) onto a target corpus with decoy ranking.")
    p_proj.add_argument("fasta", type=Path, help="Target sequence file.")
    p_proj.add_argument("--signature", dest="signatures", type=Path, action="append", required=True, help="Frozen signature JSON (repeatable).")
    p_proj.add_argument("--unrelated", type=Path, action="append", default=None, help="Unrelated-assay decoy signature JSON (repeatable).")
    p_proj.add_argument("--target-kind", choices=("state", "contrast", "strand", "activity"), required=True, help="Target kind.")
    p_proj.add_argument("--labels", type=Path, default=None, help="TSV labels (required for contrast/activity).")
    p_proj.add_argument("--units", type=Path, default=None, help="Optional TSV unit IDs.")
    p_proj.add_argument("--unit-mode", choices=("sequence", "block"), default="sequence", help="Unit mode (default: sequence).")
    p_proj.add_argument("--block-size", type=int, default=50_000, help="Block size for --unit-mode block.")
    p_proj.add_argument("--label-x", type=int, default=1, help="Label integer for class X (default: 1).")
    p_proj.add_argument("--label-y", type=int, default=0, help="Label integer for class Y (default: 0).")
    p_proj.add_argument("--control", choices=("builtin", "matched", "unmatched", "none"), default="builtin", help="Control type (default: builtin).")
    p_proj.add_argument("--control-fasta", type=Path, default=None, help="Control FASTA for matched/unmatched control.")
    p_proj.add_argument("--control-units", type=Path, default=None, help="Optional TSV unit IDs for control FASTA.")
    p_proj.add_argument("--control-labels", type=Path, default=None, help="Optional TSV labels for control FASTA.")
    p_proj.add_argument("--strand", choices=("single", "both"), default="single", help="Target strand mode (default: single).")
    p_proj.add_argument("--lowercase", choices=("upper", "mask"), default="upper", help="Soft-mask handling.")
    p_proj.add_argument("--n-random-decoys", type=int, default=1000, help="Number of isotropic subspace decoys (default: 1000).")
    p_proj.add_argument("--required-n-permuted-decoys", type=int, default=None, help="Minimum surviving permuted-source decoys required to rank (e.g. 19 or 99).")
    p_proj.add_argument("--required-n-unrelated-decoys", type=int, default=None, help="Minimum surviving unrelated-assay decoys required to rank (e.g. 19 or 99).")
    p_proj.add_argument("--composition-window-bp", type=int, default=100, help="Window length (bp) for control/shuffle (default: 100).")
    p_proj.add_argument("--n-composition-shuffles", type=int, default=5, help="Number of dinucleotide shuffles per window (default: 5).")
    p_proj.add_argument("--n-omnibus-boot", type=int, default=999, help="Wild-bootstrap draws for omnibus test (default: 999).")
    p_proj.add_argument("--n-strand-flips", type=int, default=0, help="Optional strand-flip self-check draws (0 disables).")
    p_proj.add_argument("--rank-stat", choices=("abs_cos", "abs_theta", "abs_t"), default="abs_cos", help="Decoy ranking statistic (default: abs_cos).")
    p_proj.add_argument("--alpha", type=float, default=0.05, help="Holm FWER alpha (default: 0.05).")
    p_proj.add_argument("--min-cell-count", type=int, default=15, help="Minimum cell count floor (default: 15).")
    p_proj.add_argument("--seed", type=int, default=0, help="Random seed (default: 0).")
    p_proj.add_argument("--out", type=Path, required=True, help="Output projection JSON path.")
    p_proj.set_defaults(handler=_cmd_project)

    for det_name in ("strand", "activity"):
        p_det = sub.add_parser(f"detect-{det_name}", help=f"Run calibrated {det_name} detector with 1,000-flip self-check.")
        p_det.set_defaults(detector_kind=det_name, handler=_cmd_detect)
        p_det.add_argument("fasta", type=Path, help="Input oriented single-strand sequence file.")
        p_det.add_argument("--signature", type=Path, default=None, help="Optional frozen signature JSON (omnibus if omitted).")
        if det_name == "activity":
            p_det.add_argument("--labels", type=Path, required=True, help="TSV labels.")
            p_det.add_argument("--label-x", type=int, default=1, help="Label integer for class X (default: 1).")
            p_det.add_argument("--label-y", type=int, default=0, help="Label integer for class Y (default: 0).")
        p_det.add_argument("--units", type=Path, default=None, help="Optional TSV family/unit IDs.")
        p_det.add_argument("--control", choices=("builtin", "matched", "unmatched", "none"), default="builtin")
        p_det.add_argument("--control-fasta", type=Path, default=None)
        p_det.add_argument("--control-units", type=Path, default=None)
        p_det.add_argument("--control-labels", type=Path, default=None)
        p_det.add_argument("--composition-window-bp", type=int, default=100)
        p_det.add_argument("--n-composition-shuffles", type=int, default=5)
        p_det.add_argument("--n-omnibus-boot", type=int, default=999)
        p_det.add_argument("--n-strand-flips", type=int, default=1000)
        p_det.add_argument("--masks", default=None)
        p_det.add_argument("--orders", default="3")
        p_det.add_argument("--max-span", type=int, default=4)
        p_det.add_argument("--strand", choices=("single",), default="single")
        p_det.add_argument("--lowercase", choices=("upper", "mask"), default="upper")
        p_det.add_argument("--min-cell-count", type=int, default=15)
        p_det.add_argument("--alpha", type=float, default=0.05)
        p_det.add_argument("--seed", type=int, default=0)
        p_det.add_argument("--out", type=Path, required=True)

    p_exp = sub.add_parser("explore-signature", help="Rank excess words and tied word groups (leads, not findings).")
    p_exp.add_argument("input", type=Path, help="Frozen signature JSON or sequence FASTA.")
    p_exp.add_argument("--kind", choices=("state", "contrast", "strand", "activity"), default="strand")
    p_exp.add_argument("--labels", type=Path, default=None)
    p_exp.add_argument("--units", type=Path, default=None)
    p_exp.add_argument("--control", choices=("builtin", "matched", "unmatched", "none"), default="builtin")
    p_exp.add_argument("--control-fasta", type=Path, default=None)
    p_exp.add_argument("--control-units", type=Path, default=None)
    p_exp.add_argument("--control-labels", type=Path, default=None)
    p_exp.add_argument("--composition-window-bp", type=int, default=100)
    p_exp.add_argument("--n-composition-shuffles", type=int, default=5)
    p_exp.add_argument("--masks", default=None)
    p_exp.add_argument("--orders", default="3")
    p_exp.add_argument("--max-span", type=int, default=4)
    p_exp.add_argument("--strand", choices=("single", "both"), default="single")
    p_exp.add_argument("--lowercase", choices=("upper", "mask"), default="upper")
    p_exp.add_argument("--min-cell-count", type=int, default=15)
    p_exp.add_argument("--top-k", type=int, default=12)
    p_exp.add_argument("--ledger", type=Path, default=None, help="Optional ledger JSON to append attempt rows.")
    p_exp.add_argument("--seed", type=int, default=0)
    p_exp.add_argument("--out", type=Path, required=True)
    p_exp.set_defaults(handler=_cmd_explore_signature)

    p_bat = sub.add_parser("batch-project", help="Project many signatures against many datasets (Holm/BH).")
    p_bat.add_argument("--signature", dest="signatures", type=Path, action="append", required=True)
    p_bat.add_argument("--targets-manifest", type=Path, required=True, help="JSON list of target specs.")
    p_bat.add_argument("--mode", choices=("confirm", "explore"), default="confirm")
    p_bat.add_argument("--composition-window-bp", type=int, default=100)
    p_bat.add_argument("--n-composition-shuffles", type=int, default=5)
    p_bat.add_argument("--n-omnibus-boot", type=int, default=499)
    p_bat.add_argument("--min-cell-count", type=int, default=15)
    p_bat.add_argument("--alpha", type=float, default=0.05)
    p_bat.add_argument("--seed", type=int, default=0)
    p_bat.add_argument("--out", type=Path, required=True)
    p_bat.set_defaults(handler=_cmd_batch_project)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
        return int(args.handler(args))
    except SystemExit as exc:
        return int(exc.code) if isinstance(exc.code, int) else 2
    except (KeyError, ValueError, TypeError, FileNotFoundError, ImportError) as exc:
        print(f"damask error: {exc}", file=sys.stderr)
        return 2


__all__ = ["build_parser", "main"]
