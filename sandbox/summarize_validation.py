"""Programmatically generate sandbox/VALIDATION_SUMMARY.md from sandbox/results/s01..s11*.json.

§§1–2 (statuses, runtimes, thread counts, seeds, FWER + 95% Clopper–Pearson CIs,
and verbatim key findings) are read directly from committed JSON outputs produced
by sandbox/run_s01..s11_*.py. §3 is explicitly labeled editorial design guidance
informed by S1–S11 and the remediated Phase-3 defaults.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUTPUT_MD = Path(__file__).resolve().parent / "VALIDATION_SUMMARY.md"

EXPERIMENTS: tuple[tuple[str, str, str], ...] = (
    ("S1", "s01_null_calibration.json", "i.i.d., sparse-N & Markov 1–5 nulls, exact leverage, palindromic, t_{B-1} BJ"),
    ("S2", "s02_gap_shadows.json", "Gapped masks E2 vs mixture-aware E3 vs E4 (+ gc_cmh composability)"),
    ("S3", "s03_power_attenuation.json", "Planted word attenuation λ²E(3/4)^r & lowest rejected sub-word order"),
    ("S4", "s04_alphabet_leak.json", "2^r vs 4^r alphabet-collapse leak (synth + real genomic slices)"),
    ("S5", "s05_gc_mixtures.json", "GC mixtures: unstratified vs gc_cmh (gc_window_bp=5_000) vs δ₀"),
    ("S6", "s06_repeats_overlap.json", "Self-overlap, repeats, t_{B-1} BJ FWER, BARHL2 SELEX dups & Pf soft-masking"),
    ("S7", "s07_tarone.json", "Exact E1 Tarone pruning ON vs OFF across r=2..5, sparsity & Markov/CpG"),
    ("S8", "s08_peeling.json", "Sequential orbit peeling (peel_alpha=1e-4, max_peel=8, alias classes & joint δ̂)"),
    ("S9", "s09_equal_freq_contrast.json", "Equal-frequency differential interaction vs Rung-1/Rung-2"),
    ("S10", "s10_contrast_calibration.json", "Contrast calibration: GC mismatch, all 80 e5, 200 e6, CTCF (retracted), MAX HT-SELEX"),
    ("S11", "s11_real_genomes.json", "Real-genome sanity (Markov-2 neg ctrl, E. coli CTAG/alias, USS, DUS, CRLF, RBFOX2 NOT_TESTED)"),
)


def _extract_runtime(data: dict[str, Any]) -> str:
    for key in ("elapsed_sec", "runtime_sec", "wall_sec", "total_elapsed_sec"):
        if key in data and isinstance(data[key], (int, float)):
            return f"{float(data[key]):.1f} s"
    meta = data.get("meta")
    if isinstance(meta, dict):
        for key in ("elapsed_sec", "runtime_sec", "wall_sec"):
            if key in meta and isinstance(meta[key], (int, float)):
                return f"{float(meta[key]):.1f} s"
    return "n/a"


def _extract_threads(data: dict[str, Any]) -> str:
    for key in ("omp_num_threads", "omp_threads", "threads"):
        if key in data and data[key] is not None:
            return str(data[key])
    for sub in ("parameters", "meta", "metadata", "config"):
        blk = data.get(sub)
        if isinstance(blk, dict):
            for key in ("omp_num_threads", "omp_threads", "threads"):
                if key in blk and blk[key] is not None:
                    return str(blk[key])
    for k, v in data.items():
        if isinstance(v, dict) and "omp_num_threads" in v and v["omp_num_threads"] is not None:
            return str(v["omp_num_threads"])
    return "unrecorded"


def _extract_status(data: dict[str, Any]) -> str:
    s = data.get("status")
    if isinstance(s, str):
        return s.upper()
    return "UNKNOWN"


def _extract_findings(data: dict[str, Any]) -> list[str]:
    kf = data.get("key_findings")
    if isinstance(kf, list):
        return [str(x).strip() for x in kf if str(x).strip()]
    return []


def _format_seed_value(val: Any) -> str:
    if isinstance(val, (int, str)):
        return str(val)
    if isinstance(val, list):
        if len(val) <= 4:
            return ", ".join(str(x) for x in val)
        return f"{len(val)} seeds ({val[0]}..{val[-1]})"
    if isinstance(val, dict):
        if not val:
            return "none"
        vals = list(val.values())
        if len(val) <= 3 and all(isinstance(v, (int, str)) for v in vals):
            return ", ".join(f"{k}={v}" for k, v in val.items())
        return f"dict({len(val)} entries)"
    return "unspecified"


def _extract_seed(data: dict[str, Any]) -> str:
    if "seed" in data and data["seed"] is not None:
        return _format_seed_value(data["seed"])
    if "seeds" in data and data["seeds"] is not None:
        return _format_seed_value(data["seeds"])
    params = data.get("parameters")
    if isinstance(params, dict):
        if "seed" in params and params["seed"] is not None:
            return _format_seed_value(params["seed"])
        if "seeds" in params and params["seeds"] is not None:
            return _format_seed_value(params["seeds"])
    meta = data.get("meta")
    if isinstance(meta, dict):
        if "seed" in meta and meta["seed"] is not None:
            return _format_seed_value(meta["seed"])
        if "seeds" in meta and meta["seeds"] is not None:
            return _format_seed_value(meta["seeds"])
    return "unspecified"


def _collect_fwer_ci_rows(obj: Any, prefix: str = "") -> list[tuple[str, dict[str, Any]]]:
    """Recursively collect dicts reporting empirical FWER alongside exact Clopper–Pearson 95% CIs."""
    rows: list[tuple[str, dict[str, Any]]] = []
    if isinstance(obj, dict):
        has_fwer = "fwer" in obj and isinstance(obj["fwer"], (int, float))
        has_ci = (
            ("cp_ci95_low" in obj and "cp_ci95_high" in obj)
            or ("ci95_low" in obj and "ci95_high" in obj)
            or ("cp_low" in obj and "cp_high" in obj)
        )
        if has_fwer and has_ci and prefix:
            rows.append((prefix, obj))
        for k, v in obj.items():
            if k in ("per_unit", "per_rep", "top20_e3_enriched", "top25_enriched_r2_to_r4"):
                continue
            child_prefix = f"{prefix}.{k}" if prefix else k
            rows.extend(_collect_fwer_ci_rows(v, child_prefix))
    return rows


def _format_ci_row(label: str, d: dict[str, Any]) -> str:
    fwer = float(d["fwer"])
    low = d.get("cp_ci95_low", d.get("ci95_low", d.get("cp_low")))
    high = d.get("cp_ci95_high", d.get("ci95_high", d.get("cp_high")))
    k = d.get("n_with_rejection", d.get("k"))
    n = d.get("n_units", d.get("n_reps", d.get("n")))
    kn_str = f"{k}/{n}" if (k is not None and n is not None) else "n/a"
    verdict = str(d.get("verdict", "")).upper() or "—"
    ci_str = (
        f"[{float(low):.3f}, {float(high):.3f}]"
        if isinstance(low, (int, float)) and isinstance(high, (int, float))
        else "n/a"
    )
    return f"| `{label}` | {kn_str} | {fwer:.3f} | {ci_str} | `{verdict}` |"


def build_summary_markdown(results_dir: Path = RESULTS_DIR) -> tuple[str, int, int, int]:
    loaded: list[tuple[str, str, str, dict[str, Any], int]] = []
    for exp_id, filename, desc in EXPERIMENTS:
        path = results_dir / filename
        if not path.is_file():
            raise FileNotFoundError(f"Missing required result JSON: {path}")
        raw = path.read_bytes()
        data = json.loads(raw.decode("utf-8"))
        loaded.append((exp_id, filename, desc, data, len(raw)))

    n_pass = sum(1 for _, _, _, d, _ in loaded if _extract_status(d) == "PASS")
    n_caveat = sum(1 for _, _, _, d, _ in loaded if _extract_status(d) == "CAVEAT")
    n_fail = sum(1 for _, _, _, d, _ in loaded if _extract_status(d) == "FAIL")

    lines: list[str] = [
        "# Damask Phase 3 Validation Summary (`S1`–`S11`)",
        "",
        "> *§§1–2 are generated programmatically by [`sandbox/summarize_validation.py`](summarize_validation.py) directly from committed JSON artifacts under `sandbox/results/`. §3 is editorial design guidance informed by `S1`–`S11` (not computed from JSON).*",
        "",
        f"**Overall tally:** `{len(loaded)}` experiments — **`{n_pass}` `PASS`**, **`{n_caveat}` `CAVEAT`**, **`{n_fail}` `FAIL`**.",
        "",
        "## 1. Experiment Matrix",
        "",
        "| ID | Description | Result JSON | Size | Runtime | `OMP_NUM_THREADS` | Seed(s) | Status |",
        "|---|---|---|---:|---:|---|---|---|",
    ]

    for exp_id, filename, desc, data, nbytes in loaded:
        status = _extract_status(data)
        runtime = _extract_runtime(data)
        threads = _extract_threads(data)
        seed = _extract_seed(data)
        kb = nbytes / 1024.0
        lines.append(
            f"| **{exp_id}** | {desc} | [`results/{filename}`](results/{filename}) | {kb:.1f} KB | {runtime} | `{threads}` | `{seed}` | **`{status}`** |"
        )

    # Pooled FWER + exact Clopper-Pearson 95% CI table (auto-extracted from JSONs)
    ci_entries: list[tuple[str, str, dict[str, Any]]] = []
    for exp_id, _, _, data, _ in loaded:
        for path_key, d in _collect_fwer_ci_rows(data):
            ci_entries.append((exp_id, path_key, d))
    if ci_entries:
        lines.extend([
            "",
            "### Reported Empirical FWER & Exact 95% Clopper–Pearson CIs",
            "",
            "| Experiment / Arm | `k/n` | FWER | 95% CP CI | Verdict |",
            "|---|---:|---:|---:|---|",
        ])
        for exp_id, path_key, d in ci_entries:
            lines.append(_format_ci_row(f"{exp_id}:{path_key}", d))

    lines.extend([
        "",
        "## 2. Verbatim Key Findings from Result JSONs",
        "",
    ])

    for exp_id, filename, desc, data, _ in loaded:
        status = _extract_status(data)
        findings = _extract_findings(data)
        lines.append(f"### {exp_id} — {desc} (`{status}`)")
        if findings:
            for item in findings:
                lines.append(f"- {item}")
        else:
            lines.append(f"- *(No `key_findings` list recorded; inspect [`results/{filename}`](results/{filename}).)*")
        if exp_id == "S11" and isinstance(data.get("default_max_span12_ecoli_benchmark"), dict):
            b = data["default_max_span12_ecoli_benchmark"]
            lines.append(
                f"- **Idle default library scan benchmark (`P3-W15`):** `ScanConfig(max_span={b.get('max_span')}, "
                f"orders={b.get('orders')}, explainer={b.get('explainer')!r}, strand_mode={b.get('strand_mode')!r}, "
                f"peel_alpha={b.get('peel_alpha')}, max_peel={b.get('max_peel')}, min_expected_cell={b.get('min_expected_cell')})` "
                f"on *E. coli* K-12 ({b.get('total_bases')} bp, `OMP_NUM_THREADS={b.get('omp_num_threads')}`): "
                f"`{b.get('n_masks_scanned')}` masks, `{b.get('n_words_total')}` words (`family_size_raw={b.get('family_size_raw')}`), "
                f"`{b.get('n_holm_rejected')}` Holm-rejected, **`{b.get('elapsed_sec')} s`** wall-clock."
            )
        lines.append("")

    lines.extend([
        "## 3. Editorial Design Guidance (Informed by S1–S11)",
        "",
        "| Design Choice / Proposal Question | Evidence Source | Remediated Phase-3 Default / Guidance |",
        "|---|---|---|",
        "| **Self-conjugate & palindromic double-strand correction** (§3) | `S1`, `S8` | Exact `0.5 * G^2` on `d_+(r)` for `T1`, orbit blanking `{a, rc(a)}` for `T2a`/peeling, `Sigma_aa + Sigma_{a,rc(a)}` for `T2b`. |",
        "| **Exact vs approx `(3/4)^r` leverage** (§4.2) | `S1` | Always use exact `NullSpaceFisher` Haberman leverage (`ker(B[S_0])`); `(3/4)^r` breaks down on skewed-GC corpora. |",
        "| **Block-jackknife reference distribution** (§5, `P3-C1`) | `S1`, `S6` | Finite-sample Student-t `t_{df_t}` (`df_t = max(B_eff - 1, 1)`) in `calibration.block_jackknife_variance`, warning when `B_eff < 20`. |",
        "| **Mixture-aware `E3` & composable `E4`** (§4.5, `P3-M2`, `P3-M6`) | `S2`, `S11` | Use `markov_mixture_prior_for_mask` for `both`-strand `E3` (handles strand-asymmetric genomes). `E4` (`e4_max_span=8`) is now composable with `gc_cmh` (`E4 + gc_cmh`). |",
        "| **Real-genome `2^r` leak & sparse-cell policy** (§4.4, `P3-C3`) | `S4`, `S7` | Keep full `4^r` (`E2`/`E3`) primary. Default `min_expected_cell=5.0` with `sparse_policy=\"mask_nan\"` guards asymptotic `E2`/`E3` on sparse tables; reserve exact conditional `E1` / Tarone for sparse-cell confirmation. |",
        "| **GC stratification inside long contigs** (§5, `P3-M1`) | `S5`, `S10` | `gc_cmh` automatically chunks long sequences into `gc_window_bp=5_000` bp windows before equal-width GC binning (`n_strata=8` default). |",
        "| **Peeling defaults & alias-class safety** (§4.2, `P3-C2`, `P3-W6`) | `S8`, `S11` | Default `peel_alpha=1e-4`, `max_peel=8`, with joint δ̂ re-estimation. Exact/near collinear alias ties emit `T2a_aliased`/`T2b_aliased`, `NaN` p/z, shared `alias_group`, and are excluded from `family_size` (eliminating false *E. coli* `CAAG` enrichment). |",
        "| **Contrasts: binary `C1` & `C2` scope** (§7, `P3-C3`, `DMK-S10-5/10`) | `S9`, `S10` | Binary `C1` defaults to auto-GC-stratified sequence-label permutation `max_t` (`n_perm=500`, `n_strata=8`) regardless of apparent GC match (required on repeat-rich nulls like *P. falciparum* `e5`). `C2` warns when `n_bg < 10 * n_fg` and carries theoretical `(1 + n_fg/n_bg)` variance inflation. |",
        "| **Real-data positive controls vs retractions** (`P3-C4`) | `S10`, `S11` | **Genuine recoveries:** *H. influenzae* USS, *N. meningitidis* DUS (chance-calibrated on generic masks), *E. coli* `CTAG` depletion (unpeeled & BJ `t_{B-1}`), and deduplicated MAX HT-SELEX E-box `CACGTG`. **Retracted / NOT_TESTED:** K562 CTCF Rung-3 `'8/10'` (CpG-dominated), *E. coli* Dcm (`CCWGG` depleted) / Chi / Dam `GATC` (depleted), `promos_with_randoms` (CRLF real-vs-shuffle check only), and RBFOX2 RBNS (`NOT_TESTED`, 14 nM library on disk). |",
        "",
    ])

    return "\n".join(lines), n_pass, n_caveat, n_fail


def _main() -> None:
    md, n_pass, n_caveat, n_fail = build_summary_markdown(RESULTS_DIR)
    OUTPUT_MD.write_text(md, encoding="utf-8")
    n_lines = len(md.splitlines())
    print(f"Wrote {OUTPUT_MD} ({n_lines} lines): {n_pass} PASS, {n_caveat} CAVEAT, {n_fail} FAIL")


if __name__ == "__main__":
    _main()
