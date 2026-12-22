"""Programmatically generate sandbox/VALIDATION_SUMMARY.md from the 3 consolidated JSONs (P4-X10)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUTPUT_MD = Path(__file__).resolve().parent / "VALIDATION_SUMMARY.md"

SUITES: tuple[tuple[str, str], ...] = (
    ("validate_nulls.json", "Null calibration, P4-B3/B4/B6/B9/B11/B12/B22, Beta(5,3) vs Beta(30,50)"),
    ("validate_power_and_regimes.json", "Joint max-T S9, P4-B1 focal recovery, X1 confusion, P4-B13 G8"),
    ("validate_real_data.json", "E. coli CTAG/alias + Markov-2 neg ctrl, USS, DUS, MAX, max_span=12 bench"),
)


def main() -> None:
    lines: list[str] = [
        "# Damask Validation Summary (Consolidated, Opus 5.6 P4-X10)",
        "",
        "Generated programmatically by `sandbox/summarize_validation.py` from the three consolidated JSON result files.",
        "",
        "## 1. Suite Overview",
        "",
        "| Suite | Status | Runtime | OMP Threads | Scope |",
        "|---|---|---:|---:|---|",
    ]
    details: list[str] = ["", "## 2. Detailed Checks & Key Findings", ""]
    for fname, scope in SUITES:
        p = RESULTS_DIR / fname
        if not p.exists():
            lines.append(f"| `{fname}` | MISSING | n/a | n/a | {scope} |")
            continue
        data: dict[str, Any] = json.loads(p.read_text(encoding="utf-8"))
        status = str(data.get("status", "UNKNOWN"))
        sec = float(data.get("elapsed_sec", 0.0))
        thr = str(data.get("omp_num_threads", "unset"))
        lines.append(f"| `{fname}` | **{status}** | {sec:.1f} s | {thr} | {scope} |")

        details.append(f"### `{fname}` ({status})")
        for kf in data.get("key_findings", []):
            details.append(f"- {kf}")
        details.append("")
        details.append("| Check | Passed | Details |")
        details.append("|---|---|---|")
        for ck, info in sorted(data.get("checks", {}).items()):
            st = str(info.get("status") or ("SKIPPED" if info.get("skipped") else ("PASS" if info.get("passed") else "FAIL")))
            if "fwer" in info:
                det = f"{info['k']}/{info['n']} = {info['fwer']:.4f} (Wilson 95% [{info['wilson_ci95_low']:.3f}, {info['wilson_ci95_high']:.3f}])"
            else:
                short = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in info.items() if k not in ("passed", "status")}
                det = ", ".join(f"{k}={v}" for k, v in short.items())
            details.append(f"| `{ck}` | {st} | {det} |")
        details.append("")

    OUTPUT_MD.write_text("\n".join(lines + details) + "\n", encoding="utf-8")
    print(f"Wrote {OUTPUT_MD}")


if __name__ == "__main__":
    main()
