"""Programmatically build sandbox/DIFFUSE_CASE_STUDIES_SUMMARY.md from cs01..cs05 JSONs."""

from __future__ import annotations

import json
from pathlib import Path

RESULTS_DIR = Path(__file__).resolve().parent / "results"
OUT_MD = Path(__file__).resolve().parent / "DIFFUSE_CASE_STUDIES_SUMMARY.md"

FILES = (
    ("CS1", "cs01_utr5_mpra.json", "Human 5' UTR MPRA (GSM3130436)"),
    ("CS2", "cs02_vaishnav_mpra.json", "Vaishnav yeast random promoters"),
    ("CS3", "cs03_c10_surrogates_e5_e6.json", "C10 E. coli CDS surrogates + e5/e6 null screens"),
    ("CS4", "cs04_triad_and_spikein.json", "Focal/Hybrid/Diffuse triad + spike-in recovery"),
    ("CS5", "cs05_splice_sites.json", "Junction-cropped human 5'/3' splice sites"),
)


def main() -> None:
    lines = [
        "# Damask Phase 4B Case Studies Summary (CS1–CS5)",
        "",
        "Generated programmatically by `sandbox/summarize_case_studies.py`.",
        "",
        "| Case | Status | Runtime | Description |",
        "|---|---|---:|---|",
    ]
    details = ["", "## Findings", ""]
    for cid, fname, desc in FILES:
        p = RESULTS_DIR / fname
        if not p.exists():
            lines.append(f"| `{cid}` | MISSING | n/a | {desc} |")
            continue
        d = json.loads(p.read_text(encoding="utf-8"))
        lines.append(f"| `{cid}` | **{d.get('status', 'UNKNOWN')}** | {float(d.get('elapsed_sec', 0.0)):.1f} s | {desc} |")
        details.append(f"### {cid}: {desc} (`{d.get('status')}`)")
        for kf in d.get("key_findings", []):
            details.append(f"- {kf}")
        details.append("")
    OUT_MD.write_text("\n".join(lines + details) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_MD}")


if __name__ == "__main__":
    main()
