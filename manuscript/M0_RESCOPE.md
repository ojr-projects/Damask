# Stage M0 — Purpose Reflection & Narrative Rescoping (`DONE / SKIPPED — SUPERSEDED`)

- **Status:** **`DONE / SKIPPED (SUPERSEDED)`** per O.J.R. (23 December 2026)
- **Superseded by:**
  - Unified dataset triage, control gate, incumbent-advantage crucible & Waves 1–3 execution plan: [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md)
  - Feature-complete external audit of `v0.1.0-rc1` (`CONDITIONAL GO`, 17 blocking steers): [`../docs/audit/FEATURE_COMPLETE_EXTERNAL_AUDIT.md`](../docs/audit/FEATURE_COMPLETE_EXTERNAL_AUDIT.md)

## Why Stage M0 Is Closed Without a Separate Essay

The narrative rescoping questions normally addressed in `M0`—which biological corpora justify Damask, which claims must be dropped or narrowed, what counts as a fair incumbent comparison, and what empirical novelty anchors the manuscript—have been settled directly by the feature-complete external audit and the two-model 40-dataset triage integrated in [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md).

## Hard Gate Before Stage M1 Opens

Stage **`M1`** (manuscript outline, figure briefs, and calibration audit) **remains closed** until **Gate 0** and the Wave 1 empirical gate complete:

1. **Resolve and re-verify all 17 `[BLOCKING]` external-audit steers** (`[DMK-S1]`–`[DMK-S10]`, `[DMK-D1]`–`[DMK-D7]`) and tag **`v0.1.0-rc2`**.
2. **Implement `damask windows`** (`src/damask/regions.py`, default 1 window per gene per class, `--hold-out`, `--controls`, `safari_ledger.tsv`).
3. **Clear the Wave 1 minimal control gate (`CG1`–`CG6`) and fair incumbent-advantage crucible** (`D3.1` staphylophages, `D2.2` wide-spacer `CAP-SELEX`, `D1.4` APARENT downstream hits vs both-direction `STREME`, normalised `HOMER2`, `R'MES`/Burge/Markov, exact-dedup `lsgkm`, and plain $k$-mer counting), then execute Waves 1–3 under the strict chromosome hold-out rules in [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md) §6.

> **Reminder for O.J.R. before launching `M1`:** invoke `/swarm` so `M1b` calibration audit runs on **Gemini 4 Carbon** immediately after `M1a` fresh Strategic-PI **Gemini Neon** (`docs/GOVERNANCE.md` §4).
