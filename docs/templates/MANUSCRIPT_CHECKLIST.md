# Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`) — Damask

> Copy to `manuscript/MANUSCRIPT_CHECKLIST.md` once Damask is feature complete and the Full External Model Audit (`docs/GOVERNANCE.md` §2.2) clears. Governed by [`docs/GOVERNANCE.md`](../GOVERNANCE.md) §§3–4.

---

## Stage Tracker (`M0`–`M7`)

- [ ] **M0 — Purpose Reflection & Narrative Rescoping (Gemini Neon + Claude Fable-B + O.J.R. Sign-Off)**
  - Worksheet initialized (`manuscript/M0_RESCOPE.md` from `docs/templates/M0_RESCOPE_TEMPLATE.md`).
  - **`M0.1` Purpose & Narrative Challenge:** Bluntly evaluate field alignment (integrating `docs/SPECIALIST_QUESTIONS.md`); propose 2–3 distinct candidate paper narratives challenged externally by **Claude Fable-B** (append any new non-blocking specialist questions to `docs/SPECIALIST_QUESTIONS.md`).
  - **`M0.2` "Best Possible Work" Plan & O.J.R. Sign-Off:** Decided either `[ ] Proceed Directly to M1` or `[ ] Execute Onward Plan (P1..PN)` with fresh-context internal reviews and external milestone audits—signed off by **O.J.R.** and completed before `M1`.
- [ ] **M1 — Reference Seed, Outline & Abstract Figure Briefs (Neon Strategic-PI → Carbon Swarm Audit)**
  - If not already in `/swarm`, remind **O.J.R.** to invoke `/swarm` so `M1b` runs on **Gemini 4 Carbon**.
  - **`M1a` (`Gemini Neon`):** Gather seed references (`manuscript/REFERENCES_SEED.md`, updating `docs/LITERATURE_INDEX.md` + `scratch/literature/text/`). Draft narrative outline (`manuscript/OUTLINE.md`) planning a standalone scientific paper (NO audit/workflow lead-in, NO procedural `Extended Data Note 1`, plain-prose `Supplementary Note 1` or closing Methods subsection for substantive negative results/deviations/corrections, and ONLY the closing exact-version AI declaration in *Code and Data Availability*). Fill Section 1 ONLY of `manuscript/FIGURE_SPEC.md` (abstract messages—zero chart prescriptions; flag panorama inputs, real-data competitor contrast, inner mechanism exposure, and any unrepresented verified biology).
  - **`M1b` (`Gemini 4 Carbon` in `/swarm`):** Reality-check `OUTLINE.md`, `FIGURE_SPEC.md`, and `REFERENCES_SEED.md` against raw verified JSONs, cached full texts, and prior audit steers; log numbered `[M1-D#]`/`[M1-S#]` steers in `docs/audit/AUDIT_LOG.md` and fold in before `M2`.
- [ ] **M2 — Visual Exploration, Main Figures & Legends (Claude Opus 5.5)**
  - Main publication composites (plus any scientific Extended Data figures starting at `Extended Data Fig. 1`) designed, built, and visually audited (`figures/`) following `WEFT v1` composite density, variety, and CVD-safe semantic colour guiderails.
  - **Mandatory "Shape of the Data" Panorama Panel:** Displays the full breadth/topography of the underlying dataset or full results landscape with confirmed discoveries overlaid in context (or explicit waiver noted in `FIGURE_SPEC.md`).
  - **Mandatory Real-Data Competitor-Improvement / Contrast Plot (Whenever Applicable):** Head-to-head real-data comparison against strong incumbents with honest uncertainty/deltas.
  - **Inner-Mechanism Exposure & Unrepresented-Biology Audit:** Confirms inner statistical/numerical mechanism is visually exposed and no notable verified biological finding remains buried in tables/JSONs.
  - Unambiguous tool attribution (`Damask ...`) on multi-track plots; plain scientific terminology across all labels and legends.
  - Baked-in `weft-phase` legend below every image at axis-label font size (subtle `#BDBDBD` hairline, bold `Fig. N | Title.`, optional overview, hanging-indent `a)` `b)` `c)` with balanced DP anti-runt wrapping, British English, Sentence case).
  - Section 2 of `manuscript/FIGURE_SPEC.md` completed.
- [ ] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft (`manuscript/draft.md` or `.tex`) referencing constructed figures and verified result artifacts (zero hard-coded stale numbers).
  - **Front-Matter, Structured Abstract & Process-Free Narrative:** Author **`Oliver J. Rimington`** included; **200–250 word (`<= 275` max) `Motivation:` / `Results:` / `Conclusion:` Abstract (~3–5 headline numbers max)**; NO `Availability:` block in Abstract; **zero internal review/audit/steer/workflow narration anywhere in the paper**; canonical `[1]` references (`https://doi.org/...`); British English & Sentence case everywhere; `Fig. 1a` & `Methods 4.x`; zero `e`-notation or raw underscores; italic stats; explicit `https://github.com/ojr-projects/Damask` URL; monotonic table order; zero duplicate `Figure Captions` section.
  - **De-Peppered Prose, Tables, Typography & Terminology (`docs/GOVERNANCE.md` §4.2):** Most sentences carry zero numbers; at most 1–2 headline effect sizes per paragraph/claim; zero over-precision; explicit Main + Supplementary Tables; single body typeface (zero backtick spam); zero bold-for-emphasis in body paragraphs.
  - **Standalone Methods, Plain-Prose Disclosures & Closing AI Declaration (`docs/GOVERNANCE.md` §4.1):** `4. Methods` opens directly into scientific methods (`4.1` onward). Retain substantive negative results, deviations, corrections, and caveats in plain scientific prose (`Supplementary Note 1` or closing Methods subsection). Close *Code and Data Availability* with exact-version AI declaration naming **Oliver J. Rimington** and all models actually used.
- [ ] **M4 — Independent Big-Picture Sense & De-Peppering Check (Fresh `Gemini Neon` Subagent)**
  - Clean-context review saved to `manuscript/review_m4_neon.md`: big-picture sense, logical arc, de-peppered readability, zero workflow/audit leakage anywhere, self-consistency between Abstract/main-text caveats and Methods/`Supplementary Note 1`, and §§4.2–4.4 compliance. Structural fixes integrated.
- [ ] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable 5.2 / Opus 5.5 ↔ Gemini Neon)**
  - Audits sense, meaning, rigor, readability, process-free hygiene, and visual alignment (re-checking inner mechanism and unrepresented biology); Opus 5.5 refines figures as needed; review saved to `manuscript/review_m5_opus.md`; append newly surfaced specialist questions to `docs/SPECIALIST_QUESTIONS.md`.
  - **Neon Salt-Grain & Scope Filter:** Steers reviewed in `manuscript/m5_steer_review.md` (substantive upgrades adopted; low-value pedantry pushed back transparently or flagged to O.J.R.).
- [ ] **M6 — Dual Independent Reference Verification (Independent Opus + Independent Neon)**
  - `manuscript/refcheck_opus.md` and `manuscript/refcheck_neon.md` completed.
  - Newly retrieved open full texts cached in gitignored `scratch/literature/` and logged in `docs/LITERATURE_INDEX.md`.
  - **Paywall Triage for O.J.R.:**
    - *Important paywalled papers needing gathering (core methods, numbers, or claims relied upon):* `<list or NONE>`
    - *Low-consequence standard background citations accepted unaccessed:* `<list>`
- [ ] **M6.5 — Single-PDF Typesetting & Visual Layout Audit (Claude Opus 5.5)**
  - M6 fixes folded into source first.
  - `scripts/build_manuscript_pdf.py` compiles `manuscript/Damask_manuscript.pdf` via **`tectonic`/XeLaTeX** + `docs/templates/MANUSCRIPT_PREAMBLE.tex` (NO `lineno`, `pdfauthor={Oliver J. Rimington}`, `\renewcommand{\tabularxcolumn}[1]{m{#1}}`, zero `p{...}` body columns, automatic `\busyrowsep` on multi-line tables, anti-runt wrapping, British English, passing automated §§4.3–4.4 lint gate).
  - Every rendered page visually inspected for clean layout, vertically centered rows, legible math/legends, zero clipping, and clean page breaks.
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Package assembled: final figures (`PNG` + `PDF`/`SVG`), single typeset PDF + source, reproducible `damask` code package, `docs/SPECIALIST_QUESTIONS.md` ledger, website only if genuinely needed.
  - O.J.R. completes deep read & approval → Zenodo DOI minted → Assets released.
