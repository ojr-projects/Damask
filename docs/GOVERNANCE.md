# Damask — Project Governance Constitution (`docs/GOVERNANCE.md`)

> *Established 2026-12-21. Manuscript creation, visual craft, typesetting, and reporting standards harvested from `Multicollis-maximalis` (excluding all exploration/hillclimbing and split-vault machinery), paired with Damask's mandatory fresh-context internal review and feature-complete external model audit rules.*

---

## 1. Project Mission & Scientific Standard

1. **Mission:** Damask implements and validates the lattice-residual statistical testing framework for sparse (gapped) $k$-mers specified in [`source_data/sparse_kmer_lattice_tests_proposal.md`](../source_data/sparse_kmer_lattice_tests_proposal.md), covering background-only tests (`E1`–`E4`), calibration and multiplicity control, and contrast tests (`C1`–`C10`) unified through prior-initialised iterative proportional fitting (I-projection).
2. **Baseline High-Competency Calibration (Anti-Euphoria Rule):**
   - Treat clean derivations, fast code, and passing synthetic checks as **default baseline** (`0` credit for "algebra worked cleanly" or "toy checks passed").
   - Anchor progress reports strictly on empirical statistical correctness: calibration on realistic nulls, exact mathematical parity, edge-case soundness, and real-sequence validation.
   - Fast code is still error-prone: spontaneous fresh-context review agents remain mandatory on every substantial new leg of development.
3. **Cognitive-Bandwidth Reporting Protocol:**
   - Lead chat summaries with the high-level delta (what changed, what passed/failed, what decision—if any—is needed). Put granular tables, derivation logs, and long outputs in committed files under `docs/` or `sandbox/`, not chat walls.
   - **Single Meta-Prompt for Multi-Item Claude Handoffs:** Whenever a review, audit, or figure batch requires Claude (Opus 5.5 / Fable 5.2) to evaluate or produce multiple independent items, emit **ONE compact coordinator meta-prompt** instructing Claude to enumerate targets itself, spawn **one isolated subagent per item**, instruct each subagent to log `STATUS: SAFETY_FILTER_SKIPPED` plus a 1-line factual note if an upstream safety filter trips (so sibling items never abort), and commit/push outputs via `flock`.

---

## 2. Procedural Code & Statistical Review Rules (Mandatory)

### 2.1 Fresh-Context Review Agent Rule (Every Substantial New Leg)

Whenever implementing **any substantial new leg of development**, the author agent **MUST spawn a fresh-context review agent** (clean conversation context with zero author tunnel-vision, via `invoke_subagent` or a dedicated swarm verifier) **before** treating that leg as settled or building dependent layers on top of it.

**Triggers (non-exhaustive — err on the side of spawning):**
- Adding a new statistical test or estimator (e.g., `T1` mask $G^2$, `T2a` cell-indicator LR, `T2b` exact Haberman leverage / score, `T2c` deviance screen, sequential peeling, exact 1D fibre test).
- Adding a new null model or prior construction (`E1`–`E4`, Markov transfer-matrix marginalisation, reference-corpus prior `C2`, contrast extra-coordinate lattice `C1`/`C3`).
- Adding a new calibration or variance-scaling method (block jackknife, Rao–Scott design effect, GC/gap stratification, self-conjugate variance correction, minimum-effect null $H_0: |\delta| \le \delta_0$).
- Adding a new multiplicity controller (Holm budgets, Tarone exact/asymptotic pruning, Meinshausen mask-then-word, Westfall–Young max-T).
- Adding a new contrast context (`C1`–`C10`) or compiled C++/CUDA kernel.
- Adding any new large class, core data-contract module, or end-to-end pipeline stage.

**What the fresh-context reviewer must audit:**
1. **Mathematical & statistical fidelity** against `source_data/sparse_kmer_lattice_tests_proposal.md` and standard log-linear / information-geometry theory (formulas, degrees of freedom, sign conventions, conditioning sets).
2. **Numerical & edge-case soundness** (zero counts, boundary/face zeros in sparse tables, disconnected margins after blanking/peeling, self-conjugate words, `log(0)`/`0*log(0)` guards, overflow/underflow in `-lgamma`/log-sum-exp, tolerance/convergence reporting).
3. **Sign, indexing, and canonicalization bugs** (axis order, reverse-complement mirroring, anchor position 0, off-by-1 span/gap boundaries, strand double counting).
4. **Oracle-fail & parity test coverage** (confirming naive/broken estimators actually fail adversarial tests, and compiled kernels match pure-Python references to `< 1e-10`).
5. **Interface contract adherence** (`src/damask/types.py` shapes, dtypes, and deterministic seeds).

**Resolution & logging:**
- The reviewer reports concrete issues by severity (`[CRITICAL]`, `[IMPORTANT]`, `[MINOR]`) or fixes bugs directly when explicitly authorized; any fixed code must be re-tested and verified.
- Record **every** review pass, reviewed commit, findings summary, resolution commit, and status in [`docs/REVIEW_LOG.md`](REVIEW_LOG.md).

### 2.2 Full External Model Audit at Feature Completeness (Pre-Manuscript Gate)

Once Damask reaches **feature completeness** (all core tests, null/prior modes, calibration methods, multiplicity controllers, prioritized contrast contexts, validation experiments `S1`–`S11`, and incumbent benchmarks complete):
1. Freeze a tagged release-candidate commit.
2. Write a concise handoff summary at `docs/audit/HANDOFF_FEATURE_COMPLETE_AUDIT.md` listing architecture, claims, key equations, test/benchmark outputs, and known limitations.
3. Run a **full external model audit** using an independent model family (e.g., **Claude Fable 5.2 / Opus 5.5**) focused strictly on:
   - **Technical accuracy** (code-to-equation parity, numerical stability, edge cases, C++/Python parity, reproducibility).
   - **Statistical correctness** (validity of null models, variance scaling, effective-$N$ calibration, multiplicity guarantees, exact-fibre tails, contrast assumptions, confounding risks, baseline fairness).
   - **Honest scope & limitations** (unsupported claims, boundary regimes, open caveats).
4. Log all numbered steers in [`docs/audit/AUDIT_LOG.md`](audit/AUDIT_LOG.md) using prefixes `[DMK-S#]` (technical/statistical) and `[DMK-D#]` (domain/framing), tagged **`[BLOCKING]`**, **`[WORDING]`**, or **`[WAIVED — O.J.R.]`** (only O.J.R. may apply waivers).
5. All `[BLOCKING]` steers must be resolved, tested, and re-verified before entering Manuscript Stage **M1**.

### 2.3 Oracle-Fail & Provenance Discipline

- Every simulator, null panel, calibration routine, and benchmark must include an **oracle-fail test** proving a deliberately naive or broken estimator fails on it (e.g., uncalibrated naive variance fails under overlap, E2 fails on gapped Markov nulls, unpeeled testing produces Hamming-neighbour false positives, rung-1 Fisher misses equal-frequency differential interactions).
- **Zero hard-coded results:** Every reported metric, table, and figure must be regenerated verbatim by a committed script reading verified result files.

---

## 3. Visual Evidence & Plotting Charter

1. **Division of Craft (Gemini Neon vs. Claude Opus 5.5):**
   - **Gemini Neon** fills only Section 1 of [`docs/templates/FIGURE_SPEC_TEMPLATE.md`](templates/FIGURE_SPEC_TEMPLATE.md): the *abstract scientific message*, decisive contrast/baseline, honest caveats, and verified source artifact paths. Neon must **not** prescribe chart types, layouts, colors, or subplot grids.
   - **Claude Opus 5.5** has full creative freedom to choose encodings, layouts, palettes, and typography, writes deterministic plotting scripts under `scripts/`, renders baked-in legends, and owns **visual auditing** (inspecting every rendered PNG/PDF directly for legibility, zero overlap, honest scales, and exact artifact parity).
2. **Interim Cadence:** During development/validation stages, produce **1–2 simple, focused plots per major milestone**—never clutter between review passes.
3. **Publication Composite Density, Variety & Color Guiderails (`M2`, `WEFT v1` Standard):**
   - **Purposeful multi-panel density (`~180 mm` full-width composites):** Pack 3–6+ tightly orchestrated panels where every millimetre earns its keep—avoid wasted whitespace and monotonous grids of identical bars/scatters.
   - **Chart-type variety matched to data & mechanism:** Mix complementary idioms (schematics/diagrams, diverging heatmaps, connectivity/arc maps, null calibration histograms/QQ plots, CI forest plots, quantitative curves/spectra).
   - **Disciplined, vibrant, CVD-safe semantic color:** Neutral baseline palette (ink/dark-grey/slate/light-grey for controls, non-significant cells, reference lines) plus **2–3 vivid, colourblind-safe hero hues** bound consistently across all figures.
   - **Direct on-canvas annotation & clean hierarchy:** Label key peaks, fold-changes, cutoffs, and landmarks directly on the canvas; drop top/right spines; uniform bold lowercase panel letters (`a`, `b`, `c`…) with concise italic subtitles.
   - **Unambiguous tool attribution on multi-track plots:** Prefix every track/label originating from Damask explicitly (`Damask ...`), unless all plotted tracks belong to Damask (in which case state Damask clearly in the plot/panel title).
   - **Mandatory "shape of the data" panorama panel:** Include at least one major panel showcasing the full breadth/topography of the underlying dataset or full results landscape with confirmed discoveries overlaid in context (waived only if truly inapplicable, noted in `FIGURE_SPEC.md`).
   - **Mandatory competitor-improvement / head-to-head real-data plot (whenever applicable):** Whenever claiming improvements over existing tools/baselines, plot the concrete real-data contrast side-by-side with honest uncertainty intervals.
   - **Inner-mechanism exposure & unrepresented-biology audit:** During `M1 → M2 → M5`, explicitly verify that the suite exposes enough of Damask's inner statistical/numerical mechanism (e.g., I-projection / attenuation, Hamming-neighbour peeling, gap-shadow suppression, leverage adjustment, fibre tails) and leaves no notable verified biological finding buried in tables/JSONs.
4. **Mandatory Baked-In For-Dummies Legend Below Image:**
   - Render an accessible legend directly below every plot (inside the exported image; **never** duplicate with a separate `## Figure Captions` text dump in the PDF) at **axis-label font size**, following §4.3–§4.4 `weft-phase` geometry (subtle `#BDBDBD` hairline, bold `Fig. N | Concise headline title.`, optional 1–2 sentence overview, hanging-indent `a)` `b)` `c)` lines with balanced DP wrapping, British English, Sentence case).
5. **Frontend / Websites (Exception Only):** No interactive website by default. Build one only if Damask's release deliverable genuinely requires a web interface.

---

## 4. Manuscript Creation & Release Pipeline (Stages M0–M7)

Triggered after feature completeness, validation (`S1`–`S11`), benchmarks, and the full external model audit (§2.2) clear:

| Stage | Owner(s) | Concrete Deliverable & Rules |
|---|---|---|
| **M0 — Purpose Reflection & Narrative Rescoping** | **Gemini Neon + Claude Fable-B + O.J.R. Sign-Off** | Copy [`docs/templates/M0_RESCOPE_TEMPLATE.md`](templates/M0_RESCOPE_TEMPLATE.md) to `manuscript/M0_RESCOPE.md`. **`M0.1`:** Step back and ask bluntly *"Does this project make sense in the target field, and where are we misaligned?"* (integrating `docs/SPECIALIST_QUESTIONS.md`); propose 2–3 distinct candidate narratives (including narrow note / technical report) challenged externally by Claude Fable-B. **`M0.2`:** Ask *"If time were no object and we simply wanted the best possible paper outcome, what would we do next?"* Either proceed straight to `M1` or define a focused onward plan with O.J.R. sign-off. |
| **M1 — Reference Seed, Outline & Abstract Figure Briefs** | **Fresh Strategic-PI `Gemini Neon` → `Gemini 4 Carbon` (Swarm Audit)** | **Swarm reminder:** If not already in `/swarm`, remind O.J.R. to invoke `/swarm` for `M1b`. **`M1a` (`Gemini Neon`):** Act as a strategic senior PI drafting `manuscript/OUTLINE.md`, `manuscript/FIGURE_SPEC.md` (Section 1 ONLY), and `manuscript/REFERENCES_SEED.md`, grounded strictly on verified results, cached full texts (`docs/LITERATURE_INDEX.md` / `scratch/literature/text/`), and prior audit logs. Plan a standalone scientific paper with NO process/audit ritual, plain-prose `Supplementary Note 1` (or closing Methods subsection) for substantive negative results/deviations/corrections, and ONLY the closing AI declaration in *Code and Data Availability*. Flag panorama inputs, competitor-contrast plots, inner-mechanism panels, and any unrepresented verified biology. **`M1b` (`Gemini 4 Carbon` in `/swarm`):** Reality-check `OUTLINE.md`, `FIGURE_SPEC.md`, and `REFERENCES_SEED.md` against raw verified JSONs, cached papers, and audit steers—dialing back any exaggeration and logging `[M1-D#]`/`[M1-S#]` steers in `docs/audit/AUDIT_LOG.md` before `M2`. |
| **M2 — Visual Exploration, Figures & Legends** | **Claude Opus 5.5** | Freely design, build, and visually audit all main composites (plus any scientific Extended Data figures starting at `Extended Data Fig. 1`) following §3 (`WEFT v1` density/variety/color, panorama panel, real-data competitor contrast, inner mechanism, unrepresented biology). Render baked-in legends per §4.3–§4.4. Use plain scientific terminology with zero leaked internal/code tokens. |
| **M3 — Full Manuscript Draft** | **Gemini Neon** | Draft the complete standalone manuscript prose (`manuscript/draft.md` or `.tex`) anchored to the constructed figures and verified artifacts, obeying §§4.1–4.4: de-peppered narrative-first prose, Main + Supplementary Tables, single typeface, zero bold-for-emphasis, British English, Sentence case, author **`Oliver J. Rimington`**, **200–250 word `Motivation:`/`Results:`/`Conclusion:` Abstract (~3–5 headline numbers)**, standalone `4. Methods`, plain-prose `Supplementary Note 1` (when needed), closing exact-version AI declaration, `[1]` refs with `https://doi.org/`, `https://github.com/ojr-projects/Damask`, monotonic tables, zero `e`-notation/raw underscores, zero duplicate `Figure Captions`. |
| **M4 — Independent Big-Picture Sense & De-Peppering Check** | **Fresh `Gemini Neon` Review Subagent** | Audit big-picture scientific sense, logical arc, whether the target & payoff land, de-peppered prose readability (flagging number-dense paragraphs for table offloading), zero internal-workflow/audit leakage anywhere in the paper, self-consistency ensuring every caveat/correction referenced in the Abstract or main text is documented in plain prose inside Methods or `Supplementary Note 1`, and §§4.2–4.4 compliance. |
| **M5 — Open-Ended Editorial & Visual Back-and-Forth** | **Claude Fable 5.2 / Opus 5.5 ↔ Gemini Neon** | Audit sense, meaning, rigor, de-peppered readability, process-free hygiene, and visual alignment (re-checking inner-mechanism nuance and unrepresented biology); Opus 5.5 refines figures as needed; append any newly surfaced specialist questions to `docs/SPECIALIST_QUESTIONS.md`. **Salt-Grain Rule:** Neon filters steers for fussiness and scope discipline first—adopting substantive upgrades while pushing back transparently on low-value pedantry or scope creep. |
| **M6 — Dual Independent Reference Verification** | **Independent Opus Agent + Independent Neon Agent** | Two independent agents verify every citation (existence, metadata accuracy, claim attribution). **Paywall Triage:** Flag **only important paywalled papers** needing O.J.R. gathering (core methods, numbers, or claims relied upon). Paywalled, unaccessed standard background citations (e.g., canonical intro references) are explicitly acceptable. |
| **M6.5 — Single-PDF Typesetting & Visual Layout Audit** | **Claude Opus 5.5** | Fold M6 fixes into the converged manuscript, then deterministically compile text + equations + tables + optional `Supplementary Note 1` + references + embedded figures into one PDF (`manuscript/Damask_manuscript.pdf`) via `scripts/build_manuscript_pdf.py` using **`tectonic`/XeLaTeX** + [`docs/templates/MANUSCRIPT_PREAMBLE.tex`](templates/MANUSCRIPT_PREAMBLE.tex) (NO `lineno`, `pdfauthor={Oliver J. Rimington}`, `\renewcommand{\tabularxcolumn}[1]{m{#1}}`), passing the automated §§4.3–4.4 pre-typeset lint gate, and visually inspecting every rendered page. |
| **M7 — O.J.R. Deep Read & Release** | **O.J.R.** *(with Neon/Opus support)* | O.J.R. performs full deep read alongside `docs/SPECIALIST_QUESTIONS.md`. On approval: mint **Zenodo DOI** and release manuscript PDF, figures, code package, and reproducible artifacts. |

### 4.1 Whole-Paper Process-Free Rule & Closing AI Declaration

Keep all internal engineering workflow details—code-review logs, external audit-pass counts, steer IDs, AI iteration histories, and model attributions (outside the closing declaration)—strictly inside the repository (`docs/REVIEW_LOG.md`, `docs/audit/AUDIT_LOG.md`) and **completely out of the manuscript**:
- **Zero Workflow Ritual Anywhere:** No provenance lead-in in `Methods`, no procedural `Extended Data Note 1`, and no mention of internal audits, steer IDs (`[DMK-S#]`, `[DMK-D#]`), waivers, or agent workflows anywhere in the Abstract, Introduction, Results, Discussion, Methods, *Code and Data Availability*, `Supplementary Note 1`, figures, or tables.
- **Keep Substantive Scientific Disclosures in Plain Prose:** Do **not** banish genuine scientific caveats—negative results, failed comparisons, data-processing or coordinate/indexing corrections (`before → after`), narrowed claims, or confounder limits—to the repository. Document them cleanly in **`Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections`** (or a concise closing Methods subsection), especially whenever referenced in the Abstract or main text.
- **Mandatory Closing AI Declaration (`Code and Data Availability`, Before `References`):** State exact model names/versions and human authorship/responsibility (never generic `"Google Gemini models"` / `"Anthropic Claude models"`):
  > *AI-assisted development and author responsibility.* Statistical prototyping, pipeline implementation, and manuscript drafting were performed with **Gemini Neon** (and **Gemini 4 Carbon** for plan/calibration review where used); independent read-only technical and statistical audits were performed by **Claude Fable 5.2**; and publication figures, deterministic plotting scripts, and PDF typesetting were produced with **Claude Opus 5.5**, all under the direction of **Oliver J. Rimington**, who designed the study, reviewed all analyses and code, and takes full responsibility for the content of this manuscript.
  *(Adjust exact model names/versions accurately to reflect the models actually used on Damask.)*

### 4.2 Prose Style, Typography & Plain-Language Terminology Charter (Modeled on *Minimap2*, Li 2018)

Apply across all manuscript prose (`manuscript/draft.md`, `.tex`) and user-visible figure text (`scripts/plot_fig*.py` titles, axis labels, tick labels, baked-in legends):
1. **De-Peppered Narrative-First Prose & Table Offloading:** Most sentences carry zero numbers; reserve inline numbers for at most **1–2 load-bearing headline effect sizes per paragraph or claim** (no stacked parentheticals, no inline multi-comparator CI/$p$-value triplets, no over-precision). Offload CIs, secondary $p$-values, full matrices, parameter tables, and sensitivity grids into **Main Tables (`Table 1`, `Table 2`, …)** and **Supplementary Tables (`Supplementary Table S1`, `S2`, …)**. Alternate math Methods cleanly between conceptual prose, display equations, and brief intuitive glosses.
2. **Single Body Typeface & Sparing Monospace (Zero Backtick Spam):** Plain Roman + standard *italic* (math symbols, species names, first-use definitions) only. Never wrap numbers, percentages, accessions, model/method names, gene names, or motif strings in inline backticks. Reserve monospace strictly for shell commands, literal file paths/URLs, and standalone code blocks.
3. **Zero Bold-for-Emphasis Inside Body Paragraphs:** Reserve bold strictly for headings, figure/table titles, and structured Abstract labels (`Motivation:` / `Results:` / `Conclusion:`).
4. **Plain Scientific Terminology:** Replace internal code identifiers, snake_case column/config keys, version tags, and audit codes with standard scientific English in both prose and figures.

### 4.3 Preprint Typesetting, Front-Matter, Figure-Legend & Section Standard

1. **Classic LaTeX Preprint Look (`M6.5`):** Compile deterministically with **XeLaTeX via `tectonic`** (`\documentclass[11pt,a4paper]{article}`) using [`docs/templates/MANUSCRIPT_PREAMBLE.tex`](templates/MANUSCRIPT_PREAMBLE.tex): Latin Modern Roman + Math + Mono, `24 mm` margins (`15 mm` on full-width figure pages), `1.12` leading, `booktabs` tables, subtle navy `hyperref` links, **no margin line numbers** (`lineno` off). Title block and `\hypersetup{pdfauthor={Oliver J. Rimington}}` carry **`Oliver J. Rimington`** and date—never placeholders.
2. **Structured Preprint Abstract (`Motivation:` / `Results:` / `Conclusion:`, ~200–250 words, hard ceiling 275 words, ~3–5 headline numbers max):**
   - **Motivation:** 2–3 sentences (~45–60 words).
   - **Results:** 4–6 sentences (~110–150 words).
   - **Conclusion:** 1–2 sentences (~30–45 words).
   - No `Availability:` block inside the Abstract.
3. **Uniform Classic Figure Legend Format:** Line 1 bold **`Fig. N | Concise one-sentence headline title.`** (or `Extended Data Fig. N | ...`), optional 1–2 sentence overview (no `"How to read"` / `"Data"` banners), each panel on its own new line starting with bold **`a)`**, **`b)`**, **`c)`**. Zero duplicate `## Figure Captions` / `## Figure Legends` text section in the PDF.
4. **Canonical Section Order & Numbered Citations (`[1]`):**
   1. Title, Author (`Oliver J. Rimington`), Date
   2. Structured Abstract (`Motivation:` / `Results:` / `Conclusion:`)
   3. `1. Introduction`
   4. `2. Results`
   5. `3. Discussion`
   6. `4. Methods` *(standalone scientific methods from `4.1` onward)*
   7. `Code and Data Availability` *(`https://github.com/ojr-projects/Damask`, public accessions, closing AI declaration)*
   8. `References` *(before Extended Data & Supplementary Material)*
   9. `Extended Data` *(scientific Extended Data figures only, starting at `Extended Data Fig. 1`; omit if none)*
   10. `Supplementary Material` *(optional plain-prose `Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections`, plus `Supplementary Tables S1–SN`)*
5. **Automated `M6.5` Pre-Typeset Lint Gate (`scripts/build_manuscript_pdf.py`):** Assert before invoking `tectonic`: (i) `Oliver J. Rimington` present, zero `placeholder` strings; (ii) Abstract has `Motivation:`/`Results:`/`Conclusion:`, no `Availability:`, `<= 275` words; (iii) zero forbidden internal-audit/process tokens anywhere in prose (including `Supplementary Note 1`: e.g., `DMK-S`, `DMK-D`, `REVIEW_LOG`, `AUDIT_LOG`, `Extended Data Note`, `post-audit`, `steer ID`); (iv) closing AI declaration names exact model versions; (v) zero inline backticks in body prose outside *Code and Data Availability*/code blocks; (vi) zero bold-for-emphasis inside body paragraphs; (vii) zero duplicate `## Figure Captions` / `## Figure Legends` section; (viii) `https://github.com/ojr-projects/Damask` URL present; (ix) zero computer `e`-notation (`\d+e[-+]\d+`) outside code/paths; (x) zero raw `_` tokens outside code/URLs/paths; (xi) strict monotonic `Table 1`, `Table 2`, … order; (xii) vertical center alignment (`\renewcommand{\tabularxcolumn}[1]{m{#1}}`, zero `p{...}` body columns) and automatic `\busyrowsep` when `max(body_lines) > 1`; (xiii) bracketed `[1]` refs with clickable `https://doi.org/` links; (xiv) zero common US-spelling leaks outside quoted external identifiers.

### 4.4 House-Style Polish (`weft-phase` Legend Geometry, Busy Tables, Anti-Runt Wrapping & British English)

1. **`weft-phase` Baked-In Legend Geometry:** Subtle `#BDBDBD` hairline (`0.4–0.5 pt`) spanning legend width (`5 mm` side margins on `180 mm` canvas), `~2 mm` above title; sans-serif size matching axis labels (`6.5–7.0 pt`), `line_h = 1.25`; bold `Fig. N | Concise headline sentence.`, `0.25 × lh` gap, optional overview (`0.30 × lh` gap), one paragraph per panel with bold `a)`, `b)`, `c)`, exactly one space after label, and **true hanging indent** (`ind = measured_width(label + "  ")`).
2. **Vertically Centered Table Rows & `\busyrowsep`:** Use `m{...}` (never `p{...}`) and `\renewcommand{\tabularxcolumn}[1]{m{#1}}`. Whenever any body row wraps to `> 1` line, insert thin muted grey `\busyrowsep` between every body row (single-line numeric tables stay open `booktabs`). Bold column headers; bold `Table N | Title.` with trailing period followed by optional regular-weight note.
3. **Three-Layer Anti-Runt / Anti-Orphan Wrapping:** `microtype`, `\widowpenalty=10000`, `\clubpenalty=10000`, `\displaywidowpenalty=10000`, `\finalhyphendemerits=5000`, no hyphenation in titles/headings/captions, `~` tying last two words of titles/headings/captions (unless final word `>= 12` chars); `~` binding numeric/unit/operator expressions (`p~=~0.040`, `10.39~bp`, `n~=~25`); `\interlinepenalty=10000` + `xurl` on refs; balanced dynamic-programming (Knuth–Plass) line wrapper in Python legend helpers avoiding final lines `< 25%` width or `<= 2` short words.
4. **Canonical Reference Format:** `[1] Last, F. M. et al. (Year). Article title in sentence case. *Journal Name* **vol**(issue), pages. https://doi.org/...`
5. **British English, Sentence Case & Cross-Refs:** British English everywhere in prose and figures (`colour`, `analysed`, `modelling`, `localisation`, `artefact`, `favour`, `neighbouring`, `generalises`, `regularised`, `characterised`, `standardised`, `canonicalise`); Sentence case on all titles/headings/captions; `Fig. 1a` / `Extended Data Fig. 1a` (spelling out `Figure 1` only at sentence start) and `Methods 4.x` consistently.
6. **Math Typography:** Zero computer `e`-notation (`4.77 × 10⁻⁵`, never `4.77e-5`); italic statistical symbols (`$p$`, `$r$`, `$n$`, `$N$`, `$Z$`, `$R^2$`, `$t$`, `$q$`, `$G^2$`); zero raw underscores or collapsed subscripts (`$n_{\mathrm{eff}}$`, never `neff` or `n_eff`).

---

## 5. Deliverables & Packaging Policy

- **Default release bundle:** (1) Publication-ready figures (main + scientific Extended Data if any) with baked-in legends, regenerated by committed scripts; (2) Single typeset manuscript PDF (`M6.5`) + source, process-free, with plain-prose `Supplementary Note 1` (if needed) and closing exact-version AI declaration; (3) Clean, reproducible `damask` Python package + CLI + compiled extension + Zenodo archive; (4) `docs/SPECIALIST_QUESTIONS.md` ledger.
- **No interactive website by default** unless the release genuinely requires one.

---

## 6. Swarm Concurrency, Compute Courtesy & Git Hygiene

1. **Disjoint Ownership:** Every parallel swarm worker owns an explicit, non-overlapping set of files (or uses `workspace:"share"` when concurrent edits overlap). Never have two workers edit the same file simultaneously.
2. **Local Workstation Courtesy (WSL2: 24 cores / RTX 4070 12 GB / ~15 GB visible RAM):** Keep concurrent runs polite (e.g., `OMP_NUM_THREADS=3–4` per worker when multiple jobs run in parallel; avoid exhausting RAM or disk scratch). Keep `scratch/literature/` intact when cleaning temporary scratch data.
3. **Commit & Push Regularly Automatically:**
   - Stage **ONLY explicit file paths**—**never** run `git add .`, `git add -A`, or `git commit -a`. Inspect `git diff --cached --name-only` before committing.
   - Wrap commits/pushes in `flock -w 60 /tmp/damask-git.lock bash -c '...'` so parallel agents never collide on `.git/index.lock`.
   - Verify no staged blob exceeds `50 MB` and no `.pem`/`.key`/`.env`/secret file is staged.
   - Never run `git checkout`, `git reset --hard`, `git stash`, or `git clean` while sibling workers are active.
   - Never run `pkill -f` or `killall python3`; kill only explicit PIDs you launched.
