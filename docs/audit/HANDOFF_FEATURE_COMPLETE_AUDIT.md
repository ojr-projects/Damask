# Damask — Feature-Complete External Model Audit Handoff (`v0.1.0-rc1`)

> **Trigger:** [`docs/GOVERNANCE.md`](../GOVERNANCE.md) §2.2 mandatory **Full External Model Audit at Feature Completeness** (pre-Manuscript Stage **M1** gate).
> **Release Candidate Tag:** `v0.1.0-rc1` (branch `main`, clean working tree after Pass 8b and Pass 9b `Gemini Neon (High)` audits both returned `PASS`).
> **Audit Ledger:** Log all numbered steers (`[DMK-S#]`, `[DMK-D#]`) in [`docs/audit/AUDIT_LOG.md`](AUDIT_LOG.md).

---

## 1. Architecture & Module Map

Damask (`src/damask/`, C++20/OpenMP `_core` extension via `nanobind` + `scikit-build-core`) implements unified lattice-residual statistical tests for sparse (gapped) $k$-mers on unanchored biological sequence corpora.

| Module | Responsibility |
|---|---|
| `src/damask/types.py` | Frozen dataclasses & contracts: `Mask`, `Corpus` (CSR `uint8`), `MaskCountTable`, `BlockCountTables`, `NullSpaceFisher`, `WordScanTable`, `ContrastScanTable`, `ScanConfig`, `DecompositionConfig`, `MaskDecompositionCard` (8-leaf `RegimeLabel`), `GeometryFamilySummary`, `MultiplicitySummary`. |
| `src/damask/io.py` | FASTA/FASTQ/plain-text (`.gz`, `\r\n`, RNA `U->T`, soft-mask `"upper"`/`"mask"`, dedup, adapter trim) loader into contiguous `Corpus`. |
| `src/damask/masks.py` | Canonical anchor-0 mask enumeration, reverse-complement mirroring, orbit maps, `palindromic_sym_df`, MSB-first word coding. |
| `src/damask/counting.py` | OpenMP/AVX-512F/BMI2 sparse window counting (`_core` with pure-Python parity `< 1e-10`), macro-blocked `BlockCountTables`, sparse sequence extraction. |
| `src/damask/priors.py` | Background priors `E1` (exact 1D fibre), `E2` (flat), `E3` (Markov order `m = min(r-1, span-2)` transfer-matrix marginalisation, mixture-aware on `both`-strand), `E4` (gap-stratified framing). |
| `src/damask/ipf.py` | Prior-initialised hierarchical iterative proportional fitting (I-projection) onto `(r-1)`-order sub-mask margins with cell blanking/peeling mask support and convergence diagnostics. |
| `src/damask/stats.py` | `T1` mask $G^2$, exact `NullSpaceFisher` ($\ker(B[S_0])$), `T2a` cell-indicator LR, `T2b` exact Haberman leverage/score, `T2c` deviance screen, sequential orbit peeling, collinear-Z & exact `d_H == 1` alias-class masking (`T2a_aliased`/`T2b_aliased`). |
| `src/damask/fibre.py` | Exact 1D hypergeometric / conditional fibre test (`E1`) and Tarone minimum-achievable p-values (non-palindromic exact; palindromic `both`-strand marked `E1_fibre_approx`). |
| `src/damask/calibration.py` | Unified `stratified_cmh_core` (`gc_cmh`, `e4`, `e4_gc_cmh`, 5 kb chunking, 8 equal-width GC bins), finite-sample Student-$t_{\mathrm{df}_t}$ block jackknife, 2nd-order unbiased Wishart Rao–Scott, two-stage Besag–Clifford adaptive studentised Rademacher wild bootstrap (`max_boot <= 200_000`), minimum-effect non-central $\chi^2$ / $t$ test. |
| `src/damask/multiplicity.py` | Holm, BH, Tarone exact pruning, Westfall–Young max-T helpers. |
| `src/damask/contrasts.py` | Extra-coordinate contrasts: `C1` binary Westfall–Young max-T (with `sqrt(c_BF)` studentisation & `behrens_fisher_flag`), `C3` ($K \ge 3$ pairwise binary `C1` + Bonferroni), `C4` (matched pairs via `corpus.strata`), `C10` (real vs surrogate), `C5`/`C9` (`permutation_trend_c5`, 1-df HC0 studentised trend), unified `C6`/`C7` (`_within_sequence_rademacher_core`, `within_sequence_bins_c6`, `within_sequence_strand_c7`), `E4` gap-stratified contrast CMH, contrast peeling curve (`peel_contrast_mask_curve`). |
| `src/damask/decomposition.py` | `X1` mask-level decomposition: debiased $f^*_{\mathrm{peel}}(k)$, order-adaptive `K_max`, `epsilon_rms` + `ncx2` min-effect gate, Amari Pythagorean order KL, closed-form $\tau$-adapted Walsh–Hadamard + Löwdin whitening, post-peel exact 1-df Rao projections (`SW_all`/`RY_all`/`KM_all`, `WC_pair`/`GU_wobble_orth`/`ID_pair`, `WC_stack`/`GU_stack_orth`/`CpG_coupling`), `G8` SW-majority `compositional_domain` gate, fail-closed `behrens_fisher_flag -> uncalibrated`, order-balanced FWER + optional `joint_fwer_split`. |
| `src/damask/surrogates.py` | Back-off local-block Markov-$m$ (`m=1..8`, `block_bp=None` pooled), Altschul–Erikson dinucleotide shuffle, synonymous-codon shuffle (`preserve_junction_dinuc`), importance-resampling spike-in (default half-pool, `P4R-1`), split-sample helper, cluster-split `lsgkm_two_sample_test` (canonical exact dedup + adaptive $k$-mer Jaccard `>= 0.20` + rep-anchored linear pass for `> max_freq` families; exact-only `< 15 bp` with `UserWarning`). |
| `src/damask/pipeline.py` | Public API: `scan_background`, `scan_contrast`, `scan_trend`, `scan_within_sequence`, `explore`, `run_background_scan`, `run_contrast_scan`, `annotate_lowest_irreducible_order`. |
| `src/damask/cli.py`, `__main__.py` | `damask` CLI (`info`, `background`, `contrast`, `trend`, `within`, `surrogate`; TSV, Parquet via `pyarrow`, strict RFC 8259 JSON; `summary.json`). |
| `src/damask/synth.py` | Synthetic i.i.d., Markov-$m$, equal-frequency contrast, and word-planting generators. |

---

## 2. Unified Statistical Formulation (Key Equations)

1. **Prior-initialised I-projection (`E1`–`E4`):** For mask $S$ of order $r$, project prior $q_S$ onto the polytope matching all $(r-1)$-order observed margins via IPF so the top-order interaction parameter satisfies $u_S(\hat{m}_0) = u_S(q_S)$. Under `E3` (gapped masks), $q_S$ is the Markov-$m$ transfer-matrix marginal with $m = \min(r-1, \mathrm{span}(S) - 2)$ (mixture-aware across both strands).
2. **Exact Haberman Leverage & Score/LR (`T1`, `T2a`, `T2b`):** Using the null-space Fisher operator on active cells $S_+$ ($\ker(B[S_0])$), $F = B_+^\top W_+^{-1} B_+$, palindromic `both`-strand tables apply $\kappa = 2$ (halving $G^2$ on $d_+(r)$, orbit blanking $\{a, \mathrm{rc}(a)\}$, and $\Sigma_{aa} + \Sigma_{a,\mathrm{rc}(a)}$). Collinear $Z$ and exact $d_H = 1$ symmetry ties emit `T2a_aliased`/`T2b_aliased` with `NaN` p-values and unique `alias_group` IDs excluded from FWER family size.
3. **Stratified Omnibus & Calibration:** `stratified_cmh_core` accumulates $u_{\mathrm{CMH}}$ and $\Sigma_{\mathrm{CMH}}$ across GC and/or gap strata (5 kb window chunking, 8 equal-width GC bins), paired with finite-sample Student-$t_{\mathrm{df}_t}$ block jackknife (`min_expected_cell = 5.0`), 2nd-order unbiased Wishart Rao–Scott, and two-stage Besag–Clifford studentised Rademacher wild bootstrap (`max_boot <= 200_000`) when $\nu \ge 16$ (`F` fallback otherwise).
4. **Extra-Coordinate Contrasts:** Label $y \in \{0, \dots, K-1\}$ enters as an $(r+1)$-th lattice coordinate, cancelling lower-order differential margins up to order $r-1$. Binary `C1` uses one-pass Westfall–Young max-T with $\sqrt{c_{\mathrm{BF}}}$ Behrens–Fisher studentisation; `C3` ($K \ge 3$) runs pairwise binary `C1` + Bonferroni; `C5`/`C9` use 1-df HC0 studentised permutation trend; `C6`/`C7` use exact Rung-3 influence-score studentised Rademacher wild bootstrap across sequence/block units.
5. **Mask-Level Decomposition (`X1`):** Classifies each mask into `uncalibrated`, `null`, `below_min_effect`, `compositional_domain` (`G8` SW-majority), `focal`, `multi_motif`, `hybrid`, or `diffuse` (subtypes `degenerate_iupac`, `structured_low_rank`, `isotropic_cloud`), gating strictly on `p_min_effect <= eff_alpha` and failing closed when `behrens_fisher_flag` is `True`.

---

## 3. Verified Evidence Ledger (as of `v0.1.0-rc1`)

| Evidence Suite | Status & Key Numbers | Committed Artifact / Hash |
|---|---|---|
| **Full unit + integration pytest** | **`395 passed, 17 warnings`** at both `OMP_NUM_THREADS=4` and `OMP_NUM_THREADS=1` | `2579306` (+ `1426e89` CLI regression tests `5/5`) |
| **Oracle-fail multi-seed sweep** | `tests/test_p4_diffuse_oracle_fail.py`: **`24/24 PASSED`** (`SEED_OFFSET=0..23`) | `de93b67` |
| **Mutation test (`mut2.py`)** | **`16/16 KILLED`** (including `N06_mask_no_cbf`, `N07_cbf_pal_kappa1`) | `de93b67` (`AUDIT_LOG.md`) |
| **Consolidated nulls (`n=400/200/120`)** | **`PASS` (`24/24`)**: `iid_r3` `20/400`, `mk2_gapped_r3_e3` `13/400`, `k3_tandem_1class` `4/200`, `c4` `5/200`, `c5_selex_4x_r4` `9/200`, `c6_gcgrad_tandem` `11/200`, `c7_gskew_tandem` `8/200`, `gcrep` `119/120` explore vs `7/120` scan, `beta_gc` `78/100` vs `6/100`, `tandem_1to5` `3/120` | [`sandbox/results/validate_nulls.json`](../../sandbox/results/validate_nulls.json) (`f267baf`) |
| **Power & `X1` regimes** | **`PASS` (`8/8`)**: `S9` null `0/25` / power `25/25`, `gc_cmh`/`E4` focal `8/8`, `X1` `102/105 (97.1%)`, subtype `43/43 (100%)`, `G8` motif `0` / GC-domain `4` | [`sandbox/results/validate_power_and_regimes.json`](../../sandbox/results/validate_power_and_regimes.json) (`f267baf`) |
| **Real-data controls & bench** | **`PASS` (`6/6`)**: *E. coli* `CTAG`/`CAAG` aliased, Markov-2 neg ctrl `0` rej, `max_span=12` `15.3 s` (`1,731` rej; corrected from `22.4 s` typo per `DMK-D12`), *H. inf* USS `81.3x` (raw count ratio; core top-10), *N. men* DUS `319.2x` (raw count ratio; core top-10), MAX `47` rej | [`sandbox/results/validate_real_data.json`](../../sandbox/results/validate_real_data.json) (`f267baf`) |
| **Phase 4B Case Studies (`CS1`–`CS5`)** | **All 5 `PASS`**: `CS1` 5' UTR MPRA (`245,504` unique, `WC_pair`/`GU_wobble_orth` `d=4,5`, `C5` `4/7`, `lsgkm AUC=0.914`); `CS2` Vaishnav yeast (`71,103` unique, `33/33` Rung 3, `diffuse` `r=2..4`, `lsgkm AUC=0.995`); `CS3` *E. coli* CDS `C10` (Markov-3 `0` rej, codon+junc `48` rej, `e5` `2/80`, `e6` `10/200`); `CS4` triad + spike-in (`MAX` `hybrid f1=0.669`, `ACG` `False->True`); `CS5` splice sites (gene-disjoint `n_shared_genes=0`, 5'SS `lsgkm 0.976`, 3'SS `0.773`) | [`sandbox/DIFFUSE_CASE_STUDIES_SUMMARY.md`](../../sandbox/DIFFUSE_CASE_STUDIES_SUMMARY.md) (`bba6df9`, `f267baf`) |
| **Phase 5B Incumbent Benchmarks (`B1`–`B5`)** | **All 5 `PASS`** (strict RFC 8259 JSON, canonical 136-orbit `R'MES`-style, enriched-only `B3`): `B1` Damask `0/10` null / `10/10` alt vs Rung-1 `1/10`; `B2` `Beta` GC `0/10` vs `kmer_chi2` `10/10` / `HOMER2` `10/10` / `lsgkm` `10/10`, `e5` `1/10`; `B3` `MAX` all recover core, `CTCF` `STREME 18/19` & `HOMER2 12/19` excel over Damask 4-mer `diffuse` (`GCCA`/`AGGG`/`CCAC`); `B4` `CS1` `STREME` `0` sig vs Damask `17` rej / `lsgkm 0.914`; `B5` `S2` `E3 1/20` vs `E2 20/20`, *E. coli* `89` vs `129`, *H. inf* `100` vs `107`, *N. men* `96` vs `118` (both core top-10) | [`sandbox/BENCHMARK_SUMMARY.md`](../../sandbox/BENCHMARK_SUMMARY.md) (`916c847`) |
| **Phase 5C Literature Audit (`O1`–`O7`)** | **58 verified references** (`GOVERNANCE.md` §4.4); `6/7` novelty claims narrowed (`PARTIALLY PRIOR — NARROW`), `O3` `NOVEL` with strict exact-fibre caveat; cites Tatti 2008, Webb 2010, Robin–Schbath–Vandewalle 2007 | [`docs/LITERATURE_INDEX.md`](../LITERATURE_INDEX.md) (`94f2d0c`) |
| **Fresh-context internal reviews** | **Passes 0–9** logged in [`docs/REVIEW_LOG.md`](../REVIEW_LOG.md): Pass 8b (`f267baf`, `Gemini Neon (High)`) **`PASS`**; Pass 9b (`916c847`, `Gemini Neon (High)`) **`PASS`** | [`docs/REVIEW_LOG.md`](../REVIEW_LOG.md) |

---

## 4. Honest Scope, Negative Results & Known Limitations

1. **`r = 2` under GC stratification (`P4-B4`):** Unaligned isochore boundaries bias 5 kb windows at `r = 2`, so `min_effect_delta0 = 0` emits descriptive `p_value = NaN` (excluded from FWER). Pass `min_effect_delta0 > 0` to test `r = 2`.
2. **Short sequences with unequal class dispersion (`P4R-3`):** 2nd-order Wishart `c_BF` failed empirical calibration (`0.140–0.190` on `n=200`); `classify_mask_regime` therefore fails closed to `("uncalibrated", "none")` whenever `behrens_fisher_flag` is `True`.
3. **`C6_bins` pooled-bin exchangeability:** Requires `strand_mode="single"` and assumes homogeneous between-sequence GC variance across bins (asymmetric variance across bins produces Simpson's-paradox inflation, especially at `r = 2`).
4. **`lsgkm` ultra-short windows (`< 15 bp`):** Even exact `Hamming <= 1` percolates 9-bp 5'SS into one connected component `(1, 0, 10674)`. Below `15 bp`, `lsgkm_two_sample_test` uses exact canonical deduplication only with a `UserWarning` (`clustering_mode="exact_short_seq"`).
5. **Real-data `CS4` triad:** Whole bacterial genomes (`E. coli`, `H. inf`, `N. men`) classify as `diffuse` at `r = 4, delta0 = 0` (9–10 bp motifs fragment across 4-mers atop coding/RM background); `MAX` HT-SELEX classifies as `hybrid` (`f1 = 0.669`); long-PWM tools (`STREME` 18/19, `HOMER2` 12/19) clearly outperform 4-mer Damask on full 19-bp `CTCF`.
6. **Deferred / absent items:** `C8` (multi-genome meta-analysis) is deferred. `R'MES`, `RSAT dyad-analysis`, and `YMF` are not installed locally (`B5` uses a verified analytical Prum–Rodolphe–de Turckheim 1995 `R'MES`-style Markov-2 baseline; `_rmes_mk2_gapped3` plug-in binomial variance is conservative ~2.3× under in-sample M2 MLEs). `STREME 5.5.9 --dna` scans both strands on single-strand `B1`/`B2a`/`B4` corpora and disables hold-out at `n = 40`.
7. **Literature items `[unverified]` for `M6`:** Issue numbers for `[10]` Martin (2020) and `[30]` Haberman (1973); publisher DOIs for NeurIPS `[40]` Liu et al. (2023) and `[42]` Tsui et al. (2025).
8. **Governance exclusions:** `local_maxent_models/maxent.py` was never opened; Corduroy nucleosome phase tests remain excluded.

---

## 5. Single Compact Coordinator Meta-Prompt (External Model Audit, `GOVERNANCE.md` §1.3 & §2.2)

Paste this prompt directly to an independent external auditor (e.g., Claude Opus 5.6 / Fable 5.2):

> **Role:** Feature-Complete External Technical & Statistical Auditor for **Damask `v0.1.0-rc1`** (`/home/oliver/code/Damask`, tag `v0.1.0-rc1`). Read `docs/audit/HANDOFF_FEATURE_COMPLETE_AUDIT.md`, `docs/GOVERNANCE.md` §2.2, `source_data/sparse_kmer_lattice_tests_proposal.md`, `docs/LITERATURE_INDEX.md`, and `docs/audit/AUDIT_LOG.md`.
>
> **Execution rules:** Run read-only on repository files (temporary scripts under `/tmp`). Never open `local_maxent_models/maxent.py` and never modify external datasets. Enumerate the 6 independent audit dimensions below and spawn **one isolated read-only subagent per dimension** (if any subagent trips an upstream safety filter, record `STATUS: SAFETY_FILTER_SKIPPED` + a 1-line note so sibling items continue):
> 1. **Core math, I-projection, `E1`–`E4`, `T1`/`T2a`/`T2b`, peeling & aliasing** (`priors.py`, `ipf.py`, `stats.py`, `fibre.py`, `masks.py`).
> 2. **Calibration, variance scaling & multiplicity** (`calibration.py`, `multiplicity.py`: block jackknife $t$, Wishart RS, Besag–Clifford WB, `E4`/GC CMH, `min_effect_delta0`, Tarone).
> 3. **Contrasts (`C1`/`C3`/`C4`/`C5`/`C6`/`C7`/`C9`/`C10`) & surrogates** (`contrasts.py`, `surrogates.py`: permutation exchangeability, `c_BF`, Rademacher core, Jaccard clustering, codon/Markov/dinuc surrogates).
> 4. **Decomposition (`X1`) & pipeline wiring** (`decomposition.py`, `pipeline.py`, `cli.py`: WH/Löwdin, Rao projections, `G8`, `f*_peel`, fail-closed gates, CLI exports).
> 5. **Empirical validation, case studies & incumbent benchmarks** (`sandbox/validate_*.py`, `run_cs01..cs05_*.py`, `bench_incumbents.py` + JSONs: fairness, oracle-fail, no leakage, exact parity with summaries).
> 6. **Novelty claims (`O1`–`O7`), honest scope & manuscript readiness** (`docs/LITERATURE_INDEX.md`, `README.md`, `HANDOFF_FEATURE_COMPLETE_AUDIT.md`, `SPECIALIST_QUESTIONS.md`).
>
> **Deliverable:** Write one consolidated report at `docs/audit/FEATURE_COMPLETE_EXTERNAL_AUDIT.md` with numbered steers (`[DMK-S#]` technical/statistical, `[DMK-D#]` domain/framing/fairness), tagged `[BLOCKING]` or `[WORDING]`, each with exact file:line, concrete reproduction/evidence, and recommended fix, plus an explicit `GO` / `CONDITIONAL GO` / `NO-GO` verdict for entering Manuscript Stage **M0/M1**. Commit and push ONLY that new report (and `AUDIT_LOG.md` updates if instructed) inside `flock -w 60 /tmp/damask-git.lock`.
