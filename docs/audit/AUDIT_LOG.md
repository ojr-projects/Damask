# Damask External Model Audit Log (`docs/audit/AUDIT_LOG.md`)

> Canonical ledger for external model audits ([`docs/GOVERNANCE.md`](../GOVERNANCE.md) §2.2), including the **Full External Model Audit at Feature Completeness** (technical accuracy & statistical correctness) and `M1b` / `M0.1` editorial calibration steers.
>
> **Steer ID convention:**
> - `[DMK-S#]` — Technical / statistical correctness steer
> - `[DMK-D#]` — Domain / framing / incumbent-fairness steer
> - `[M1-S#]` / `[M1-D#]` — Manuscript `M1b` Carbon calibration audit steer
>
> **Severity tags:** `[BLOCKING]` (must resolve & re-verify before advancing), `[WORDING]` (tighten claims/prose/limitations), `[WAIVED — O.J.R.]` (applied **only** by O.J.R. with a 1-line rationale). Non-blocking specialist open questions go append-only to [`docs/SPECIALIST_QUESTIONS.md`](../SPECIALIST_QUESTIONS.md).

---

## Audit Pass Index

| Pass | Date | Scope / Trigger | Commit Audited | Auditor Model | Blocking | Wording | Waived | Verdict |
|---|---|---|---|---|---|---|---|---|
| 0 (Interim, advisory) | 2026-12-21 | Pre-Phase-4 interim audit of Phase 3 `S1`–`S11` ([`PHASE3_INTERIM_AUDIT.md`](PHASE3_INTERIM_AUDIT.md), `79ab1da`) | `906443a` | 7× Claude Opus 5.5 (read-only fleet) | 11 (`P3-C1..C4`, `P3-M1..M7`) | 17 (`P3-W1..W17`) | 0 | `REMEDIATED (Pass 5: PASS)` — `bd141ee`, `419404d`, `9a76140` |
| — (Design review, advisory) | 2026-12-21 | First adversarial review of diffuse contrast outcomes proposal v0.1 ([`DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md`](../DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md), `c6aa42e`); proposal only | `f9e5e0a` | Gemini Carbon (`High`) | 0 (advisory: `5 [CRITICAL]`) | 0 (advisory: `7 [IMPORTANT]`, `4 [MINOR]`) | 0 | `INTEGRATED INTO v0.2 / PLAN v1.3` — promotion to `[DMK-*]` pending O.J.R. |
| — (Design review, advisory) | 2026-12-21 | Second external review of diffuse contrast outcomes proposal v0.1 ([`DIFFUSE_OUTCOMES_REVIEW_FABLE.md`](DIFFUSE_OUTCOMES_REVIEW_FABLE.md), `fed5149`); proposal only, no library code audited | `f9e5e0a` (repo at `2aee1a1`) | Claude Fable 5.2 | 0 (advisory `DC-F1..F11`, not promoted) | 0 (advisory `DC-A1..A9`) | 0 | `INTEGRATED INTO v0.2 / PLAN v1.3` — Fable §3 order of work adopted; promotion pending O.J.R. |
| 1 (Interim, advisory) | 2026-12-22 | Phase 3 + 4A audit with simplification focus ([`PHASE4A_OPUS56_AUDIT.md`](PHASE4A_OPUS56_AUDIT.md)) | `2eb8c64` | 6× Claude Opus 5.6 (read-only) + coordinator re-tests | 23 (`P4-B1..B23`) | 9 (`P4-W1..W9`) | 0 | `OPEN` — pause Phase 4B; simplify, then fix |
| — | — | — | — | — | 0 | 0 | 0 | *(Feature-complete §2.2 external audit still pending.)* |

---

## Interim Audit Pass 1 Steers (`P4-*`, Opus 5.6, Phase 3 + 4A)

> **Advisory notice:** IDs come from [`PHASE4A_OPUS56_AUDIT.md`](PHASE4A_OPUS56_AUDIT.md), which holds the evidence and fixes. Promotion to `[DMK-S#]`/`[DMK-D#]` or `[WAIVED — O.J.R.]` is O.J.R.'s decision. "Reproduced" means the coordinator re-tested it with a separate script.

| ID | Severity | Summary | Reproduced | Status |
|---|---|---|---|---|
| `P4-B1` | `[BLOCKING]` | Post-peel residual is never tested under `gc_cmh`/`E4`; `focal` is unreachable | Yes | `OPEN` |
| `P4-B2` | `[BLOCKING]` | Mask-level contrast max-T scores observed and permuted data differently on sparse tables | Yes | `OPEN` |
| `P4-B3` | `[BLOCKING]` | Default word max-T ignores unequal class dispersion | Yes | `OPEN` |
| `P4-B4` | `[BLOCKING]` | `gc_cmh` invalid at r = 2 when isochores do not align with windows | Yes | `OPEN` |
| `P4-B5` | `[BLOCKING]` | Minimum-effect test drops the jackknife t reference | Yes | `OPEN` |
| `P4-B6` | `[BLOCKING]` | Background scans are uncalibrated by default; no word mode handles GC and repeats together | No | `OPEN` |
| `P4-B7` | `[BLOCKING]` | `rao_scott=True` has no effect on `E4`/`gc_cmh` scans | Yes | `OPEN` |
| `P4-B8` | `[BLOCKING]` | `Q_CMH` skips one-block strata and does not centre block scores | No | `OPEN` |
| `P4-B9` | `[BLOCKING]` | `E4` has no sparse-cell guard | Yes | `OPEN` |
| `P4-B10` | `[BLOCKING]` | `exact_e1` overwrites calibrated p-values | No | `OPEN` |
| `P4-B11` | `[BLOCKING]` | K ≥ 3 contrasts default to unguarded asymptotic Holm | No | `OPEN` |
| `P4-B12` | `[BLOCKING]` | Raw jackknife function is anticonservative on sparse cells (pipeline guards it) | No | `OPEN` |
| `P4-B13` | `[BLOCKING]` | G8 labels ordinary motifs `compositional_domain` | Yes | `OPEN` |
| `P4-B14` | `[BLOCKING]` | `epsilon_rms` biased low under overdispersion and on palindromic masks | Yes | `OPEN` |
| `P4-B15` | `[BLOCKING]` | Minimum-effect gate compares a point estimate; its p-value is unused | No | `OPEN` |
| `P4-B16` | `[BLOCKING]` | Admissibility gates fail open or are hard-coded | No | `OPEN` |
| `P4-B17` | `[BLOCKING]` | Diffuse suppression can hide real words | Yes | `OPEN` |
| `P4-B18` | `[BLOCKING]` | Regime labels change with sequencing depth | No | `OPEN` |
| `P4-B19` | `[BLOCKING]` | High-order Markov surrogates drift towards uniform composition | Yes | `OPEN` |
| `P4-B20` | `[BLOCKING]` | Spike-in at ε = 0 is not a null | Yes | `OPEN` |
| `P4-B21` | `[BLOCKING]` | `lsgkm` two-sample p-value invalid | No | `OPEN` |
| `P4-B22` | `[BLOCKING]` | Second-order Rao–Scott misses its level with one dominant direction | No | `OPEN` |
| `P4-B23` | `[BLOCKING]` | Oracle tests are tuned to their seeds | No | `OPEN` |
| `P4-W1..W9` | `[WORDING]` | Unread config fields, vacuous or stale experiments, unsupported benchmark, misnamed checks (audit §2) | `W1`, `W8` | `OPEN` |

**Simplification plan (`P4-X1`–`P4-X10`):** audit §3. Suggested order of work: audit §5.

---

## Interim Audit Pass 0 Disposition (`P3-*`, Pre-Phase-4)

> **Advisory notice:** The IDs below (`P3-C1..C4`, `P3-M1..M7`, `P3-W1..W17`) come from [`PHASE3_INTERIM_AUDIT.md`](PHASE3_INTERIM_AUDIT.md) (`79ab1da`, auditing `906443a`). Formal promotion to `[DMK-S#]`/`[DMK-D#]` or `[WAIVED — O.J.R.]` remains O.J.R.'s decision. Remediation was independently verified in Fresh-Context Review **Pass 5** (`Gemini Carbon (High)`, see [`../REVIEW_LOG.md`](../REVIEW_LOG.md)).

### Tier 1 (`CRITICAL`) & Tier 2a (`MAJOR [BLOCKING]`)

| ID | Summary | Resolution Commit(s) | Status & Evidence |
|---|---|---|---|
| `P3-C1` | Block jackknife used `N(0,1)` instead of `t_{df_t}` | `bd141ee`, `419404d`, `9a76140` | `FIXED` (`calibration.py:df_t`, `min_blocks_warn=20` w/ ULP guard, `_LEVERAGE_GUARD=1e-10`, peeled BJ `v_emp<=0` NaN; `S6` 4× dup `0.025`/`0.050`; `S1` 1B Markov `B=40` `0.300 -> 0.096`, strictly `FAIL` vs `<=0.08` gate) |
| `P3-C2` | Peeling alias ties produced sign-flipped FPs; non-identifiable rows emitted `p=1` | `bd141ee`, `419404d`, `9a76140` | `FIXED` (`NaN` + `alias_group` + family-size exclusion, collinear Z + exact `d_H==1` symmetry-tie check, `peel_alpha=1e-4, max_peel=8`; *E. coli* `{CAAG, CTAG}` 0 false `CAAG`; `AAAA+CCCC` peel independently) |
| `P3-C3` | Asymptotic `C1` & sparse `E2` miscalibrated on real/sparse nulls | `bd141ee`, `419404d`, `9a76140` | `FIXED` (binary `C1` defaults to auto-GC-strat `max_t` `n_perm=500`: `e5` 80/80 `0.487 -> 0.050`, `e6` 200/200 `0.080 -> 0.055`; Cochran + per-cell `min_expected_cell=5.0` guard in `E2/E3` and `C2`, `S1` 1E `0.100 -> 0.033`) |
| `P3-C4` | Retract unsupported CTCF, Dcm, Chi, GATC, RBFOX2 & promoter claims | `bd141ee`, `419404d`, `9a76140` | `FIXED` (retracted in `S10`/`S11` JSONs & `VALIDATION_SUMMARY.md`; added MAX HT-SELEX `CACGTG` control, *E. coli* Markov-2 neg control `0` hits, chance-calibrated USS `9/20` / DUS `7/20`, RBFOX2 `NOT_TESTED`, `promos_with_randoms` relabeled real-vs-shuffle) |
| `P3-M1` | `gc_cmh` skipped stratification inside long contigs | `bd141ee` | `FIXED` (`_chunk_corpus_to_window` `gc_window_bp=5_000`, reconciled `n_strata=8`; `S5` `r=2 λ: 8864.2 -> 1.66`) |
| `P3-M2` | Pooled both-strand `E3` failed on strand-asymmetric Markov nulls | `bd141ee` | `FIXED` (`markov_mixture_prior_for_mask`; `S2` `markov2_both_asymmetric` `1.00 -> 1/120 = 0.008`) |
| `P3-M3` | Loose / non-failable status gates | `419404d` | `FIXED` (all `S1`–`S11` drivers have pre-registered CP95 `FAIL` branches; honest tally `4 PASS / 2 CAVEAT / 5 FAIL`) |
| `P3-M4` | `lowest_irreducible_order` misdescribed as generating-order estimator | `bd141ee`, `419404d` | `FIXED` (documented as lowest rejected sub-word order; `S3` gates on 10/10 pure parity) |
| `P3-M5` | `e6` sampled 10 copies of `ArcA` only | `419404d` | `FIXED` (`200` units across all `94/94` modules, `n_perm=250`: `max_t` `11/200 = 0.055`, `PASS`) |
| `P3-M6` | `E4` not composable with `gc_cmh` | `bd141ee` | `FIXED` (`E4_GC_CMH` GC × gap CMH; `S2` bimodal GC `40/40 -> 1/40 = 0.025, λ=1.08`) |
| `P3-M7` | `E1` + Tarone untested off i.i.d. | `419404d` | `FIXED` (`S7` adds CpG-depleted Markov-1 `n=200` at `N=5k, 20k`; `VALIDATION_SUMMARY.md` scopes `E1`/Tarone appropriately) |

### Tier 2b (`WORDING` — `P3-W1..W17`) & Key Tier-3 Minors

| ID Group | Summary | Resolution Commit(s) | Status |
|---|---|---|---|
| `P3-W1..W5` | Oracle vs deployable `E3` & `m` cap, `NullSpaceFisher` off-i.i.d. divergence, `ncp_exact`/`ncp_quad` & `r=2` excess, Pierce deflation (`3–23%`), `E4` cross-mask shadow | `bd141ee`, `419404d` | `FIXED` (disclosed & benchmarked in `S1`/`S2`/`S3` & `VALIDATION_SUMMARY.md`) |
| `P3-W6` | Joint `delta_hat` re-estimation for peeled dual motifs | `bd141ee` | `FIXED` (`init=None` joint refit; dual `d_H=1` err `0.5445 -> 1.22e-15`) |
| `P3-W7..W14` | Generic `2^r` leak (+ yeast & *E. coli* CDS), modest Tarone gain, `_equal_width_gc_bins`, *P. falciparum* descriptive GC/masking, non-grid 7k/15k block sweep, MD5 BARHL2 & synthetic dedup, `S9` stress nulls & delta curve, `S10` `n=100` bimodal GC + `Beta(5,3)/(3,5)` + `DMK-S10-10` warning | `bd141ee`, `419404d` | `FIXED` (all updated in code, JSONs, and `VALIDATION_SUMMARY.md`) |
| `P3-W15` | Default *E. coli* scan runtime & `OMP_NUM_THREADS` logging | `419404d` | `FIXED` (idle `max_span=12, orders=(2,3,4,5), E3, both, OMP=4`: `46.248 s` for `306` masks / `192,150` words) |
| `P3-W16` | Pass 4 hash (`906443a`) & non-Neon Pass 5 review | `9a76140` + this commit | `FIXED` (`REVIEW_LOG.md` updated) |
| `P3-W17` | `S11` caveat framing | `419404d` | `FIXED` (`CAAG` fixed, false claims retracted, `CAVEAT` explicit) |
| Tier-3 (`DMK-S9-7`, `DMK-S10-5/10`, `F8`, `F12`, `F17`) | Analytic depletion note, `C2` `n_bg < 10*n_fg` warning + `NaN`/sparse parity, `C1` auto-GC warning, `S1` 400-rep `r=2,3` check, bare pytest `PYTHONPATH`, generic-only `S11` masks | `bd141ee`, `419404d`, `9a76140` | `FIXED` (`349/349` bare pytest at `OMP=4` & `OMP=1`) |

---

## Diffuse Outcomes Design Reviews Cross-Reference (`v0.2` / Plan `v1.3`)

> **Advisory notice:** Carbon (`c6aa42e`) and Fable (`fed5149`) reviewed [`DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`](../DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md) `v0.1` (`f9e5e0a`). Per O.J.R.'s instruction (2026-12-21), Fable's §3 order of work and both Carbon's and Fable's findings are integrated into `v0.2` and [`IMPLEMENTATION_PLAN.md`](../IMPLEMENTATION_PLAN.md) `v1.3`. Formal promotion to `[DMK-S#]`/`[DMK-D#]` remains O.J.R.'s decision.

| Review ID(s) | Core Requirement | Phase-4 Deliverable / Target |
|---|---|---|
| `Carbon [CRITICAL-1]` | df-pivotalized `g2_mask_z` + `(n_masks, n_perm)` matrix + fix double-`df` $\mathcal{E}(S)$ | Wave 4A-0 (`contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#7` |
| `Carbon [CRITICAL-2]` + `[IMPORTANT-3]` | Closed-form $\tau$-adapted WH + Löwdin whitening, unconditional `κ=2` palindromic, exact $\chi^2_{\text{score,adj}}$, post-peel Rao, `r=2` `GU_wobble_orth`, `r=4` `WC_stack`/`GU_stack_orth`, `||w_v||` guard | Wave 4A-1 (`decomposition.py`), Oracles `#6`, `#9`, `#10` |
| `Carbon [CRITICAL-3]` + `[IMPORTANT-5,6]` | 2nd-order unbiased Wishart RS (`nu >= 10`), stratified omnibus `Q_CMH`, contrast `E4` (`span<=8`), `post_peel_fit`/`fisher_m0`/`v_mat` hooks, `ValueError` on `stratified=True, strata=None`, sparse floor | Wave 4A-0 (`stats.py`, `calibration.py`, `contrasts.py`), Oracle `#11` |
| `Carbon [CRITICAL-4]` + `[IMPORTANT-2]` | 1-df Fisher-collinear alias-class peeling in `f*_peel`, calibrated gate `min(1e-4, 0.05/|O|)`, order-adaptive `K_max(S)` | Wave 4A-0 (`stats.py`, `contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#8` |
| `Carbon [CRITICAL-5]` + `[MINOR-1,4]` | Repaired `CS1`–`CS5` (`trim_3p=9` & `total>=100` `GSM3130436`, junction-cropped splice + gene/GC perm, RegulonDB vs intergenic, 20-bp HT-SELEX `CTCF`, 5'→3' CDS, local `5–10 kb` Markov-$m$, 80 `e5` + ≥200 `e6`), delete linker histones / NDR creep, note `R'MES` absent | Wave 4A-1 (`surrogates.py`), Wave 4B-2 (`CS1`–`CS5`), Oracle `#12` |
| `Carbon [IMPORTANT-1,4,7]` + `[MINOR-2,3]` | Full-$4^r$ `n_eff_cell`, drop uncalibrated SVD, `$r$-way parity` wording, drop `rho_spread` gate, per-family closed testing + optional `joint_fwer_split=(0.75, 0.25)` | Proposal `v0.2` §§3.2, 3.4, 3.5; Wave 4A-1 (`decomposition.py`) |
| `Fable DC-F1`, `DC-A1` *(Order #1)* | Mask-level RMS effect size $\hat\epsilon^2_{\text{rms}}(S)$ + non-central $\chi^2$ min-effect null + 4×/16× down-sampling stability | Wave 4A-0 (`types.py`), Wave 4A-1 (`decomposition.py`), Oracle `#13`, `SPECIALIST_QUESTIONS.md Q3` |
| `Fable DC-F2`, `DC-F3`, `DC-F4` *(Order #1)* | Debiased $f^*_{\text{peel}}$, explicit 8-leaf partition tree, unbiased moment $\hat N_{\text{eff}}^{\text{WH}}$ (drop $\tilde H$), non-flaky #2 + **diffuse-mask word suppression** | Wave 4A-1 (`decomposition.py`), Wave 4A-2 (`pipeline.py`), Oracles `#2`, `#14`, `#18` |
| `Fable DC-F6`, `DC-A5` *(Order #2)* | Gate **`G8`** equal-order geometry exchangeability + `SW_all` cumulant sign check (`compositional_domain`); within-seq GC variance stratification | Wave 4A-0 (`contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#15` |
| `Fable DC-F5`, `DC-A3` *(Order #3)* | Unified rank-1 product-tensor peakedness theorem; drop `svd_top1_share`; rank-1 ALS/HOSVD `pos_peakedness` $(\pi_1\dots\pi_r)$ & `degenerate_iupac` flag | Proposal `v0.2` §§1.2, 3.2; Wave 4A-1 (`decomposition.py`), Oracle `#17` |
| `Fable DC-A7`, `DC-F9` *(Order #4)* | `surrogates.py` (local-block Markov-$m$, dinuc shuffle, synonymous-codon shuffle ± junction dinucleotides, spike-in resampler, split-sample) + **`lsgkm` classifier two-sample test** + MI/potts/WH/spectrum incumbent table | Wave 4A-1 (`surrogates.py`), Wave 4B-2 (`CS1`–`CS5`), Phase 5, `SPECIALIST_QUESTIONS.md Q4` |
| `Fable DC-F7`, `DC-F8`, `DC-F10`, `DC-F11` | Behrens–Fisher dispersion flag/check; 1–2 df 3-bp phase-class contrast (drop DFT/Nyquist claim); separate Rung 1–2 signals from Rung 3; symmetric quantiles + $a^{\otimes r}$ diagnostic | Wave 4A-0 (`contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#16` |
| `Fable DC-A2`, `DC-A4`, `DC-A6`, `DC-A8` *(Order #5)* | Amari hierarchical order decomposition; WH max scan + `ID_pair` + relational-sector test (`3/6/21/60` df); 2D word × geometry axis; causal MPRAs lead, codon-pair vs junction dinucleotides, variable-spacer dyads, bacterial repeats, G4 spacing | Wave 4A-1 (`decomposition.py`), Wave 4B-1/4B-2 (`C3`–`C10`, `CS1`–`CS5`) |
