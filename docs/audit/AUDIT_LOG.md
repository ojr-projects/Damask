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
| 1 (Interim, advisory) | 2026-12-22 | Phase 3 + 4A audit with simplification focus ([`PHASE4A_OPUS56_AUDIT.md`](PHASE4A_OPUS56_AUDIT.md)) | `2eb8c64` | 6× Claude Opus 5.6 (read-only) + coordinator re-tests | 23 (`P4-B1..B23`) | 9 (`P4-W1..W9`) | 0 | `REMEDIATED (Pass 7b: PASS WITH MINOR NOTES; 2 reopened by Pass 2)` — `dd1f805`–`c8316f1` |
| 2 (Interim, advisory) | 2026-12-22 | Pass 2 re-check before Phase 4B ([`PHASE4A_OPUS56_PASS2.md`](PHASE4A_OPUS56_PASS2.md)) | `33efb8d` | Claude Opus 5.6 (single auditor) | 5 (`P4R-1..P4R-5`) | 2 (`P4R-6..P4R-7`) | 0 | `IN REMEDIATION` — target: fresh `Gemini Neon (High)` audit after fixes + `CS1`–`CS5` |
| 2 (Interim, advisory) | 2026-12-22 | Re-check of `P4-*` fixes and Phase 4B readiness ([`PHASE4A_OPUS56_PASS2.md`](PHASE4A_OPUS56_PASS2.md)) | `33efb8d` | Claude Opus 5.6 (read-only) | 5 (`P4R-1..5`) | 2 (`P4R-6..7`) | 0 | `OPEN` — conditional go: `P4R-1`, `P4R-2` and the plan rewrite before 4B; `P4R-3..5` before case studies |
| — | — | — | — | — | 0 | 0 | 0 | *(Feature-complete §2.2 external audit still pending.)* |

---

## Interim Audit Pass 2 Steers (`P4R-*`, Opus 5.6, Phase 4B readiness)

> **Advisory notice:** Evidence and fixes are in [`PHASE4A_OPUS56_PASS2.md`](PHASE4A_OPUS56_PASS2.md). Promotion or waiver is O.J.R.'s decision. `P4-B11` and `P4-B20`, marked `FIXED` in the Pass 1 table below, are reopened here.

| ID | Severity | Summary | Needed before | Status |
|---|---|---|---|---|
| `P4R-1` | `[BLOCKING]` | Spike-in has no effect at its default settings (reopens `P4-B20`) | Phase 4B | `OPEN` |
| `P4R-2` | `[BLOCKING]` | K = 3 word contrasts reach .18–.20 when one class has repeats (reopens `P4-B11`) | Phase 4B | `OPEN` |
| `P4R-3` | `[BLOCKING]` | Mask-level contrast max-T about .11–.12 on short sequences with repeats | Case studies | `OPEN` |
| `P4R-4` | `[BLOCKING]` | `lsgkm` baseline leaks near-duplicates across the hold-out split | Case studies | `OPEN` |
| `P4R-5` | `[BLOCKING]` | Validation gates too weak, and skips count as passes | Case studies | `OPEN` |
| `P4R-6` | `[WORDING]` | 7 of 24 unseen seed streams fail; mask-level c_BF has no test | — | `OPEN` |
| `P4R-7` | `[WORDING]` | Line-count and `FIXED` claims need correcting | — | `OPEN` |

---

## Interim Audit Pass 1 Steers (`P4-*`, Opus 5.6, Phase 3 + 4A)

> **Advisory notice:** IDs come from [`PHASE4A_OPUS56_AUDIT.md`](PHASE4A_OPUS56_AUDIT.md), which holds the evidence and fixes. Promotion to `[DMK-S#]`/`[DMK-D#]` or `[WAIVED — O.J.R.]` is O.J.R.'s decision. "Reproduced" means the coordinator re-tested it with a separate script.

| ID | Severity | Summary | Commit(s) | Status & Evidence |
|---|---|---|---|---|
| `P4-B1` | `[BLOCKING]` | Post-peel residual never tested under `gc_cmh`/`E4`; `focal` unreachable | `ed1c0a8` | `FIXED` (`post_peel_omnibus_fn` callback via `stratified_cmh_core(blank_mask=...)`; `validate_power_and_regimes`: `gc_cmh` `8/8`, `E4` `8/8` focal; kills `M16`) |
| `P4-B2` | `[BLOCKING]` | Mask-level contrast max-T scored observed and permuted data differently | `886da1a` | `FIXED` (one-pass `permutation_max_t_c1` puts observed labels in column 0) |
| `P4-B3` | `[BLOCKING]` | Default word max-T ignored unequal class dispersion | `886da1a`, `d6c45ac` | `FIXED` (`sqrt(c_BF)` word scaling; `1:5` tandem `40 vs 200` `0/20` in `validate_nulls`, `1/40` diagnostic; kills `M20`) |
| `P4-B4` | `[BLOCKING]` | `gc_cmh` invalid at r = 2 when isochores do not align with windows | `d6c45ac` | `FIXED` (under GC strat with `delta0=0`, `r=2` emits `UserWarning`, `test_kind='descriptive_r2_gc'`, `p=NaN`; unaligned isochores `r=2` `0/40`, `r=3` `3/40`) |
| `P4-B5` | `[BLOCKING]` | Minimum-effect test dropped jackknife `t` reference | `d6c45ac` | `FIXED` (`df_t` & `word_se_jk` passed to `minimum_effect_test`; `fewblocks` `B=10` `delta0=1e-6` controlled) |
| `P4-B6` | `[BLOCKING]` | Background scans uncalibrated by default; no combined GC + repeat mode | `d6c45ac` | `FIXED` (`scan_background` defaults to `gc_block_jackknife+rao_scott`; `gcrep` `20/20` `explore` vs `1/20` `scan_background`) |
| `P4-B7` | `[BLOCKING]` | `rao_scott=True` had no effect on `E4`/`gc_cmh` scans | `886da1a`, `d6c45ac` | `FIXED` (unified `stratified_cmh_core` + `want_blocks` wired through `pipeline.py`) |
| `P4-B8` | `[BLOCKING]` | `Q_CMH` skipped one-block strata and did not centre block scores | `886da1a` | `FIXED` (all strata included, centred once globally; 7 single-seq tandem strata `2/60 = 0.033`) |
| `P4-B9` | `[BLOCKING]` | `E4` had no sparse-cell guard | `886da1a`, `d6c45ac` | `FIXED` (mean count/cell guard + pipeline `sparse_warned`; `sparse_e4_guard` PASS) |
| `P4-B10` | `[BLOCKING]` | `exact_e1` overwrote calibrated p-values | `dd1f805` | `FIXED` (`sparse_policy="exact_e1"` deleted) |
| `P4-B11` | `[BLOCKING]` | K ≥ 3 contrasts defaulted to unguarded asymptotic Holm | `d6c45ac` | `REOPENED -> P4R-2` (Pass 2: single pooled `c_BF` inflated `K=3` single-class repeats `.176/.202`; replaced with pairwise binary `C1` + Bonferroni) |
| `P4-B12` | `[BLOCKING]` | Raw jackknife function anticonservative on sparse cells | `d6c45ac` | `FIXED` (`min_expected_cell=5.0` inside `block_jackknife_variance`; `direct_bj_sparse_guard` PASS) |
| `P4-B13` | `[BLOCKING]` | G8 labelled ordinary motifs `compositional_domain` | `ed1c0a8` | `FIXED` (SW-majority rule: `>=3` rej, majority `SW_all >= 0.50`, 1 sign; motif `0`, GC-domain `4/4`) |
| `P4-B14` | `[BLOCKING]` | `epsilon_rms` biased low under overdispersion and palindromic masks | `ed1c0a8` | `FIXED` (`sqrt(max(0, (G^2 - c*df)/N_phys))`, `N_phys=n_loci` palindromic, `n_eff=N_phys/c` in `ncx2`) |
| `P4-B15` | `[BLOCKING]` | Minimum-effect gate compared point estimate; `p_min_effect` unused | `ed1c0a8` | `FIXED` (gates strictly on `p_min_effect <= alpha_m`) |
| `P4-B16` | `[BLOCKING]` | Admissibility gates failed open or were hard-coded | `ed1c0a8` | `FIXED` (fail-closed `calibrated` -> `'uncalibrated'`; `behrens_fisher_flag` from `perm_res.mask_bf_flag`) |
| `P4-B17` | `[BLOCKING]` | Diffuse suppression could hide real words | `ed1c0a8` | `FIXED` (flag-only `suppressed_diffuse_mask`; never mutates `rejected`) |
| `P4-B18` | `[BLOCKING]` | Regime labels changed with sequencing depth | `ed1c0a8` | `FIXED` (`X1` four-label tree cuts on `f_peel_star_1 < 0.50`) |
| `P4-B19` | `[BLOCKING]` | High-order Markov surrogates drifted towards uniform composition | `a991dd3` | `FIXED` (hierarchical back-off `mass=2.0`, `block_bp=None` pooled option; GC preserved on 5 kb & 59-nt reads) |
| `P4-B20` | `[BLOCKING]` | Spike-in at ε = 0 was not a null | `a991dd3` | `REOPENED -> P4R-1` (Pass 2: default `n_seqs=None` selected entire foreground pool regardless of `epsilon`; fixed to default half-pool + raise on full-pool `epsilon != 0`) |
| `P4-B21` | `[BLOCKING]` | `lsgkm` two-sample p-value invalid | `a991dd3` | `FIXED` (dedup exact seqs, 50/50 hold-out `mannwhitneyu`, raises on `NaN`, no hard-coded path) |
| `P4-B22` | `[BLOCKING]` | Second-order Rao–Scott missed level with one dominant direction | `47694db` | `FIXED` (studentized Rademacher WB `T=Q/tr(K)` for `nu>=16`, `F` fallback `nu<16`; rank-1 `B=24/64` `a=.0025` `1/400=0.0025`) |
| `P4-B23` | `[BLOCKING]` | Oracle tests tuned to their seeds | `47694db` | `FIXED` (rebuilt end-to-end `test_p4_diffuse_oracle_fail.py`, kills `M01/M07/M13/M14/M16/M20/M21/M25`, `5/5` `SEED_OFFSET`s) |
| `P4-W1..W9` | `[WORDING]` | Unread config fields, vacuous/stale experiments, benchmark provenance, misnamed checks | `dd1f805`–`c8316f1` | `FIXED` (dead config fields removed, `run_contrast_scan` guards/E4 wired, `Beta(5,3)` vs `Beta(30,50)`, committed `max_span=12` `15.22 s` bench w/ stratified CMH peeling, `k_max=max(2,d//3)`, pre-peel subtype, Bonferroni `irreducible_rung`; Pass-7b Carbon `PASS WITH MINOR NOTES`) |
| `P4-X1..X10` | `[SIMPLIFY]` | Four-label tree, 1 CMH core, 1-pass perm, drop C2/Meinshausen/tie guards/dead code, 3-call API, 3 validation drivers | `dd1f805`–`c8316f1` | `DONE` (corrected per `P4R-7`: **`1,337` net lines removed across `src/`** [`4,715` deleted, `3,378` added, `git diff --numstat 0f7f5bf..33efb8d -- src`]; `calibration.py` `+64` net; sandbox `11` drivers -> `3` + `val_common.py`, `-65,608` deleted lines in `47694db`; dead Rung-1 `seq_presence_counts` & stale docstrings scrubbed in `c8316f1`) |

---

## Interim Audit Pass 2 Steers (`P4R-*`, Opus 5.6, Pre-Phase-4B Re-Check)

> **Advisory notice:** IDs come from [`PHASE4A_OPUS56_PASS2.md`](PHASE4A_OPUS56_PASS2.md), auditing `33efb8d`. Formal promotion or waiver is O.J.R.'s decision.

| ID | Severity | Summary | Commit(s) | Status & Evidence |
|---|---|---|---|---|
| `P4R-1` | `[BLOCKING]` 4B | Spike-in `n_seqs=None` selected the entire foreground pool regardless of `epsilon` (reopens `P4-B20`) | *P2-1* | `PENDING COMMIT` (default `k = pool_fg.n_seqs // 2`; raise `ValueError` if `k >= pool_fg.n_seqs` with `epsilon != 0`) |
| `P4R-2` | `[BLOCKING]` 4B | `K >= 3` pooled `c_BF` gave `.176/.202` word FWER under single-class repeats (reopens `P4-B11`) | *P2-1* | `PENDING COMMIT` (pairwise binary `C1` max-T + Bonferroni across `K(K-1)/2` pairs) |
| `P4R-3` | `[BLOCKING]` 4B-2 | Mask-level contrast max-T ~2× nominal on 160-nt 4× tandem smaller class | *P2-3* | `PENDING` (2nd-order Wishart `c_BF` tested at `.140–.185` on `n=200`; will fail closed `behrens_fisher_flag -> uncalibrated`) |
| `P4R-4` | `[BLOCKING]` 4B-2 | `lsgkm_two_sample_test` only deduped exact copies; near-duplicate families leaked `124/124` | *P2-3* | `PENDING` (will split by $k$-mer Jaccard similarity cluster and evaluate per-cluster mean scores) |
| `P4R-5` | `[BLOCKING]` 4B-2 | Validation gates underpowered (`n=20/40`), skips reported `passed=True`, USS/DUS never ran `scan_background` | *P2-3* | `PENDING` (upgrade cheap nulls to `n=400`, explicit `SKIPPED`/`ERROR`, run USS/DUS through `scan_background`) |
| `P4R-6` | `[WORDING]` | 7/24 unseen seeds flaky on `test_pass7_*`; `N06`/`N07` survived `mut2.py` | *P2-3* | `PENDING` (multi-seed rate bounds + `N06`/`N07` tests + verify `16/16` mutants & `24/24` seeds) |
| `P4R-7` | `[WORDING]` | Log line-count claim (`~3,200+` vs `1,337` net `src/`, `calibration.py +64`) and `P4-B11`/`P4-B20` status | *P2-1* | `FIXED` (corrected above against `git diff --numstat 0f7f5bf..33efb8d -- src`) |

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
