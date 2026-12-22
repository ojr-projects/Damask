# Damask Phase 3 + 4A Audit (Claude Opus 5.6)

| Field | Value |
|---|---|
| **Date** | 2026-12-22 |
| **Commit audited** | `2eb8c64` (`main`; code as of `9fba6eb`) |
| **Trigger** | O.J.R. request: review Phase 3 + 4A for critical issues, with simplification as the main goal. This is not the §2.2 feature-complete audit. |
| **Auditors** | Claude Opus 5.6: six independent read-only subagents, plus a coordinator who re-tested the main claims with separate scripts |
| **Raw evidence** | [`phase4a_opus56/`](phase4a_opus56/): six reports and all repro scripts. Scratch paths quoted in the reports map to `phase4a_opus56/repro/`. |
| **Repo state** | No library, test, driver or result file was changed. Baseline suite: 408/408 passed. |

> **Advisory.** Findings use `P4-*` IDs (`B` blocking, `W` wording, `X` simplification). `S1`–`S11` always means a validation experiment. Promotion to `[DMK-S#]`/`[DMK-D#]`, or a waiver, is O.J.R.'s decision.
> **Evidence marks:** **[R]** reproduced by the coordinator with an independent script; **[2]** found independently by two or more auditors; unmarked means one auditor, measured. *Inferred* means not run.

---

## 0. Bottom line

1. **The core is sound.** Exact fibres, IPF use, palindromic halving, Holm/BH/Tarone, dense-table permutation max-T, and the per-word jackknife t (with expected count ≥ 5) all hold up.
2. **The layers around the core are not ready for Phase 4B.** Most defects sit where two options meet: gc_cmh × decomposition, minimum effect × jackknife, E4 × Rao–Scott, sparse × max-T. The background scan accepts 2,040 option combinations; the tests exercise 28.
3. **Green tests give false comfort here.** The 18 oracle tests were re-run on 24 other random streams, and every stream failed at least one. Of 26 deliberate code breaks, 10 survived the full suite.
4. **Simpler versions did as well or better where measured.** A four-label tree scores 0.80 against 0.62 for the current classifier. One short CMH core matches three functions totalling 572 lines.

**Recommendation:** pause Phase 4B. Simplify first (§3), because several blocking defects disappear with the code that contains them. Then fix what is left and re-run validation.

---

## 1. Blocking findings

### 1a. Wrong error rates or wrong answers in the scans

| ID | Finding | Evidence | Fix |
|---|---|---|---|
| **P4-B1** [R][2] | Under `gc_cmh` or `E4`, the "post-peel residual" p-value is the pre-peel omnibus (`decomposition.py:2078-2081`). `focal` and `multi_motif` cannot be reached. | One planted word: `focal` 24/24 under none/jackknife, `unresolved` 24/24 under gc_cmh/E4. | Test the residual on the post-peel support with the same strata. |
| **P4-B2** [R] | Mask-level contrast max-T scores observed and permuted data differently (`contrasts.py:1768` vs `pipeline.py:1590-1600`). | Sparse r=5 nulls: 16/16 called; the marginal permutation p called 0/16. On other sparse tables it reverses and calls nothing. Dense tables are fine. | Put the observed labels through the same pass as column 0 (§3, X3). |
| **P4-B3** [R] | The default word max-T ignores unequal dispersion between classes (`pipeline.py:1537`). | Null, 40 vs 200 sequences, tandem repeats in the small class: 49/60 (coordinator); 1.000 [0.988, 1] (auditor). Balanced repeats are fine (6/100). | Divide by √c_BF, already computed for masks: 0.050 [0.024, 0.090], power unchanged. Prototype only; check on e5/e6. |
| **P4-B4** [R] | `gc_cmh` is invalid at r = 2 when isochore edges do not line up with the 5 kb windows (`calibration.py:730-808`). S5 uses aligned 20 kb blocks, which hides this. | 2 Mb nulls with random isochores: 17/20 (coordinator), 100/100 (auditor, different design). Aligned: 2/20. r = 3–4 stay calibrated. | Report r = 2 as descriptive, or test it against a minimum effect. Randomise edges in S5. More bins or smaller windows did not fix it. |
| **P4-B5** [R][2] | `min_effect_delta0 > 0` replaces the jackknife t with a Normal tail (`pipeline.py:1053`, `calibration.py:1439`). | δ₀ = 1e-6 moves FWER from 1/100 to 25/100 at 20 blocks; .037 to .660 at 10 blocks. | Pass `df_t` through. |
| **P4-B6** | Background scans are uncalibrated by default and give no warning (`pipeline.py:646`). The "locked defaults" are defaults only once a mode is chosen. No word-level mode handles GC mixture and repeats together, although gate G3 requires both. | FWER 1.00 on repeat or GC-mixed nulls. With both present: jackknife .93, gc_cmh 1.00. | Calibrate by default, with one GC-stratified block jackknife. |
| **P4-B7** [R] | `rao_scott=True` does nothing for E4/gc_cmh scans without decomposition, yet E4 output is labelled `rao_scott`. With decomposition, E4 `Q_CMH` still ignores block scaling (`calibration.py:1329`). | p-values identical on/off. E4 `Q_CMH` on tandem nulls: 299/300 rejected. | Covered by X2. |
| **P4-B8** | `Q_CMH` skips strata with fewer than 2 blocks and does not centre block scores (`calibration.py:1341,1355`). | 299/300 false rejections with seven one-sequence strata; scale inflated by exactly B/(B−1). | Covered by X2. |
| **P4-B9** [R] | E4 has no sparse-cell guard (`pipeline.py:938`). | 20 kb i.i.d., mask (0,2,3,6): 27/150 (coordinator); .263 [.21, .32] (auditor). | Threshold on mean count per cell. |
| **P4-B10** | `sparse_policy="exact_e1"` overwrites jackknife p-values with uncalibrated ones (`pipeline.py:952-961`). | .66 [.59, .73] against .065 for `mask_nan`. | Delete the option. |
| **P4-B11** | K ≥ 3 contrasts default to asymptotic Holm with no sparse or dispersion guard (`pipeline.py:1196`). Blocks `C3`. | 4× duplicated nulls: 1.000 (200 reps). Sparse r = 4–5: mask p < .05 in 48%. | Permute K labels. |
| **P4-B12** | The jackknife function itself is anticonservative on sparse cells. The pipeline masks these, so only direct callers and S1 are exposed. | .090 [.078, .103]; .050 [.041, .060] with expected count ≥ 5. | Move the guard into the function. |

### 1b. Decomposition cards and labels

| ID | Finding | Evidence | Fix |
|---|---|---|---|
| **P4-B13** [R][2] | G8 labels ordinary motifs as `compositional_domain` (`decomposition.py:612-619`). Similar effects across masks are what any motif longer than the mask produces. | One planted 6-mer, i.i.d. background, r = 4: 60/80 and 70/80 masks (coordinator). | Drop the CV rule. Tried instead: ≥ 3 rejected masks, most with SW share ≥ .5, one common sign: 0/36 motif scans flagged, 12/12 GC-domain r = 2 scans caught. |
| **P4-B14** [R] | `epsilon_rms` shrinks by √c under overdispersion (`decomposition.py:222`), and reads √2 low on palindromic both-strand masks. The proposal's G1 formula has the same error. | True 0.100 reads 0.050 at c = 4; (G² − c·df)/N gives 0.100. | Use N/c, halved for palindromic both-strand. Correct the proposal too. |
| **P4-B15** [2] | The minimum-effect "test" is a point comparison. `p_min_effect` is computed and never used. δ₀ defaults to 0. | At true effect = δ₀ the gate passes 50–55%; the unused p-value passes 3.5–4.3%. | Gate on `p_min_effect`. |
| **P4-B16** [2] | Gates fail open. `None` counts as a pass, G0/G7 are hard-coded true, the Behrens–Fisher flag is hard-coded false, and contrasts never set G3/G4. | An ungated contrast design is `diffuse` 5/5 through the pipeline; oracle #12 passes only because the test supplies G4 by hand. | Keep the gates that are computed, plus one "calibrated" flag that must be true. |
| **P4-B17** [R] | Diffuse suppression edits `rejected` and can hide real words, leaving `p_adj` contradicting it (`pipeline.py:1088-1098, 1609-1619`). | Three planted words at r = 2 vanished in 19/40 runs; 1/12 in the coordinator's weaker design. | Flag only; never edit `rejected`. |
| **P4-B18** | Labels change with sequencing depth, because more reads allow more peels. | The same r = 4 signal is `diffuse` 80% of the time at low depth and 0/240 at high depth. | Covered by X1. |

### 1c. Controls that Phase 4B depends on

| ID | Finding | Evidence | Fix |
|---|---|---|---|
| **P4-B19** [R] | High-order Markov surrogates drift towards uniform composition (`surrogates.py:236`). | Order 5: GC .25 → .32 at 5 kb; .30 → .49 on 59-nt reads. | Back off to order m−1 (tested: GC within .001). A centred prior already exists in this file, but only for order > 8. |
| **P4-B20** [R] | The spike-in resamples with replacement, so ε = 0 is not a null (`surrogates.py:889`). | 20/40 false positives; independent control 1/40. | Draw without replacement from one half and use the other as background (*inferred*). |
| **P4-B21** | The default `lsgkm` p-value ignores fold dependence, duplicates leak across folds, and a NaN AUC returns the smallest p (`surrogates.py:1232`). | .113 at α = .05; 100% with 4× duplicates. | One hold-out half with Mann–Whitney (.053); deduplicate; raise on NaN. |
| **P4-B22** | Second-order Rao–Scott misses its level when one direction dominates. | .0117–.0203 at α = .0025; 20-mask FWER about .21–.34. | **Open**, see §4. |
| **P4-B23** | The oracle tests are tuned to their seeds. | Passes over 24 other streams: #7 7, #12 8, #9 11, #3 12, #11 13, #18 13, #17 20, #14 21, #5 and #16 23. The other eight pass 24/24. | Assert pass rates over seeds, and run the pipeline end to end. |

---

## 2. Wording and provenance

| ID | Item |
|---|---|
| **P4-W1** [R] | `ScanConfig.dedup_sequences`, `lowercase_policy`, `trim_5p` and `trim_3p` are never read. C1 also ignores `explainer`, `min_effect_delta0`, `min_expected_cell`, `sparse_policy` and `peel_alpha`. Remove them or raise. |
| **P4-W2** | Whole sequences duplicated as separate records defeat every method here (1.000). Deduplication is a precondition, and its switch does nothing (P4-W1). |
| **P4-W3** | The S11 "46.2 s, 2,828 rejections" benchmark is in the JSON, but no committed driver writes it. Commit the code or drop the claim. |
| **P4-W4** | S10 part 1b is vacuous: Beta(5,3) and Beta(3,5) have equal GC variance, so there is almost nothing to detect. |
| **P4-W5** | S6 results are stale since `1bcc7cf` (109 values), and three S11 alias IDs have changed. No status changes on re-running all 11 drivers. |
| **P4-W6** | The five Phase 3 FAILs are not five method failures. S1 (raw function) and S5 (gc_cmh, r = 2) are real. S6 and S10 mostly reflect gates that a correct method would often fail. S8 is a planting artefact. S9 is a CAVEAT caused by an uncorrected two-mask union; joint max-T gives .048. |
| **P4-W7** | `irreducible_rung` uses unadjusted p-values, so 10.1% of pure-null words get a rung above 0. |
| **P4-W8** | The down-sampling check resamples nothing. [R] For δ₀ = .03 it equalled `epsilon > delta0` on 400/400 tables. |
| **P4-W9** | After peeling, `wh_max_z` and `n_eff_wh` are not in Walsh–Hadamard coordinates. The phase contrast also responds to smooth decay, not only 3 bp periodicity. The IUPAC cutoff is 0.50 in code and 0.45 in the proposal. |

---

## 3. Simplification plan

Line counts are estimates and overlap in places. Only items marked *prototyped* were built and compared.

| ID | Replace | With | Evidence | Lines saved |
|---|---|---|---|---|
| **P4-X1** | 8-leaf tree, seven gates, rank-1 ALS, N_eff, V4 sector, WH scan, down-sampling | **Four labels.** Null if the mask is not significant. If the residual is not significant: `focal` (one peel) or `multi_motif`. Otherwise `diffuse` if the first peel explains < 50%, else `hybrid`. Minimum effect and the new G8 go in front. *Prototyped.* | Fresh seeds, background .797 vs .620; contrast .790 vs .601 | ~750 |
| **P4-X2** | `stratified_cmh_scan`, `e4_gap_stratified_scan`, `stratified_q_cmh` | **One CMH core** whose strata are GC bins, gap letters, or both. Centre summed block scores once. *Prototyped* (E2 prior only). | Agrees to 2.9e-11; also fixes B7 and B8 (sizes .027–.077) | ~450 |
| **P4-X3** | Two permutation passes, Wilson–Hilferty, separate observed-score path | **One pass**, observed labels as column 0, words and masks together. Keep c_BF; standardise masks as (G²/c_BF − mean)/sd. *Statistic prototyped.* | Fixes B2 by construction; same size, power .973 vs .987 dense and 1.00 vs .33 with one sparse mask | not estimated |
| **P4-X4** | `C2` | **Delete.** With its variance factor corrected, C2 matches C1 in size and power. | .900/.188/.107/.052 at 1/5/10/50× uncorrected; .043–.048 corrected | ~230 |
| **P4-X5** | Five multiplicity modes | **Holm and max-T**, plus BH as an exploratory column. Meinshausen can only lose rejections here: words are already tested at α/M. | 0 gains, 1,435 losses in 2,000 random cases | not estimated |
| **P4-X6** | 2,040 accepted option combinations | **Three calls:** `scan_background` (calibrated by default), `scan_contrast` (max-T), `explore` (nominal, labelled so) | Two-way option clashes caused B1, B5, B7 and B10 | not estimated |
| **P4-X7** | Contrast peeling curve | ~25 lines: rank by z², refit the top 3. *Prototyped.* | Identical on 40/40 tables, 12× faster; palindromic masks not compared | ~135 |
| **P4-X8** | Exact-G² tie guards, PCG solver, unused diagnostics (`loo_ipf_e3_variance`, `parametric_bootstrap_max_t`, unused `ipf.py` output) | **Delete.** Keep the collinearity rule and peeling itself. | Tie guards fired 0 times in 34,400 tables and 63 *E. coli* masks | ~430 |
| **P4-X9** | Six corpus subset/chunk helpers, duplicated deviance and stationary solvers, three Markov samplers, k-fold `lsgkm`, codon repair | One `Corpus.take/chunk`, one back-off sampler, one hold-out | Codon version equal or better; rest partly *inferred* | ~650 |
| **P4-X10** | Eleven sandbox drivers | **Three:** null harness, power harness, real data. One pass rule. | Eight copies of the same interval function, four pass rules | 11,410 → ~2,000–2,500 |

Library total: very roughly 2,500 of 17,513 lines, plus about 9,000 lines of drivers.

**Test-only code to wire in or delete:** `e4_gap_stratified_contrast_c1` (itself correct), `check_behrens_fisher_dispersion`, `compute_gc_and_var_strata`, `excess_spectrum_and_phase_contrast`, `count_contiguous_kmer_blocks`, `exploration_summary`.

### Tested, and should stay

- **The per-word jackknife t.** One scale per mask looked equivalent on uniform repeats (19/400 vs 25/400) but fails with a single localised repeat (.237 vs .060).
- **Peeling.** Without it, one strong motif produces a false word in .22–.72 of tables, against .04–.08 with it.
- **c_BF.** Raw G² has size 1.000 on 4× tandem nulls, against .175 with it. That is better, but not fixed.
- **`amari_order_decomposition`,** as a stand-alone function. Case study CS2 needs it.
- **The exact E1 fibre test,** for confirming single sparse words.

---

## 4. Open or conflicting evidence

1. **Rao–Scott reference.** Auditor B found that second-order scaling with an F reference held size on duplication nulls. Auditor F found it is not a drop-in fix when one direction dominates. Do not adopt it until one harness has run both designs.
2. **X1 limits.** The simple tree was not tested with block or permutation calibration, E3 priors or real genomes. Its 50% cut suits the simulated 60/40 mixtures; hybrid recall runs from .43 to .81 for cuts of .4–.6. It never answers `unresolved`.
3. **Score-only peeling** (15× faster) matched the peeled set on 59/63 *E. coli* masks but gave more false words on palindromic r = 3. Not ready.
4. **Sparse masks in a max-T family** can hide real signal elsewhere (detection .56 → .04, 25 reps). Excluding them up front is the likely fix, but is untested.
5. **S8 null (21/300) and S10 matched-stratum C1 (9/100)** need more reps.

---

## 5. Suggested order

1. **Delete first:** C2, `exact_e1`, Meinshausen, tie guards, unused diagnostics, down-sampling, unread config fields (X4, X5, X8, W1).
2. **Merge:** one CMH core and one permutation pass (X2, X3). Clears B2, B7, B8.
3. **Fix what remains in the scans:** B3–B6, B9, B11, B12.
4. **Replace the classifier** with X1, plus B1, B13–B17.
5. **Repair the controls:** B19–B21. Phase 4B must not start before this.
6. **Rebuild validation:** three drivers, randomised isochores, multi-seed oracle tests (X10, B23). Settle §4.1 there.
7. Fresh review, then Phase 4B.

---

## 6. Scope

- **Read in full by an auditor:** `decomposition.py`, `stats.py`, `calibration.py`, `contrasts.py`, `pipeline.py`, `multiplicity.py`, `types.py`, `masks.py`, `counting.py`, `io.py`, `priors.py`, `surrogates.py`.
- **Read in part:** `synth.py`, `ipf.py`, the Phase 4A tests, the S1–S11 drivers. All 11 drivers were re-run in scratch copies.
- **Not inspected:** C++ kernels, `fibre.py` internals, most of the older tests, and the biology behind the real-data claims (re-run, not re-derived).
- Almost all error rates come from synthetic data, and many coordinator checks used 20–60 reps. They confirm that large failures exist; they do not measure exact rates.
- No literature claims are made.
