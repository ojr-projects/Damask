# Damask Phase 3 Interim External Audit (`S1`–`S11`)

| Field | Value |
|---|---|
| **Date** | 2026-12-21 |
| **Commit audited** | `906443a` (`main`; Phase 3 Wave 2 `d580345` + verifier-p3 Pass 4 fixes) |
| **Trigger** | O.J.R. request: interim audit of the Phase 3 validation claims before Phase 4 design lock (not the §2.2 feature-complete audit) |
| **Auditors** | Claude Opus 5.5: 7 independent read-only subagents (6 grouped by experiment + 1 cross-cutting integrity), synthesis by coordinator |
| **Artifacts audited** | `sandbox/run_s01..s11_*.py`, `sandbox/results/s01..s11_*.json`, `sandbox/VALIDATION_SUMMARY.md`, `sandbox/summarize_validation.py`, relevant `src/damask/*.py`, `docs/IMPLEMENTATION_PLAN.md` Phase 3 criteria, `docs/REVIEW_LOG.md` |
| **Raw reports** | [`phase3_interim/`](phase3_interim/): one file per agent with full evidence, file:line refs, inspected / not-inspected lists |
| **Repo state** | No library, driver or result file was modified. Re-runs were done from scratch copies with output redirected. |

> **Status of this document:** interim and advisory. Steers below use `P3-*` IDs and are **not** yet entered into [`AUDIT_LOG.md`](AUDIT_LOG.md) as `[DMK-S#]`/`[DMK-D#]`. O.J.R. decides which to promote or waive.

---

## 0. Bottom line

1. **The engine is mostly sound, but the validation reports were too generous.** The core algebra checks out:
   - exact fibres, with `p_min ≤ p`, brute-force verified to `8.7e-15`;
   - exact Haberman leverage;
   - palindromic `d_+(r)` and the `0.5·G²` halving;
   - E3 transfer-matrix contraction;
   - CMH combination;
   - within-stratum permutation max-T;
   - C++/Python parity.

   The results also reproduce. Re-runs of S4, S6 and S8 were bit-identical apart from timing, `VALIDATION_SUMMARY.md` regenerates byte-identically, and **335/335 tests pass**.
2. **The "10 PASS / 1 CAVEAT / 0 FAIL" tally does not hold up.** Each driver grades itself. Several gates are looser than the plan's criterion (FWER thresholds of 0.12–0.20 at α = 0.05, with 10–40 reps), and S4, S6, the S7 power check, the S3 order check and the S11 RBFOX2 check cannot fail in practice. On re-grading against `IMPLEMENTATION_PLAN.md` the tally is **2 PASS / 7 CAVEAT / 2 FAIL** (§1).
3. **Three defects affect default library behaviour, not just wording:**
   - block-jackknife p-values use a Normal reference where t₍B−1₎ is needed;
   - default peeling turns exact alias ties into sign-flipped false discoveries;
   - `gc_cmh` does not stratify inside long contigs.
4. **The default asymptotic tests are not calibrated on real or sparse nulls.**
   - C1 on GC-matched *P. falciparum* nulls: FWER 8/17 = 0.47.
   - E2 Holm on sparse nulls: FWER 0.17–0.20.

   This was either left out of the gates or blamed on something else.
5. **Most of the "real biology recovered" narrative is not supported.** USS/DUS recovery is genuine and well above chance, and CTAG depletion is genuine. CTCF, Dcm, Chi, Dam GATC, RBFOX2 and the σ70 promoter claims fail on inspection or were never tested.

**Recommendation:** do **not** lock Phase 4 defaults from `VALIDATION_SUMMARY.md` §3 as written. First fix the four critical items (§2), then re-run the affected experiments with pre-registered gates and confidence bounds.

---

## 1. Re-graded experiment status

| ID | Claimed | Audited | One-line reason |
|---|---|---|---|
| S1 | PASS | **CAVEAT** | i.i.d./exact-leverage/palindromic core is good. The block-jackknife arm fails (global Holm FWER 0.08–0.84), which neither the gate nor the summary reports. The Markov claim relies on an oracle prior. |
| S2 | PASS | **CAVEAT** | E3 removes contiguous shadows only when the true order ≤ r−1. Default both-strand pooling fails on strand-asymmetric Markov backgrounds (rej = 1.00). E4 still rejects at 0.13. |
| S3 | PASS | **CAVEAT** | Attenuation law holds to leading order (conservative at r = 2). `lowest_irreducible_order` recovers the target in **0/5** single-word plants, and the gate can only fail if detection fails. |
| S4 | PASS | **PASS (wording)** | "Keep 4^r primary" is supported by the synthetic CpG N-sweep. The gate checks only identities, and "real vertebrate" leans on a selected splice-window set. |
| S5 | PASS | **CAVEAT** | Synthetic nulls pass. The library `gc_cmh` silently skips stratification for ≥ `n_strata` long contigs. The real-genome "restoration" is not a null test. The 6–8 % rule is a hard-coded string. |
| S6 | PASS | **CAVEAT** | One purpose-built mask, a gate that cannot reach FAIL, a Normal-reference block jackknife, and cross-sequence duplication left uncorrected. The 50 kb default is argued, not measured. |
| S7 | PASS | **CAVEAT** | Tarone code is correct. The real failure is untested: the asymptotic E2 scan fails FWER on sparse nulls *without* Tarone (Tarone lowered it). Power gain is only 0–2/40. |
| S8 | PASS | **CAVEAT** | Curated FP removal is real. Tied/aliased cases were excluded from the tallies, and in them peeling reports the wrong word with large −δ. The effect-size claim is unsupported. |
| S9 | PASS | **PASS (wording)** | Meets its stated criterion. Rung-1 nil power holds by construction, the Rung-1 test is presence/absence only, and Rung 2 already detects 6/9 scenarios. |
| S10 | PASS | **FAIL** | CTCF "recovery" is at chance (0/10 r = 5). Asymptotic C1 fails on a real GC-matched null (8/17). The e6 sample is 10 copies of one module (ArcA). Synthetic GC-mismatch arm is supported on 40 extra reps. |
| S11 | CAVEAT | **FAIL / INCONCLUSIVE** | Default peeling outputs false CAAG enrichment (z = +21.8 vs −48.9 unpeeled). Dcm/Chi/GATC/RBFOX2 not recovered or not testable. Promoter negatives are per-sequence shuffles. USS/DUS and CTAG are genuine. |

---

## 2. Tier 1: CRITICAL (all `[BLOCKING]`)

### P3-C1: Block-jackknife p-values use a Normal reference; anticonservative at Holm thresholds
*Found independently by the S1/S3 and S5/S6 auditors.*
- **Where:** `src/damask/calibration.py:321-326` computes a two-sided Normal p from the block-jackknife z. There is no t₍B−1₎ reference and no minimum-block guard (`types.py:655` requires only B ≥ 2).
- **Evidence:**
  - S1's own JSON gives 40-block global Holm FWER of 0.84 / 0.44 / 0.36 / 0.32 / 0.20 (single strand, Markov m = 1..5) and 0.08–0.40 (both strands). The gate checks only median λ_GC, which cannot see tails.
  - Independent MC at r = 5: B = 40 gives 10/30 (Normal) vs 3/30 (t₃₉); B = 4 gives 30/30 vs 0/30.
  - At |z| > 3.5 the empirical tail is 4–5× the Normal tail at B = 20–40.
  - This explains the 1–2 residual false positives on S6's gapped mask.
- **Why it matters:** VALIDATION_SUMMARY §3 locks the 50 kb block jackknife as the default. Any corpus under about 5 Mbp has B < 100.
- **Fix:**
  - Use a t₍B−1₎ reference, or Rao–Scott with Satterthwaite df.
  - Enforce a minimum B, or warn below it.
  - Add a BJ FWER row to S1/S6 and gate on it.

### P3-C2: Default peeling turns exact alias ties into sign-flipped false discoveries; non-identifiable words reported as p = 1
*Found independently by the S2/S8 and S11 auditors.*
- **Mechanism:** once some cells of a 1-D fibre or margin line are peeled, the remaining free cells can be exactly tied in |G²₁|, and which one is chosen depends on float noise.
- **Evidence (S11, E. coli, r = 4, E3, default `max_peel=16`):**
  - Step 10 peels **CAAG with δ > 0 (z = +21.8, p = 8.8e-116)**.
  - Unpeeled E3 says CAAG is *depleted* (z = −48.9).
  - The genuinely depleted CTAG (z = −46.5) is then reported as z = 0, p = 1.
- **Evidence (S8):**
  - With AAT planted, peeling picks {ACT, AGT} with δ̂ ≈ −λ (p down to 1e-236) and gives AAT p = 1.0. It picked wrong in 4/8 seeds.
  - These cases were moved out of the PASS tallies (`run_s08` L265–268, L455–457).
  - Affected: 25 % of r = 3 and 6.25 % of r = 5 words on palindromic both-strand masks, plus degenerate (W/S/R/Y) motif positions.
- **Compounding:** `stats.py:871-879` emits z = 0, p = 1 for non-identifiable words and keeps them in the Holm family.
- **Fix:**
  - Detect exact and near ties.
  - Report alias classes, not a single word.
  - Emit NaN plus an alias flag and exclude these words from `family_size`.
  - Add the E. coli C.AG case as a regression test.
  - Reconsider `max_peel=16` as the default; depth beyond 5 was never exercised in S8.

### P3-C3: Default asymptotic tests are miscalibrated on real and sparse nulls
*Severity raised at synthesis: two auditors each rated a component MAJOR [BLOCKING]; together they show the default inference path is invalid on realistic nulls.*
- **C1 contrast (S10):**
  - GC-matched *P. falciparum* e5 null (12.9 % vs 13.2 % GC) gives λ_GC = 2.01 with 3 Holm rejections. This is ungated; the gate looks only at permutation arms.
  - Re-run on 17 of 80 units: asymptotic Holm FWER **8/17 = 0.47**; GC-stratified permutation max-T 2/17.
  - VALIDATION_SUMMARY:110 recommends permutation only "when corpora differ in GC", which this contradicts.
- **E2 background scan (S7):**
  - `e2_asymptotic_empirical_fwer_holm` = 0.167 (uniform, N = 3k) and 0.200 (GC 19 %, N = 5k), with *no* Tarone.
  - Binomial p = 0.016 / 0.003 against a true FWER of 0.05.
  - Probe: a rejected r = 5 word had E2 p = 1.9e-6 vs exact E1 p = 4.1e-5.
  - S1 tests only N ≥ 160k, so sparse-table calibration of the default path appears nowhere in Phase 3.
- **Fix:**
  - Make permutation max-T (or a design-effect-corrected C1) the default for real contrast corpora.
  - Add a sparse-cell policy: exact-fibre fallback, or a minimum expected count per cell.
  - Add a sparse-N regime to S1.
  - Re-run all 80 e5 units with n_perm ≥ 500.

### P3-C4: Real-data "recovery" claims are materially false for CTCF, Dcm, Chi, GATC, RBFOX2 and the promoter contrast
- **CTCF (S10 Part 4):**
  - `contig_r5_scan.n_top10_matching_ctcf_core = 0`; the top r = 5 words are TAATA, GTTGA, CAGCA.
  - The headline "8/10" uses `_pattern_matches_consensus` (`run_s10:542`), which accepts any sub-word of the 14-mer or its reverse complement. Chance rates are 55 % (r = 2), 21 % (r = 3), 6.6 % (r = 4); expected ≈ 3.9/10.
  - The hits are CpG/GC words, and core sub-words are significant with the **wrong sign** (CACCA δ = −0.44, Holm-rejected).
- **E. coli (S11):**
  - CCAG/CTGG is attributed to "Dcm/Chi core", but Dcm CCWGG sub-words are depleted (CCAGG z = −29.8, CC.GG z = −19.2). The excess tracks codon structure [inference]: CAG 3-mer z = +154.
  - The Chi 8-mer is never scanned, and Chi 5-mers and gapped words are null or depleted.
  - Dam GATC (z = −20 unpeeled) is *depleted*, not "absorbed". Peeling moves it to z ≈ −3, and of the named sub-masks GA.C/G.TC are themselves depleted.
- **RBFOX2:**
  - GCATG p_adj = 1, rank 51/1024, 5 Holm rejections in the whole scan.
  - The low-concentration explanation is independently verified (R ≈ 1.01 at about 14 nM vs 13.5 at 365 nM in ENCODE TSVs), so this library cannot test recovery. It should be labelled NOT TESTED.
  - Reads are not adapter-trimmed (TGGAATTCTC in about 97 % of reads).
- **Promoters:**
  - All 7,513 "random" negatives in `promos_with_randoms` are per-sequence shuffles of the positives, with exactly matching composition. C1 therefore contrasts real vs shuffled DNA.
  - TATAAT is not enriched in unanchored counts (ratio 0.966); its signal is positional.
  - Motif matches are at chance (6 vs 4.8 expected, P = 0.33).
  - `DEV_DATA_CATALOG.md` mislabels these negatives as "random non-promoters".
- **Genuine:**
  - *H. influenzae* USS: 9/20 vs 0.54 expected, P ≈ 3e-4.
  - *N. meningitidis* DUS: 5/20 vs 0.73 expected, P ≈ 0.006.
  - CTAG depletion: z = −46.5, BJ z = −48.9.
- **Fix:**
  - Use chance-calibrated match metrics (expected-by-chance plus P), and require motif-length words.
  - Retract the CTCF, Dcm, Chi, GATC and RBFOX2 recovery claims.
  - Relabel the promoter test as real-vs-shuffle, or rebuild it with genuine genomic negatives.
  - Add an S11 negative control (a composition-matched simulated genome).

---

## 3. Tier 2: MAJOR

### 3a. `[BLOCKING]`: implementation or design defects that block the Phase 4 design lock

| ID | Finding | Evidence | Fix |
|---|---|---|---|
| **P3-M1** | `gc_cmh` does not stratify inside long contigs | `stratified_cmh_scan` chunks only when `n_seqs < n_strata` (`calibration.py:775-779`); otherwise it bins whole sequences. The S5 driver pre-chunked genomes to 2–10 kb, which hid this. Auditor test: 8 Mbp as 10 contigs gives r = 2 λ_GC ≈ 23,871 (same as unstratified); as 2 kb chunks it gives λ = 2.0. | Always chunk to a GC window (5–10 kb) before binning. Add a regression test. Reconcile the `n_strata` defaults (4 in calibration, 8 in pipeline). |
| **P3-M2** | Default E3 fails in both-strand mode on strand-asymmetric backgrounds | `markov2_both_asymmetric_caveat`: E3 rej 1.00 (λ_GC 909), E4 1.00, excluded from the gate (`run_s02` L640/L296). The cause is fitting a Markov chain to pooled fwd+rc k-mers, which are a mixture, not a chain (`pipeline.py:691-700`). Real genomes have genes on both strands. | Prototype fix (`phase3_interim/audit_S2_S8.md`, `mixfix.py`): prior = ½(q_S^fwd + τ·q_mirror(S)^fwd). On 10 reps rejection fell from 1.00 to 0.00 on {0,1,3} and 1.00 to 0.10 on {0,2,4}. Validate, then adopt. |
| **P3-M3** | Status gates are looser than the plan's criteria; several cannot fail | FWER gates 0.12–0.20 at α = 0.05 with n = 10–40. S4 checks two algebraic identities only. S6's else-branch is CAVEAT, so it can never FAIL. S7's `min_gain >= 0` is true by construction. S3's lio gate accepts lio ≤ target, which always holds. S11 computes `rbfox2_direction_ok` and then omits it. USS/DUS thresholds sit exactly at the observed values. Full table in `phase3_interim/audit_cross_cutting.md`. | Pre-register gates as Clopper–Pearson upper bounds on pooled rejections (≥ 200 reps for FWER claims). Every gate must be able to return FAIL. |
| **P3-M4** | `lowest_irreducible_order` does not recover the generating order for single-word plants | 0/5 recovered: returns 2, 2, 3, 3 (targets 3, 3, 4, 4) and 2 (target 3). The driver's own design comment predicted lio == r (`run_s03:400-404`). Only parity-constructed cases recover. | Document lio as "lowest rejected sub-word order", which is correct behaviour, not an order estimator. Reword the claim and remove the tautological gate. |
| **P3-M5** | e6 null screen sampled 10 replicates of one module | stride `9400 // 10 = 940` aliases with 94 modules, so every unit is `s0X0__ArcA` (`run_s10:463`). 1/10 has a 95 % CI of [0.003, 0.45]. The auditor's 15 distinct modules gave 0/15, so the conclusion is probably right but not shown. | Sample ≥ 200 units across modules and report CIs. |
| **P3-M6** | Recommended "E4 confirmation" is not runnable alongside the other defences | The pipeline raises an error for E4 combined with `gc_cmh` / `block_jackknife` / `rao_scott`. E4 has no peeling and caps span at 8 (default `max_span` is 12). The planted ACxG shadow on {0,1,2} is rejected at 1.00 by E2, E3 and E4 alike. | Either make E4 composable with stratification and variance scaling, or drop it from the locked-default guidance. |
| **P3-M7** | E1 + exact Tarone is recommended as a default but was never tested off i.i.d. | S7 nulls are i.i.d. only. No Markov or CpG background. Exactness assumes independent windows, which overlapping windows are not (impact looked negligible on i.i.d.). | Add Markov/CpG regimes to S7 before locking. |

### 3b. `[WORDING]`: claims overstated relative to the evidence

| ID | Narrative or summary claim | What the evidence supports |
|---|---|---|
| **P3-W1** | "Clean null calibration across i.i.d. and Markov backgrounds" | The matched prior is an oracle: the exact marginal of the generator (`run_s01:297-300`). Markov-5 at r = 5 rejects at 1.00 (λ 24–25). Skewed exact-leverage pooled FWER is 24/320 = 0.075 (p = 0.033). |
| **P3-W2** | "Naive approximations break down badly" (leverage) | On i.i.d. tables exact leverage equals the closed form ∏(1−p) (≤ 7e-16), so S1C only shows the *uniform* constant (3/4)^r fails, and only at r ≥ 4. The need for the null-space construction (Markov, zero-cell, blanked cases) is untested. |
| **P3-W3** | S3 "tracks λ²E(3/4)^r closely" | Gated against the noise-free table, not the law. Ratio to the law: median 1.14, and 1.10–1.53 at r = 2 (excess about 0.42λ; the law is conservative). 37/72 power cells are saturated, and the unsaturated mean error is 0.051 (max 0.27). Uniform composition only. |
| **P3-W4** | "E3 cleanly removes shadows… mildly conservative (matching Pierce)" | Holds only when the true Markov order ≤ r−1. Markov-2 on {0,2} rejects at 1.00 under every prior, and every default r = 2 gapped mask gets m = 1. G² deflation is 3–23 % with pooled Holm 0.016 vs 0.05, i.e. about 1.5× effective-N loss. `loo_ipf_e3_variance` is never called by the pipeline. "Matching Pierce" holds for direction only [inference]. |
| **P3-W5** | "E4 eliminates [gapped-motif shadows]" | E4 still rejects at 0.13 on {0,2,4} (n = 15). The S2 "gapped leak" is the same order-cap effect: an m = 3 prior removes it. |
| **P3-W6** | "Peeling… recovers accurate effect sizes" | Single-word δ̂ is identical with peeling on and off (errors up to 0.46). The first-peeled word in dual cases stays biased about −0.3 because it is never re-fitted. Needs joint re-estimation. |
| **P3-W7** | "Strong dinucleotide or codon bias leaks into 2^r on real vertebrate genomes" | The leak is generic: non-CpG-depleted yeast has 40 E1-only rejections (TGCA: E2 p = 0.87, E1 p = 6e-11). The only real vertebrate genome is one 10 Mbp zebrafish slice. The 5'SS "CpG" headline is a selected window set (all 62,968 windows have GT at position 20; 540 duplicates). Codon bias is synthetic only. δ₀ does not fully absorb the leak. |
| **P3-W8** | "Genuine pruning gains" (Tarone) | Family shrinks (R/M 0.23–0.35 on sparse data), but power gain is +0–0.05 (≤ 2/40 reps), and dense corpora saturate at R/M ≈ 1. |
| **P3-W9** | "GC-stratified CMH with 6–8 % bins restores calibration" (real genomes) | Real-genome λ_GC values measure signal plus confounding, not miscalibration. The 3-species mix goes 408 → 206 against single-species baselines of 49, 94 and 234; S. cerevisiae is 4.6–5.1 vs a chrI-only 3.1. The 6–8 % rule is literal text (`run_s05:651-658`); the cited adaptive rule is not implemented. At 8 Mbp, k = 8 leaves r = 2 λ = 2.5. |
| **P3-W10** | "Block jackknife and soft-masking neutralize repeats" | Masked *P. falciparum* after the jackknife: r = 4 λ 14.6 with 54 Holm hits; r = 5 λ 6.3 with 78 hits. Masking drops 61 % of bases and moves GC from 20 % to 30 %, changing scope. GC stratification was never applied. Dispersed (cross-sequence) duplication is invisible to the jackknife (design effect 0.99, 19 FPs). |
| **P3-W11** | "50 kbp" block default | 10k, 50k and 100k results are near-identical. On SELEX and the cross-sequence null, blocks are reads capped at 256 groups, so the "50 kbp" jackknife is really about 3 kb. "10k splits tandem tracts" is untested. |
| **P3-W12** | "Proving dedup is essential" | Qualitative point holds (scattered duplicates: design effect 1.02–1.03), but dedup was never applied to the synthetic duplication null. The sorted design effect of 5.79 is inflated by alphabetical sorting (2.56 with no duplicates). |
| **P3-W13** | Rung-3 detects motifs "where per-sequence Fisher has almost no power" | True by construction, since the generator equalises marginals. The Rung-1 test is presence/absence (saturated at 0.96–0.98 presence). Rung 2 detects 6/9 scenarios. Only large effects tested (δ 0.6–0.8). |
| **P3-W14** | "GC-stratified permutation max-T restores false-positive control" | Supported on synthetic bimodal data only. Reported n = 10 (FWER 1/10, CI upper 0.445); the auditor's 40 extra reps gave 2/40. No real GC-mismatched corpus was tested. `stratified_perm=True` without strata silently runs unstratified. |
| **P3-W15** | "Full multi-megabase genome scans finish in seconds" | Holds only for curated 23–25-mask families (E. coli 4.1 s: 23 masks, 6,290 words). The library default (`max_span=12`, orders 2–5, E3) on E. coli is 306 masks, 192,150 words, **≈ 470 s** under heavy load (load average 55–115 on 24 cores). The default scan is likely minutes and has never been timed. Thread counts were not recorded. |
| **P3-W16** | "335 tests across four fresh-context review passes" | 335/335 confirmed. Only Pass 4 reviewed Phase 3, and it reviewed the pre-fix `d580345`; `906443a` was never re-reviewed (REVIEW_LOG resolution still `*(Pass 4 fix commit)*`). Passes 2–4 all used the same model family. |
| **P3-W17** | S11 caveat framed as "useful nuances rather than software bugs" | The CAAG output is a default-path false discovery (P3-C2), and GATC/RBFOX2 are non-recoveries (P3-C4). |

---

## 4. Tier 3: MINOR

**Reporting and diagnostics**
- No QQ plots anywhere, although the plan's S1 criterion names them. λ_GC (a median) cannot see the tails that drive FWER.
- Pooled S5 λ_GC is dominated by r = 4 (1312/1682 words). λ = 0 on δ₀ rows is meaningless. Mask-level T1 under `gc_cmh` is unstratified.
- S1 palindromic r = 2 T1 var/2df is 1.25–1.30, ungated. Both-strand Markov-1 r = 2 g2/df is 1.297 (about +3.6 SE).
- S10: n_perm of 100–150 is coarse near α; one decision sat at p = 0.0495.
- S8: "0.38 mean unintended peels/mask" is the worst mask (r = 5 both-strand), not the mean (r = 3 is 0.10).

**Design and power**
- S8: one seed per configuration. No self-overlapping, Markov/E3 or block-jackknife peeling coverage. `max_peel=16` never reached (deepest was 5). `peel_alpha=1e-4` gives the same FP removal with 13× fewer null peels.
- S9: the null control is uniform i.i.d. (0/20, upper bound 0.168 vs a 0.15 gate). A Markov null on (0,2,5) gave FWER 6/40. "Equal frequency" deviates by up to 5.8 % (about 5 MC SE). `irreducible_rung=3` is meaningless at r = 2.
- S7: "exact" assumes independent windows. Pure-leak estimates on real data have a noise floor (median falls from 0.011 to 0.0023 with N). The E1-only counts mix leak with ordinary disagreement between the tests (see the `e1_only_strict_p2_ge_005` suggestion).
- S6: lattice self-overlap check uses 60 reps and is not part of the status. The r = 6 variance check tests the simulator, not Damask.
- S5: `_quantile_bin_indices` is equal-width, not quantile (misnamed). On well-separated mixtures auto-k reproduces true strata trivially. Each S5 result is a single realisation.
- S11: four motif-informed gapped masks were added to the USS/DUS scans (top hits mostly come from generic masks, but this should be disclosed).

**Hygiene and reproducibility**
- S6's last key finding is hard-coded text. VALIDATION_SUMMARY §3 "Locked defaults" is hard-coded (`summarize_validation.py:122-133`) despite the "zero hard-coded metrics" header.
- Recommended defaults are not enforced in the library: `dedup_sequences=False`, `lowercase_policy="upper"`, and a fixed `n_strata`.
- Recorded runtimes could not be reproduced (S6: 1.9 s recorded vs 92 s re-run under load). Thread counts are unrecorded.
- Bare `python -m pytest` with the system interpreter fails the OMP thread-invariance test (subprocess path). Document the venv + `scripts/build.sh` route; the `.so` is untracked.

---

## 5. Verified correct (NOTE)

- **Fibres and Tarone:** exact fibre p and `p_min` match brute-force enumeration on 300 tables (Python and C++, max diff 8.7e-15, zero `p_min > p` violations). Tarone R/T is correct and strict-`<` ties are conservative. Implied-N delta-method formula is correct.
- **Leverage and palindromes:** the covariance B(BᵀM⁻¹B)⁻¹Bᵀ with support restriction is correct. `d_+(r)` = 6/12/45/117 is correct, and the `0.5·G²` halving matches.
- **Priors and nulls:** E3 order rule, transfer-matrix gap contraction, stationary start, 0.5 pseudocount, palindromic symmetrisation and E4 conditioning are correct. Strand-symmetric generators hold to < 1e-13. The 4^r null is exact for all S4 masks under Markov-1.
- **Variance scaling:** the CMH combination is correct. Block-jackknife weights and palindrome handling are correct. Segmental-duplication design effect is ≈ 4.0, matching the copy factor. The Kish factor is correct. The min-effect test is conservative.
- **Contrasts:** the Pass-4 max-T fix holds (obs/null agree to 7.7e-11). Label permutation moves whole sequences. Stratified permutation is exactly within-stratum. Westfall–Young + Phipson–Smyth is valid. Unstratified permutation failing under GC mismatch is a correct oracle-fail.
- **Peeling:** on exact noise-free tables, false positives go 201 → 0 with δ̂ error ≤ 3e-10.
- **Reproducibility:** all RNGs are seeded. S4/S6/S8 re-runs are bit-identical. No S1–S9 result is stale relative to `906443a` (the changed code paths are not exercised). The summary regenerates byte-identically, and every number in it matches the JSONs.
- **Biology:** USS/DUS recovery is significantly above chance, CTAG depletion is valid, and the RBFOX2 low-concentration diagnosis is independently confirmed from ENCODE TSVs.

---

## 6. Verdicts on the Phase 3 narrative claims

| Narrative paragraph | Verdict |
|---|---|
| Exact geometry and null calibration work as derived | **Partly.** Palindromic is supported. Leverage values are correct, but their necessity is not demonstrated. The Markov claim is overstated. Block-jackknife calibration is invalid and unreported (P3-C1). |
| Gapped shadows well-characterised; E3 default, E4 confirmation | **Overstated.** Order-cap and strand-mixture failures (P3-M2, P3-W4). E4 neither eliminates nor composes (P3-M6, P3-W5). |
| Full 4^r primary; exact 2^r for confirmation and Tarone | **Supported, with corrections.** The leak is generic, not "strong-bias only" or vertebrate-specific. Tarone's power gain is marginal. The sparse failure belongs to asymptotic E2, not Tarone (P3-C3). |
| Real-genome confounders: GC-CMH, block jackknife, soft-masking, dedup | **Partly.** Synthetic GC result holds, but the library implementation fails on long contigs (P3-M1). Block jackknife is anticonservative (P3-C1). Soft-masking does not neutralise. The dedup point holds qualitatively. |
| Peeling and contrasts behave cleanly | **Partly.** FP removal holds on identifiable cases, but alias ties produce false discoveries (P3-C2). The Rung-3 advantage holds by construction. Permutation control is shown on synthetic data only, and asymptotic C1 fails on a real null (P3-C3). |
| Real datasets confirm signal recovery | **Not supported**, except USS, DUS and CTAG (P3-C4). |
| "Scans finish in seconds" / "four fresh-context review passes" | **Overstated** (P3-W15, P3-W16). |

---

## 7. Recommended remediation order (before Phase 4 design lock)

1. **P3-C1:** t₍B−1₎ / Satterthwaite reference plus a minimum-B guard. Re-run the block-jackknife arms of S1 and S6.
2. **P3-C2:** tie and alias detection in peeling, NaN + flag for non-identifiable words, family-size exclusion, regression test on E. coli C.AG and the S8 AAT case. Re-evaluate the `max_peel` default.
3. **P3-M1, P3-M2:** GC-window chunking inside `gc_cmh`, and the strand-mixture E3 prior. Each is a small library change with an audit prototype or test recipe already written.
4. **P3-C3:** sparse-cell policy for E2. Make permutation (or a design-effect-corrected test) the default for real C1 contrasts. Re-run all 80 e5 units and ≥ 200 module-diverse e6 units.
5. **P3-M3:** rewrite every status gate as a pre-registered binomial upper bound that can FAIL. Re-run S1, S2, S7 and S10 with ≥ 200 reps where FWER is claimed.
6. **P3-C4:** rebuild S11 with chance-calibrated matching, a negative control, genuine promoter negatives and a high-concentration RBNS library (adapter-trimmed). Retract the unsupported claims.
7. Fix the `[WORDING]` items in VALIDATION_SUMMARY and the Phase 3 narrative. Derive §3 from JSON, or label it as editorial judgement.
8. Commission a fresh review pass on the fix commit with a reviewer outside the Pass 2–4 model family. Log it in `REVIEW_LOG.md`.

---

## 8. Scope and limitations of this audit

- **Not inspected by any agent:** the C++ kernel sources, which were exercised only through the parity tests and fibre brute-force; `ipf.py` internals; `counting.py` / `masks.py` beyond block planning; the C2 implementation body; and `_compute_rung2_p`. Each raw report lists its own inspected and not-inspected files.
- **Not re-run end to end:** S1, S3, S5, S7, S9, S10 and S11. Agents ran targeted probes instead (e.g. 17 e5 units, 40 extra S10 reps, the S7 N = 3k probe). The S2 re-run timed out under machine load.
- **Runtime figures in this audit are inflated:** load average was 55–115 on 24 cores while seven auditors ran concurrently.
- **Inference:** statements tagged [inference] (codon-usage explanations for CCAG/GATC; Pierce correspondence; Tarone conditioning on margins) rely on recalled literature and were not freshly verified.
- **Severity of P3-C3 was raised at synthesis:** the component findings were rated MAJOR by their auditors.
