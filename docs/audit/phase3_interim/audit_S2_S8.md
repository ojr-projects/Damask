# Damask Phase 3 interim audit — S2 (gap shadows / E3 / E4 / Pierce) and S8 (orbit peeling)

Auditor: external read-only (Opus 5.5 subagent). Commit audited: `906443a` (main, clean tree, still clean after audit).
Pass criteria referenced: `docs/IMPLEMENTATION_PLAN.md` L206 (S2: "E2 rejects; E3 and E4 do not") and L212 (S8: "Hamming-neighbour false positives removed"; settle stopping alpha and max-peel-depth).

## Reproducibility
- `sandbox/run_s08_peeling.py`, run from a scratch copy with redirected output: **bit-identical** to the committed `sandbox/results/s08_peeling.json` once timings are stripped and floats rounded to 1e-9.
- S2 rerun: **not verified.** The scratch copy hit my 200 s timeout because other audit agents were loading the CPU, and no output was written. All S2 numbers below come from the committed JSON.
- Both `VALIDATION_SUMMARY.md` sections (S2 L31–35, S8 L71–76) match the JSON `key_findings` word for word. I re-derived every headline number from the raw JSON blocks and they agree.

---

## Findings

### S2

**[MAJOR] [BLOCKING] Default E3 is invalid on a strand-asymmetric Markov null in `strand_mode="both"` (the default). The cause is the implementation, not the method, and a cheap exact fix exists.**
- Evidence: `s02_gap_shadows.json → section_2a.regimes.markov2_both_asymmetric_caveat`. Mask {0,1,3}: E3 Holm rejection 1.00, λ_GC 909.5. E4: 1.00, λ_GC 961. Mask {0,2,4}: E3 1.00 (λ 214.8), E4 1.00 (λ 47.7). The driver keeps this regime out of the PASS logic (`run_s02_gap_shadows.py` L640, `is_null_for_e3_e4` L296).
- Defaults: `ScanConfig` has `explainer="E3"` and `strand_mode="both"` (`types.py` L602–603). The pipeline fits the E3 Markov chain to **pooled both-strand k-mer counts** (`pipeline.py` L691–700, then `priors.markov_prior_for_mask`). Both-strand data is a 50/50 mixture of the forward chain and its reverse complement. A mixture of chains is not itself a Markov-m chain, so the prior is misspecified.
- My check (`/tmp/claude-1000/s/873360028418/scratchpad/mixfix.py`, same chain and seeds as the driver, 10 reps):
  - Mixture-aware prior: `q_S^both = ½(q_S^fwd + τ·q_{mirror(S)}^fwd)`, with both terms fitted from single-strand k-mers.
  - {0,1,3}: rejection 1.00 → **0.00**, λ 933 → **0.57**.
  - {0,2,4}: rejection 1.00 → **0.10**, λ 208 → **0.89**.
- Why it matters:
  - Real genomes are strand-asymmetric locally: genes sit on both strands, and replication and transcription skew composition. Default scans will therefore report mixture-induced "gapped interactions".
  - The fix above handles the pure-chain case. Mixtures caused by gene orientation also affect single-strand scans, and need orientation stratification or a δ₀ floor.
  - The user narrative ("restore clean null calibration across … Markov backgrounds"; "E3 cleanly removes shadows") leaves this out. The VALIDATION_SUMMARY decision table only says "note strand-symmetry requirement".
- Fix: build the E3 prior in both-strand mode as the mirror/RC mixture of single-strand-fitted priors. Add the asymmetric regime to the PASS set. Re-run S1, S2 and S11.

**[MAJOR] [WORDING] "E3 cleanly removes shadows cast by contiguous Markov structure" only holds when the true Markov order is ≤ m = min(r−1, span−2). Most default masks are outside that range.**
- Evidence:
  - `markov2_single / 0,2` (excluded as `NOTNULL`): E2, E3 and E4 all reject at 1.00 (E3 λ_GC 4894).
  - The Markov-3 regime tests only r=4 masks (`run_s02` L226). The r≤3 cells that would fail were never run.
  - S1 (VALIDATION_SUMMARY L27) reports Markov-5 failing E3 at r=5, rejection 1.00.
  - 2C-ii: the {0,1,4}/{0,2,4} "leak" is the same effect (a Markov-3 chain against an m=2 prior), not something special to gapped motifs. An m=3 prior removes it (`E3_m3_span4` rejection 0.00).
- Defaults: `orders=(2,3,4,5)`, `max_span=12`. Every r=2 gapped mask gets m=1. On any genome with order ≥2 structure, all r=2 gapped masks will reject, and many r=3 gapped masks will too.
- This matches the proposal's definition (§4.5: "structure beyond contiguous words of order up to m+1"). The narrative still reads as a blanket guarantee.
- Fix: say "contiguous structure of order ≤ r". Report the E3 coverage order m in each word row. Recommend a higher-order sensitivity prior (m = span−2 for gapped masks), with the LOO correction, because its λ_GC was 0.51.

**[MAJOR] [WORDING] "E4 eliminates [gapped-motif shadows]" is overstated.**
- (a) A planted gapped ACxG on {0,1,3} casts a shadow onto **contiguous {0,1,2}**. E2, E3 and E4 all reject at 1.00 (λ 3.79, `sub_2c_i.planted_013_ACxG_lam1p5.by_mask."0,1,2"`). E4 on a contiguous mask is just E2, so no explainer removes this cross-mask shadow. It was left out of `key_findings`.
- (b) E4 null rejection on wider masks is 0.13 (2/15 reps) for both the planted and chain {0,2,4} cases. That is weak MC evidence, not "eliminated".
- (c) E4 cannot be used where the S5/S6 narrative says it is essential:
  - `pipeline.py` L633–644 raises an error for E4 combined with `gc_cmh`, `block_jackknife` or `rao_scott`.
  - E4 does no peeling (L733).
  - E4 is limited to span ≤ 8, while the default `max_span` is 12.
  - So "E4 as targeted strict confirmation" cannot be run with the layered real-genome defences.
- Fix: restate the claim. Add GC-stratified and block-jackknife E4 (CMH over gap×GC strata), or say E4 confirmation is uncalibrated against GC mixtures and repeats. Add cross-mask shadow attribution.

**[MAJOR] [WORDING] "Mildly conservative" understates the Pierce deflation, and the deflation is permanent.**
- Evidence (2B): E[G²_in]/E[G²_true] is 0.774 for {0,1,3}, 0.841 for {0,1,2,4}, 0.927 for {0,2}, and 0.970 for {0,2,4}. Deflation therefore ranges from 3% to 23% depending on the mask, not uniformly "17–23%".
- In 2A with the more skewed chain (α=0.7), E3 single-word λ_GC is 0.67–0.69 on markov1 {0,2} and markov2 {0,1,3}. Empirical per-word p<0.05 is 0.015–0.018 against 0.05 nominal. Pooled E3 Holm rejection over 15 null cells is 0.016 against 0.05; pooled E4 is 0.043.
- The ratio is O(1) and does not shrink as N grows: the prior and the table use the same data.
- Power cost (derived): with variance factor c=0.67, a calibrated test at a z≈4.9 genome-wide threshold would need only z≈4.0. That is roughly a 1.5× effective-sample-size loss for borderline words in the directions that deflate.
- Direction matches Pierce (1982) [inference: when an efficient estimator replaces the parameter, asymptotic variance does not increase]. "Matching Pierce's theory" is fair only qualitatively.
- `loo_ipf_e3_variance` is never called by the pipeline (grep finds no use). The recommendation "report LOO diagnostic" is therefore not implemented, and block-jackknife E3 uses a fixed q̂ (`pipeline.py` L805–816).
- Fix: rescale z per cell with var_loo/var_fixed (or run the jackknife with re-estimated priors), or at least emit the LOO ratio per mask.

**[MINOR] LOO-IPF diagnostic: computed validly, but evidence is thin.** Code (`calibration.py` L342–490): the jackknife influence uses (fixed q̂ vs re-estimated q^(−b)), 40 sequence blocks, all converged. It tracks MC closely: 0.778 vs 0.774, 0.830 vs 0.841, 0.979 vs 0.970, 0.898 vs 0.927. However, it uses only 5 LOO reps and 20 MC reps. The m1 {0,2} *true-prior* λ_GC of 1.25 (G²/df 1.06) shows how noisy these MC estimates are.

**[MINOR] S2 thresholds are lax and MC precision is low.** The calibration gate is `max ≤ 0.16` (≈3× nominal, `run_s02` L662) with 25 reps per cell (binomial SE ≈ 0.044). 2C uses 15 reps. Pooled rates (above) are the better evidence. Use a pooled binomial test with ≥100 reps.

**[MINOR] `mean_window_retention_frac = 0.5` for E4 on palindromic both-strand masks is a reporting artefact.** The CMH table emits only canonical-orbit rows (`calibration.py` ~L207: `sel = codes ≤ rc_perm`), so retention looks halved. No data is actually lost.

**[MINOR] The E3_m3_span4 comparator is vacuous on masks inside span 4.** It gives λ_GC = 0.0 and max|z| 0.1 on {0,1,2}/{0,1,3} in 2C-ii, because the prior contains the whole mask. Those rows should be dropped or flagged.

**[NOTE] Verified correct:**
- `markov_order_for_mask` = min(r−1, span−2).
- The forward-DP transfer-matrix contraction (gap axes summed out once they leave the m-window; trailing non-S axes dropped).
- Stationary π via the de Bruijn solve with power-iteration fallback.
- Pseudocount 0.5.
- Palindromic τ-symmetrisation.
- The driver's `exact_markov_marginal_for_mask` duplicates the library DP rather than checking it independently. The verifier-p1 brute-force DP test is cited in REVIEW_LOG; I did not re-run it.
- E4 conditional-independence logic is correct for Markov order ≤ span−1. Null generators are correct for single-strand and strand-symmetric regimes. The make_markov_chain symmetrisation asserts stationarity and RC invariance.

### S8

**[MAJOR] [BLOCKING] The PASS set leaves out the hard cases. In those cases peeling reports the wrong word with the wrong sign, and the true word is missed.**
- Evidence: `part1_gauge_symmetry_2v2_dH1_AAT`, λ=0.5 and 1.0, AAT planted (both strands).
  - Peeling picks orbit {ACT,AGT} with δ̂ = −0.49 / −0.94 (p = 3.6e-66 / 1.8e-236).
  - The planted AAT then gets δ̂ = 0, **p = 1.0, not rejected**.
- `part3_gauge…equal_dH1` (ACGT+ACGA equal): ACGC and ACGG are peeled at −0.74 and −0.94, and both planted words get p = 0.82.
- These rows are moved out of the PASS tallies (`run_s08` L265–268, L455–457). The key finding words this as "0 non-fibre FPs".
- My check (`/tmp/claude-1000/s/873360028418/scratchpad/gauge.py`): T2a |G²| is **exactly tied** (346.1381 vs −346.1381, etc.), and the representative peeling picks is a coin flip (4 of 8 seeds chose ACT).
- Prevalence: on odd-r palindromic masks in both-strand mode, every "centre-palindromic" word x…?…comp(x) is in a tied pair. That is 25% of words at r=3 and 6.25% at r=5. These are not rare edge cases.
- In single-strand mode, a 2-fold degenerate motif position (IUPAC W/S/R/Y) with near-equal enrichment hits the same gauge, decided by noise.
- This is the same mechanism as the S11 *E. coli* CTAG/CAAG tie.
- Fix: detect |G²| ties or near-ties within each 4-cell line and report them as alias groups. Use a deterministic convention (for example, prefer positive δ). Count these rows in the S8 FP/FN tallies.

**[MAJOR] [WORDING] "Recovers accurate effect sizes" is not shown, and in single-word cases peeling has no effect on δ̂.**
- Single-word rows: δ̂ is **identical ON vs OFF** in all 36 rows, so step-1 peeling does not change the estimate. Errors reach 0.46:
  - r5_pal_both_contig λ=1.5: δ̂ 1.037.
  - r3_gapped λ=1.5: δ̂ 1.921.
  - r3_contig λ=1.5: δ̂ 1.745.
- The biases are systematic: single-strand r=3 overestimates and palindromic both-strand underestimates. These come from a mismatch between the planting estimand and the log-linear estimand, which the median-based gate (<0.08) hides.
- Dual d_H=1 cases: step-1 words stay biased by about −0.3, because their δ̂ is never re-fitted after step 2:
  - ACGT 1.3 → 1.027.
  - Gapped ACGT 1.2 → 0.917.
  - Pal-both ACGA 0.9 → 0.551.
- Fix: after peeling, re-estimate all peeled δ̂ jointly in the final model (all peeled orbits blanked). Report the planted-vs-loglinear estimand explicitly. Restrict the accuracy claim to exact tables, where error is ≤ 3.2e-10.

**[MINOR] One replicate per configuration.** The "36 identifiable configurations" are 12 cases × 3 λ, with one seed each. "36/36 step 1" and "2 FPs" have no replication.
- Selection also leaves out: self-overlapping words (AAAA, ATAT), Markov backgrounds, E3 priors, the block-jackknife-gated pipeline path (`pipeline.py` L803–846), cross-mask shadows, and dense regimes.

**[MINOR] `peel_alpha`/`max_peel` defaults are not actually settled.**
- All three alphas give identical FP totals (2/2/2), because the planted z values are 10–62.
- The largest peel depth observed was 5, so `max_peel=16` was never exercised.
- The null peel count scales with 4^r: expect about 16 null peels per r=7 single-strand mask at 1e-3.
- The "0.38 mean unintended peels/mask" in the key finding is the *maximum* over masks (r5 both). r3 is 0.10 and r4 is 0.175.
- Consider a within-mask Bonferroni-scaled peel_alpha (α/#cells).

**[MINOR] The null FWER with peeling lacks an OFF baseline, and the post-selection check is only empirical.**
- Part 2 Holm FWER is 0.075 / 0.10 / 0.00 (n=40), identical across peel_alpha. That suggests no inflation, but r4-both at 0.10 has a 95% CI of about [0.03, 0.24].
- The sequential hypotheses are data-dependent: the step-k null is conditional on earlier peels. Validity is argued only empirically, on the i.i.d. global null. That is acceptable for an interim stage, but say so.

**[NOTE] Verified correct:**
- Exact noise-free tables: 201 FPs OFF → 0 ON, δ̂ error ≤ 3.2e-10.
- The large FP reduction in the curated set: 1282 → 2 single-word, 318 → 1 dual.
- Orbit blanking {a, rc(a)} in both-strand mode.
- The peeled-row overlay of pre-blank statistics.
- The p-values Holm uses are per-word T2a values.

---

## Narrative verdicts
- "E3 cleanly removes shadows cast by contiguous Markov structure": **overstated**. It holds only for order ≤ r and for single-strand or strand-symmetric data. Under the default both-strand mode with an asymmetric chain it fails completely.
- "Mildly conservative … matching Pierce": the **direction is right, the magnitude is understated** (up to 23% G² deflation, λ_GC as low as 0.65), and it is not corrected in the pipeline.
- "E4 eliminates them": **overstated**. Leakage is 0.13 on {0,2,4}; there is a contiguous-mask cross-shadow at 1.00; and E4 cannot be combined with GC-CMH or block-jackknife calibration.
- "E3 fast default / E4 confirmation": defensible as a speed trade-off only once the above limitations are stated.
- "Peeling eliminates virtually all neighbour spillover FPs and recovers accurate effect sizes": the **first half holds only on a curated set** that leaves out tied cases (25% of r=3 both-strand words). The **second half is not supported**.

## Files inspected
`sandbox/run_s02_gap_shadows.py`, `sandbox/run_s08_peeling.py`, `sandbox/results/s02_gap_shadows.json`, `sandbox/results/s08_peeling.json`, `sandbox/VALIDATION_SUMMARY.md`, `sandbox/summarize_validation.py` (grep), `src/damask/priors.py` (full), `src/damask/calibration.py` (L342–495, L849–990, L192–240 partial), `src/damask/stats.py` (L1044–1510), `src/damask/pipeline.py` (L167–186, L584–905), `src/damask/types.py` (ScanConfig, Corpus), `src/damask/synth.py` (`plant_word` header, `generate_markov` signature), `docs/IMPLEMENTATION_PLAN.md` L190–217, `source_data/sparse_kmer_lattice_tests_proposal.md` (§4.5 L118–140, grep for peeling), `docs/REVIEW_LOG.md` (grep).

## Files not inspected
`src/damask/ipf.py` (IPF convergence not audited here), `stats.py` outside L1044–1510 (T2b/Fisher internals, `_finalize_t2a_stats`), `src/damask/counting.py`, `masks.py`, `fibre.py`, `multiplicity.py` (Holm assumed correct), `contrasts.py`, C++ `src/cpp/*`, `tests/*`, other S-drivers and their JSONs.

## Scratch scripts
- `/tmp/claude-1000/s/873360028418/scratchpad/gauge.py`: exact-tie demonstration.
- `/tmp/claude-1000/s/873360028418/scratchpad/mixfix.py`: mixture-aware E3 prior fix.
- `/tmp/claude-1000/s/873360028418/scratchpad/s08.py`: S8 reproduction.
