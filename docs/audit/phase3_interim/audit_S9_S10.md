# External audit — Phase 3 S9 & S10 (Damask @ 906443a)

Auditor: Opus 5.5 subagent (read-only). Scope: S9 (equal-frequency differential interaction) and S10 (contrast calibration under composition mismatch, e5/e6 real nulls, K562 CTCF ChIP).
All re-analysis scripts/outputs live in `/tmp/claude-1000/s/873360028418/scratchpad/` (parity.py, chance.py, s9null.py, real_nulls.py, e5more.py, synth_more.py, *.log). No repo file was modified; no sandbox driver was run in place.

## Findings

### CRITICAL

**[CRITICAL] [BLOCKING] DMK-S9/S10-1 — "Damask recovers canonical motifs … CTCF ChIP-seq" is not supported by S10 Part 4; the PASS gate uses a near-chance "match" metric.**
- Evidence (`s10_contrast_calibration.json` → `part4_ctcf_chip_positive`):
  - `contig_r5_scan.n_top10_matching_ctcf_core = 0`. The top r=5 enriched words are TAATA, GTTGA, CAGCA, GGAGA, CTGCC, … None is a CTCF sub-word.
  - The headline "8/10 top r=2..4 match" comes from `_pattern_matches_consensus` (`run_s10_contrast_calibration.py:542-560`). It counts a word as matching if any placement of it fits anywhere in the 14-mer consensus or its reverse complement. The 8 "matches" are CG, GC, CGC, A..G, C....G, G....C, CT.G and AG.GG: mostly order-2 CpG/GC words.
  - I computed the chance match rate over all words for span ≤ 6 (chance.py). It is 55% at r=2, 21% at r=3, 6.6% at r=4 and 2.0% at r=5. The top-10 order mix is six r=2, two r=3 and two r=4, so about 3.9/10 matches are expected by chance alone. The GC-rich bias of the consensus pushes that higher.
  - The pass threshold `p4_ctcf_ok` (≥5/10, line 760) is therefore close to chance.
  - Several CTCF core sub-words are significant but with the wrong sign: CACCA δ=−0.44 (rung-3 p=1.3e-11, Holm-rejected), CCAG δ=−0.28, ACCA δ=−0.17 and GCCC δ=−0.12 (`ctcf_contig_r4_subwords`, `ctcf_contig_r5_subwords`).
  - 814 of 1,682 words are Holm-rejected in a GC-matched contrast. This mostly reflects CpG-island and repeat structure (top hit CG, rung-1 p=1.6e-27), not the CTCF motif.
- Why it matters: the coordinator narrative lists CTCF among datasets where Damask "recovers canonical contiguous and gapped motifs rapidly". For CTCF that claim is false. A Rung-3 top interaction conditions on all (r−1)-sub-word×label margins. Inside a long motif it can be negative or near zero, so ranked Rung-3 lists are not motif recovery.
- Fix:
  - Remove CTCF from the "recovers canonical motifs" claim. Report it as a negative or instructive result: CpG-dominated ranking, and core sub-words absorbed or sign-flipped at Rung 3.
  - Replace the match metric with a chance-calibrated one: a permutation or random-consensus baseline, or a requirement of r≥4 contiguous words with the correct sign.
  - Make S10 Part 4 CAVEAT, not PASS. Optionally add a Rung-1/Rung-2 view, or a CpG-stratified or peeled ranking, before any CTCF claim.

### MAJOR

**[MAJOR] [BLOCKING] DMK-S10-2 — On a real GC-matched null, asymptotic C1 + Holm fails FWER badly. This is not flagged, and the recommended default contradicts it.**
- Evidence:
  - JSON `part2_pf3d7_at_rich_null.c1_asymptotic`: λ_GC=2.01 (r=2: 2.99), 3 Holm rejections, min p_adj=3.5e-4, on a unit with `truth.null=True` and fg/bg GC of 12.9% vs 13.2%. GC is matched, so the cause is not GC mismatch. It is overdispersion: AT tandem repeats and overlap dependence.
  - S10 uses 1 of 80 available e5 units. I re-ran 17 units with the driver's own helpers (real_nulls.py, e5more.py). Asymptotic Holm had FWER 8/17 = 0.47, with λ_GC in 0.84–2.01 (median ≈1.27). GC-stratified permutation max-T (n_perm=100) had 2/17 = 0.12. Unstratified permutation max-T had 0/7.
  - The PASS logic (`run_s10…py:756-765`) only gates on permutation results, so the asymptotic failure never affects status.
  - `VALIDATION_SUMMARY.md:110` sets the policy as "Default C1 Rung 3 with GC-stratified sequence-label permutation max-T **when corpora differ in GC**". That implies asymptotic C1 is fine when GC is matched, which the e5 data refutes.
- Fix:
  - Flag asymptotic C1 as miscalibrated on real repeat-rich nulls in the summary and narrative.
  - Make permutation max-T (or a block-jackknife/Rao–Scott design-effect correction) the default for real-corpus C1, regardless of GC match.
  - Run the full 80-unit e5 set with n_perm ≥ 500.

**[MAJOR] [BLOCKING] DMK-S10-3 — The e6 "E. coli null screen" samples 10 replicates of one module (ArcA), not 10 units across the screen.**
- Evidence:
  - `run_s10…py:461-465`: `stride = len(all_units)//10 = 940`. Unit names are `s{000..099}__{94 modules}`, so `all_units[i*940]` is always `s{10i}__ArcA`. JSON `per_unit` confirms all 10 are `s0X0__ArcA` (n_fg=47, n_bg=1895).
  - The narrative "Holm FWER=1/10, perm 1/10" covers one module out of 94 modules × 100 screens = 9,400 units, and 10 units cannot resolve FWER at the 0.05 scale (95% CI for 1/10 is [0.003, 0.45]).
  - My re-run on 15 distinct modules (screen s000, real_nulls.py): Holm 0/15, stratified permutation 0/15, median λ_GC=1.10 (max 1.34). The E. coli conclusion probably survives, but the reported evidence does not show it.
- Fix: sample across modules, e.g. a random sample of ≥200 units seeded deterministically, or one per module × several screens. Report the FWER with a CI.

**[MAJOR] [WORDING] DMK-S9-4 — S9's "Rung-1 has almost no power" holds by construction, Rung-1 is a saturating presence test, and Rung 2 detects 6 of 9 scenarios.**
- Evidence:
  - (a) The generator (`synth.py:1398ff`) solves the background so that the target word's marginal frequency equals the foreground's. Any marginal-frequency test, window-count or presence-based, therefore has about nominal power. S9 demonstrates a definition; the informative parts are C1's power and its null calibration.
  - (b) Rung 1 is a per-sequence presence/absence Fisher test (`contrasts.py:360`, selected at line 1143 whenever presence counts are supplied). Presence saturates in long sequences: the mean presence is 0.957 / 0.984 in the r=2 scenarios. In the r4-both pipeline scan, order-2 words with huge real dinucleotide differences (Rung-2 p≈1e-290) show rung1_p = 1.0. The window-count Rung 1 (`_compute_rung1_window_p`) exists but is not reported.
  - (c) Rung 2, "differential beyond composition", has raw power 1.0 in 6 of 9 signal scenarios and Bonferroni power 1.0 in the same 6. Only r3_gapped_pos_both, r4_contig_pos_single and r4_gapped_pos_both are irreducible at Rung 3 alone. Composition-normalised incumbents such as HOMER's GC/autonormalisation [inference] are closer to Rung 2 than to Rung 1.
  - Status: PASS is justified by the stated criterion, "detected by C1, missed by Rung-1 Fisher".
- Fix: reword the narrative to "equal-frequency differential interactions are invisible to marginal (Rung-1) tests by construction; a composition-adjusted Rung-2 test catches 6/9; Rung 3 catches all 9 at the tested effect sizes". Also report the window-count Rung 1 alongside the presence Fisher.

**[MAJOR] [WORDING] DMK-S10-5 — S10 Part 1 calibration verdicts rest on 10 replicates with loose, partly post-hoc thresholds. C2 10× is predictably anti-conservative.**
- Evidence:
  - The thresholds are stratified FWER ≤ 0.15 and C2-10× FWER ≤ 0.20 (`run_s10…py:750-755`). The observed C2 value is exactly 0.20 (2/10), and the stratified values are 0.10 (1/10).
  - For theory: C2 treats q_bg as fixed, so the expected variance inflation is ≈1 + n_fg/n_bg = 1.10 [derived]. The observed λ_GC=1.15 is consistent with that, so C2 is approximately calibrated, not calibrated.
  - My 40 extra replicates (synth_more.py, seeds 50000+) support the stratified result: stratified permutation 2/40 = 0.05 (true strata) and 2/40 (GC-binned); C2 10× 2/40. Pooled over 50 replicates: stratified (true) 3/50, C2 4/50. The permutation method is fine. The JSON-level evidence is just too thin to show it.
- Fix:
  - Raise n_reps to ≥100, set the thresholds a priori (e.g. Clopper–Pearson upper bound ≤ 0.10), and report CIs.
  - Describe C2 as needing bg ≫ fg with a known (1 + n_fg/n_bg) inflation, or apply that correction.

### MINOR

- **[MINOR] [WORDING] DMK-S9-6 — the S9 null control is the trivially easy null and is underpowered.**
  - At δ=0 the generator yields fg = uniform i.i.d. and bg = uniform i.i.d. (p* = p0, so the composition shift is zero). Only the single target cell is tested, over 20 replicates: 0/20 has a 95% Clopper–Pearson upper bound of 0.168, and the threshold is ≤ 0.15 (line 370).
  - My stress null (s9null.py, 40 replicates, n=600×80) used fg i.i.d. uniform vs bg i.i.d. shifted (AT 0.35), or vs a sticky order-1 Markov background (diagonal 0.7); both have zero true Rung-3 difference at r≥3.
    - Mask (0,2,5) under the Markov background: per-word rejection rate 0.066, λ_GC 1.20, within-mask Bonferroni FWER 0.15 (6/40).
    - (0,1,2,3) and the i.i.d. shift are fine (λ 0.98–1.09).
  - This points to window-overlap overdispersion affecting the asymptotic test (consistent with DMK-S10-2).
  - Fix: add composition-shift and Markov-background nulls with family-level FWER and ≥200 replicates.
- **[MINOR] [WORDING] DMK-S9-7 — "equal frequency" is only approximate for the depletion scenarios.**
  - The docstring says the match is exact to machine precision (`synth.py:1421-1426`). Observed fg/bg ratios are 1.0576 for r2_gapped_neg_both (≈5 MC SE above 1) and 1.0459 for r3_gapped_neg_single (≈2.4 SE). Both negative-δ cases deviate in the same direction, which suggests the analytic `p_fwd = p0·exp(δ)` (plus the Hamming-1 heuristic) underestimates realised fg frequency. Rung-1 raw power there is 0.20 (4× nominal).
  - Fix: correct the docstring, or calibrate p* empirically for depletion.
- **[MINOR] [WORDING] DMK-S9-8 — power is shown at large effects only (δ = 0.6–0.8 log-fold, n = 500–800 sequences), with no power curve.** "Reliably detects" should be qualified to the tested regime, or a δ sweep added.
- **[MINOR] [WORDING] DMK-S9-9 — `irreducible_rung` labelling.** The label is set to 3 whenever rung3_p < 0.05, regardless of lower rungs (`contrasts.py:1172-1179`). For r=2, Rung 2 ≡ Rung 3, so "irreducible_rung=3" is vacuous for order-2 rows. This affects interpretation of `irreducible_rung_counts` in S9 pipeline scans and CTCF (1,240 rows with rung 3).
- **[MINOR] [BLOCKING-lite → WORDING] DMK-S10-10 — `stratified_perm=True` silently falls back to unstratified when `corpus.strata is None`** (`contrasts.py:1310`; `pipeline.py:930/1241`). The pipeline does not auto-compute GC strata for contrasts. The S10 driver builds strata through private `calibration._quantile_bin_indices`. Users following the "GC-stratified permutation" default will get unstratified permutation without warning, and S10 Part 1 shows unstratified FWER = 1.0 under GC mismatch. Fix: auto-bin GC (n_strata=8, consistent with S5) or raise/warn.
- **[MINOR] [WORDING] DMK-S10-11 — S10 is titled "under GC mismatch", but every real dataset is GC-matched.** Pf 12.9/13.2%, e6 ≈0.46/0.46, CTCF 57.8/57.8%. GC mismatch is tested only on an easy bimodal synthetic, where 2 quantile bins essentially recover the oracle strata. Continuous-GC contrasts and real mismatched pairs are untested. The narrative "GC-stratified permutation restores control when corpora differ in GC" therefore rests on synthetic data only.
- **[MINOR] DMK-S10-12 — permutation granularity.** n_perm = 100–150 gives a minimum Phipson–Smyth p of 0.0099 / 0.0066. Unit r19's rejection sits at exactly (4+1)/101 = 0.0495, and decisions near α are Monte Carlo-noisy. Use n_perm ≥ 1000 for reported real-data calls.

### NOTE (verified correct)

- **NOTE — obs/null max-T scale parity (Pass-4 fix) is confirmed.** I fed identity "permutations" (strata = labels) to `permutation_max_t_c1` and compared with the per-mask max of `_obs_t2b_stats`. Maximum relative difference was 7.7e-11 for strand=both (including palindromic masks) and 7.6e-11 for single (parity.py, 8 and 10 masks).
- **NOTE — sequence-level permutation preserves within-sequence dependence.** Per-sequence word histograms are multiplied by the permuted per-sequence fg indicator (`contrasts.py:1349-1356`), so overlap and repeats travel with their sequence.
- **NOTE — stratified permutation is genuinely within-stratum.** Per-stratum `rng.permuted` keeps exact per-stratum fg counts; single-label strata stay fixed (`contrasts.py:1310-1322`). A permutation of the pooled statistic within strata is an exact conditional test, so using the unstratified T2b as the observed statistic is valid.
- **NOTE — Westfall–Young.** It is single-step max-T with (count ≥ obs + 1)/(B + 1) p-values (`types.py:569-581`). This is valid and mildly conservative relative to step-down.
- **NOTE — label permutation as an oracle-fail.** Unstratified permutation max-T fails (FWER = 1.0) under GC mismatch, as expected: labels are not exchangeable there, so this is a correct oracle-fail demonstration. Unstratified C1 λ_GC splits into r=2 1.38 and r=3 31.0, which is correct behaviour: GC mixtures induce higher-order interactions in pooled tables.
- **NOTE — S9 generator for r ≥ 3.** The order-1 Markov background has zero top interaction on any mask, contiguous or gapped, because the chain marginal factorises pairwise.
- **NOTE — summary numbers match the JSON.** Every number in `VALIDATION_SUMMARY.md` lines 19-20 and 78-88 matches the JSON keys.
- **NOTE — S9 disclosure.** S9 key findings honestly print R1 p = 0.039 for A.C..G. `all_pipeline_rung1_missed_raw = false` is computed but not gated, and it is not mentioned in the narrative.

## Narrative claims — verdict
1. "Rung-3 reliably detects equal-frequency higher-order motifs where standard per-sequence Fisher tests have almost no power": **true but tautological/overstated** (DMK-S9-4, -6, -8). Rung 2 catches 6/9; effects are large.
2. "GC-stratified sequence-label permutation max-T restores false-positive control when fg/bg differ in GC": **supported on synthetic bimodal GC** (strengthened by my 40 extra reps: 0.05). Not tested on real GC-mismatched data. Omits that asymptotic C1 fails on real GC-matched AT-rich nulls (DMK-S10-2).
3. "CTCF ChIP-seq — Damask recovers canonical contiguous and gapped motifs rapidly": **not supported** (DMK-S9/S10-1).

## Files inspected
- sandbox/run_s09_equal_freq_contrast.py
- sandbox/run_s10_contrast_calibration.py
- sandbox/results/s09_equal_freq_contrast.json
- sandbox/results/s10_contrast_calibration.json
- sandbox/VALIDATION_SUMMARY.md (S9/S10 rows, lines 19-20 and 78-110)
- docs/IMPLEMENTATION_PLAN.md (lines 190-225)
- docs/DEV_DATA_CATALOG.md (e5/e6/chip rows)
- docs/REVIEW_LOG.md (pass 4 row)
- source_data/sparse_kmer_lattice_tests_proposal.md (§7.1 ladder, §8 S9/S10 rows)
- src/damask/contrasts.py (lines 222-440, 870-1000, 1140-1200, 1298-1590)
- src/damask/synth.py `generate_equal_freq_contrast`
- src/damask/multiplicity.py `westfall_young_max_t`
- src/damask/types.py `MaxTAccumulator`
- src/damask/pipeline.py (max_t path, lines 930-1260, partial)
- io.py (grep for lowercase policy only)
- e5/e6 unit truth.json files and a bg md5 check

## Files not inspected
- S1–S8 and S11 drivers and JSONs
- sandbox/summarize_validation.py
- calibration.py beyond the two private helpers used
- stats.py (`build_null_space_fisher`, `contrast_basis`)
- ipf.py
- C++ kernels (src/cpp)
- synth `_solve_bg_generator_equal_freq` and `_exact_planted_marginal_prob` internals
- contrasts `_compute_rung2_p` beyond its header
- T2a upgrade path (contrasts.py 997-1140)
- C2 implementation (`test_contrast_c2_prior`)
- tests/ (only grepped)
- docs/audit/AUDIT_LOG.md
