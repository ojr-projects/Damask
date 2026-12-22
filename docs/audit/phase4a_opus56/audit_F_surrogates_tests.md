# Audit F: surrogates, Phase 4A test rigor, mutation check (HEAD 2eb8c64, read-only)

All numbers below were run in the scratch copy `base/` (import path of damask and _core asserted) unless marked INFERRED.
Raw outputs: *.out next to this file. Environment: `. ./env.sh`.

## Findings
### BLOCKING
1. decomposition.py:2078-2081. When an omnibus result is supplied (pipeline.py:981-1000: every gc_cmh or E4 scan),
   p_res_cal is recomputed from the PRE-peel omnibus G2. The post-peel residual is never tested, so leaf 4 (focal, multi_motif)
   is unreachable once the omnibus rejects. s5 part A: planted CTAG, f1=.92-.95, `focal` under none/block_jackknife 3/3,
   `unresolved` under gc_cmh 3/3 with p_res = p_mask. s8: gapped spike under E4 `unresolved` 3/3.
   Mutant M16 (p_res_cal := 0 on this path) survives the full suite.
   Fix: run stratified_q_cmh with the post-peel blank mask, or Rao-Scott/plain T1 on post_state; delete the max() expression.
2. surrogates.py:236-239 with 0.5 pseudocount per cell. Shrinks to UNIFORM. At 5 kb, order 5 has 4.88 obs/context, 0.61 params/obs,
   29% uniform weight. s1: GC .250 -> .273 (m=4), .324 (m=5); 59-nt reads GC .30 -> .37/.44/.48/.50 (m=2..5).
   s1: iid DNA vs own surrogate on {0,1}: G2/df 27.5 (m=4), 123 (m=5), `diffuse` 6/6 each at GC .25; m=5 GC .38: 5/6 diffuse.
   GC .50: no failure (hence unseen). The order>8 branch (unused by the plan) already centres on p1; the used branch does not.
   10-mer overlap with source .062 vs .043 for independent sequence at m=5: it over-smooths, it does not memorise.
   Fix tested (s9_fix.py `backoff`): back off to the order m-1 estimate; one sampler for all orders; GC exact to .001, G2/df .3-.7
   (iid and Markov-2 truths, m=3..5; ~.5 expected because the surrogate is fitted to the comparison corpus).
3. surrogates.py:889. Spike-in resamples WITH replacement. eps=0: 36% of sequences lost; vs an independent background
   chi2 rejects .575 and the label permutation .592 at .05 (G2/df 1.48; iid control .050/.075); vs its own source G2/df .50, 0 rejections.
   Nominal eps is not the realised tilt (default strand "both"): `sum` realises 2x eps (.02 -> .040-.043);
   `mean` realises about eps*2/L_windows (L=1000, eps=5 -> .005). At `sum` eps=.1, L=1000 only 51/3000 unique sequences remain.
   Fix: weighted sampling without replacement (Gumbel top-k) from one half, other half as background; report realised eps. (Fix INFERRED, not run.)
4. surrogates.py:1232-1238 lsgkm default `scores` permutation is anti-conservative: null P(p<=.05)=.113, P(p<=.01)=.043 (300 reps, 30/class).
   4x duplicated sequences, random founder labels: AUC 1.000, rejection 1.000 (40 reps) -> folds are not grouped by duplicate.
   Unscorable short sequences give AUC=NaN and the MINIMUM p (0.1 at n_perm=9), since NaN >= NaN is False (3/3).
   Fix tested: one held-out half + Mann-Whitney: .053 / .010 (300 reps). Dedupe first, raise on NaN.
5. Gates are fail-open (decomposition.py:1569 `is not False`; flags initialised True/None at 1925-1937).
   The contrast pipeline passes no admissibility overrides (pipeline.py:1573-1586), so G3, G4 and the Behrens-Fisher flag never fire.
   s5 part B: the exact #12 arm-A design through run_contrast_scan is `diffuse` 5/5. Test #12 passes because it hand-feeds g4 (test file :939).
   s5 part C: 4x tandem foreground has ratio 3.99, direct flag True, card flag False.
6. Oracle #16 tests tandem repeats inside a sequence, not duplicated families. s12, 300 reps, g2_mask_z permutation at .05:
   iid .027, tandem .103, 4x duplicates across sequences 1.000 with the flag raised in 10.7%. The test limit is .20.
   Fix: permute at family/cluster level or require dedup; assert that case.
7. G8 swallows focal hits: s5 part E, single planted CTAG, orders 2-4: all three r=3 masks `compositional_domain` in 4/4 seeds
   (f_kmax >= .97, k=1-2) because CV(eps)<=.25 is treated as proof of composition (decomposition.py:619, applied at 1557) before the focal leaf.
   {0,1} is `diffuse` in the 2/4 seeds where G8 did not fire (K_max=1 at r=2). Fix: test focal/multi_motif before G8, or drop the CV rule and keep cumulants.
8. Second-order Rao-Scott does not hold level with one dominant direction (s7): per-mask rejection at .0025 is .0117 (B=64, 6000 reps),
   .0203 (B=24, 3000 reps); implied 20-mask FWER .21 and .34 vs .05. Isotropic control .0023. At .05: .062 / .073.
   An F(df_eff,B-1) reference is partial (.0062/.0043) and far too conservative when isotropic, so it is not a drop-in fix.
9. Minimum effect is a point-estimate cut: p_min_effect is computed and never used (decomposition.py:1551; spec G1 requires the test).
   At eps = delta0 = .03 the gate passes 55% (200 reps); p_min_effect<=.05 in 3.5%. Fix: use p_min_effect <= alpha_m; removes delta0_implied (1735).

### Test rigor
Seeds: 24 alternative seed streams (conftest maps default_rng(s) -> default_rng([s,offset])). All 24 runs fail at least one of the 18.

| # | pass/24 | spec match / remarks |
|---|---|---|
| 1 | 24 | deterministic; matches |
| 2 | 24 | matches; power part uses stats functions directly |
| 3 | 12 | 11 fails: naive word power not < .40 |
| 4 | 24 | deterministic; planted sizes chosen to land in [.50,.70) |
| 5 | 23 | S10 e5 AT-rich null named in spec is absent; runs the pipeline |
| 6 | 24 | kappa loop re-implements the formula in the test and never calls the library z (so M01 survives) |
| 7 | 7 | 16 fails: planted G2 falls below its own 32 precondition |
| 8 | 24 | naive arm is hand-fed classify_mask_regime (tautological) |
| 9 | 11 | 9 naive arm, 3 post-peel abs(z)<2 on three axes, 1 regime |
| 10 | 24 | deterministic; helper level |
| 11 | 13 | 9 fails are Damask's OWN second-order RS FWER > .20; 2 are p>.01 |
| 12 | 8 | 10 naive arm, 6 Damask arm; hand-fed G4; arm B "null" uses GC .70 vs .30 classes, no noisy labels |
| 13 | 24 | deterministic; point estimate only |
| 14 | 21 | 2 precondition, 1 regime |
| 15 | 24 | end to end; good |
| 16 | 23 | wrong duplication model (finding 6); limit .20 |
| 17 | 20 | 4 fails: IUPAC recovery .60-.75 < .80 |
| 18 | 13 | 11 fails: naive arm emits no word |
test_p4_wave0_hooks::test_permutation_max_t_c1_g2_mask_z...: 21/24. test_decomposition, test_surrogates: 24/24 (lsgkm live test excluded).
End-to-end pipeline use: #5, #11B, #15, #18 only.
Fix: assert rates over seeds, with preconditions set by exact expected counts.

Mutation check (mut.py, 26 mutants). The three P4 files first; survivors then ran the remaining suite.
`test_bench_kernels_quick_smoke` fails in the unmutated copy too (bench/ not copied) and is ignored.
TEN survive the full suite: M01 kappa=1 in Rao projections; M03 kappa=1 relational; M07 pre-peel T1 as block-calibrated residual;
M13 no order/mask FWER weight; M14 no calibrated peel gate; M15 post-peel rank-1; M16 omnibus residual p := 0; M20 kappa=1 in BF studentiser;
M21 kappa=1 in E4 contrast CMH; M25 joint alpha split ignored.
M11, M12 (min effect, downsampling) are killed only by the hand-fed leaf test; M09, M10 (G8 halves) only by the helper unit test.
Caught by P4: M02 M04 M05 M06 M08 M09 M10 M11 M12 M17 M18 M19 M24 M26. Caught only by older tests: M22, M23.

## SIMPLIFY (line savings are estimates)
S1 Block Markov: single back-off sampler replaces order-0, <=8 and >8 branches (surrogates.py:185-333): ~-105. Add `block_bp=None` = pooled
   fit and drop synth.shuffle_markov_empirical (523-607; used only by tests): ~-80. Pooling is what 59-nt reads need.
S2 lsgkm: single hold-out + Mann-Whitney; drop k-fold, OOF, both permutation modes, hand AUC (1030-1267): ~-150. Remove the hard-coded home path (1151).
S3 Codon shuffle: drop the greedy repair (~680-745) and use 20000 steps: ~-65. s11: exact at 100/300/1000 codons 1.000/.975/.925 vs greedy .975/.900/.850, <=25 ms.
S4 One Corpus.take / Corpus.chunk replaces _copy_meta, _pack_chunks_to_corpus, contrasts._subset_corpus (117), calibration._subset_corpus_by_seq_indices (642),
   _chunk_corpus_for_gc (667), _chunk_corpus_to_window (730) and most of split_corpus_halves: ~-200 (INFERRED).
S5 Stationary solver exists twice (synth.py:165-237, priors.py:37-96): ~-65. fit_markov_chain/use_stationary only needed in priors.
S6 ipf.py: no src caller reads log_potentials or disconnected; union-find (142-204), potentials plumbing, rank special cases n_zero 1/2: ~-90. Tests need edits.
S7 Spike-in: drop `mean`/`sum` choice: ~-10.
Droppable before 4B: none of the named controls without losing a CS item, except that the dinucleotide shuffle is close to block Markov-1 (CS3 names it explicitly).

## Correct
- Dinucleotide shuffle: exact counts 300/300; uniform over all Eulerian paths in 4 enumerated cases (10-20 paths, chi2 p .11-.83). No illegal outputs.
- Codon shuffle: protein and codon counts preserved in every case (320 shuffles asserted); plain mode uniform (5 cases, p .22-.57).
  Junction mode is NOT uniform (chi2/df 9-114) but relative frequencies stay .41-1.48; one 9-codon case missed the target 15.9%. It stops at first hit. WORDING: say so.
- N positions, offsets, labels preserved by the block surrogate (existing test, read). Block edges are negligible (one restart per 5 kb; INFERRED).
- Low orders m=1,2 calibrated: #12 M2 surrogate rejects .043 at .05 (300 reps).
- Split halves: no window crosses halves. But 4x duplicate families straddle both halves 87.8%: dedupe or group first (IMPORTANT for DC-A7).
- lsgkm missing binary: available=False, p NaN, no raise.

## Caveats
s8's E4 rejection rate (0/300) is not used: that script gave the generator and surrogate the same seed.
lsgkm at 100/class was started and timed out; only 30/class (and 40/class duplicates) are reported. `retrain` mode calibration not measured.
Fixes 1, 3, 5, 6, 7, 9 are proposed, not tested.

## Inspected
surrogates.py (all); test_p4_diffuse_oracle_fail.py (all); test_surrogates.py (all); decomposition.py 50-93, 422-627, 1523-2290 and parts of 304-350, 1090-1135;
pipeline.py 975-1125, 1565-1632; contrasts.py 1303-1321, 1700-1940, 2020-2158; calibration.py 575-640, 1295-1320; ipf.py 142-420, 597-748; priors.py 37-166, 270-370;
synth.py 165-240, 523-612; proposal 2.3, 6, 7.2; IMPLEMENTATION_PLAN 4.1 (part).
## Not inspected
Bodies of test_decomposition.py and test_p4_wave0_hooks.py (names and mutation behaviour only); rest of synth.py, ipf.py 420-597, priors.py 176-269; REVIEW_LOG Pass 6 (keyword search only);
C++ source; stats.py, counting.py, multiplicity.py, fibre.py, io.py; any real data; 4^r x K contrasts beyond K=2.

## Repro
cd here; . ./env.sh; $PY <script>. s1_markov s2_shuf s3_spike s4_lsgkm s5_pipe s7_rs s8_t12 s9_fix s10_ls s11_greedy s12_dup; seeds: SEED_OFFSET=n pytest in base/; `$PY mut.py 2`; s6_lines.sh maps failures to lines.

## Mutant results
M02_whiten_kappa1 | P4 killed by 1 ['test_lowdin_whiten_wh_scores_background_and_contrast[True]'] |  | 1 failed, 50 passed in 14.09s
M01_rao_kappa1 | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 13.97s
M04_fpeel_no_debias | P4 killed by 2 ['test_14_low_snr_spike_debiased_f_peel_star', 'test_compute_f_peel_star_oracle14'] |  | 2 failed, 49 passed in 13.25s
M03_relational_kappa1 | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 13.86s
M05_bg_res_uses_prepeel_G2 | P4 killed by 6 ['test_01_single_word_spike_r4_r5_pre_peel_hamming_shadow_trap', 'test_08_odd_r_palindromic_alias_focal_spike_background_and_contrast', 'test_09_pre_peel_focal_to_template_leakage_ctag_r4', 'test_14_low_snr_spike_debiased_f_peel_star', 'test_decompose_background_focal_vs_diffuse_and_fwer', 'test_decompose_background_odd_r_palindromic_alias_oracle8'] |  | 6 failed, 45 passed in 12.68s
M06_c1_res_uses_prepeel_G2 | P4 killed by 1 ['test_08_odd_r_palindromic_alias_focal_spike_background_and_contrast'] |  | 1 failed, 50 passed in 12.83s
M08_disable_G8 | P4 killed by 1 ['test_15_local_subblock_gc_domains_g8_compositional_domain'] |  | 1 failed, 50 passed in 12.88s
M07_block_res_uses_prepeel_T1 | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 12.99s
M09_G8_no_CV_branch | P4 killed by 1 ['test_check_g8_exchangeability'] |  | 1 failed, 50 passed in 12.96s
M10_G8_no_cumulant | P4 killed by 1 ['test_check_g8_exchangeability'] |  | 1 failed, 50 passed in 13.31s
M11_no_min_effect | P4 killed by 1 ['test_classify_mask_regime_all_8_leaves'] |  | 1 failed, 50 passed in 13.24s
M12_no_downsampling | P4 killed by 1 ['test_classify_mask_regime_all_8_leaves'] |  | 1 failed, 50 passed in 16.38s
M13_no_order_fwer | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 15.93s
M14_no_calibrated_peel_gate | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 15.37s
M15_rank1_postpeel | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 14.21s
M16_omnibus_pres_const0 | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 14.63s
M17_WH_drop_chat | P4 killed by 1 ['test_16_unequal_dispersion_behrens_fisher_flag_and_perm_level'] |  | 1 failed, 50 passed in 13.95s
M18_BF_no_studentise | P4 killed by 1 ['test_16_unequal_dispersion_behrens_fisher_flag_and_perm_level'] |  | 1 failed, 50 passed in 12.96s
M19_BF_swap_weights | P4 killed by 1 ['test_16_unequal_dispersion_behrens_fisher_flag_and_perm_level'] |  | 1 failed, 50 passed in 13.36s
M20_BF_kappa1 | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 13.41s
M21_E4c1_kappa1 | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 13.38s
M23_RS_unbias_factor1 | P4 killed by 0 NONE | full-suite killed:test_wishart_safe_b50_d243_order1_and_auto_unbiased,(bench artefact),test_oracle_fail_wishart_rao_scott | 51 passed in 13.51s
M22_RS_no_pal_half | P4 killed by 0 NONE | full-suite killed:test_palindromic_both_strand_scale_near_unity[positions0-6],test_palindromic_both_strand_scale_near_unity[positions1-12],(bench artefact) | 51 passed in 14.08s
M24_QCMH_kappa1 | P4 killed by 1 ['test_11_anisotropic_block_overdispersion_and_multicontig_gc_cmh'] |  | 1 failed, 50 passed in 12.74s
M25_fwer_split_ignored | P4 killed by 0 NONE | full-suite killed:(bench artefact) | 51 passed in 12.88s
M26_gates_ignored | P4 killed by 2 ['test_12_real_vs_1mer_shuffle_and_untrimmed_adapter_hygiene', 'test_classify_mask_regime_all_8_leaves'] |  | 2 failed, 49 passed in 13.00s
done
