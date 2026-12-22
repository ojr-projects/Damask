# Audit D: pipeline, multiplicity, types, masks, counting, io (HEAD 2eb8c64)

## Data scenarios (all are nulls: no planted word)
- iid: uniform bases. rep: 40-bp segments copied Geometric(0.4) times WITHIN a sequence (inside one jackknife block).
- dup: whole sequences copied Geometric(0.4) times (copies fall in DIFFERENT blocks, so this breaks the jackknife's block-independence assumption by design).
- gc: per-sequence GC ~ N(.45,.08). gcrep: both. gcmis (C1): class GC means .40/.50. dupclass (C1): duplicate families confined to a class; labels are not exchangeable, so max-T is not expected to hold.
- Background: 200 x 1 kb, both strands, E3, max_span 6, orders 2-3, 370 words. Intervals are 95% Clopper-Pearson.
- In gc/gcrep a "false" word is a compositional artefact: the pooled table does have a non-zero interaction.

## Findings
1. BLOCKING. pipeline.py:646 calibration_mode="none", :649 rao_scott=False. Plan 4.0 locks jackknife and GC defaults, but only their parameters are defaults; the modes are off and nothing warns. See bg2/bg_fwer output.
2. BLOCKING. No mode handles GC heterogeneity plus within-sequence repeats (pipeline.py:680, 716-721 make them exclusive; proposal 2.3 G3 requires both). gcrep fails in all modes.
3. BLOCKING. pipeline.py:1051-1062 (and 1327-1338 for C2) with block_jackknife: minimum_effect_test (calibration.py:1398) uses N(0,1), discarding t_df. fewblocks: 24 x 8 kb.
4. BLOCKING. pipeline.py:952-961 sparse_policy="exact_e1" overwrites jackknife p-values with uncalibrated E1 p-values.
5. BLOCKING. Suppression hides strong words. Contrast pipeline.py:1609-1619 for every multiplicity mode; background :1088-1098 only under meinshausen. p_adj is left unchanged, so p_adj<=alpha with rejected=False. K_max=1 at r=2 (decomposition.py:1779-1782) makes three strong words "diffuse". Removal is after Holm/max-T, family size unchanged: it cannot raise FWER. It is not FDR-safe under bh (inferred, not run).
6. BLOCKING. decomposition.py:2078-2081: p_res_cal = max(p_mask_cal, same tail) = p_mask_cal under gc_cmh/E4. The post-peel residual is never tested there, so focal/multi_motif (leaf 4) cannot be reached.
7. BLOCKING. Gates: decomposition.py:1569 accepts None. g0, g7 hard-coded True; behrens_fisher_flag hard-coded False; split_sample_confirmed always None (1925-1937). g5 cannot be False because E1 skips decomposition (pipeline.py:794).
8. WORDING/bug. Silently ignored inputs: ScanConfig lowercase_policy, dedup_sequences, trim_5p, trim_3p (zero reads in src); decomposition under E1 (:794) and C2 (:1210-1364); rao_scott under E4/gc_cmh without decomposition (:700, :721; E4 is even labelled "rao_scott"); C1 ignores explainer, min_effect_delta0, min_expected_cell, sparse_policy, peel_alpha.
9. SIMPLIFY. Meinshausen gate (multiplicity.py:611) only removes rejections: words are already tested at alpha*w_m, which sums to alpha.
10. SIMPLIFY. Option space, duplicates, dead code: see output below.
Other: decomposition.py:1572 uses max_pi<=0.50, proposal 3.5 says 0.45. User masks= are not canonicalised (pipeline.py:180-186): S, mirror(S), S gives a family of 192 not 64 (conservative). max_t runs the permutation engine twice with decomposition (1537, 1548) and test_contrast_c1_mask up to 3 times per mask.

## Inspected
Read fully: pipeline.py, multiplicity.py, types.py, masks.py, counting.py, io.py, __init__.py; IMPLEMENTATION_PLAN 2.3, Phase 3, 4.0, 4.1; proposal 2.2-3.5.
Read in part: calibration.py (287-372, 528-945, 1114-1452), contrasts.py (807-1206, 1470-1778), decomposition.py (304-420, 569-627, 1388-2290), synth.py (1009-1110).
Not inspected: C++ kernels, stats.py, fibre.py, ipf.py, priors.py, surrogates.py bodies, rest of the partly read files, sandbox scripts, REVIEW_LOG and docs/audit contents. No real genomes were run.

## Repro
export OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/home/oliver/code/Damask/src
Scripts in this directory: bg_fwer.py KIND REPS SEED; c1_fwer.py KIND REPS SEED; special.py {fewblocks,exact_e1,level1,bgcards} REPS; wiring.py; probe.py; supp_rate.py; misc.py; callers.py; spyplug.py (pytest plugin).
Note: "exact_e1" uses 17 sequences x 40 bp, repeats of 10 bp, orders 2 and 4.

## Raw output
### bg_fwer
```
iid default(none) FWER 22/400=0.055 [0.035,0.082] mean false words 0.055 of 370
iid block_jackknife FWER 22/400=0.055 [0.035,0.082] mean false words 0.055 of 370
iid gc_cmh FWER 19/400=0.048 [0.029,0.073] mean false words 0.0475 of 370
iid meinshausen/none FWER 9/400=0.022 [0.010,0.042] mean false words 0.0225 of 370
iid order_holm/jk FWER 24/400=0.060 [0.039,0.088] mean false words 0.06 of 370
iid jk+delta0=1e-6 FWER 27/400=0.068 [0.045,0.097] mean false words 0.07 of 370
sec 79.7327868938446
gc default(none) FWER 400/400=1.000 [0.991,1.000] mean false words 15.8525 of 370
gc block_jackknife FWER 400/400=1.000 [0.991,1.000] mean false words 15.4475 of 370
gc gc_cmh FWER 18/400=0.045 [0.027,0.070] mean false words 0.045 of 370
gc meinshausen/none FWER 400/400=1.000 [0.991,1.000] mean false words 16.0675 of 370
gc order_holm/jk FWER 400/400=1.000 [0.991,1.000] mean false words 16.1725 of 370
gc jk+delta0=1e-6 FWER 400/400=1.000 [0.991,1.000] mean false words 15.3525 of 370
sec 130.15472722053528
dup default(none) FWER 400/400=1.000 [0.991,1.000] mean false words 12.1675 of 370
dup block_jackknife FWER 400/400=1.000 [0.991,1.000] mean false words 12.42 of 370
dup gc_cmh FWER 400/400=1.000 [0.991,1.000] mean false words 20.5825 of 370
dup meinshausen/none FWER 400/400=1.000 [0.991,1.000] mean false words 11.9175 of 370
dup order_holm/jk FWER 400/400=1.000 [0.991,1.000] mean false words 12.1075 of 370
dup jk+delta0=1e-6 FWER 400/400=1.000 [0.991,1.000] mean false words 13.5125 of 370
sec 148.86823177337646
gcdup default(none) FWER 400/400=1.000 [0.991,1.000] mean false words 25.065 of 370
gcdup block_jackknife FWER 400/400=1.000 [0.991,1.000] mean false words 24.5975 of 370
gcdup gc_cmh FWER 400/400=1.000 [0.991,1.000] mean false words 21.31 of 370
gcdup meinshausen/none FWER 400/400=1.000 [0.991,1.000] mean false words 24.78 of 370
gcdup order_holm/jk FWER 400/400=1.000 [0.991,1.000] mean false words 24.38 of 370
gcdup jk+delta0=1e-6 FWER 400/400=1.000 [0.991,1.000] mean false words 25.5725 of 370
sec 185.74689078330994
```
### bg2
```
fewblocks jk delta0=0.0 21/400=0.052 [0.033,0.079]
fewblocks jk delta0=1e-06 142/400=0.355 [0.308,0.404]
sec 35.371978759765625
exact_e1 iid mask_nan 14/200=0.070 [0.039,0.115]
exact_e1 iid exact_e1 5/200=0.025 [0.008,0.057]
exact_e1 rep mask_nan 13/200=0.065 [0.035,0.109]
exact_e1 rep exact_e1 132/200=0.660 [0.590,0.725]
sec 21.780625104904175
rep default(none) FWER 400/400=1.000 [0.991,1.000] mean false words 10.3225 of 370
rep block_jackknife FWER 21/400=0.052 [0.033,0.079] mean false words 0.055 of 370
rep gc_cmh FWER 400/400=1.000 [0.991,1.000] mean false words 17.1325 of 370
rep meinshausen/none FWER 400/400=1.000 [0.991,1.000] mean false words 9.9225 of 370
rep order_holm/jk FWER 17/400=0.043 [0.025,0.067] mean false words 0.0425 of 370
rep jk+delta0=1e-6 FWER 25/400=0.062 [0.041,0.091] mean false words 0.07 of 370
sec 110.42511916160583
gcrep default(none) FWER 400/400=1.000 [0.991,1.000] mean false words 23.7825 of 370
gcrep block_jackknife FWER 372/400=0.930 [0.900,0.953] mean false words 3.555 of 370
gcrep gc_cmh FWER 400/400=1.000 [0.991,1.000] mean false words 16.2 of 370
gcrep meinshausen/none FWER 400/400=1.000 [0.991,1.000] mean false words 23.4975 of 370
gcrep order_holm/jk FWER 394/400=0.985 [0.968,0.994] mean false words 6.0625 of 370
gcrep jk+delta0=1e-6 FWER 380/400=0.950 [0.924,0.969] mean false words 3.9425 of 370
sec 135.1080446243286
```
### c1_fwer
```
iid default(max_t) FWER 4/100=0.040 [0.011,0.099] mean false words 0.04 of 232
iid holm FWER 4/100=0.040 [0.011,0.099] mean false words 0.04 of 232
iid tarone FWER 4/100=0.040 [0.011,0.099] mean false words 0.04 of 232
sec 34.831969022750854
gcmis default(max_t) FWER 5/100=0.050 [0.016,0.113] mean false words 0.05 of 232
gcmis holm FWER 7/100=0.070 [0.029,0.139] mean false words 0.07 of 232
gcmis tarone FWER 7/100=0.070 [0.029,0.139] mean false words 0.07 of 232
sec 36.43936109542847
rep default(max_t) FWER 6/100=0.060 [0.022,0.126] mean false words 0.06 of 232
rep holm FWER 100/100=1.000 [0.964,1.000] mean false words 9.21 of 232
rep tarone FWER 100/100=1.000 [0.964,1.000] mean false words 9.21 of 232
sec 38.92072153091431
```
### cards
```
dupclass default(max_t) FWER 99/100=0.990 [0.946,1.000] mean false words 8.2 of 232
dupclass holm FWER 100/100=1.000 [0.964,1.000] mean false words 14.83 of 232
dupclass tarone FWER 100/100=1.000 [0.964,1.000] mean false words 14.83 of 232
sec 31.752384662628174
bgcards rep cards none 100/100=1.000 [0.964,1.000]
bgcards rep cards rao_scott 7/100=0.070 [0.029,0.139]
bgcards rep cards gc_cmh 100/100=1.000 [0.964,1.000]
bgcards rep cards gc_cmh+rs 7/100=0.070 [0.029,0.139]
bgcards gcrep cards none 100/100=1.000 [0.964,1.000]
bgcards gcrep cards rao_scott 98/100=0.980 [0.930,0.998]
bgcards gcrep cards gc_cmh 100/100=1.000 [0.964,1.000]
bgcards gcrep cards gc_cmh+rs 10/100=0.100 [0.049,0.176]
bgcards gc cards none 100/100=1.000 [0.964,1.000]
bgcards gc cards rao_scott 100/100=1.000 [0.964,1.000]
bgcards gc cards gc_cmh 9/100=0.090 [0.042,0.164]
bgcards gc cards gc_cmh+rs 9/100=0.090 [0.042,0.164]
sec 147.04217267036438
level1 iid C1 cards p_mask_adj<=.05 15/200=0.075 [0.043,0.121]
level1 iid C1 words 10/200=0.050 [0.024,0.090]
level1 rep C1 cards p_mask_adj<=.05 9/200=0.045 [0.021,0.084]
level1 rep C1 words 8/200=0.040 [0.017,0.077]
sec 163.6123561859131
```
### wiring
```
== config fields ignored by scan
identical p with mask/dedup/trim set: True
== rao_scott + E4 / gc_cmh
E4 none labels ['none', 'rao_scott'] rs_scale None same p True
E3 gc_cmh labels ['gc_cmh', 'gc_cmh'] rs_scale None same p True
== decomposition silently dropped
E1 cards None
C2 cards None
== strong words: regime and suppression
1 planted none holm unresolved k 1 f* 0.9 p_res==p_mask False planted p_adj [1.1e-36] rejected [ True]
1 planted none meinshausen unresolved k 1 f* 0.9 p_res==p_mask False planted p_adj [2.1e-36] rejected [ True]
1 planted block_jackknife holm unresolved k 1 f* 0.9 p_res==p_mask False planted p_adj [2.7e-29] rejected [ True]
1 planted block_jackknife meinshausen unresolved k 1 f* 0.9 p_res==p_mask False planted p_adj [2.7e-29] rejected [ True]
1 planted gc_cmh holm unresolved k 1 f* 0.88 p_res==p_mask True planted p_adj [9.3e-38] rejected [ True]
1 planted gc_cmh meinshausen unresolved k 1 f* 0.88 p_res==p_mask True planted p_adj [1.9e-37] rejected [ True]
2 planted none holm hybrid k 1 f* 0.53 p_res==p_mask False planted p_adj [4.9e-44 8.0e-35] rejected [ True  True]
2 planted none meinshausen hybrid k 1 f* 0.53 p_res==p_mask False planted p_adj [4.9e-44 7.6e-35] rejected [ True  True]
2 planted block_jackknife holm hybrid k 1 f* 0.53 p_res==p_mask False planted p_adj [4.6e-33 8.3e-28] rejected [ True  True]
2 planted block_jackknife meinshausen hybrid k 1 f* 0.53 p_res==p_mask False planted p_adj [4.6e-33 8.0e-28] rejected [ True  True]
2 planted gc_cmh holm hybrid k 1 f* 0.52 p_res==p_mask True planted p_adj [2.5e-45 3.1e-45] rejected [ True  True]
2 planted gc_cmh meinshausen hybrid k 1 f* 0.52 p_res==p_mask True planted p_adj [2.5e-45 3.0e-45] rejected [ True  True]
3 planted none holm diffuse k 1 f* 0.42 p_res==p_mask False planted p_adj [1.6e-31 4.5e-53 5.6e-40] rejected [ True  True  True]
3 planted none meinshausen diffuse k 1 f* 0.42 p_res==p_mask False planted p_adj [1.4e-31 4.5e-53 5.4e-40] rejected [False False False]
3 planted block_jackknife holm diffuse k 1 f* 0.41 p_res==p_mask False planted p_adj [6.9e-26 7.2e-35 3.7e-31] rejected [ True  True  True]
3 planted block_jackknife meinshausen diffuse k 1 f* 0.41 p_res==p_mask False planted p_adj [6.3e-26 7.2e-35 3.5e-31] rejected [False False False]
3 planted gc_cmh holm diffuse k 1 f* 0.4 p_res==p_mask True planted p_adj [5.5e-51 3.8e-53 2.1e-52] rejected [ True  True  True]
3 planted gc_cmh meinshausen diffuse k 1 f* 0.4 p_res==p_mask True planted p_adj [5.0e-51 3.8e-53 2.0e-52] rejected [False False False]
== contrast, same planted words in fg only
1 holm focal f* 0.97 p_adj [1.17e-35] rejected [ True]
1 max_t focal f* 0.97 p_adj [0.] rejected [ True]
2 holm hybrid f* 0.64 p_adj [4.55e-43 2.78e-57] rejected [ True  True]
2 max_t hybrid f* 0.63 p_adj [0. 0.] rejected [ True  True]
3 holm hybrid f* 0.51 p_adj [1.31e-45 1.80e-62 4.85e-44] rejected [ True  True  True]
3 max_t null f* 0.56 p_adj [0. 0. 0.] rejected [ True  True  True]
```
### probe
```
single planted word, background E2, r=2: p_res by seed
0 focal p_res 0.1142233354128435 g2 160.1 res 12.9
1 focal p_res 0.5316562858192617 g2 151.3 res 7.0
2 focal p_res 0.24959360403597824 g2 126.2 res 10.2
3 focal p_res 0.6672156356382533 g2 190.2 res 5.8
4 focal p_res 0.580660621270508 g2 179.6 res 6.6
5 focal p_res 0.9103396707469804 g2 209.0 res 3.4
three fg words, contrast max_t
0 1 focal g2 158.4 cal 0.92 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.004975124378109453
   unstratified perm G2 (rescaled) mean per mask [9.  9.5 9.1] max [30.4 25.6 29.1] accumulated max-z quantiles [0.9 2.4 3.6] WH obs [10.81478858]
   auto GC strata x label [(5, 5), (11, 8), (16, 16), (17, 27), (28, 22), (6, 10), (12, 5), (5, 7)]
0 3 diffuse g2 531.8 cal 5.08 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.009950248756218905
   unstratified perm G2 (rescaled) mean per mask [8.8 9.5 9. ] max [23.4 29.8 27.9] accumulated max-z quantiles [0.8 2.3 3.2] WH obs [8.20936567]
   auto GC strata x label [(9, 0), (16, 0), (23, 10), (29, 18), (6, 21), (14, 27), (3, 10), (0, 14)]
1 1 focal g2 170.7 cal 0.99 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.004975124378109453
1 3 diffuse g2 486.3 cal 4.23 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.004975124378109453
2 1 focal g2 199.8 cal 1.03 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.004975124378109453
2 3 diffuse g2 545.2 cal 5.35 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.009950248756218905
3 1 focal g2 184.4 cal 1.12 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.004975124378109453
3 3 diffuse g2 485.3 cal 3.63 df 9.0 p_mask_cal 0.004975124378109453 p_mask_adj 0.004975124378109453
```
### supp
```
C1 max_t 3 planted fg words, regimes {'diffuse': 19, 'null': 15, 'hybrid': 6}
all 3 rejected without decomposition 40/40=1.000 [0.912,1.000]
all 3 hidden once decomposition is on 19/40=0.475 [0.315,0.639] sec 5.392294883728027
```
### misc
```
gated rejects something ungated misses: 0 /2000; ungated rejects extra: 1435 /2000
holm/bh/tarone brute-force mismatches 0
all gates None/unevaluated -> diffuse ; empty dict -> diffuse
flag values seen over 15 background scans {'g0_hygiene': {True}, 'g1_min_effect': {False, True}, 'g2_rung3': {None}, 'g3_strat_jk': {None, True}, 'g4_e4_or_c10': {None, True}, 'g5_full_4r': {True}, 'g6_post_peel': {False, True}, 'g7_order_specific': {True}, 'g8_exchangeable': {False, True}, 'behrens_fisher_flag': {False}, 'split_sample_confirmed': {None}}
S, mirror(S), S -> family 192 vs 64
C1 p identical with explainer/delta0/min_expected_cell/sparse_policy/peel_alpha changed True
background enum/bool option combos 2880 accepted 2040 raise 840 (x2 decomposition on/off)
FULL DEFAULT ScanConfig, iid false words 0 family 191790 masks 306 sec 7.9
FULL DEFAULT ScanConfig, rep false words 759 family 191682 masks 306 sec 157.5
```
### callers
```
file,name,lines,public,src_refs,tests,sandbox,reach_from_pipeline
__init__.py,core_available,3,True,0,1,0,False
__init__.py,core_info,12,True,0,1,4,False
calibration.py,loo_ipf_e3_variance,149,True,0,4,1,False
calibration.py,parametric_bootstrap_max_t,101,True,0,6,0,False
contrasts.py,e4_gap_stratified_contrast_c1,133,True,0,2,0,False
contrasts.py,check_behrens_fisher_dispersion,68,True,0,3,0,False
counting.py,count_contiguous_kmer_blocks,72,True,0,10,1,False
decomposition.py,excess_spectrum_and_phase_contrast,100,True,0,2,0,False
fibre.py,exact_fibre_1d,97,True,0,45,0,False
io.py,_build_lut,17,False,2,0,0,False
io.py,encode_sequence,23,True,1,6,0,False
io.py,_coerce_optional_1d,22,False,3,0,0,False
io.py,_validate_trim,7,False,2,0,0,False
io.py,corpus_from_sequences,110,True,1,51,21,False
io.py,_is_gzip_file,4,False,1,0,0,False
io.py,_open_text_maybe_gz,4,False,1,0,0,False
io.py,_detect_format,15,False,1,0,0,False
io.py,_parse_fasta,32,False,1,0,0,False
io.py,_parse_fastq,43,False,1,0,0,False
io.py,_parse_plain,15,False,1,0,0,False
io.py,_read_single_file,17,False,1,0,0,False
io.py,load_corpus,43,True,0,7,22,False
ipf.py,g2_statistic,29,False,0,30,0,False
masks.py,tuple_to_word_code,8,False,0,15,0,False
masks.py,word_code_to_str,3,False,0,1,13,False
masks.py,str_to_word_code,8,False,1,99,37,False
masks.py,format_sparse_word,7,False,0,1,17,False
masks.py,family_size,22,False,0,7,0,False
multiplicity.py,exploration_summary,68,True,0,7,0,False
pipeline.py,run_background_scan,480,True,0,50,30,True
pipeline.py,run_contrast_scan,508,True,0,21,17,True
surrogates.py,_check_pos_int,7,False,10,0,0,False
surrogates.py,_valid_runs,18,False,2,0,0,False
surrogates.py,_copy_meta,16,False,7,0,0,False
surrogates.py,_pack_chunks_to_corpus,36,False,6,0,0,False
surrogates.py,_sample_block_markov,150,False,1,0,0,False
surrogates.py,generate_local_block_markov_surrogate,40,True,0,7,0,False
surrogates.py,_shuffle_dinuc_segment,96,False,1,0,0,False
surrogates.py,generate_dinucleotide_shuffle,29,True,0,2,0,False
surrogates.py,codon_junction_dinuc_counts,18,True,1,4,0,False
surrogates.py,_shuffle_codons_seq,224,False,1,0,0,False
surrogates.py,generate_synonymous_codon_shuffle,41,True,0,3,0,False
surrogates.py,generate_importance_resampled_spike_in,88,True,0,2,0,False
surrogates.py,_stratified_half_split,32,False,2,0,0,False
surrogates.py,split_corpus_halves,83,True,0,2,0,False
surrogates.py,_roc_auc_rank,9,False,3,0,0,False
surrogates.py,_write_fasta_subset,7,False,3,0,0,False
surrogates.py,_stratified_kfold,11,False,1,0,0,False
surrogates.py,_run_lsgkm_oof,88,False,2,0,0,False
surrogates.py,lsgkm_two_sample_test,125,True,0,4,0,False
synth.py,_validate_counts_and_strand,11,False,7,0,0,False
synth.py,_normalize_probs_4,10,False,1,0,0,False
synth.py,_cdf_thresholds_4,12,False,1,0,0,False
synth.py,_sample_bases_iid,15,False,3,0,0,False
synth.py,_build_fixed_length_corpus,23,False,9,0,0,False
synth.py,_compute_stationary_markov,73,False,3,0,2,False
synth.py,_prepare_transition_cdfs,13,False,2,0,0,False
synth.py,_sample_initial_states,14,False,2,0,0,False
synth.py,_run_markov_scalar_tail,27,False,2,0,0,False
synth.py,_sample_markov_fixed_length,63,False,2,0,0,False
synth.py,_sample_markov_variable_lengths,69,False,1,0,0,False
synth.py,generate_iid,16,False,2,66,32,False
synth.py,generate_markov,64,False,2,26,16,False
synth.py,shuffle_markov_empirical,84,False,0,5,0,False
synth.py,_sample_stationary_renewal_starts,46,False,1,0,0,False
synth.py,_exact_planted_marginal_prob,102,False,2,2,0,False
synth.py,plant_word,133,False,1,17,12,False
synth.py,planted_table_expected,26,False,0,4,3,False
synth.py,generate_cpg_depleted,45,False,0,4,1,False
synth.py,generate_codon_structured,33,False,0,4,1,False
synth.py,generate_gc_mixture,63,False,0,14,4,False
synth.py,generate_with_repeats,104,False,0,15,3,False
synth.py,_markov1_mask_prob,26,False,2,0,0,False
synth.py,_sinkhorn_doubly_stochastic,8,False,1,0,0,False
synth.py,_build_markov1_target_for_word,31,False,1,0,0,False
synth.py,_solve_bg_generator_equal_freq,142,False,1,0,0,False
synth.py,generate_equal_freq_contrast,152,False,0,17,2,False
unreachable lines per file {'__init__.py': 15, 'calibration.py': 250, 'contrasts.py': 201, 'counting.py': 72, 'decomposition.py': 100, 'fibre.py': 97, 'io.py': 352, 'ipf.py': 29, 'masks.py': 48, 'multiplicity.py': 68, 'pipeline.py': 0, 'surrogates.py': 1118, 'synth.py': 1405} 3755

DUP helper names
_norm_two_sided_p [('calibration.py', 3), ('decomposition.py', 4), ('stats.py', 3)]
_cell_deviance [('calibration.py', 14), ('stats.py', 18)]
_g2_masked [('contrasts.py', 27), ('stats.py', 28)]
_subset_corpus [('contrasts.py', 48), ('pipeline.py', 44)]
_validate_alpha [('multiplicity.py', 7), ('pipeline.py', 7)]
identical bodies [[('calibration.py', '_norm_two_sided_p'), ('stats.py', '_norm_two_sided_p')], [('calibration.py', '_cell_deviance'), ('decomposition.py', '_cell_deviance_array'), ('stats.py', '_cell_deviance')], [('multiplicity.py', '_validate_alpha'), ('pipeline.py', '_validate_alpha')]]
```
### spy
```
background distinct combos 28
(('E1', 'none', False, 'holm', 'mask_nan', 'both', False, False), 3)
(('E1', 'none', False, 'holm', 'mask_nan', 'single', False, False), 2)
(('E1', 'none', False, 'tarone', 'mask_nan', 'single', False, False), 2)
(('E2', 'block_jackknife', False, 'holm', 'mask_nan', 'single', False, False), 2)
(('E2', 'block_jackknife', True, 'holm', 'mask_nan', 'single', False, False), 1)
(('E2', 'block_jackknife', True, 'holm', 'mask_nan', 'single', False, True), 1)
(('E2', 'gc_cmh', False, 'holm', 'mask_nan', 'both', False, False), 1)
(('E2', 'gc_cmh', False, 'holm', 'mask_nan', 'both', False, True), 1)
(('E2', 'gc_cmh', False, 'holm', 'mask_nan', 'single', False, False), 1)
(('E2', 'gc_cmh', False, 'holm', 'mask_nan', 'single', False, True), 1)
(('E2', 'none', False, 'bh', 'mask_nan', 'single', False, False), 1)
(('E2', 'none', False, 'holm', 'mask_nan', 'both', False, False), 3)
(('E2', 'none', False, 'holm', 'mask_nan', 'single', False, False), 10)
(('E2', 'none', False, 'holm', 'mask_nan', 'single', False, True), 1)
(('E2', 'none', False, 'holm', 'mask_nan', 'single', True, False), 1)
(('E2', 'none', False, 'meinshausen', 'mask_nan', 'single', False, False), 1)
(('E2', 'none', False, 'meinshausen', 'mask_nan', 'single', False, True), 2)
(('E2', 'none', False, 'order_holm', 'mask_nan', 'single', False, False), 1)
(('E2', 'none', False, 'tarone', 'mask_nan', 'single', False, False), 1)
(('E3', 'gc_cmh', False, 'holm', 'mask_nan', 'both', False, False), 1)
(('E3', 'none', False, 'holm', 'mask_nan', 'both', False, False), 10)
(('E3', 'none', False, 'holm', 'mask_nan', 'both', False, True), 1)
(('E3', 'none', False, 'holm', 'mask_nan', 'single', False, False), 4)
(('E3', 'none', False, 'holm', 'mask_nan', 'single', False, True), 1)
(('E4', 'gc_cmh', False, 'holm', 'mask_nan', 'single', False, False), 2)
(('E4', 'none', False, 'holm', 'mask_nan', 'both', False, False), 1)
(('E4', 'none', False, 'holm', 'mask_nan', 'single', False, False), 3)
(('E4', 'none', False, 'holm', 'mask_nan', 'single', False, True), 1)
contrast distinct 9
(('C1', 'bh', False), 1)
(('C1', 'holm', False), 1)
(('C1', 'max_t', False), 3)
(('C1', 'max_t', True), 2)
(('C1', 'order_holm', False), 1)
(('C1', 'tarone', False), 1)
(('C1', None, False), 2)
(('C2', 'holm', False), 1)
(('C2', None, False), 4)
```
