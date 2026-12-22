# Audit A: decomposition.py / MaskDecompositionCard (HEAD 2eb8c64), Opus 5.6

Simulator: multinomial tables, GC 0.5 or 0.36, N=200k loci (background) or 100k per class (contrast), signal scaled so the
top-order non-centrality (ncp) is 30/100/300/1000/3000. Development 13,034 cards; fresh-seed check in `held/`.
324 development cards whose generator could not reach the requested ncp (boundary tables) are excluded from a2.out accuracies.
"mix" = SW parity 40% + word 60% of ncp; "iso" = Gaussian coefficients on the whole top-order space.
Truth labels are the auditor's: word=focal, two=multi_motif, mix=hybrid, SW/WC/iso/WWWW=diffuse, null=null.

## BLOCKING
B1. `omnibus_result` path never tests the post-peel residual (decomposition.py:2078-2081): p_res_cal = max(p_mask, chi2.sf(INITIAL g2/c)).
    The pipeline takes this path for calibration_mode="gc_cmh" and explainer="E4" (pipeline.py:981-1024). Any significant omnibus therefore
    has a "significant residual". Focal word, ncp 1000, r=3 and r=4, 40 tables each: 39/40 focal without it, 0/40 with the same omnibus passed
    in (80/80 unresolved). Through run_background_scan (motif4, 3 corpora): r=3 9/9 and r=4 3/3 non-null masks unresolved under gc_cmh, against
    focal/multi_motif under "none". f* also divides an unstratified peel trace by a stratified g2. (h_misc.py, pipe.py)
B2. G8 CV rule (612-619, 1634-1675). eps CV <= .25 has no sampling basis, and equal effect across masks is what one motif longer than the mask makes.
    One planted 6-mer, i.i.d. uniform background: 18/18 r=3 and 30/30 r=4 cards = compositional_domain. ~15-bp GC domains, r=2: 12/18 cards = diffuse.
    Truly equal eps, 10 masks, df 81: flagged .069 at ncp 20, 1.0 at ncp 100. Two masks with eps ratio 1.6: always flagged.
    Alternative tried (>=3 rejected masks, majority with SW_all share >=.5, common sign): 0/36 motif scans, 12/12 GC-domain r=2 scans; CV rule 12/36 and 9/12.
    (g8.py, g8alt.py)
B3. eps_rms (222) = sqrt((G2/c - df)/N). Under overdispersion c, E[G2]=c df+N eps^2, so the estimate is eps/sqrt(c).
    True .1: c=1 .1006, c=2 .0704, c=4 .0497, c=8 .0352; (G2-c df)/N gives .0995-.1006. The proposal's G1 formula has the same error.
    Palindromic both-strand: G2 is halved but N (2125, 2224) counts both strands: .0709 (r=2), .0703 (r=4), contrast r=3 .1009 vs .1414 expected.
    Fix: N_eff = N/c, halved for palindromic both-strand; the ncx2 non-centrality needs the same N_eff.
B4. Hybrid/diffuse depends on N. fk uses peels up to K_max, so more reads give more peels. r=4 WC_stack: P(diffuse) .80 at ncp 30, 0/80 at 300, 1000, 3000.
    r=4 iso .86 at ncp 30, 0/80, 0/80, .04. fk>=.70 with a significant residual goes to unresolved: all 1,878 unresolved cards.
    mix at ncp>=300 (background, a2.out): unresolved 475/755, hybrid 205/755.
B5. Minimum effect is a point comparison (1551, 1921); p_min_effect (1974) is computed and never read by the tree. At true eps=delta0=.03 the gate passes
    .497, the ncx2 test .043 (n=400). Default delta0 = 0.0 (types.py:733), so the gate does nothing by default. The spec gives .03 as an example for genomes.

## WORDING / smaller defects
W1. After any peel, _restrict_basis_to_active (171-189) returns an arbitrary SVD rotation, so n_eff_wh and wh_max_z are not in WH coordinates.
    mix, ncp 3000, 8 peels: SW_all z = 27.4, wh_max_z = 7.5; N_eff on the card 35.4, 20-30 in random rotations of the same space.
W2. g0_hygiene and g7 are hard-coded True, behrens_fisher_flag hard-coded False, split_sample None; None counts as a pass (1569). Cards do not show G0..G8 were checked.
W3. phase contrast is not 3-bp specific: smooth lag decay with no periodicity gives p=.002 (one constructed example). No caller in src/.
W4. geometry_concentration falls with family size under the null: .68 at 5 masks, .085 at 100. It is a within-family share.
W5. contrast cards do not pass pre_m0 (2237-2265), so rank-1 is fitted post-peel: SW subtype degenerate_iupac 36% (contrast) vs 97% (background), ncp>=300.
W6. K_max is 1 at r=2 (1782), so two words cannot be multi_motif there (0/390 at ncp>=300, background + contrast). The spec says max(2, d//3).

## Ablation
Regime label uses: p_mask, eps_rms, downsampling_stable, g8 flag (and g0-g7 flags), p_res_cal, f1, fk, k_peeled. Subtype only: rank1_var_frac, pos_peakedness, n_eff_wh, df_eff, top_phys_p_adj, top_phys_r2.
top_phys_axis/top_phys_z feed only the G8 cumulant branch. No label or pipeline decision reads: p_min_effect, epsilon_rms_ci, amari_order_kl, g2_rung3_over_rung2,
n_aliased_peels, alias_flag, g2_res_kmax, k_max_used, n_eff_wh_ci, n_eff_cell, pred_best_word_share, wh_max_z, wh_max_p_adj, relational_sector_p, global_epistasis_r2, geometry_concentration.
- fk == 1-(G2_res-df_res)/(G2_0-df_0), max difference 3e-16 over non-aliased omnibus-significant cards at c=1.
- downsampling check has no information of its own: delta0>0 equals eps>delta0 in 540/540 grid points; delta0=0 equals chi2.sf(df+ncp/16)<=.05 in 135/135 (body replicated in stats_chk.py).
Minimal tree: null if p_mask>a; residual n.s. -> focal (k=1) / multi_motif (k>=2); residual sig -> diffuse if f1<.5 else hybrid. (min-effect p and G8 in front, not exercised here: delta0=0, single masks.)
Accuracy, Wilson 95% CI:
| set | current | minimal |
|---|---|---|
| dev background, all ncp | .615 [.605,.625] | .797 [.789,.806] |
| dev contrast, all ncp | .632 [.617,.647] | .777 [.763,.789] |
| fresh seeds background, all | .620 [.608,.633] | .797 [.786,.808] |
| fresh seeds background, ncp>=300 | .611 [.594,.628] | .865 [.853,.876] |
| fresh seeds contrast, all | .601 [.581,.621] | .790 [.773,.806] |
Paired on fresh seeds: background minimal-only right 1025, current-only 51; contrast 465 vs 20.
Cut f1 at .4/.5/.6 on fresh background: .778/.797/.791. Balanced accuracy .803/.788/.752 (current .665).
The .5 cut favours the 60/40 mix by construction; hybrid recall is .43-.81 over that range. The minimal rule never says unresolved, so it always commits.
Near the old cuts: 26% of residual-significant cards lie within .1 of .5, 28% within .1 of .7.
Subtype: one statistic (largest debiased share among pre-peel WH axes and the WC/ID/GU/stack/CpG templates, cut .5) .968 [.959,.975] vs .761 background, .957 vs .462 contrast (fresh seeds).
 Weak spot: iso cards at contrast ncp 30-100 (dev), .674 new vs .761 current.
Removal estimate, not implemented: about 750 of 2290 source lines (downsampling 68, N_eff 83+39, rank-1 120, V4 100, phase 100, most of the ncx2 CI 77, G8 rewrite ~60, card glue ~90) plus their fields and tests.
 Keep amari_order_decomposition as a stand-alone function: the proposal's CS2 needs it.

## Checked and found correct
- Null size at .05, no peeling. Palindromic r=4 (n=1500, se .0056): templates .049-.053, V4 .051, WH scan .053. Single strand r=2,3 (n=600) and r=4 (n=300): .033-.068.
- ||z_sym||^2 equals chi2_score_adj on every null table tested. Amari top term x 2N equals G2 to 1.4e-11.
- N_eff estimator on ideal z~N(mu,1): median near truth, CI coverage .93-1.00 where reported, NaN on 4000/4000 null draws; mostly NaN for iso at ncp 100.
- Null tables: 257/268 background and 110/116 contrast labelled null at alpha .05. Permutation phase p level .054 (n=2000).
- V4 rejects for words, iso, SW and WC alike at ncp 300 (60/60 each): valid as a test, no use for telling regimes apart.

## Inspected
decomposition.py (all); types.py MaskCountTable, DecompositionConfig, MaskDecompositionCard; stats.py 1267-1597; contrasts.py 1779-2039; pipeline.py 641-669, 975-1125, 1540-1632;
calibration.py 1114-1138; proposal v0.2; REVIEW_LOG.md (lines cut at 1200 characters); test_p4_diffuse_oracle_fail.py 1-420 in full, a short preview after that; test_decomposition.py preview only.
## Not inspected
Rest of those files, surrogates.py, multiplicity.py, ipf.py, masks.py, C++ kernels, docs/audit/, Carbon and Fable reviews.
Not simulated: block_tables (Rao-Scott/jackknife) path, permutation-calibrated contrasts, E3 priors, real genomes. The test suite was not run.

## Scripts (this directory)
common.py confusion.py analyse.py a2.py h_misc.py stats_chk.py pal.py pipe.py g8.py g8alt.py phase.py cpal.py; outputs analyse.out, a2.out, held/a2.out.
Run with PYTHONPATH=/home/oliver/code/Damask/src OMP_NUM_THREADS=1 /home/oliver/code/Damask/.venv/bin/python <script>.
confusion.py arguments: bg|contrast, reps, orders, seed. Dev: bg 40 2,3,4 11; bg 14 5 13; contrast 25 2,3 12; contrast 8 4 14. Fresh: bg 25 2,3,4 901; contrast 12 2,3,4 902; bg 8 5 903.
