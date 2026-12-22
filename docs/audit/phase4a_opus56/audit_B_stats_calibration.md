# Auditor B - stats.py / calibration.py (HEAD 2eb8c64), read-only
Everything under "Measured" was run here; intervals are 95% Clopper-Pearson. "Inferred" is code reading only.
Run scripts from /tmp/claude-1000/s/011430708240/scratchpad/B with PYTHONPATH handled in common.py, python = repo .venv, OMP_NUM_THREADS=1.

## Measured defects
B1 BLOCKING. min_effect_delta0>0 discards the block-jackknife t reference. pipeline.py:1053 -> calibration.py:1439 uses the normal tail.
  Pipeline null (tandem x4, r=4, 80 kb, Holm .05, 300 reps), delta0 = 0 / 1e-6 / 0.05  (e10_mineff.py):
  B=10  11/300 .037[.018,.065] / 198/300 .660[.603,.714] / 125/300 .417[.360,.475]
  B=20  18/300 .060[.036,.093] /  85/300 .283[.233,.338] /  42/300 .140[.103,.185]
  B=40  17/300 .057[.033,.089] /  47/300 .157[.117,.203] /  22/300 .073[.047,.109]
  Fix: pass df to minimum_effect_test and use the t tail.
B2 BLOCKING. rao_scott / block_size silently ignored for E4 and gc_cmh.
  stratified_q_cmh applies RS only if mode=="gc_cmh"; e4 and e4_gc_cmh return rs_scale=1. pipeline.py E4 and gc_cmh branches return raw test_mask_t1.
  Label is "rao_scott" for E4; words and mask p are bit-identical with rao_scott on/off (e4_silent.py). Tandem null: e4 p=8.8e-19, gc_cmh with RS p=0.14 on the same corpus.
  E4 Q_CMH with block_size, tandem null, 20 blocks: 299/300 rejected at .05 (e12).
B3 BLOCKING. gc_cmh RS skips strata with <2 blocks (their variance stays in Sigma but not in M), so scale is deflated.
  300 reps (e12): 7 one-sequence strata: 299/300 at .05, 298/300 at .01. 6 one-sequence strata + 1 of four: 226/300 .753[.701,.801].
B4 BLOCKING (conservative, and contaminates cal_scale used by decomposition). Block scores are not centred:
  calibration.py res_b = n_b - w_b*m; projection annihilates w_b*m, so sum_b u_b = u_stratum, not 0, yet c_w=1/(1-sum w^2) is applied.
  e5_center.py, 100 reps, iid null, 4 strata: 2/4/20 blocks per stratum -> mean scale 1.997/1.330/1.051 (= B/(B-1)); correctly centred .991/1.001/.997.
  With signal (15% mod-4 triplets): 15.9/5.9/1.79 vs 1.005/.997/1.003 centred. Rejection at 1e-3 was 1.0 either way in that strong-signal case.
  Null size with RS, GC sd .08, 16 strata, r=2: 2/300 .007[.001,.024] (without RS 16/300) (e11_gc.py).
B5 BLOCKING. E4 has no sparse guard: pipeline.py:938 covers only E2/E3, and min_stratum_count=16 is per 4^r-cell stratum.
  iid null, 300 reps (e6): mask (0,2,3,6), 20 kb (1.2 counts/cell/stratum): Q@.05 169/300 .563[.505,.620]; word FWER 79/300 .263[.214,.317]
  80 kb (4.9/cell): Q 37/300 .123[.088,.166]; FWER 23/300 .077[.049,.113].
  mask (0,2,5), 5 kb (1.2/cell): Q 52/300 .173; FWER 33/300 .110[.077,.151]. >=4.9/cell: Q .047, .060; FWER .040, .040.
  Fix: drop or guard strata by mean cell count, not by total 16.

## Measured simplifications
S1 One CMH core (e3_cmh.py, ~25 lines) returns word z and Q from the same (u, Sigma): R=B0 u, V=diag(B0 Sigma B0').
  Strata are GC bins, gap letters, or both. Compared with stratified_cmh_scan, e4_gap_stratified_scan and stratified_q_cmh in 3 modes, 7 masks, both strands, 4 seeds:
  max |dz| or relative |dQ| = 2.9e-11, same df, same NaN pattern. Compared under E2 only; E3 priors per stratum not compared.
  Those three functions are 131+162+279 = 572 lines.
S2 One block RS (e12_unified_rs.py): block score = sum over strata, centred once, 2nd-order scale, F(df_eff, df_eff*nu) reference.
  .05 / .01 over 300 reps: 7 single strata 13, 2; 6+1 8, 3; 5x2 23 (.077[.049,.113]), 5; 4x10 18, 4; e4 15, 2. Mean scale 3.75-3.87 (raw design effect about 3.8).
  Single-strand masks only.
S3 Tie guards are dead on data. d_H==1 exact-tie and loose-tie rules (stats.py): 0 firings in all simulated scans (e1: 8 scenarios x 5 configs, 34,400 tables) and E. coli.
  E. coli span<=8, r=2,3,4, E3, 63 masks: 63/63 output identical with both rules removed (476 peel steps; collinearity rule fired 14) (e8).
  Poisson ACGT+ACGA: 500/500 identical. They fire only on noise-free tables, where removal changes the ACGC/ACGG fixture (test_p3_audit_fixes.py:202): aliased NaN becomes two T2a depletions (delta -1). (e9)
S4 Score-only greedy peel (common.py simple_peel): argmax |z|, blank its collinear class, refit; no per-candidate IPF.
  Same peel set in 89-100% of simulated tables per scenario, 59/63 E. coli masks (mean Jaccard .964). E. coli 0.49 s vs 7.12 s in total.
  FWER/power about equal on single-strand and r=4; on palindromic r=3 it reported more false words than current (e.g. .136 vs .080, one motif, mu=200)
  probably because my prototype did not NaN the 8 permanently aliased rows as the current code does (cause not tested).
  Peeling itself is needed: unpeeled z with one motif at mu=200 gives P(any false word) .22-.72 vs .04-.08 peeled.
S5 PCG in _compute_m1_word_var buys nothing: E. coli r=4 .38 vs .37 s, r=5 4.40 vs 4.47 s; se differs by <=1.5e-11 (e9). Jitter fallback: 0 firings on the 63 E. coli masks.
S6 RS nu>=10 switch: replace with 2nd order + F always (e2, e7).
  B=4 tandem r=2/3/4 at .05: current .097/.082/.083, 2nd+F .047/.040/.035; at .001: .010/.007/.007 vs .001/.001/0 (1000 reps).
  B=20..100, r=2..5, all five e2 scenario files (500-2000 reps): current .027-.078, 2nd+F .024-.073, first-order chi2 .048-.106 (worst r=5 patchy).
  Sign-flip: similar for B>=20, cannot reject at B=4, .10 at r=5 patchy. No gain.
S7 Do NOT replace the jackknife t by one per-mask scale: one 800-bp repeat array, r=5, B=100: scalar FWER 142/600 .237[.203,.273], jk_t 36/600 .060[.042,.082].
S8 Unused outside tests: loo_ipf_e3_variance (149 lines; only a docstring mention in sandbox/run_s02), parametric_bootstrap_max_t (101 lines).
S9 Duplicates: _cell_deviance x3, _norm_two_sided_p x3, _g2_masked x2, _subset_corpus x3, two chunkers, three GC-stratum builders, chi2 tail x2.
  Winner selection in scan_mask_with_peeling is a max by (|G2|, |z|, delta>0, -code): p is monotone in |G2|.

## Checked and found correct
Raw T1, iid r=5: .0525 (2000 reps). rao_scott_scale_t1 is centred correctly and handles palindromic both-strand (patchy r=3,4 both: .034-.056).
Jackknife t word FWER .034-.065 over B=4..100 in tandem, patchy, one-array, iid. Holm-scale normal reference fails (up to 1.0 at B=4), so t is needed.
CMH and E4 palindromic pair covariance agree with the independent core. Null FWER of the peeled scan .029-.062.
Pooled RS does not fix GC heterogeneity (sd .08, r=2: 300/300); Q_CMH does (17/300).

## Inferred, not run
gc_cmh blocks are capped near gc_window_bp: 5-kb windows are separate sequences, so block_size=50000 gave ~10-kb (both-strand count) blocks (block sizes were observed in e5; the effect on size was not tested).
e4_gap_stratified_scan docstring says corpus.strata alone triggers GCxgap; code needs gc_strata_n>=2.
After peeling, words reuse pre-peel design effects. r=3 and r=5 palindromic both-strand contiguous masks have 8/32 and 32/512 rows permanently NaN (measured); a class-level p would recover them.

## Inspected
stats.py, calibration.py, priors.py in full; pipeline.py 130-160, 225-520, 640-1110; decomposition.py 88-135, 1980-2200; counting.py 51-145, 442-510; synth.py 1009-1180; types.py 152-197, 610-720;
proposal sections 4-6; AUDIT_LOG.md 1-110; parts of test_p3_audit_fixes.py, test_p4_wave0_hooks.py; grep of REVIEW_LOG.md.
## Not inspected
C++ sources, ipf.py, fibre.py, multiplicity.py, surrogates.py, contrasts.py (greps and helper heads only), rest of decomposition.py/pipeline.py, sandbox JSONs, most tests. Test suite not run.
