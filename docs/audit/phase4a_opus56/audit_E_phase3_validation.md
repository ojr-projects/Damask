# Damask Phase 3 validation-suite audit (HEAD 2eb8c64) - part E

Repo not modified. Drivers were copied to E/repo/sandbox with output paths redirected and run at HEAD, OMP=1.

## 1. Which gate fails, and why
P5 = chance a method with true error exactly 5% passes that gate (gates.py; exact binomial). Joint values assume independence.

| Exp | Failing gate | Observed | P5 | Class |
|---|---|---|---|---|
| S1 FAIL | 1b_markov_bj_t_pooled_fwer_cp (run_s01:1552; def :78) | 24/250 = .096 | .985 | (a) real, but only for the raw API without the sparse guard |
| S5 FAIL | pooled hi<=.15 (n=50, passes only k<=2) and long_contig_fixed_ok (run_s05:1055-1098) | 5/50; r=2 lambda 1.66; 2/10 | .54 and .91 per 10-rep arm; about .41 joint | (a) real r=2 defect, plus (b) |
| S6 FAIL | r4_contiguous_single T1-RS hi<=.10 (run_s06:785-797) | 20/300, hi .1011 | .881 for one test; 12 such tests plus two .677 segdup gates: about .10 joint | (b) |
| S8 FAIL | self_overlap_and_markov_e3 (run_s08:893,939), requires <=5 FPs | 202 | n/a | (c) planting artefact. NOT the null FWER 21/300, whose gate PASSES |
| S9 CAVEAT | iid perm hi<=.12 (run_s09:640-647) | 18/200 = .090 | .11 at the correct union rate .0975 | gate bug: two masks each tested at 5%, union never corrected |
| S10 FAIL | oracle_fails_ok (run_s10:1189-1195) | part1b unstratified arms .05 and .02, required >=.80 | n/a | (d) the "broken" arm is a true null |
| S10 (verdicts) | matched C1 9/100, e5 4/80 not PASS | | six null gates: about .06 joint | (b); 9/100 alone has not been separated from 5% |
| S11 CAVEAT | hard-coded: best possible result is CAVEAT (run_s11:870-874) | | 0 | by design |

## 2. Experiments
### S1 block jackknife (bj.py; same 10 chains, new seeds; global Holm FWER)
| Layout | reps | t | t, E>=5 | t, E>=20 | Normal | sign-flip max-T, E>=5 | median-deff scalar + Normal, E>=5 | nominal, E>=5 |
|---|---|---|---|---|---|---|---|---|
| 40 x 5 kb | 2000 | .090 | .050 | .047 | .305 | .055 | .056 | .059 |
| 160 x 5 kb | 1000 | .078 | .053 | .049 | .112 | .052 | .060 | .061 |
| 160 x 1.25 kb | 1000 | .089 | .045 | .039 | .133 | .048 | .042 | .042 |
| 40 x 20 kb | 1000 | .070 | .047 | .046 | .295 | .049 | .053 | .055 |
| 20 x 10 kb | 1000 | .073 | .050 | .050 | .648 | .051 | .049 | .050 |
95% CI: 180/2000 [.078,.103]; 100/2000 [.041,.060].
Obs/exp at p<1e-4 by expected count (40 x 5 kb): E 0-2: 23; 2-5: 22; 5-10: 3.6; 10-20: 1.8; 20-40: 0.9; >160: 0.93.
Root cause: skewed, near-empty cells. Not B, not df, not block correlation. More blocks do not fix it (.078, .089). The guard costs about 1% of the family (2617 -> 2585 words).
The pipeline already masks E<5 after the jackknife (pipeline.py:932-965, types.py:630). calibration.block_jackknife_variance does not. So the default pipeline path is protected by reading; I did not run the pipeline BJ path end to end.
max(deff,1)+t is far too conservative (3/2000). Sign-flip offers no gain.
Segdup null (seg.py, S6 generator, 400 mask-reps, no E guard): naive 399, t 25 (.063), one median scalar per mask 19 (.048). Uniform 4x duplication only; localised repeats not tested.

### S5 gc_cmh (gc.py, gc_small.py, gc_skew.py)
| Design | N | reps | K | window | r=2 mean z2 | r=2 FWER | all-order FWER |
|---|---|---|---|---|---|---|---|
| S5 linspace, isochores aligned to windows | 2 Mb | 150 | 8 | 5k | 1.64 | .30 | .053 |
| same | 2 Mb | 150 | 16 | 5k | 1.00 | .04 | .047 |
| same | 20 Mb | 15 | 8 | 5k | 7.8 | 1.00 | (r=2 only) |
| same | 20 Mb | 15 | 16 | 5k | 0.97 | .00 | (r=2 only) |
| random GC, unaligned 20 kb isochores | 2 Mb | 100 | 8 | 5k | 22.9 | 1.00 | 1.00 |
| same | 2 Mb | 100 | 32 | 5k | 17.0 | 1.00 | 1.00 |
| same | 2 Mb | 100 | 32 | 2k | 3.0 | .68 | .21 |
| same | 2 Mb | 25 | 8 / 32 | 500 | 1.12 / 1.32 | .04 / .16 | (r=2 only) |
| same | 2 Mb | 25 | 8 / 32 | 200 | 3.2 / 6.7 | .88 / 1.00 | (r=2 only) |
| same | 20 Mb | 10 | 8 / 32 / 64 | 5k | 226 / 164 / 161 | 1.00 | (r=2 only) |
| skewed GC (.25+.5 Beta(1,4)), unaligned | 2 Mb | 40 | 8 | 5k | 3.8 | .83 | .40 |
| same | 20 Mb | 6 | 8 | 5k | 29 | 1.00 | 1.00 |
| homogeneous | 2 Mb | 100 | 8 | 5k | 1.02 | .07 | .05 |
r=3 and r=4: mean z2 .97-1.04 and order FWER 0-.07 in every design where run, including skewed 20 Mb (only 6 reps).
Two causes: (i) in the S5 design, 10 GC levels fall into 8 bins, so some bins mix two levels; K=16 fixes that. (ii) Windows that straddle a GC boundary; no K fixes that, and the S5 design hides it because 20 kb segments align exactly with 5 kb windows. Bias grows with N.
No window size was robust. Simplest honest fix: do not claim calibrated r=2 inference under gc_cmh (report as descriptive, or test against a minimum effect); keep r>=3.

### S8 (mk.py, 40 reps, single strand, a different Markov-2 chain from the driver)
Plant ACxG in sequence: FPs 1893 -> 189 with peeling, all 40 reps affected. Plant the same word directly in the count table: 1565 -> 2, 2 reps affected. Peeling works; overwriting bases breaks the Markov background at neighbouring offsets, so those words are truly non-null.
Null FWER 21/300 = .070 [.044,.105]: compatible with 5%; not rerun with more reps.

### S9 (s9.py, 500 new reps)
| Null | union asym (as gated) | joint Bonferroni asym | union perm | joint perm max-T |
|---|---|---|---|---|
| composition shift | .080 | .040 | .064 | .048 |
| sticky Markov-1 | .156 | .088 | .086 | .048 |
Joint permutation is calibrated. Sticky asymptotic inflation is real (within-sequence dependence), and permutation handles it.

### S10 part 1b (beta.py)
Beta(5,3) v Beta(3,5) have equal GC variance, so the Rung-3 difference is nil: noncentrality 0.00 on 9 df (r=2), 2.10 on 27 df (r=3). The stratified PASS there is therefore vacuous. Beta(5,3) v Beta(30,50) gives 290 on 9 df at r=2, a usable oracle.

## 3. Staleness (cmp.py; all 11 rerun at HEAD)
All JSONs were last committed at 419404d. No status changes at HEAD. Identical apart from timing/threads/NaN: S1, S2, S3, S4, S5, S7, S8, S9, S10.
- S6 stale: 109 leaves, Rao-Scott scale/df/p, from 1bcc7cf's changed second-order rule (mean scale 1.0016 -> 1.0341).
- S11: 3 alias_group ids changed; and default_max_span12_ecoli_benchmark (46.2 s, 2,828 rejections, quoted in the summary) is written by no committed driver. grep finds it only in summarize_validation.py:216.
Phase 4A code (decomposition, surrogates, g2_mask_z, Q_CMH) is not exercised by S1-S11 as far as I read.

## 4. Simplification
11,410 driver lines plus 256 summariser; 52,592 JSON lines. Eight drivers carry their own Clopper-Pearson function, with four different pass rules.
Null calibration is spread over S1, S2, S5, S6, S7, S8 part 2, S9 stress and S10 parts 1-3. Power is S3, S7c, S9.
Proposal: one null harness (generator x scan config -> k/n, CI, tail ratio), one power harness, one real-data script. My estimate is 2,000-2,500 lines, saving about 9,000; not prototyped.
One rule: n>=1000 per cell, fail if CP lower bound > .05, or if rate > .075.
Minimal set: (1) null grid: iid, Markov 1-3, sparse, GC mixture with random boundaries, segdup; (2) label-permutation null: composition shift, sticky, e5/e6; (3) power v lambda^2 E prod(1-p); (4) equal-frequency contrast; (5) peeling with table-level plants; (6) USS/DUS/CTAG and MAX SELEX, plus the Markov negative control. Exact identities (S1C, S4 identity, S8 exact tables) belong in pytest.

## 5. Inspected / not inspected
Read: gate and status blocks of S1, S2, S5-S11; S1 1B; S5 generators and long-contig test; S8 parts 1b (partly) and 2; S9 stress; summarize_validation.py; calibration.py BJ and gc_cmh; pipeline BJ and sparse guard; permutation_max_t_c1; plant_word; diffs of 9a76140, 1bcc7cf, 9fba6eb (truncated).
Not read: S3, S4 bodies; most of S2, S7, S10, S11; decomposition.py; surrogates.py; tests; raw phase3_interim reports. Real-data claims were rerun, not re-derived.
Scripts: gates.py bj.py gc.py gc_small.py gc_skew.py seg.py mk.py s9.py beta.py cmp.py runall.sh; logs in E/logs (seg.py, mk.py, beta.py, gates.py, gc_small.py's final run and gc_skew.py printed to the console only).
