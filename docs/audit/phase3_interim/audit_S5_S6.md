# External audit — S5 (GC mixtures) and S6 (overlap / repeats / PCR duplicates / soft-masking / block size)

Commit audited: `906443a` (main). Read-only audit. No repo files were edited. All scripts and outputs are in `/tmp/claude-1000/s/873360028418/scratchpad/`.

## Bottom line

- **S5:** the code passes on the synthetic GC-mixture nulls, and the CMH combination is implemented correctly. The PASS logic uses only synthetic nulls, which is the right choice. Three things are wrong or overstated:
  - The library's default `gc_cmh` does not stratify inside long contigs. S5 hid this by chunking the genomes in the driver first.
  - The "6–8 % bin width" rule is a hard-coded string, and it does not hold at larger N.
  - The real-genome runs are not nulls, so they cannot show that calibration was "restored".
- **S6:** PASS rests on one purpose-built scenario (one mask, one block size). The other scenarios the plan names do not show calibration being restored. The block jackknife uses a normal reference where a t reference is needed; this is anticonservative at Holm-level thresholds (checked by Monte Carlo). The 50 kb block size is argued, not measured. The SELEX "sorted" contrast is inflated by an artefact of lexicographic sorting.

---

## Findings

### S5

**[MAJOR] [BLOCKING] `gc_cmh` default does not stratify inside long contigs; the S5 driver hid this by pre-chunking**
- **Evidence.** `calibration.stratified_cmh_scan` (calibration.py:775-779) only chunks when `corpus.n_seqs < n_strata`. In every other case it bins whole sequences by GC.
  - Every S5 real-genome corpus was chunked in the driver before the scan: `_chunk_corpus_preserving_strata` at run_s05:67-102, called at 385, 429, 440 with 10 kb / 5 kb / 2 kb chunks.
  - Reproduction (`b_gc.py`): an 8 Mbp continuous Uniform[0.25, 0.75] GC corpus.
    - Laid out as 10 contigs of 800 kbp with mixed GC, `stratified_cmh_scan(n_strata=8)` (the pipeline default) gives r=2 λ_GC = **23 871**. That is identical to the unstratified λ of 23 848.
    - The same bases laid out as 4000 × 2 kb sequences give λ = 2.0.
- **Why it matters.** Any eukaryotic genome with 8 or more chromosomes gets per-chromosome GC binning. In practice that is no stratification, and the S5 guidance silently does not apply to real-world inputs.
- **Fix.** Always chunk to a fixed GC window (expose `gc_window_bp`, e.g. 5–10 kb) before binning. Add a regression test that uses few long contigs of mixed GC.

**[MAJOR] [WORDING] The real-genome results do not show that calibration was "restored"; they are not nulls**
- **Evidence.**
  - 3-species bacterial mixture: E2 λ goes 408 → 207 (true strata) / 206 (k=8), with **1305–1314 Holm rejections still remaining**.
  - Single-species baselines with no mixing at all already have λ = 49 (*C. jejuni*), 94 (*E. coli*) and 234 (*B. cenocepacia*).
  - *S. cerevisiae* chrI + chrMT: λ goes 26.4 → 5.06 (true strata) / 4.60 (k=4). The chrI-only baseline already has λ = 3.12 (r=2 λ = 68).
  - The true chrI stratum itself spans 0.318–0.582 GC (width 0.26).
  - The status logic (run_s05:627-645) correctly ignores the real data. The VALIDATION_SUMMARY bullets and the user narrative ("restores calibration") still present the real-data reductions as calibration.
  - λ_GC here is the median per-word z² divided by the χ²₁ median (0.4549), pooled over every mask at r=2–4. It measures genomic-control inflation of word scores, which on real genomes is signal plus confounding.
- **Why it matters.** This conflates biological signal with miscalibration. Claims that CMH restores calibration on real genomes are untested.
- **Fix.**
  - Call the real-genome runs "descriptive (signal-bearing)".
  - Add a real-genome-derived null: simulate each stratum from its own fitted order-k Markov chain, then run stratified E3. This tests stratum-specific dinucleotide/Markov heterogeneity, which the GC-only i.i.d. nulls cannot.

**[MAJOR] [WORDING] The "6–8 % bin width" default is hard-coded and does not hold as N grows**
- **Evidence.**
  - The recommendation is a literal string at run_s05:651-658.
  - The "dynamic `ceil((q99−q01)/0.06)` clamped to [4, 12]" rule it cites is **not implemented** anywhere in `src/` (grep). `n_strata` is fixed at 8.
  - Only the continuous-gradient corpus actually tests bin width (see the next finding).
  - The committed JSON reports k=4 (width 0.132) as "0 FPs" while its r=2 λ = **10.40**. At k=8 (width 0.071), r=2 λ = 1.58. The "0 FPs" comes from a Holm family of 1682, of which only 50 words are r=2.
  - My rerun (`b_gc.py`, mean z² in parentheses):

    | Corpus size | k=8 (≈6 %), r=2 λ | k=16, r=2 λ |
    |---|---|---|
    | 0.8 Mbp | 1.79 (1.42) | 1.92 (1.41) |
    | 8 Mbp | **2.50 (1.86)** | 0.74 (0.65) |

  - [inference] Within-bin GC spread leaves a mean bias ∝ N·Var_within(GC) against an SD ∝ √N. So the excess z² grows roughly as N·w⁴, and no fixed width is safe as N grows.
- **Fix.** State the width as a function of N (or derive it adaptively), implement the rule or drop it from the text, and report per-order λ and mean z² rather than pooled Holm counts.

**[MINOR] [WORDING] "auto k" equals the true strata because the binning is equal-width, not quantile; the bimodal cases are oracle-equivalent**
- **Evidence.**
  - `_quantile_bin_indices` (calibration.py:693-722) builds equal-width bins on [q01, q99]; its docstring says so.
  - On the well-separated bimodal and 3-species i.i.d. nulls, the middle bins are empty. Auto k=2/4/8 therefore reproduce the true strata exactly: `n_nonempty_strata` = 2 at k=8, and = 3 for the bacterial i.i.d. null at k=4 and k=8. The resulting λ values are identical to the true-strata values.
  - This is not suspicious, but these cases test the CMH combination, not bin width.
  - The function name and the `stratified_cmh_scan` docstring ("quantile-bins") are misleading.
- **Fix.** Rename the function, and stop presenting the bimodal "auto k=4" results as evidence about bin width.

**[MINOR] Pooled λ_GC hides per-order failures, and some reported values are meaningless**
- Overall λ is dominated by r=4 (1312 of 1682 words). r=2 has only 50 words, so its median is noisy.
- For the minimum-effect rows, "λ = 0.0" is meaningless because z is 0 for every |δ| ≤ δ0.
- **Fix.** Report per-order mean z² with bootstrap CIs, a KS test, or a QQ plot.

**[MINOR] No Markov-heterogeneous strata null**
- All synthetic S5 nulls are i.i.d. within each stratum, so stratified E3 against stratum-specific Markov structure is never tested.

**[MINOR] Mask-level T1 under `gc_cmh` is unstratified**
- See the pipeline docstring and pipeline.py:749-776. Mask-level p-values, and any mask-level gate in a scan run with `gc_cmh`, stay GC-confounded.
- This is outside S5's scope. It should be stated in the guidance.

**[NOTE] Minimum-effect test**
- `minimum_effect_test` uses the two-sided `2·sf((|δ|−δ0)/se)`. At the boundary its size is ≈ α/2, so it is conservative.
- S5 correctly concludes that δ0 is a complement, not a substitute: 50 Holm FPs remain at δ0 = 0.20 on the (0.25, 0.75) mixture.

**[NOTE] CMH combination verified correct**
- Each stratum gets its own E2/E3 IPF fit and exact Haberman `diag_var`.
- Scores are combined as `Z = Σ_g(n−m)/√(Σ_g v)` over independent strata.
- `score_scale` doubles δ for self-conjugate words, consistent with the palindromic convention.

### S6

**[MAJOR] [BLOCKING] Block-jackknife z is referred to N(0,1) instead of t_{B−1}, which is anticonservative in the tails**
- **Evidence.**
  - calibration.py:321-326: `z_cal = resid/√var_emp` and `p = erfc(|z|/√2)`, i.e. a normal reference even though `var_emp` has about B−1 degrees of freedom.
  - Monte Carlo (`a_jk_t.py`): 40 i.i.d. 2 Mbp replicates × 136 words, mask (0,2,4,6), both strands. P(|z| > 3.5), compared with the normal and t_{B−1} references:

    | Blocks (B) | Var z | Observed P(\|z\|>3.5) | Normal | t_{B−1} |
    |---|---|---|---|---|
    | 20 | 1.147 | **0.0024** | 0.00047 | 0.0024 |
    | 40 | 1.085 | **0.0020** | 0.00047 | 0.0012 |
    | 200 | – | 0.0013 | 0.00047 | 0.0006 |

  - At B = 20, the observed tail rate matches t₁₉ exactly.
  - This explains:
    - the gapped mask on the segdup null still having 1–2 Holm FPs after jackknifing (B = 40 at 50k);
    - Part 1B's jackknife Var(z) = 1.14–1.35, which is larger than the naive Var(z).
- **Why it matters.** With the 50 kb default, any corpus under about 5 Mbp has B < 100. A 4–5× tail excess at the |z| > 3.5 threshold (Holm-level stringency) breaks FWER.
- **Fix.** Use a t_{B_eff−1} reference (or pool or shrink the design effect across words). Add a tail-FPR regression test.

**[MAJOR] S6 PASS rests on one purpose-built scenario; most of the plan's criterion is unmet**
- **Evidence.** `status` (run_s06 main) requires only:
  - (i) the r=6 count-variance check, which validates the RSW formula and the simulator, not a Damask statistic;
  - (ii) mask[0] at 50k on the bespoke 4× segdup null;
  - (iii) the i.i.d. deff band.
- The plan's criterion (IMPLEMENTATION_PLAN S6 row) is that block-jackknife / design-effect scaling restores calibration for self-overlap, tandem and planted repeat families, and SELEX duplicates. Against the other scenarios:

  | Scenario | Result after jackknife |
  |---|---|
  | Planted tandem/interspersed repeats | Calibrated λ 112–899, unchanged. These are genuine signal, and no repeat masking was demonstrated. |
  | Cross-sequence 4× duplication null | deff 0.99, **19 Holm FPs remain** (calibrated λ 3.50) |
  | SELEX | Jackknife has no effect |
  | Gapped mask on the segdup null | 1–2 Holm FPs |

- **Fix.** Downgrade to CAVEAT, or restate the criterion narrowly as "within-block dependence only".

**[MAJOR] [WORDING] The 50 kb block-size default is argued, not shown empirically**
- **Evidence.**
  - The value is hard-coded in `recommendations` (run_s06 main).
  - 10k / 50k / 100k give near-identical results everywhere:
    - segdup deff 3.99 / 4.07 / 3.85;
    - *P. falciparum* r=4 deff 5.09 / 5.42 / 5.21;
    - i.i.d. deff 1.02 / 1.04 / 1.06.
  - SELEX and the cross-sequence null are **bit-identical across block sizes**. There, blocks are sequences merged by `max_blocks = 256` (counting.py:73-133). The "50 kbp jackknife" on SELEX is really about 78-read (≈3 kb) macro-blocks.
  - "10k risks splitting tandem tracts" is untested: the segdup clusters (2.5 kb × 4 = 10 kb) align exactly to the 10 kb grid by construction.
  - Given the t-reference issue above, larger blocks (smaller B) make tail calibration worse.
- **Fix.** Sweep cluster lengths that are not aligned to the grid and vary the autocorrelation range. Report tail FPR as a function of B.

**[MAJOR] [WORDING] "Soft-masked low-complexity regions … which 50 kbp block jackknife and soft-masking neutralize" is not supported**
- **Evidence.**
  - Masked + 50k jackknife on *P. falciparum* still gives:
    - r=4: calibrated λ 14.6, 54 Holm;
    - r=5: λ 6.3, 78 Holm;
    - r=3: λ 31.3;
    - Rao–Scott T1 p ≈ 1e-27.
  - This is a real genome, so neither "calibration" nor "neutralization" can be assessed.
  - Masking removes 60.7 % of the bases and moves GC from 20.0 % to 30.0 %. That reduces scope and signal, not just variance.
  - On unmasked sequence, the 2nd-order Rao–Scott gives df_eff 1.7–4 with scale 100–165. That points to a few dominant heterogeneous directions — compositional heterogeneity [inference: coding vs AT-rich intergenic].
  - The GC-stratification layer was never applied to *P. falciparum*.
  - Rao–Scott is highly sensitive to the order switch: r=4 at 100k (1st order) gives scale 8.3, against 165 for 2nd order at 50k.
- **Fix.** Reword. Run `gc_cmh` + jackknife on masked *P. falciparum*.

**[MINOR] [WORDING] The SELEX "sorted 5.79" figure is inflated by lexicographic clustering**
- **Evidence** (`d_selex.py`, r=4 E3, B = 256):

  | Read order | Median deff |
  |---|---|
  | Deduplicated, lexicographically sorted (no duplicates present) | **2.56** |
  | Raw, grouped by MD5 hash (duplicates adjacent, otherwise random) | **3.70** |
  | Raw, lexicographically sorted | 5.79 |
  | Raw, shuffled | 1.03 |
  | Deduplicated, hash order | 1.03 |

- The qualitative point holds: scattered duplicates are invisible to the jackknife. The number 5.79 overstates the duplicate effect.
- **Fix.** Group duplicates by hash, not by sorting.

**[MINOR] [WORDING] "Proving that explicit deduplication is essential" is not demonstrated as calibration**
- On SELEX, dedup takes G²/df from 396.7 to 228.0. That is still enormous and is real signal, so it is not a calibration test.
- The synthetic cross-sequence duplication null, where dedup would demonstrably restore calibration, was never run with dedup.
- Dedup matches exact sequences only (io.py:183-187). Near-duplicates from PCR or sequencing errors are untreated.
- The Kish factor (4.40) is not comparable to the G² ratio (1.74).
- More generally, any dispersed repeat (interspersed families, cross-chromosome segmental duplications) evades the block jackknife. The narrative frames this as a SELEX-only problem.

**[MINOR] The self-overlap checks are weakly powered and do not test the Damask statistic**
- Part 1A (400 reps) validates the simulator and the count-variance formula: AAAAAA 1.612 vs 1.666 theory; ACACAC 1.131 vs 1.133. It does not test T2b.
- Part 1B (60 reps): SE of Var(z) ≈ 0.18 and SE of FPR ≈ 0.028.
  - Naive Var(z) ranges 0.86–1.14, which is inconclusive.
  - Rao–Scott T1 FPR at r=4 is 0.10.
- Neither part enters the status.
- **Fix.** Use ≥ 1000 reps, cover both-strand and gapped self-overlapping words, and include it in the status.

**[MINOR] S6 runtime is not reproducible**
- The committed `runtime_sec` = 1.93 s, which VALIDATION_SUMMARY shows as "1.9 s".
- My rerun of an exact copy at 906443a, with output redirected, took **92.1 s**.
- Every statistic was bit-identical; only `runtime_sec` and `omp_num_threads` differed.
- Do not cite S6 timings.

**[NOTE] The recommended defaults are not enforced by library defaults**
- `io.load_corpus` defaults to `dedup_sequences=False` and `lowercase_policy="upper"`.
- `n_strata` is fixed at 8.

**[NOTE] Verified correct (S6)**
- On the segdup null, deff ≈ 4.0, which matches the copy factor of 4 as theory predicts; Rao–Scott scale = 4.12.
- The linearised block jackknife is implemented correctly: `c_w = 1/(1−Σw²)`, centred dual scores, and the palindromic factor-2 handling.
- The Kish factor Σc²/Σc = 4.40 is computed correctly.
- The cross-sequence duplication limitation is conceded in the S6 key finding.

---

## Verified correct
- Every S5/S6 number in `sandbox/VALIDATION_SUMMARY.md` (lines 50-63, 106-107) matches the JSON.
- S6 reruns bit-identically, apart from the runtime field.
- The CMH score combination and per-stratum Haberman variance are correct.
- The block-jackknife linearisation and its weights are correct.
- `minimum_effect_test` is conservative and NaN-safe.
- No hard-coded metrics in key_findings. The recommendation strings, however, are hard-coded: "0.06-0.08" in S5 and `default_block_size: 50_000` in S6.
- 31 related pytest tests pass (`-k "cmh or jackknife or rao or strat or dedup or lowercase or min_effect"`).

## Files inspected
- sandbox/run_s05_gc_mixtures.py
- sandbox/run_s06_repeats_overlap.py
- sandbox/results/s05_gc_mixtures.json
- sandbox/results/s06_repeats_overlap.json
- sandbox/VALIDATION_SUMMARY.md (S5/S6 sections, lines 1-20, 45-70, 95-115)
- docs/IMPLEMENTATION_PLAN.md (lines 190-217)
- docs/REVIEW_LOG.md (grep only)
- src/damask/calibration.py:
  - lines 1-345;
  - lines 496-850 (block jackknife, Rao–Scott, CMH, binning, chunking);
  - lines 990-1046 (minimum_effect_test)
- src/damask/pipeline.py (lines 377-420, 580-870)
- src/damask/io.py (LUT/lowercase, dedup at 170-215)
- src/damask/counting.py (`_build_block_plan` at 73-135; `count_mask_blocks` signature)
- src/damask/types.py (ScanConfig defaults, grep)

## Not inspected
- calibration.py:345-495 (LOO E3) and 849-989 (E4)
- `parametric_bootstrap_max_t`
- stats.py internals (`build_null_space_fisher`, `score_words_t2b`)
- ipf.py, priors.py, synth.py (`generate_gc_mixture`, `generate_with_repeats`)
- The C++ kernels
- summarize_validation.py
- tests/ source (only run, not read)
- The S5 driver was not re-run (runtime budget)
- docs/DEV_DATA_CATALOG.md
