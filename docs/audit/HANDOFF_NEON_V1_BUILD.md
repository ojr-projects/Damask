# Handoff to Neon: build version 1.0

**24 December 2026. From: Opus 5.6 (overseer).** Specification: [`SIGNATURE_V1_SPEC.md`](../SIGNATURE_V1_SPEC.md), approved by O.J.R. Read it in full first. Base: `signature-mode` at `1391e3f`.

## 1. Check of your `signature-mode` repairs

**`DMK-S29` to `DMK-S38` are accepted as repairs. One new blocking gap, `DMK-S39`, comes from my audit list, not from your work.** Suite: 451 passed. Public functions, new seeds, 100 genes of 2 kb per group, no gene with top-order structure unless planted:

| Target | Rejections |
|---|---:|
| Strand, no composition change | 12/300 |
| Strand, balanced islands | 15/300 |
| Strand, unbalanced islands | 10/300 |
| Strand, 10 planted per gene (power) | 138/150 |
| Two-group, islands in one group only | 56/300 (known limit, uncalibrated) |

Your two logged failures are accepted. The shared-unit result is sampling noise, as your 83/2000 shows. The duplicated-row difference comes from drawing separate shuffles for each copy, and is harmless.

### `[DMK-S39]` `[BLOCKING]` The frozen signature and its reproducibility are not corrected

Only the target has a control subtracted. `build_signature` stores the raw vector, and `reproducibility_cosine`, split-half and the permuted decoys all use it. Composition alone can therefore satisfy O.J.R.'s 0.7 rule. Two independent datasets, no gene with top-order structure:

| Design | Genes per group | Lower limit at least 0.7 | Median cosine |
|---|---:|---:|---:|
| Strand, unbalanced islands | 100 | 0/150 | 0.66 |
| Strand, unbalanced islands | 400 | **32/60** | 0.89 |
| Two-group, islands in one group | 100 | **33/150** | 0.82 |
| Two-group, islands in one group | 400 | **60/60** | 0.95 |
| Either, no composition change | 100 | 0/150 | about 0 |

Correct error bars do not help: the composition pattern really is reproducible. It is just not the thing we want to reproduce.

## 2. Build, in this order

1. **Controls everywhere (`DMK-S39`, spec §2).** One code path that applies a control to any dataset, used by signatures, reproducibility, split-half, decoys and projection. Store raw, control and excess vectors with the covariance of the excess. Excess is the default everywhere. Then add the user's own controls: matched to units, unmatched, or none. Report the control's composition match.
   - Use the same window rule for target and control. For sequences shorter than one window, use the whole sequence and record it.
   - Many source sequences are short. Show by simulation what the default control does at 20, 40 and 200 bases, including how much real signal it removes. If it removes most of it, say so and stop for a decision on the default.
2. **Activity detector (spec §3):** the difference of strand signatures between two groups, for a frozen signature and as an omnibus test. Resample units within groups, or delete shared units from both.
3. **Checks and labels:** strand flip, `calibrated` / `outside calibrated scope` / `untested` / `failed self-check` / `no control`, and the warnings in the spec. Warn, do not block. Turn existing refusals into labels, except where no answer can be computed, inputs are incompatible or a hash fails.
4. **Exploration view (spec §4):** ranked words and tied word groups from the excess signature, with the standard caution on every output, and the ledger.
5. **Batch table:** many signatures against many datasets in one call, with false discovery rates for exploring and Holm for confirming.
6. **Documentation:** the statement on pooled composition at the top, then one worked example each for the core, both detectors and a user-supplied control. Synthetic examples only.

7. **Pattern scope.** Strand mode supports contiguous patterns and symmetric gaps only (spec §3). Asymmetric gaps return `untested` with a plain reason. Include symmetric gapped patterns in every exam setting.

Reuse what exists. Add no statistic that the spec does not name.

## 3. Acceptance before the exam

- **`DMK-S39`:** in the four composition designs above, 400 runs each, the excess reproducibility limit reaches 0.7 in at most 5% of runs for the strand designs. Report the two-group designs as limits. With a real planted pattern strong enough to give a true cosine of .9, the limit still covers it.
- **Core accuracy tests in spec §5** pass.
- **A small rehearsal** of the exam with development seeds, about 400 runs per setting. Fix problems here, not during the exam. Log every rehearsal.
- Each new rule has a test that fails when the rule is removed.
- Fresh-context review, full suite at 1 and 4 threads.

**Then stop and hand back.** Do not run the final exam. The overseer checks the frozen code and the exam script first, because the exam runs once.

### 3.1 Exam script changes (24 December 2026, after Astra's review)

Checked against `sandbox/v1_exam_suite.py` at `b5949f8`. Make these before the last rehearsal.

- **`[DMK-S40]` `[BLOCKING]` The batch test does not run Damask.** It draws random p-values and checks the Benjamini–Hochberg step. Simulate 200 comparisons as sequences and call the public batch function.
- **`[DMK-S41]` `[BLOCKING]` False positives are tested for the omnibus form only.** Those settings run with `use_sig=False`; the frozen-signature form appears only in power and direction. That is the form the paper relies on. Compute both forms in the same runs, on the same simulated data.
- **`[DMK-S42]` `[BLOCKING]` Match the public functions.** The exam uses internal functions for speed. On at least 50 runs per detector, show that `detect_strand` and `detect_activity` give the same estimate, p-value and label, including the strand-flip check.
- **Strict level:** also count p ≤ .01 in every false-positive setting. Limits are in spec §5.
- **Combined settings:** add the three in spec §5.
- **Untested runs:** report them. A setting with fewer than 95% tested fails.
- **Short sequences:** add 14, 30 and 40 bases to the 20, 40 and 200 already asked for, for two-group signatures with both strands pooled, at 4 letters. Report the share of planted signal kept, and of sequences with no distinct shuffle. The 22-protein test uses this to choose its control.

Report rehearsal results at .01 whatever they show. The limits do not move.

### 3.2 Pre-exam check of `bb1668c` (24 December 2026)

**The library passes this check. The exam script needs four changes before the one-time run.** `DMK-S40`, `S41` and `S42` are closed. Suite: 465 passed, run independently. Rehearsal rates are sound (pooled 4.3% to 5.2% at .05; 0.8% to 1.1% at .01).

- **`[DMK-S43]` `[BLOCKING]` The frozen-signature false-positive test cannot see a missing correction.** With the control switched off, the frozen form still rejected at close to 5% in most settings (for example 8/160 for strand, 200-base islands, pattern 0,1,2), because the tested signature does not point towards the composition bias. **Add a second frozen signature that does:** for each composition setting (constant skew, all island settings including the known limits and the combined one, and first kilobase), the average raw strand vector of an independent corpus of 1,500 genes from the same setting, generated with its own seeds and scaled to unit length. For the activity settings use the matching strand vector, as below. Same limits as the setting it belongs to. Coordinator results, pattern 0,1,2:

| Setting | Corrected, p ≤ .05 | Corrected, p ≤ .01 | Uncorrected, p ≤ .05 |
|---|---:|---:|---:|
| Strand, islands 200 | 64/1000 | 11/1000 | 31/60 |
| Strand, islands 300 | 14/400 | 2/400 | 37/60 |
| Strand, first kilobase | 23/400 | 4/400 | 9/80 |
| Strand, constant skew | 15/300 | 3/300 | not run |
| Activity, islands 300 in one group | 23/400 | 4/400 | 18/80 |
| Activity, first kilobase | 14/300 | 3/300 | 7/80 |
| Strand, islands at skew .30 (known limit) | 35/300 | 8/300 | not run |

  A separate, smaller run gave 25/300 and 23/300 for the first two rows. All four patterns were tried there, and 0,1,2 was the most sensitive without correction. Also report, ungated, the uncorrected rate beside every composition setting, so readers can see which settings are a real test.
- **`[DMK-S44]` `[BLOCKING]` The retry in spec §5 is not in the script.** A sound tool misses an ordinary setting about 4% of the time at .05 and about 5% at .01, and there are 128 ordinary rows, so it will be needed. Any detector and setting with a missed row is rerun automatically with 10,000 new runs from a separate fixed seed base. Only the rows that missed are decided by the rerun. The same applies to core accuracy. Keep and publish both runs. Test the path with a forced miss. Labels, parity and short-sequence checks have no retry.
- **`[DMK-S45]` `[BLOCKING]` Batch: use 2,000 trials, as the spec's "2,000 runs per setting" requires.** With 100, a sound tool fails the 6% limit 23% of the time; with 2,000, 2%. The limit does not change.
- **`[DMK-S46]` `[WORDING]` The omnibus strand-flip check catches very little.** It now compares random sign flips with random sign flips of the same scores, so without labelled families it passes by construction. With each gene entered five times under different names: 97/100 false positives, 100/100 checks passed. The `halved_se` label test only exercises a test hook. Your reason for removing the centring is sound. Do not add a statistic. Say in the guide, README and docstring that the omnibus form detects only mislabelled families, and that neither form detects unlabelled copies or composition bias.

**Also report, ungated:** power for the omnibus form. Coordinator runs at 10 copies: strand 148/160 and activity 75/160 for pattern 0,2,4, against 158 to 160 of 160 for the other patterns. The published power is for a signature matching the planted pattern exactly, and must be described that way.

**Your question on the batch limit with no real signals:** keep 6%, with 2,000 trials.

**Before handing back:** rehearse only what changed (the new signature rows at 400 runs, the forced retry, about 100 batch trials), run the suite, and commit. No full rehearsal. No limit or library statistic changes. Do not run the final exam. The coordinator checks the difference, then clears it.

### 3.3 Final exam cleared (24 December 2026)

**`DMK-S43` to `DMK-S46` are closed at `22afdaf`. The one-time final exam may run.** Library changes since `bb1668c` are wording only. Suite: 465 passed, run independently at `69b13c6`. One rehearsal row looked high (activity, 300-base islands in both groups, pattern 0,1,2,3, composition-aligned: 41/400). The coordinator repeated it with new seeds: 47/1000 with the same signature and 60/1000 with a newly built one. It was chance.

**How to run it**

1. From a clean tree on `signature-mode`, with no change to `src/` or `sandbox/*.py` since `22afdaf`. Do not merge `main` in first.
2. Run `sandbox/run_v1_final_exam.py --confirm-single-shot` once, in the background, with all output saved to a log file. Expect about 5 to 6 hours, or up to about 9.5 if a slow part needs its retry. Leave other heavy jobs off the machine.
3. The results file is written only at the end. If the run is interrupted before then (crash, reboot), start the same command again: the seeds are fixed, so it repeats the same exam. Record the interruption and keep the partial log. This is the only allowed restart.
4. Once a results file exists, never run the exam again, whatever it says. The script handles the single retry itself.
5. Commit the results file and the log unedited. Report every missed row, its retry, and the final verdict, including rows that passed on retry.
6. If anything still fails, stop. Do not fix, tune or rerun. The coordinator narrows the calibrated scope under spec §5.
7. Do not merge, tag, run the control gate or open real data.

### 3.4 After the exam: one label fix (25 December 2026)

**The final exam passed and is closed (`d974e70`).** The coordinator recomputed every false-positive and core verdict from the raw counts: 332 rows, 8 missed first time, all 8 passed the 10,000-run retry, none failed. Code was unchanged from `22afdaf`, the tree was clean, and the log shows one uninterrupted run. **Never run it again.**

- **`[DMK-S47]` `[BLOCKING]` Settings the exam never tested are still labelled `calibrated`.** `_evaluate_scope` looks at the kind of control but not its settings. Coordinator test, 300-base islands (GC skew .10), 100 genes, pattern 0,1,2, omnibus, 400 runs, every row labelled `calibrated`:

| Setting | False positives at .05 |
|---|---:|
| Default (window 100, 5 shuffles) | 21 |
| 1 shuffle | 16 |
| Window 500 | 31 |
| Window 2,000 | 122 |

  **Fix the label only.** Add a reason, and so `outside calibrated scope`, when any of these differs from the examined default: control window not 100; fewer than 5 shuffles; smallest word count below 15 in a tested row (the floor can be lowered by the user); fewer than 999 omnibus resamples in omnibus mode. In `detect_strand` and `detect_activity`, also when fewer than 1,000 strand flips were run. Apply the first three everywhere `_evaluate_scope` is used, including projections, signatures and batch. Test each reason, through Python and the command line. No statistic, p-value or default may change: show that default outputs are identical to `22afdaf` apart from provenance fields.
  The exam's label cases use 2 shuffles. Their expected labels do not change, because each already has another reason or a label that takes priority. Do not edit the exam script or its results.
- **`[DMK-S48]` `[WORDING]` Exploration ranks unknown reproducibility as perfect.** In `_explore_entry`, missing reproducibility gets weight 1.0, so an unmeasured lead can outrank a measured one. Rank such leads after the measured ones and show the reproducibility as missing.
- **Publish the measured rates** in the README and guide, from `v1_final_exam.json`: pooled and worst false-positive rates by group, the power curve for both forms, the known-limit curve, and all 8 rows that needed the retry. Say that the exam covered four patterns (0,1,2; 0,2,4; 0,1,2,3; 0,1,5,6), and that the 95% reproducibility limit is cautious: it held in 99.95% to 100% of runs, so it understates agreement.

**Before handing back:** run the suite and commit on `signature-mode`. Do not merge, tag, run the control gate or open real data.

## 4. Limits

- Work on `signature-mode` in its own worktree. Do not merge or tag.
- Synthetic data only. No control gate, no hold-outs.
- If a limit cannot be met, report it. The remedy is a narrower scope, not a looser limit or another correction.

## 5. Hand back

What was built, rehearsal results with intervals and power, every failure, the short-sequence result, and anything in the spec that proved unclear or wrong.
