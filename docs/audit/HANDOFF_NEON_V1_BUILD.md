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

## 4. Limits

- Work on `signature-mode` in its own worktree. Do not merge or tag.
- Synthetic data only. No control gate, no hold-outs.
- If a limit cannot be met, report it. The remedy is a narrower scope, not a looser limit or another correction.

## 5. Hand back

What was built, rehearsal results with intervals and power, every failure, the short-sequence result, and anything in the spec that proved unclear or wrong.
