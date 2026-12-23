# Audit of `signature-mode`, and the fix list for Neon

**23 December 2026. Two independent Opus 5.6 auditors (D, E) plus coordinator tests, on a clean clone at `a617305`. Synthetic data only.**

## 1. Verdict: NOT READY for real data. Repair, do not rebuild

**Sound:** the estimator, its standard error and degrees of freedom; the count floor; behaviour with 6–15 units and overdispersed units; signs and strand conventions; construction of permuted and random decoys; the omnibus test. Full suite: 437 passed.

**Not sound:** the step from a projection to "this transfer is supported". Six blocking faults, all in what is claimed or how units and decoys are handled.

Neon's four panel runs are not tuning. Between the failed and the passing run only the validation script changed, new seeds were used, and the reasons were logged. One correction: run 4 was not "bit-identical" to run 3, because one omnibus count moved from 1990 to 1995.

## 2. Blocking steers

### `[DMK-S29]` Pooling mixed composition creates top-order structure

Every simulated gene below is a first-order chain, so none has top-order structure. The pooled table does. The projection p-value is right about the pooled corpus, but the documents say lower orders are "removed by construction", and that is false for mixtures. Auditor D: with 10% CpG-island-like genes in one class, `transfer_claim_supported` was true in 190/200 runs with both decoy families present. Plain variation in GC content was harmless.

**Two-group contrast** (coordinator; 100 genes of 2 kb per class; false rejections of 400 at 5%, signature learned from an independent source of the same design):

| Composition varies | Raw | Minus whole-gene shuffle | Minus 200-nt shuffle | Minus 100-nt shuffle |
|---|---:|---:|---:|---:|
| Nowhere | 23 | 23 | 14 | 22 |
| Between genes (10% island-like) | 400 | 15 | 26 | 8 |
| Within genes, 1 kb region | 399 | 368 | 27 | 22 |
| Within genes, 200-nt island | 400 | 400 | 109 | 39 |
| *Power, 10 planted per gene* | 342 | 259 | 243 | 246 |
| *Power, 20 planted per gene* | 400 | 399 | 400 | 400 |

**Strand contrast** (coordinator; 100 genes of 2 kb; sense minus reverse complement):

| Composition within genes | Raw | Minus 200-nt shuffle | Minus 100-nt shuffle |
|---|---:|---:|---:|
| 200-nt island, balanced between strands | 13 | 19 | 15 |
| 200-nt island, GC skew .10 | 343 | 36 | 29 |
| First 1 kb with mild skew | 25 | 16 | 19 |
| First 1 kb with GC skew .20 | 29 | 19 | 21 |
| Constant skew, no regions | 24 | 18 | 18 |
| *Power, constant skew, 10 planted per gene* | 363 | 294 | 298 |

**A whole-gene shuffle is not enough. Use short windows.** The strand design is much the safer one, and is the design of the primary study.

**Fix.** `project` reports `theta_raw`, `theta_composition` (the same projection on the target after dinucleotide shuffling in 100-nt windows, averaged over several shuffles) and `theta_excess`, their difference. Count raw and shuffled words over the same windows. Compute the interval and p-value for `theta_excess` by deleting each unit together with its own shuffles. `theta_excess` is the primary result. Make the window length a recorded parameter.

**State the limits:** composition changing inside a window is not removed (39/400 above), and the correction costs power.

### `[DMK-S30]` Remove `transfer_claim_supported`

This replaces my own instruction in Part B of the earlier handoff. The Boolean gives wrong answers in several ways, and patching each would repeat the `DMK-S1` pattern:

- ten unrelated signatures gave at least one "supported" claim in 66/400 (D) and 101/400 (E);
- noisy decoys gave 183/400, and copies of one decoy 191/400 (E);
- an exact **reversal** was "supported" in 400/400 with no flag (E).

**Fix.** Delete the Boolean and its reasons. Report the evidence: `theta_excess` with interval and adjusted p-value, alignment, direction (`aligned` or `reversed`), and each decoy family's rank with `N`. State in the output that decoy ranks are not adjusted across signatures. Whether a transfer is supported is decided by a rule written into the frozen analysis plan, for one primary source, target and mask. The decoy requirement itself is unchanged.

### `[DMK-S31]` Units shared by both classes are treated as independent

`signature.py:768` allows them and `:1251-1269` adds the two variances. Coordinator, 40 shared genes, 1,000 runs: opposite effects 141 against 44 with paired deletion; same-direction effects 0 against 43; different genes 58 against 53.
**Fix:** when a unit appears in both classes, delete it from both at once, in the jackknife, the omnibus and the split halves. Choose degrees of freedom to match. If only some units are shared, handle both kinds correctly or refuse.

### `[DMK-S32]` Decoys are not checked

**Fix:** refuse a decoy that duplicates another by content or input hash, or shares the source's input hash. Report each decoy's name, hash, number of units and reproducibility, and warn when decoys are less reproducible than the source, because a well-measured source beats noisy decoys for free. Record how many decoys were requested and how many survived. Allow the count to be fixed in advance, at 19 or 99, and refuse to rank if fewer survive.

### `[DMK-S33]` No usable reproducibility limit

O.J.R. requires reproducibility of at least 0.7 by its **lower confidence limit**. The current figure is the median of 20 splits of one dataset, and its interquartile range is not a confidence interval.
**Fix:** add a function that takes two **independent** signatures (source and replicate) and returns their cosine with a one-sided 95% lower limit, by deleting units from each. Work on a transformed scale and refuse shared input hashes. Report it for the antisymmetric part too. Keep split-half as a description.
**Acceptance:** the one-sided limit covers the true cosine in at least 93% of runs (lower 95% Clopper–Pearson limit) at true values .5, .7 and .9, with 30 and 100 units. If it cannot be calibrated, stop and report.

### `[DMK-S34]` The panel does not test what it claims

In case 8 the source, the "unrelated" decoys and the target come from one model, in a single run. Of 19 deliberate faults, 15 passed both the test suite and the panel.
**Fix:** replace case 8 with separately generated sources, run at least 1,000 times. Add the designs in `DMK-S29`, shared units, a reversed signature, an omnibus null and duplicate decoys. Add tests that catch the 15 missed faults (listed in auditor E's report).

## 3. Wording steers

| ID | Change |
|---|---|
| `DMK-S35` | Correct "lower orders removed by construction" and similar in the README, `signature.py:19-21` and the signature plan (§8 and the novelty paragraph): true for one homogeneous corpus, not for a mixture |
| `DMK-S36` | Output: include signature, decoy and target hashes, seed and window length. Record block mode as `block`. Return `untested` when all units are identical, not p ≈ 1e-132 |
| `DMK-S37` | State the limits: separate `project` calls are not adjusted together; rare long repeats with unbalanced classes give 149/1000; power is low near the unit-share limit |
| `DMK-S38` | Permuted decoys: warn when `aligned=True` falls back to a base shuffle, and derive seeds so that neighbouring seeds do not share decoys |

## 4. Instructions for Neon

1. Work on `signature-mode` only, after rebasing onto `v0.1.0-rc5` once that is tagged. Do not merge.
2. Do §2, then §3. Add no other statistic. Synthetic data only.
3. **Acceptance for `DMK-S29`:** with new seeds and at least 1,000 runs per design, `theta_excess` has an upper 95% limit of at most 0.10 in every strand design above, and at most 0.07 with no composition variation. Report the two-group designs as limits, not as passes. Report power beside every size figure.
4. Freeze the code, run the final panel once, and log any failure and its cause. If a limit is missed, stop and report. Do not change the design to pass.
5. Fresh-context review, then push and write a short handoff listing what changed.

## 5. Consequences for the plan

- The strand design should stay the primary study. Two-group contrasts carry a known composition risk and should not be the headline.
- The backup source and target pair should also be a strand design if one is available.
- Decoys should be at least as well measured as the source, or the source should be thinned to match.
- The same effect applies to ordinary group contrasts (`C1`) between corpora of different mixtures. It is a property of the data, not of the test, and belongs in the README limits.

## 6. Scope

**Coordinator-tested:** `DMK-S29`, `DMK-S31`. **Confirmed by reading code:** the unadjusted decoy ranks in `DMK-S30`. All other figures are the auditors' own. The composition models are illustrative and are not fitted to any genome.

**Not tested:** real sequence; r=4 for the corrections in `DMK-S29`; block units; the fixes proposed here, apart from the windowed shuffle. Reports and scripts are in the gitignored folder `scratch/signature_audit/`.
