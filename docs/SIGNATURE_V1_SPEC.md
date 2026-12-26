# Damask version 1.0: core, detectors and exploration

**Approved by O.J.R., 24 December 2026.** For Neon, who builds it. Replaces draft 1, which described only a strand tool.

**Aim.** A general module that describes how sequence datasets differ once lower-order patterns are removed, two calibrated detectors built on it, and an open exploratory side. Specialists can build their own analyses on the core without waiting for us.

| Layer | Promise | When it goes wrong |
|---|---|---|
| **Core** | Accurately describes the sequences supplied, with uncertainty. Says nothing about cause | We fix it |
| **Detectors** (strand, activity) | False positives controlled inside a stated scope, shown by an exam | We fix it, or narrow the scope |
| **Exploration** | Ranked leads. No promise | The user judges |

**Principle: warn, do not block.** Users can break the statistics, as with any tool. Damask refuses only when it cannot compute an answer. Otherwise it runs, and labels the result.

## 1. Core

**Input:** one or two sets of sequences; patterns of 3 or 4 letters, contiguous or gapped (others allowed, labelled untested by us); and optionally:

- a **unit** for each sequence (gene, construct or family), used for all uncertainty;
- **masking**, as `N` in the sequence, done however the user likes;
- a **control** (§2).

**Readouts**, for each pattern, as a table and a versioned file:

1. The full signature: one signed value per word, with standard errors and covariance.
2. Total signal, with a test of whether there is any.
3. The same after subtracting the control, beside the uncorrected values.
4. Reproducibility: split-half, and between independent datasets with a lower confidence limit.
5. Similarity to other signatures: alignment, projection with interval, direction, and rank among decoys.
6. Coverage: number of units, effective number, largest share, and words too rare to estimate.
7. Provenance: input hashes, control used, settings, version and seed.

**What "accurate" means.** The readouts describe the pooled sequences supplied. If one dataset mixes sequences of different composition, the mixture itself creates top-order signal, and the core reports it. That is a true property of the data and not necessarily shared biology. This statement goes at the top of the documentation, with the measured example: a mixture in one group gave a signal in 400 of 400 simulated runs although no gene had one.

## 2. Bring your own control

The user supplies control sequences, and Damask reports target minus control. This is how domain knowledge enters without entering the core.

| Control | Example | How uncertainty is handled |
|---|---|---|
| **Built in (default)** | Dinucleotide shuffle in 100-base windows, several shuffles averaged | Each unit is deleted together with its own shuffles |
| **Matched, one or more per unit** | Same-gene flanking sequence; the user's own shuffles or simulations | Each unit is deleted together with its own controls |
| **Unmatched set** | Composition-matched regions from elsewhere | The control's own uncertainty is added |
| **None** | Raw readout | Labelled `no control` |

- The control is handled exactly like the target: same patterns, masking, windows and strand rule.
- Damask reports how well the control matches in base and neighbouring-base content, and warns when it is far off. It does not judge whether the control is right for the question.
- A control that already contains the signal removes it. A control that lacks the nuisance leaves it in. The documentation says so with one example of each.

## 3. Calibrated detectors

| | Strand detector | Activity detector |
|---|---|---|
| Question | Does this gene set carry a strand-specific pattern, or match a frozen signature? | Is the strand pattern different between two groups of genes, such as active and inactive? |
| Measure | Sense minus reverse complement | That measure in group X minus group Y |
| Control | Built in | Built in |
| Needs | Sequences with a known direction | The same, for both groups |
| Cannot see | Patterns equal on both strands | The same |

**Calibrated scope:** 3 and 4 letters, contiguous or with **symmetric** gaps (spacing that reads the same in both directions, such as positions 0,2,4 or 0,1,5,6). Strand mode cannot use asymmetric gaps such as 0,1,3, because the reverse complement falls on a different pattern; these return `untested`; at least 30 units per group, effective number at least 20, largest unit at most 20%; every word count at or above 15; family labels supplied; the examined settings (100-base control window, at least 5 shuffles, at least 999 omnibus resamples, 1,000 strand flips; `DMK-S47`). Results inside it are labelled `calibrated`. Outside it, or with a custom control, the detector still runs and says `outside calibrated scope`, with the reason. Counts that are too sparse give `untested`.

**Why the activity detector uses strand differences.** False results of 400, 100 genes per group, built-in control, no real pattern (about 20 expected):

| One group contains | Direct two-group | Strand difference |
|---|---:|---:|
| Islands, balanced between strands | 53 | 19 |
| Islands, unbalanced | 42 | 15 |
| Nothing | 25 | 16 |

It costs sensitivity. With a pattern planted in one group only, it was found in 40%, 77% and 97% of runs at 10, 15 and 20 copies per 2 kb gene. The direct method found 58%, 96% and 100%.

**Known limit: very strong strand skew in short regions.** Strand detector, 300-base islands in every gene, built-in control, 400 runs per pattern (20 expected): at GC skew .10, 12 to 27 false results across five contiguous and symmetric gapped patterns; at GC skew .29, 15 to 41. The README states this, and the detector warns when it finds local skew this strong.

**Direct comparison** of high and low activity stays in the core, uncalibrated. Controlled random-insert libraries are the natural next detector, after version 1.0 and with their own exam.

**Checks in every detector run:**
1. *Strand flip.* Reverse-complement each family at random, 1,000 times. About 5% should reject; above 8% the row is labelled `failed self-check`. In simulation, sound data gave 5%, error bars halved on purpose gave 32%, and labelled but ungrouped copies gave 40%. **It misses unlabelled copies and composition effects.** For the activity detector the flip is done within each group.
2. *Warnings* for duplicate sequences across families, repeated decoys, and inputs shared between signature, decoy and target.

## 4. Exploration

Returns collections of words, word groups and gap patterns that appear to carry signal after lower orders are removed.

- Ranked by effect size and reproducibility, with p-values shown beside them.
- Words that cannot be told apart are listed as a group. No single word is named as the culprit.
- Any number of datasets, controls and masks can be tried. Each attempt can be logged to a ledger, and a false discovery rate across logged rows is available.
- Every output carries: *"Leads, not findings. Trying several masks, controls or groupings makes the p-values optimistic. Confirm on data you have not used."*

A lead is confirmed by freezing it and running a detector on fresh data.

### 4.1 Signature map (first job after the version 1.0 freeze)

> **Method settled on 26 December 2026 in [`HANDOFF_NEON_MAP.md`](audit/HANDOFF_NEON_MAP.md), which wins where they differ.** The 100 kb starting size below proved too small: halves of the same window barely agreed. Tracks use 3-letter words in 500 kb windows.

Approved by O.J.R., 24 December 2026. Shows where along a chromosome each frozen signature is strong, weak or reversed. It is an exploratory view, ships after version 1.0, and does not reopen the freeze or delay the transfer study.

- **Compute once, project many.** Estimate the whole control-subtracted top-order vector in each window (starting size 100 kb, no overlap, repeats masked), and store it with its uncertainty. Each signature is then a projection of that stored vector, so adding one costs almost nothing.
- **Any number of signatures.** A signature is shown as a main track if its one-sided 95% lower limit for reproducibility is at least 0.7. Others may be shown, labelled "not reproducible enough".
- **Group signatures that say the same thing.** One contiguous 3-letter pattern shape has only 27 independent directions, 15 of them strand-specific; a 4-letter shape has 81 and 36. Past that, extra signatures are mixtures of earlier ones. Report how many independent directions the library covers, and cluster similar signatures.
- **Strand is fixed to the chromosome's plus strand.** Gene direction is drawn alongside, because a transcription-linked signature should reverse with it.
- **Each track shows** the estimate, its uncertainty and its rank against decoy signatures. A false discovery rate covers all windows and signatures together. Neighbouring windows are not treated as independent.
- **One long-region check first.** One simulation, with settings and pass level written down beforehand: null sequence, and mixed composition, at the chosen window size. If it fails, the map shows estimates and decoy ranks without p-values.
- **Hold-outs.** Human maps use chromosomes 17, 20, 21 and 22 only until the main transfer test is finished. The signature library is fixed before any other chromosome is opened.
- **In the paper** the map gives context and leads. The headline remains the planned transfer tests.

## 5. Tests before release

**Core: accuracy.** On simulated data with known truth, for one dataset, two datasets and strand, with each kind of control: 95% intervals cover the true pooled value, with a lower 95% limit of at least 93%; the reproducibility limit does the same at true values .5, .7 and .9. This includes composition mixtures, where the *pooled* value is the truth.

**Detectors: final exam.** Run once on frozen code with new seeds, 2,000 runs per setting, 3 and 4 letters, both detectors.

| Part | Settings | Pass if |
|---|---|---|
| False positives, ordinary | No composition change; constant skew; balanced islands; strong unrelated pattern; very uneven gene lengths; labelled families; the smallest allowed dataset; unequal group sizes | Upper 95% limit at most 7% |
| False positives, strict level | Every false-positive setting in this table, also counted at p ≤ .01 | Upper 95% limit at most 2% (ordinary) or 4% (stress and combined) |
| False positives, combined | Unbalanced islands with very uneven lengths and labelled families; short masked fragments with leftover repeats; for the activity detector, the same planted pattern in both groups | Upper 95% limit at most 10% |
| False positives, stress | Unbalanced islands (200 and 300 bases, GC skew .10) in every gene, in both groups or only one; first kilobase with GC skew .20 | Upper 95% limit at most 10% |
| Known limit, reported and not gated | The same islands at GC skew .20 and .30 | None. The curve is published |
| Power | 5, 10, 15 and 20 copies per 2 kb gene, 100 genes per group | At least 90% found at 20 copies. Full curve published |
| Direction | Reversed pattern | Labelled `reversed` in at least 99% of significant runs |
| Batch | 200 comparisons, 0 or 20 real, simulated as sequences and run through the public batch function | Average false discovery rate at most 6% |
| Labels | Out-of-scope inputs, custom control, halved error bars, sparse counts | Correct label in at least 99% of runs |

**What every false-positive setting must cover.** Both forms of each detector: a frozen signature and the omnibus test. The frozen signature is tested in two directions: an ordinary pattern, and one pointing along the composition bias itself, which is the hardest case (`DMK-S43`, added before the exam but after coordinator test runs). Report how many runs were untested; a setting with fewer than 95% tested fails. On a sample of runs, the exam's fast route must give the same answer as the public functions.

**What the exam does not show.** It grades the detectors. It does not grade the choice of a source signature, two-group signatures, or the study's final verdict, which has its own rehearsal ([transfer plan §11.3](SIGNATURE_TRANSFER_PLAN.md)). Do not claim exact 5% or 1% error rates; quote the measured rates and limits.

**One retry, fixed now.** Both runs are published. With this many settings a sound tool can miss one by chance. A setting that misses is rerun once with 10,000 new runs, and that result is final. No setting or limit changes after the exam starts. If a setting still fails, the calibrated scope is narrowed to exclude it.

**Result, 25 December 2026: passed** (`d974e70`, code `22afdaf`). Of 332 false-positive and accuracy rows, 8 missed first time and passed the retry; none failed. Pooled false positives were 4.0% to 4.9% at .05 and 0.6% to 1.0% at .01, by group and form. The exam is not run again.

**Exploration** is not examined for false positives. It is tested only for correct arithmetic, grouping and labels.

## 6. Freeze

**Frozen as `v1.0.0` on 25 December 2026**, after the exam, the external audit (log passes 10 to 15) and the control gate. Reopen only for:

- a wrong core readout;
- a detector failing **inside** its calibrated scope;
- a new detector, which brings its own exam.

A surprising result outside the calibrated scope, or from a user's own control, is not a reason to reopen.

## 7. The paper

**Headline: transfer.** A signature frozen in one dataset is tested in independent sequence sets, without lining anything up on an event. The detectors support this; they are no longer the centrepiece (O.J.R., 24 December 2026).

1. The core idea: describing whole datasets by the structure left after lower orders are removed, then freezing that description.
2. Transfer where the answer is known: 22 proteins, test-tube signatures matched to in-cell data ([transfer plan §11.2](SIGNATURE_TRANSFER_PLAN.md)).
3. Transfer where it is not: one contest between rival explanations, decided by the ordered verdict table (§11.3 there). "Unresolved" is an acceptable result. Any new biology rests on this, not on exploratory lists.
4. The two detectors, with their exam, as the evidence that the test can be trusted.
5. The open interface, with one worked example of a user-supplied control.
6. The signature map, for context and leads.

**Novelty** (survey, 24 December 2026, corrected the same day after the closest paper was read). *Could someone get the same result easily with another tool?* **Partly, yes.** A short script of about 56 lines reproduced the core calculation, and existing work already gives the lower-order-removed vector (Posfai et al. 2025) and uses the same kind of log-linear test on bases at fixed positions around point mutations (Zhu et al. 2017, MutationMotif). The survey did not find the whole workflow in one place, which does not prove it is absent.

- **Anchored against unanchored.** MutationMotif asks which bases, at set distances from a mutation, influence it. Every sequence is lined up on an event. Damask has no event: it counts a pattern wherever it occurs across whole sequences, and compares whole datasets. The interaction term is shared; the question, the data and the sampling are not. Unanchored counting brings overlapping words, dependence within genes and mixed composition, which is why whole-gene uncertainty and the control step are needed.
- **We may say:** "Log-linear tests of high-order interactions exist for bases aligned on an event such as a mutation (Zhu et al. 2017). We apply the same decomposition to unanchored patterns across whole sequences. To our knowledge, ours is the first packaged workflow for testing whether such a signature, frozen in one dataset, recurs in independent sequence sets, with whole-gene uncertainty, composition control and decoy ranking." Add "calibrated" only after the exam.
- **We must not say** that the interaction term is new, that comparing word use between two sequence sets or strands is new in general, or that others could not do this.
- **The paper compares against** the short script, a log-linear test with independent counts, and a Markov-corrected profile method.

**Fairness.** An earlier version of this section said MutationMotif gave 100% false results. That comparison was unfair and is withdrawn: it left out the tool's matched control and used overlapping words, which is outside its intended use. In a fairer two-group simulation, the independent-count test and whole-gene resampling did equally well on plain data (4.0% and 3.8%) and on skewed islands (4.3% and 4.5%). They differed only on heavy repeats, a fifth of each gene (100% and 7.0%). The advantage of whole-gene uncertainty is therefore specific to dependence within genes, and the paper must say so.

## 8. Order of work

1. Overseer checks Neon's signature repairs (`DMK-S29`–`S38`).
2. Neon adds: user controls, the activity detector, the strand flip, labels and the exploration view. Most of the rest exists.
3. Freeze, exam, external check, control gate, version 1.0.
4. After the freeze: the 22-protein known-answer test, then the contest. The signature map (§4.1) runs alongside and never holds them up.

## 9. Approved by O.J.R., 24 December 2026

1. The three layers, and "warn, do not block".
2. Two calibrated detectors in version 1.0: strand, and activity by strand difference.
3. The calibrated scope in §3 and the pass limits and single retry in §5. The numbers are proposals, and the exam tests them.
4. The freeze rule in §6.
5. The stress test's pass level is GC skew .10 (200- and 300-base islands). O.J.R. confirmed this on 24 December 2026, knowing it was set after seeing the coordinator's results at .10 and .29. Stronger skew is reported as a known limit.
6. After Astra's review: the known-answer transfer test, and the exam additions in §5 (strict level, combined settings, both detector forms, a real batch test). The new limits were set by the coordinator before any result at p ≤ .01 or for the combined settings was seen.
