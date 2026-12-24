# Signature comparison tool: version 1.0 scope and final exam

**Draft for O.J.R., 24 December 2026.** For O.J.R., who approves the scope and limits, and for Neon, who builds it.

**Aim.** A tool that compares frozen signatures with many datasets without a fresh round of calibration each time. It does one job, refuses what it was not built for, checks itself on every run, and passes one exam agreed in advance.

**It answers:** does this dataset share a strand-specific pattern with this signature, beyond short-range composition, in which direction, and how sure are we?
**It does not answer:** why. A match can come from function, mutation or something nobody measured.

## 1. Supported uses

| | Version 1.0 | Otherwise |
|---|---|---|
| Comparison | Strand: each gene against its own reverse complement | Two-group and single-corpus comparisons run only with `--experimental`, and are labelled so |
| Patterns | 3 and 4 letters, contiguous or gapped | Refused |
| Genes per dataset | At least 30, with an effective number of at least 20 | `untested` |
| Largest gene | At most 20% of the sequence | `untested` |
| Counts | Every cell at or above the count floor (15) | `untested` |
| Composition correction | Always on, 100-base windows | Cannot be turned off |
| Related genes | The user supplies family labels, or states that there are none | Refused |

The resampling unit is the gene family. "Gene" below means one such unit.

## 2. What each run reports

One row per signature, dataset and pattern:

- `theta_excess`, its 95% interval, p-value and direction (`aligned` or `reversed`);
- alignment, and the uncorrected value beside it;
- rank among each decoy family, with the number of decoys, and a warning if they are less reproducible than the signature;
- number of genes, effective number and largest share;
- `tested`, `untested` or `failed self-check`, with the reason;
- hashes of every input, the version and the seed.

It never prints "transfer supported". That is decided by the rule in the study plan.

## 3. Checks inside every run

1. **Strand flip.** Reverse-complement each gene family at random, 1,000 times, and repeat the test. About 5% should reject. Above 8%, the row is marked `failed self-check` and its p-value is withheld. Below 2%, it is marked conservative.
2. **Input checks.** Duplicate sequences across families, repeated decoys, and a decoy or target that shares input with the signature are refused.
3. **Hash check** on every frozen signature.

**Evidence for check 1** (coordinator, 40 simulated datasets per row, 400 flips each):

| Dataset | Average rejection |
|---|---:|
| Normal; 20 genes; very uneven gene lengths | 4.8%; 5.0%; 5.0% |
| Error bar deliberately halved | 32% |
| Five copies of each gene, flipped as a family | 40% |
| Five copies of each gene, flipped separately | 5% (**missed**) |

So it catches bad error bars and labelled families that were not grouped. It **cannot** catch families nobody labelled, or composition effects. That is why family labels and the correction are compulsory.

## 4. Exploring and confirming

- **Explore:** any number of comparisons. The whole table is ranked, with a false discovery rate (Benjamini–Hochberg) across every row attempted, including separate runs logged to the same ledger. Results are leads.
- **Confirm:** a few comparisons, listed and frozen beforehand, on data not used for exploring. Holm adjustment, at least 19 decoys per family (99 for claims at 0.01), and the study plan's pass rule.

The output states which mode was used. A lead cannot be relabelled as confirmed on the same data.

## 5. The final exam

Run once, on frozen code with new seeds. Every setting has 2,000 runs, for 3- and 4-letter patterns.

| Part | Settings | Pass if |
|---|---|---|
| **False positives, ordinary** | No composition change; constant strand skew; strand-balanced islands; strong unrelated pattern in the target; very uneven gene lengths; labelled families; the minimum allowed dataset (30 genes) | Upper 95% limit at most 7% |
| **False positives, stress** | Skewed 200-base islands in every gene; strongly skewed first kilobase | Upper 95% limit at most 10% |
| **Intervals** | True effects of zero, weak and strong | Lower 95% limit of coverage at least 93% |
| **Power** | Planted pattern at 5, 10 and 20 copies per 2 kb gene, 100 genes | At least 95% found at 20 copies. The full curve is published |
| **Direction** | Reversed pattern | Labelled `reversed` in at least 99% of significant runs |
| **Batch** | 200 comparisons, with 0 or 20 real | Average false discovery rate at most 6% |
| **Reproducibility limit** | True values .5, .7 and .9 | Lower 95% limit of coverage at least 93% |
| **Self-checks and refusals** | Halved error bars; unlabelled duplicates; repeated decoys; too few genes; sparse counts | Each is flagged or refused in at least 99% of runs |

**One retry rule, fixed now.** With this many settings, a sound tool can miss a limit by chance. A setting that misses is rerun once with 10,000 new runs, and that result is final. There are no other reruns, and no setting or limit changes after the exam starts.

**If a setting still fails,** the supported uses in §1 are narrowed to exclude it, or version 1.0 is not released. It does not start another round of patches.

## 6. After the exam

1. Fresh external check of the exam itself, then the plan's small control gate on real data: false-positive control and one known-answer test.
2. Tag version 1.0 and freeze the code, defaults and limits.
3. Reopen only for a wrong result **inside** the supported uses, or to add a new use, which needs its own exam. An odd case outside §1 is not a reason to reopen.

## 7. Known limits to print in the README

- Composition that changes over less than about 100 bases is not fully removed.
- The correction costs power, so a miss is not evidence of no match. Each run gives its interval so that weak and absent can be told apart.
- Exam results come from simulated sequence. Real genomes can differ in ways the models do not cover.

## 8. Order of work

1. Neon finishes the current repairs (`DMK-S29`–`S38`). No new features before that.
2. The overseer checks them. If the composition correction or the reproducibility limit fails, §1 is narrowed first.
3. Neon adds the strand flip, family labels, batch table and refusals.
4. Final exam, external check, control gate, version 1.0.

## 9. For O.J.R. to approve

1. **Strand comparisons only** in version 1.0.
2. **The minimums in §1:** 30 genes, effective number 20, largest share 20%. These are proposals. The exam tests them at the boundary.
3. **The pass limits and single retry in §5.**
4. **The freeze rule in §6.**
