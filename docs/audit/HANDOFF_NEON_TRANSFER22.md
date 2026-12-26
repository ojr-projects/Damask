# Handoff to Neon: the 22-protein transfer test

**25 December 2026. From: Opus 5.6 (overseer).** Approved by O.J.R. The question, pass rule and limits are in [`SIGNATURE_TRANSFER_PLAN.md`](../SIGNATURE_TRANSFER_PLAN.md) §11.2, which wins if this document differs. Everything here was fixed before any of the 22 proteins' files was opened for this test.

**In one line:** does a protein's signature, frozen from test-tube binding, pick out that protein's in-cell binding from all the candidates?

## 1. Two jobs, with a stop between them

| Job | Contents | Data |
|---|---|---|
| **1. Build and rehearse** | §§3 to 6, on made-up sequence. Commit, hand back, **stop** | No file belonging to the 22 proteins is opened |
| **2. The one run** (only after the coordinator clears job 1) | Freeze the sources, commit them, then open the targets and score once | The 22 proteins |

Use Damask `v1.0.0` unchanged: `src/` must equal the tag. Work on a new branch `transfer-22` from `main`, in its own worktree. Run everything in `/home/oliver/code/Damask/.venv` with that worktree's `src` first on the path (and the same compiled file, SHA-256 `88912770…97fc0`), and record both. If you find a library fault, stop and report it.

## 2. Hard limits

- **Chromosomes 1, 3, 17, 20, 21 and 22 only.** Filter peak files to these while reading them, and keep only these from the genome file. Nothing about any other chromosome is counted, printed or saved.
- Never open the `fg.fa`, `bg.fa` or `bg1x.fa` files in `/home/oliver/data/chip/`. They include held-out chromosomes and have no coordinates.
- Seeds, limits, protein list and rules do not change after job 1 is cleared.
- One score. No second protein set, SELEX set, word length or control after a result is seen.

## 3. Sources (test tube)

- Files: `/home/oliver/data/selex/<PROTEIN>_*/{fg,bg}.fa`. If a protein has several sets, use the one with most `fg` records, then the longest insert, then the first by name. Skip a set whose `fg` or `bg` file is missing (five in the collection have broken links).
- Check in `truth.json` that the named protein matches the folder. A mismatch drops the protein.
- Remove exact duplicate reads within each class. No read cap.
- Signature: `kind="contrast"`, bound against that set's own unbound input, `strand_mode="both"`, built-in control at its defaults, pattern 0,1,2,3. Also build 0,1,2 as the secondary version.
- Resampling units: 200 random blocks of reads per class, as in [`run_v1_control_gate.py`](../../sandbox/run_v1_control_gate.py).
- **Reproducibility rule:** split the reads into two random disjoint halves, build both, and require the one-sided 95% lower limit from `reproducibility_cosine` to be at least 0.70. A protein that fails or is untested is dropped from both sides. It gets no second set. The 4-letter result alone decides who is dropped.

## 4. Targets (in cells)

- Peaks: `/home/oliver/data/chip/_downloads/<PROTEIN>_*.bed.gz` (one each, narrowPeak, hg38). Genome: `hg38.fa.gz` in the same folder; lower case marks repeats.
- **Region:** 201 bases centred on the summit (column 2 plus column 10). Where two regions of one protein overlap, keep the one with the higher signal (column 7), then the first by position. Drop any with a base other than A, C, G or T. Keep at most the 5,000 strongest.
- **Background:** five regions per peak from the same six chromosomes, 201 bases, touching no full peak interval of **any** of the 22 proteins, and not overlapping each other within a protein. Match each to its peak on G+C (bins of 2 percentage points) and repeat fraction (0; up to .25; up to .5; up to .75; up to 1). If a bin runs out, move to the nearest G+C bin and count it. Draw separately for each protein.
- Ignore case when counting words. Save coordinates for every region.
- Target vector: `kind="contrast"`, peaks against background, same pattern, strands and control. Each region is one unit.
- **Support:** at least 300 peak regions and a `tested` status. A target that fails drops its protein from both sides. Decide this from counts only, before any score is computed.

**If fewer than 12 proteins remain at any point, stop: the verdict is "inconclusive".** If that happens at the source stage, no target file is opened.

## 5. The score and the verdict

With *n* proteins left, for the 4-letter pattern:

1. Cosine between every source's excess vector and every target's excess vector: an *n* × *n* table, sources in rows.
2. Subtract each row's mean and each column's mean, and add back the overall mean.
3. In each row, rank the protein's own target among all *n*, highest first. **Ties count against it.**
4. **Statistic:** the mean of those ranks.
5. **p-value:** 99,999 random reassignments of target labels, one-sided, p = (1 + number as good or better) / 100,000.

| Verdict | Rule |
|---|---|
| **Pass** | p ≤ .01 **and** the correct target is in the top three for at least half of the proteins |
| **Inconclusive** | Fewer than 12 proteins |
| **Fail** | Anything else |

The script prints the verdict itself. The 3-letter version is reported and cannot rescue a failure.

**Comparators, same regions, reads, proteins, ranking and shuffles** (fix the exact formulas in code during job 1):

| Name | Vector over the 256 words, bound minus unbound |
|---|---|
| Lower-order only | Log word probability predicted from single-letter and neighbouring-pair frequencies, with its mean removed |
| Short script | Top-order part of log word frequencies, no control and no error bars |
| Markov-corrected | Log of observed over expected count, expected = N(abc) × N(bcd) / N(bc), with its mean removed |
| Plain counts | Log word frequency, with its mean removed |

For each, report the mean rank, p, top-three count, and the paired difference in rank from Damask (sign-flip test over proteins, 99,999 flips, two-sided). **Two claims are limited in advance:**
- The paper may say "top-order structure is what transfers" only if Damask's mean rank is better than the lower-order signature's with paired p ≤ .05.
- It may say "Damask does better than" a comparator only on the same terms.

**Always report:** the full table before and after centring, results without centring, how often the right target ranks first, and who is confused with whom. Repeat the shuffle within these families only, to ask whether the match is to the protein or just to its family:

- ETS: ELF1, ELK1, ELK4, GABPA
- E2F: E2F1, E2F4
- Nuclear receptors: ESRRA, HNF4A, NR2F1, THRB
- E-box: MNT, USF1
- bZIP: NFE2, NFIL3
- All others alone

With so few family members this second shuffle has little power. Report it as descriptive.

## 6. Rehearsal (job 1)

Run the whole script on made-up data through the same code path, with only the file loaders replaced.

| Check | Must show |
|---|---|
| Planted match: 22 made-up proteins, each with its own 6-letter word, 20-base reads and 201-base regions of differing G+C | Pass |
| No match: the same, but target words unrelated to source words, 20 full runs | At most 1 pass |
| Scoring step alone: 2,000 random tables with an added column effect, for *n* = 12 and *n* = 22 | p ≤ .01 in at most 1.6% of tables |
| Protein drop-outs: 11 left, and 12 left | "Inconclusive" and a normal verdict |
| A peak file with entries on other chromosomes | None reaches any output |
| Broken link, tied ranks, too few peaks, name mismatch | Each handled as written above |

You may check that the 22 proteins' files exist, by name only. Test the real-file readers on **CTCF** peaks (not in the test) and on the MAX reads used in the control gate, and time them.

The real run must refuse to start if the tree is not clean, `src/` differs from `v1.0.0`, or a result already exists. If it crashes before any score is computed, stop and report it; the coordinator clears a restart.

## 7. Job 2, once cleared

1. Build the sources. Commit the frozen signature files, their hashes, the kept and dropped proteins and the reproducibility table. Push.
2. Only then open the targets, apply the support rule, and score once.
3. Commit the result unedited, whatever it says, with the region coordinates (each file under 50 MB).
4. Add rows to `safari_ledger.tsv` for every source, target and score, including dropped ones.
5. Hand back. Do not interpret beyond the verdict table, start the contest or the map, or open any other chromosome.

## 8. Hand back after job 1

The commit, the rehearsal table with counts, run times, the exact comparator formulas, and anything here that was unclear or looks wrong. **Challenge the design now. It cannot change later.**

## 9. Job 1 check and clearance for job 2 (26 December 2026, Opus 5.6)

Job 1 at `27d764e` is accepted, with one fix needed first (`DMK-S49`). Job 2 is **cleared as soon as steps 1 and 2 below are done**; no second check by the coordinator is needed.

1. In `_source_worker_job2`, replace `info.update(sel)` with `info = {**sel, **info}`. Today a protein dropped for poor reproducibility is recorded as `dropped:None`. Add a test on made-up reads that such a protein keeps `reproducibility_below_0.70`.
2. Run the full test suite. Commit and push. Compared with `27d764e`, `sandbox/run_transfer22.py` must differ by that one line only. If anything else needs changing, stop and report it.
3. Run job 2 as in §7. The rehearsal does not need repeating: the line is used only in job 2 and touches no number.

If the lower-order comparison comes out in Damask's favour but the main verdict is not Pass, no claim follows from it. The claims in §5 apply only after a Pass.
