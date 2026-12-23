# External re-verification of `v0.1.0-rc2`

- **Commit audited:** `1ee1f52` (code last changed in `00598e6`), 23 December 2026
- **Auditor:** Claude Opus 5.6, read-only, one agent, own scripts and seeds
- **Checks:** the 28 steers of [`FEATURE_COMPLETE_EXTERNAL_AUDIT.md`](FEATURE_COMPLETE_EXTERNAL_AUDIT.md) and the claims in [`HANDOFF_RC2_REVERIFICATION.md`](HANDOFF_RC2_REVERIFICATION.md)

## 1. Verdict: CONDITIONAL GO

**M1 stays closed.** rc2 fixes most of the last audit, and the statistical core needs no redesign. Seven blocking items remain: five of the original steers are only partly fixed, and two problems are new.

| | Resolved | Partly | Not resolved | Not checked |
|---|---:|---:|---:|---:|
| Blocking (17) | 12 | 5 | 0 | 0 |
| Wording (11) | 9 | 2 | 0 | 0 |

New steers: 2 blocking (`[DMK-S17]`, `[DMK-D13]`) and 3 wording (`[DMK-S18]`, `[DMK-S19]`, `[DMK-D14]`).

The two that matter most:

1. **Committed results do not match the release.** Rerun at the tag, `validate_real_data.py` and benchmark B5 both return **FAIL**, on the *N. meningitidis* DUS check. The committed files say PASS because they were made before the last code changes.
2. **The new four-word grouping gives words a score that is not theirs.** In the default *E. coli* scan one word has its own z of -1.0 and is reported at -20.7.

**Tag:** `v0.1.0-rc1` and `v0.1.0-rc2` exist locally and on the remote. `v0.1.0-rc2` points to `1ee1f52`.
**Tests:** 419 passed, 31 warnings (`OMP_NUM_THREADS=4`).

Counts below are runs with at least one call, out of runs simulated. Square brackets are exact 95% intervals. The target is .05 unless stated.

## 2. Status of every steer

| ID | Status | Evidence |
|---|---|---|
| `DMK-S1` | **PARTLY** | Strong motifs are fixed. Weaker ones still give runs that name only wrong words. See 3.1. |
| `DMK-S2` | RESOLVED | Null labels, 15% microsatellites: mask p-values 12/300 [.021, .069], cards the same, words 16/300 [.031, .085]. The three uncalibrated columns are gone. One nominal column remains: `[DMK-S19]`. |
| `DMK-S3` | **PARTLY** | Single sequences are fixed. One long sequence plus several short ones has no power and gives no warning. See 3.2. |
| `DMK-S4` | RESOLVED | `E1` raises an error in `scan_background()` and in the calibrated CLI. The advice to use it is gone. |
| `DMK-S5` | **PARTLY** | Two-letter contrasts and GC islands are fixed. The trend test still fails at r=3. See 3.3. |
| `DMK-S6` | **PARTLY** | Dominant sequences are fixed. Corpora of 2-4 sequences give false calls through a rounding fault. See 3.4. |
| `DMK-S7` | RESOLVED | r=5, 500 x 200 nt: at GC .20 and .27 all cards are `untested` (60/60 each; also 60/60 without GC strata). The "active cells only" change does not reopen the fault, because the main mask test still uses every cell. Just above the floor (GC .36) false cards are 37/400 [.066, .125]; at GC .50, 22/400 [.035, .082]. |
| `DMK-S8` | RESOLVED | Untested masks are labelled `untested` in the API and the CLI. |
| `DMK-S9` | RESOLVED | B3 rerun: AUC .922, none dropped, identical to the committed file. |
| `DMK-S10` | **PARTLY** | The control is now a true cycle 0, but from a different library than the MAX sample. See 3.5. |
| `DMK-D1` | RESOLVED | B4 rerun reproduces both STREME directions exactly. The claim is gone. |
| `DMK-D2` | RESOLVED | HOMER is GC-normalised and there is a GC-matched arm. My 400-run Damask check: mismatch 22/400 [.035, .082], matched 24/400 [.039, .088]. HOMER, STREME and `lsgkm` in B2a were read, not rerun. Remainder in `[DMK-D14]`. |
| `DMK-D3` | RESOLVED | CS1 rerun is identical. The pairing claim is withdrawn. Remainder in `[DMK-D14]`. |
| `DMK-D4` | RESOLVED | CS5 rerun is identical, with the column-permuted control beside it (5' site 8 words against 5; 3' site 7 against 0). |
| `DMK-D5` | RESOLVED | The claim is withdrawn in the script and logs. |
| `DMK-D6` | RESOLVED | Two active labels, with effect sizes first. |
| `DMK-D7` | RESOLVED | `O3` and `O6` dropped, `O7` merged into `O5`, the rest narrowed. No new literature search was made. |
| `DMK-S11` | RESOLVED | Stated in the README. My r=5 word rates were 24/400 (GC .50) and 31/400 [.053, .108] (GC .36), in line with "about 7%". |
| `DMK-S12` | **PARTLY** | The README calls it "a small smoothing bias on very sparse strata". The audit measured 82/200 false positives on short, near-deterministic chains. Give that figure. |
| `DMK-S13` | RESOLVED | `cluster_ids` added and the limit documented. By reading. |
| `DMK-S14` | RESOLVED | 0/200 [0, .018] false r=2 calls on 60-nt reads. |
| `DMK-S15` | RESOLVED | K=8 warns at 500 permutations and stops at the advised 560. |
| `DMK-S16` | RESOLVED | Strand is inherited, convergence failures are counted, API and CLI defaults agree. By reading and the test suite. |
| `DMK-D8` | RESOLVED | The exact order is in the README. |
| `DMK-D9` | RESOLVED | Repeat and duplicate warning is in the README. |
| `DMK-D10` | **PARTLY** | Ratios are described correctly. The "core in top 10" check still decides PASS or FAIL, its 27-42% chance pass rate is not stated, and it now fails (`[DMK-D13]`). |
| `DMK-D11` | RESOLVED | CS2 rerun is identical; one-per-family still gives 79 rejected words. |
| `DMK-D12` | RESOLVED | Edits are present. I did not look the references up again. |

**Signed `C7` (extra item):** correct. Planted `ACG` gives t = +3.9 to +4.3; planted `CGT` and `TAG` give -4.4 to -4.0; 20/20 significant each.

## 3. What is left on the five partly fixed blocking steers

### 3.1 `DMK-S1`: weaker degenerate motifs still name only wrong words
- **Where:** `calibration.py:1282` (detection), called only inside the peeling loop.
- **What:** default scan, 100 sequences of 2 kb. "Per word" is the mean number planted per sequence. The last column is runs that rejected something but none of the planted words.

| Planted | Per word | rc2: any call | rc2: only wrong words | rc1: only wrong words |
|---|---:|---:|---:|---:|
| `TAG` + `TCG` | 3 | 82/200 | 34/200 | 44/200 |
| `TAG` + `TCG` | 4 | 146/200 | **26/200** [.087, .185] | 67/200 |
| `TAG` + `TCG` | 5 | 190/200 | 11/200 | 100/200 |
| `TAG` + `TCG` | 8, 20 | 400/400 | 0/400 | 261/400 |
| `CACG` + `CATG`, both strands | 3 | 139/200 | **36/200** [.129, .240] | 89/200 |
| `CACG` + `CATG`, both strands | 4 | 183/200 | 11/200 | 124/200 |
| `CACG` + `CATG`, both strands | 8 | 200/200 | 0/200 | 156/200 |

- **Why:** a word can pass Holm without passing the stricter peeling threshold (1e-4). It is then rejected alone and the grouping is never tried. The builder tested only strong motifs, where detection is 100%.
- **Fix:** try the grouping for every rejected word. Raising `peel_alpha` to .01 cut the rate at 4 per word to 9/200 [.021, .084], so this route works.
- **What held:** a single planted word was never grouped (0/300). Unequal pairs (10:4 to 10:10) always included a true word (800/800). Null error was 16/400 and 17/400 with grouping made easy to trigger.

### 3.2 `DMK-S3`: uneven corpora lose all power silently
- **Where:** `calibration.py:799-801`. The rule counts blocks but ignores their size. Eight short contigs count as eight blocks, so the long sequence is not divided.
- **Evidence:** planted `ACGT`, r=4:

| Corpus | Found |
|---|---:|
| 45 kb alone | 60/60 |
| 45 kb + 5 x 300 nt | 60/60 |
| 45 kb + 7 x 300 nt | **0/60** |
| 100 kb + 8 x 1 kb | **0/60** |
| 45 kb + 10 x 4.5 kb | **0/60** |
| 3 x 49 kb + 6 x 300 nt | 2/60 |
| 200 kb + 6 x 2 kb | 38/60 |
| 1 Mb + 5 x 300 nt | 60/60 |

  No run was labelled `insufficient_blocks`. A plasmid or BAC with a few small contigs is an ordinary input.
- **Fix:** use the effective number of blocks, 1 / sum(share of bases squared), for both the scaling rule and the fail-closed rule.
- **What held:** tandem repeats in single sequences of 4, 5, 6.5, 10 and 20 kb gave 57/1000 [.043, .073] in total, and 45-600 kb gave 50/1200. Five sequences of 700 nt gave 12/200, four of 900 nt 5/200. Power was 60/60 at 45, 75, 300 and 410 kb. Below 4 kb the scan returns NaN with a warning.

### 3.3 `DMK-S5`: the trend test (`C5`) still reports composition as r=3 interaction
- **Where:** `contrasts.py:1948`, `permutation_trend_c5`. The fix covers r=2 only, and the README mentions only r=2.
- **Evidence:** independent bases, purine content following the covariate, default settings, r=3:

| Design | Masks | Words |
|---|---:|---:|
| purine shift 5%, exponential covariate, 1,000 sequences | **51/200** [.196, .321] | 18/200 [.054, .139] |
| purine shift up to 20 points, uniform covariate, 200 sequences | **48/200** [.183, .305] | **37/200** [.134, .246] |

  The first audit reported this (98/400 and 70/400 for masks).
- **Fix:** subtract each read's own shuffle expectation, or mark `C5` descriptive unless a base-shuffled control is run beside it.
- **What held:** a 20 Mb genome with 400 GC-rich islands gives 4/100 [.011, .099] at the new 1 kb window, against 25/60 at the old 5 kb.

### 3.4 `DMK-S6`: false calls when there are only a few sequences
- **Where:** `contrasts.py:2381` (words) and `:2388` (masks).
- **What:** with n sequences, flipping signs gives only 2^(n-1) distinct results, so p cannot honestly go below about 2^-(n-1): .5 for two sequences, .25 for three. The code compares equal numbers that differ in the last decimal place, misses the ties, and reports p = .002.
- **Evidence:** random sequence, r=3 words, one mask. "Corrected" counts ties to within 1e-9. I tested the correction on words only; masks show the same fault (`C7`, two sequences: 43/400).

| Sequences | Lowest honest p | `C7` as shipped | `C6` as shipped | Corrected, `C7` and `C6` |
|---|---:|---:|---:|---:|
| 2 x 20 kb | .5 | **52/400** [.099, .167] | **45/400** [.083, .148] | 0/400 |
| 3 x 3 kb | .25 | **39/400** [.070, .131] | **32/400** [.055, .111] | 0/400 |
| 4 x 5 kb | .125 | 17/400 | 10/400 | 0/400 |
| 12 x 3 kb | <.001 | 17/400 | 21/400 | 17/400, 21/400 |
| 40 x 2 kb | <.001 | 14/400 | 23/400 | 14/400, 23/400 |

  The handoff's 5/100 for three sequences of 3 kb looks right only because of this fault. The correct number is zero.
- **Fix:** count ties with a small relative tolerance, for words and masks. Return NaN with a warning when 2^-(n-1) exceeds alpha.
- **What held:** one 20 kb sequence with thirty of 400 nt gave 13/200 (`C7`) and 9/200 (`C6`), against 104/200 and 127/200 before.

### 3.5 `DMK-S10`: the MAX control comes from another library
- **Where:** `validate_real_data.py:42` and `run_cs04_triad_and_spikein.py:120`. Both take the first file whose name contains "ZeroCycle", which is `ZeroCycle_TAGCGA20NCG`. The MAX sample is `TGACCT20NGA`, and its own cycle 0, `ZeroCycle_TGACCT20NGA_0_0_ERR196017`, is in the same folder. B3 uses it.
- **Effect:** small. On three subsamples, 46-55 rejected words with the wrong library and 43-50 with the right one; `concentrated` throughout.
- **Fix:** name the matched file, as the first audit asked, and rerun both drivers.

## 4. New steers

### `[DMK-S17]` `[BLOCKING]` The four-word group gives its score to words that have no evidence
- **Where:** `calibration.py:1282-1371` (test) and `:1492-1521` (scores overwritten); the same logic is in `stats.py:1277` and `:1537`.
- **What:** the test asks whether two words up and two down fit better than the best single word by 5%. It does not ask whether each of the four words departs from expectation. When two of the four are rare, a word with no departure can be included. All four then get the group z and p, replacing their own.
- **Real data:** default *E. coli* scan (orders 3 and 4, span up to 6): 37 groups, 148 words. For 14 of them the word's own z (`delta_hat / se_delta` in the same row) is below 4.2, the weakest z rejected outside groups. Examples:

| Mask | Word | Own z | Reported z | Reported p |
|---|---|---:|---:|---:|
| (0,1,4,5) | `ACGC` | -1.0 | -20.7 | 3e-35 |
| (0,1,3,4) | `AATC` | -1.2 | -17.0 | 5e-29 |
| (0,2,4) | `ACG` | -1.2 | -8.2 | 1e-11 |

- **Known truth:** I drew three-letter windows from a table in which `TTG` sits exactly at its expected count (base composition .35/.15/.15/.35). Grouping rejected such words in 78/200 runs at half effect size and 90/200 at .9. One row, at the first step: own z .5, reported z 6.8, p = 8e-9.
- **Fair comparison:** ordinary peeling already rejects these words often, because removing one word changes the null for its neighbours: 68/200 and 191/200 in rc1, 102/200 and 199/200 in rc2. With peeling switched off it is 4/200 at each effect size. So the grouping adds to an existing weakness. What is new is a z and p that contradict the estimate beside them.
- **Consequence:** ranking by `z_score` now ranks group scores. In *N. meningitidis*, eight of the ten top words are group members and none is part of the DUS. Ranking by own z does not bring a DUS word back either, so this fix alone will not turn that check green.
- **Fix (not prototyped):** keep each word's own z and p, put the group z and p in separate columns, and group only when all four words pass a stated threshold on their own. Rank and gate on the word's own score.
- **Reproduction:** `grp.py`, `zero.py`, `last.py`.

### `[DMK-D13]` `[BLOCKING]` Committed results do not regenerate at the release tag, and two checks fail
I exported `1ee1f52` to a scratch folder and ran every driver there, plus benchmarks B3, B4 and B5. B1 and B2 were not rerun.

| File | Result at the tag |
|---|---|
| CS1, CS2, CS3, CS5, `validate_nulls`, `validate_power_and_regimes`, B3, B4 | identical, apart from timings |
| `validate_real_data.json` | **status PASS becomes FAIL.** DUS core no longer in the top 10; rejected words 88 to 104. *H. influenzae* 119 to 97. Span-12 scan 2,216 to 2,130 |
| `bench_incumbents.json`, B5 | **PASS becomes FAIL**, same cause |
| `cs04_triad_and_spikein.json` | *E. coli* f1 .196 to .299 and 112 to 103 words; *H. influenzae* 119 to 97; *N. meningitidis* 88 to 104. Labels stay `diffuse` |

- **Why:** these files were written between 11:44 and 11:59. `1a8206b` (12:18) then changed the grouping, which is the likely cause, and only CS1, CS2 and CS5 were regenerated after it.
- The handoff and `AUDIT_LOG.md` quote the old CS4 numbers (`f1=0.196-0.216`) as rc2 results.
- **Fix:** after `[DMK-S17]`, regenerate every JSON and summary at the final code commit, and record that commit in each file. Do not change the DUS check to make it pass; report what it gives and its chance rate.

### `[DMK-S18]` `[WORDING]` Other degenerate motifs still name unplanted words
- Two degenerate positions (`TWW`: `TAA`, `TAT`, `TTA`, `TTT`): 119/200 runs reject only unplanted words, and report some of them as **enriched**. In rc1 it was 148/200.
- Three of four letters (`TAG`, `TCG`, `TGG`): 98/100 runs reject only unplanted words, nearly always the fourth word, `TTG`, as depleted.
- These are equivalent descriptions of the same table, so no test can choose between them. Say in the README and the paper that a rejected word departs from its lower-order expectation, and need not be the word that was selected for.

### `[DMK-S19]` `[WORDING]` `contrasts.tsv` still shows an unlabelled nominal p-value
`rung3_p` is not calibrated. After Bonferroni it gives 80/300 false positives on the null of `DMK-S2`, and 173/200 at GC .30 with r=3 and 4. The calibrated `p_adj` is in the same table. Rename it `rung3_p_nominal`, or leave it out by default.

### `[DMK-D14]` `[WORDING]` Smaller points
- **B2a:** HOMER and STREME have 12 runs, not the 100 requested; 0/12 allows a true rate up to .26. The intervals are in the JSON but not in the summary table.
- **B1 and B2b:** these still call `homer2` directly, without its normalisation. Say so in the tables.
- **CS1:** the note says the signal "reflects" upstream ATGs. Damask tested no three-letter mask there and rejected no words. Say the ATG difference was found by direct counting. The filtered check has only 96 sequences per group, so its zero is weak evidence. On the same data STREME finds one motif and `lsgkm` reaches AUC .914.
- **Speed:** the span-12 *E. coli* scan went from 15.3 s to 28.7 s in the committed files. The 1 kb GC window is the likely cause.
- **Label:** a mask whose follow-up test could not be run is printed as `concentrated`. I saw this in 1 of 720 planted runs.

## 5. Order of work

1. Fix the tie count (3.4), the effective block count (3.2) and the MAX file name (3.5). These are small.
2. Change the grouping once for both `[DMK-S17]` and 3.1.
3. Restrict or correct the trend test (3.3).
4. Regenerate all results at that commit, update the summaries and the handoff, and tag rc3.
5. Re-verify only these seven items and the null panel.

`IMPLEMENTATION_PLAN.md` also keeps M1 closed until the Wave 1 control gate passes. This audit does not cover that gate.

## 6. Scope

**Read:** the full `0c67360..1ee1f52` diff of `calibration.py`, `stats.py`, `pipeline.py`, `types.py`, `contrasts.py`, `decomposition.py` and `surrogates.py`, with the surrounding code where a claim depended on it; most of the `sandbox/*.py` diff; both `test_audit_rc2_wave_*.py` files; the README and `LITERATURE_INDEX.md` diffs; the benchmark and case-study summaries; the handoff, audit log and review passes 10-12.

**Not read or read only in part:** `regions.py` and `test_regions.py` (new since rc1, about 3,000 lines, and outside the 28 steers; they need their own review); the full `cli.py` diff; unchanged modules (`ipf.py`, `priors.py`, `counting.py`, `fibre.py`, `masks.py`, `multiplicity.py`) and the C++ sources, which did not change; the other test files.

**Not run:** B1 and B2 in full; HOMER; the suite at `OMP_NUM_THREADS=1`; stratified `E4` grouping; trend tests at r >= 4; any literature lookup.

**Limits:** most error rates come from simulation. `maxent.py` was not opened, held-out chromosomes were not used, and no external data were changed.

**Working files:** `scratch/rc2_reverify/` (gitignored). `sim.py` with `b1.txt` to `b10.txt` covers S1, S2, S3, S5, S6 and S7; `tie.py` covers 3.4; `last.py` covers 3.3, D2, S14 and the DUS ranking; `max.py` covers 3.5; `repo/` with `cmpj.py` and `b5.py` covers `[DMK-D13]`.
