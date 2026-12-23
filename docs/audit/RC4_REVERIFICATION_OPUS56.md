# External re-verification of `v0.1.0-rc4`, and the rc5 fix list

**23 December 2026. Three independent Opus 5.6 auditors plus coordinator re-tests, on a clean clone at `15a9f1e` (code `afa2448`). Synthetic data only.**

## 1. Verdict: NOT CLEARED, two small blocking fixes

All earlier blocking steers are resolved. Two new blocking faults were found; both were reproduced by the coordinator with separate scripts and seeds. Both fixes are local. After rc5, only the changed items need rechecking, not the full audit.

| Item | Status | Evidence |
|---|---|---|
| `DMK-S17` rejection rule | `RESOLVED` | `rejected` matched `p_adj` in 1,320 scans across modes and options; exports correct |
| `DMK-S1` naming of weak pairs | `[WAIVED — O.J.R.]` | Table reproduces exactly and is described honestly. Own seeds agree |
| `DMK-S3` uneven sequences | `RESOLVED` | All eight rc2 designs find the planted word 60/60. Null words 516/13200 |
| `DMK-S5` composition in the trend test | `RESOLVED` | Shuffle expectation exact (6e-17). See `DMK-S24` for a remaining limit |
| `DMK-S6` few sequences in `C6`/`C7` | `RESOLVED` | Refuses correctly in all 30 combinations; alpha and sign correct. See `DMK-S22`, `DMK-S25` |
| `DMK-S10` MAX control file | `RESOLVED` | Read from code; data not opened |
| `DMK-S20` neighbouring-base leak | `RESOLVED` as disclosure | Wording needs `DMK-S24` |
| `DMK-D13` result stamps | `RESOLVED` | Synthetic drivers and summaries reproduce; the DUS failure is reported as a failure |
| Non-CMH `T2a` jackknife fix | `RESOLVED` at r=3 | Tandem null, words 576/10500. Fails at r=4 (`DMK-S21`) |
| Null panel | `RESOLVED` | Words: iid 629/12100, Markov 247/6000, GC mixtures 615/14000. Contrast `C1`: 13–37 of 500. Known-bad comparisons still fail |
| Test suite | 429 passed | One thread |

## 2. New blocking steers

### `[DMK-S21]` `[BLOCKING]` Words whose count equals its expectation are rejected in repeat-only corpora

In a corpus made almost entirely of short tandem repeats, a word can show observed 500, expected 499.9999, and p = 1e-33. Its margins leave it almost no freedom to vary. The leftover from an unfinished fit is divided by an equally tiny variance.

Coordinator runs, default settings, 20 sequences of 2 kb, 200 runs per row (false "observed = expected" calls only):

| Sequence | r=3 | r=4 |
|---|---:|---:|
| All 20-nt tandem repeats | 0 | 170 |
| All 10-nt tandem repeats | 3 | 20 |
| Half repeats (also 1,000 fresh runs) | 0 | 0 |
| One tenth repeats | 0 | 0 |
| Random | 0 | 0 |

The trigger is unusual, and most bad runs print a convergence warning. It blocks because a p-value wrong by tens of orders of magnitude is still reported as a rejection, at default settings.

**Where:** `calibration.py:1208` (tests only `v_mod_s > 1e-10`); `_LEVERAGE_GUARD = 1e-10` at `calibration.py:48` and `stats.py:53`.

**Fix**
1. Treat a word as untested when its leverage is below about 1e-3. Raise the guard in both files and add the matching check to the CMH path. A scratch trial cut three failing designs to 2, 7 and 0 runs per 100 with power intact.
2. Return `NaN` for the word and mask tests of any mask whose fit did not converge, with a warning that names the mask.

**Acceptance:** no rejected word with observed equal to expected (within 0.1%) in 1,000 runs of each repeat-only design at r=3 and r=4; power on planted `TAG` and `ACGT` unchanged. Rerun the real-data drivers and **report how many masks and words become untested**. If that is more than a handful, stop and report, because the guard would then be costing real tests.

### `[DMK-S22]` `[BLOCKING]` `C6` and `C7` still test two-letter masks

`scan_contrast` and `scan_trend` exclude r=2, because differences in base composition between sequences look like two-letter structure. The within-sequence tests do not, give no warning, and the README Quick Start uses `--orders 2,3`.

| Null | Masks called | Words called |
|---|---:|---:|
| `C7`, r=2, G and C content varying between sequences (coordinator) | 141/600 | 118/600 |
| Same, no variation (coordinator) | 16/600 | 19/600 |
| Same variation, r=3 (coordinator) | 41/600 | 29/600 |
| `C6`, r=2, GC variation that differs by position (auditor) | 410/1000 | 254/1000 |

**Where:** `_within_sequence_rademacher_core` in `contrasts.py`. The `C7` docstring claim that G-skew "cannot inflate the null" (`contrasts.py:2501-2503`) is false at r=2.

**Fix:** apply the existing rule from `contrasts.py:1438` (`NaN`, warning, `allow_r2_inference` opt-in) through the API and CLI. Correct the docstring, README line 87 and the Quick Start commands.

**Acceptance:** r=2 is `NaN` with a warning by default in both modes and both routes; r=3 results are unchanged.

## 3. New wording steers (documentation and warnings, no new statistics)

| ID | Change |
|---|---|
| `DMK-S23` | **Shared p-value.** Exactly collinear pairs get the smaller of their two p-values (`pipeline.py:581-588`), though the README says per-word p-values are never overwritten. Use the larger, and say pairs share one |
| `DMK-S24` | **Trend test.** The 8.5% CpG leak was measured on a small corpus. It grows with size: 729/1000 masks and 914/1000 words at 1,000 x 500 nt under full depletion. A moderate shift gave the coordinator 8/100 at that size. r=4 did not leak. Say that absence from *one* shuffled control does not clear a hit, and recommend comparing with many shuffles. Add that mask p-values run at about 10% when the covariate is strongly skewed and composition follows it |
| `DMK-S25` | **`C6`/`C7` with few effective sequences.** Warn when one or two sequences dominate: power is lost, and a long repeat in the dominant one gives false mask calls (124/1000 and 222/1000) |
| `DMK-S26` | **Silent loss of tests.** Warn whenever GC strata are dropped for sparsity, with the share of sequence still used. At 4 kb, r=4, 226/400 runs returned all `NaN` with no warning. Mask p-values are also too small (up to 16%) below about 4 kb |
| `DMK-S27` | **README limits.** Both-strand `E2` needs strand-symmetric sequence. False word calls reach 8–10% at r=4 when a quarter to half of the sequence is tandem repeat (coordinator: 83, 89 and 103 of 1,000). `C1` at r=4 inflates when one class has strongly skewed purine content (236/600 masks) |
| `DMK-D15` | **Provenance.** Record a hash of the compiled kernel in result files, because `git_dirty` cannot see it. State the MAX cycle used by each driver: two use cycle 3, one uses cycle 4 |
| `DMK-S28` | **Tests.** Seven of 17 deliberate faults pass the suite, including the original rc2 `DMK-S17` fault. Add an own-p check for peeled groups, and cover `block_jackknife`, `explore()` and the error split |

## 4. rc5 instructions for Neon

1. On `main`: fix `DMK-S21` and `DMK-S22`, then the seven items in §3. Change no other statistic and tune no threshold beyond the leverage guard.
2. Where §3 says "limits", document them. **Do not try to fix them.** Sign flips for the trend test and new block weights both looked promising in trials, but each needs its own validation and neither is needed now.
3. Commit code first, regenerate all results, run the suite at 1 and 4 threads, get a fresh-context review, tag `v0.1.0-rc5`.
4. Handoff: list every result that changed since rc4, and the untested counts asked for in `DMK-S21`.
5. Do not run the control gate or merge `signature-mode`. Do not mark steers waived.

## 5. Scope

**Not rerun, because they need real data:** `validate_real_data`, `cs01`–`cs05`, `bench_incumbents`. Their counts are Neon's.

**Not tested:** `E4`; background scans under `bh`/`tarone` beyond the rejection rule; decomposition labels; contrasts with three or more classes or matched pairs; contrasts at r=5; real genomes. The `signature-mode` branch was not examined.

**Auditors' reports and scripts** are in the gitignored folder `scratch/rc4_reverification/`. Figures not marked "coordinator" are the auditors' own.
