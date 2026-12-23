# Feature-complete external audit: Damask `v0.1.0-rc1`

- **Commit audited:** `0c67360` (tag `v0.1.0-rc1`), 23 December 2026
- **Auditor:** Claude Opus 5.6, one read-only agent per handoff dimension, with the main findings re-tested by the coordinator on separately written scripts and new seeds
- **Trigger:** `docs/GOVERNANCE.md` §2.2, before manuscript stage M1

## 1. Verdict: CONDITIONAL GO

**M0 (deciding what the paper says) can start now. M1 (drafting) stays closed until the blocking steers below are fixed and re-verified on a new release candidate.**

The statistical core is sound: counting, model fitting, exact variance, the Markov prior, Holm correction, the decomposition algebra and the compiled kernels all matched independent references. The problems are in four places around it:

1. **Reporting.** The default scan can name the wrong words, and default contrast tables export uncalibrated p-values.
2. **Edges of calibration.** Short corpora, five-letter masks with sparse cells, two-letter contrasts, and data dominated by a few sequences.
3. **Evidence.** Several benchmark and case-study claims come from a wrong control file, a one-directional run, or an incumbent with its correction switched off.
4. **Claims.** One novelty claim should go, others should narrow, and nothing yet shows Damask finding a verified real signal that a fairly run incumbent misses.

There are 17 blocking steers and 11 wording steers. Several fixes delete code.

**How to read "Confirmed":** *re-tested* means the coordinator reproduced it with an independent script; *re-run* means the agent's own script was run again; *two agents* means two agents found it separately; *agent only* means it rests on one agent's work.

## 2. Blocking steers: technical and statistical

### `[DMK-S1]` `[BLOCKING]` The default scan can name the wrong words for a two-letter-degenerate motif
- **Where:** `calibration.py:1267-1394`; same logic from `stats.py:1293`.
- **What:** on four words that differ at one position, "two enriched" and "the other two depleted" are the same model. Greedy peeling can remove the depleted pair, after which the true words are marked as aliases with p = NaN. This reopens `P3-C2` for the default path.
- **Evidence:** default `scan_background`, runs in which only unplanted words were rejected:

  | Planted | Wrong words only |
  |---|---|
  | `TAG` | 0/100 |
  | `TAG` + `TCG`, moderate | 126/200 |
  | `TAG` + `TCG`, strong | 77/100 |
  | `CACG` + `CATG` | 60/100 |

  With 2:1 planting the agent saw 2/200. In the default *E. coli* scan `CCAG` is NaN although its unpeeled z is +48.8.
- **Contrasts:** they do not peel, so the effect differs: 6/100 runs named only wrong words, but 88/100 also listed unplanted neighbours.
- **Fix:** report the tied line as one group with one p-value; point tied words to it instead of NaN; keep the unpeeled effect and z for every word, marked descriptive. The group p-value must allow for choosing the group from the data, and near-ties need a stated rule. This fix has not been prototyped.
- **Acceptance test:** the four designs above; no run may report only unplanted words, and null FWER must stay at or below .05.
- **Confirmed:** re-tested.

### `[DMK-S2]` `[BLOCKING]` Default contrast tables export uncalibrated p-values
- **Where:** `pipeline.py:1407`, `:1555`, `:1563`; `decomposition.py:1713`; CLI `masks.tsv`, `decomposition.tsv`.
- **Evidence:** null labels, 15% of sequences with a microsatellite, any call per scan:

  | Column | False positives |
  |---|---|
  | word max-T `p_adj` | 8/200 |
  | card `p_mask_adj` | 7/200 |
  | `mask_results.p_value`, Bonferroni | **87/200** |
  | `bh_q` | **57/200** |
  | `top_phys_p_adj` | **32/200** |

  On the real e5 null panel the agent found 42/80, 33/80 and 47/80 for the last three. In background scans of tandem repeats `top_phys_p_adj` gave 184/200.
- **Fix:** export the permutation mask p-values already computed; delete contrast `bh_q`, `top_phys_p_adj` and `top_phys_z`.
- **Confirmed:** re-tested (contrasts); agent only (background).

### `[DMK-S3]` `[BLOCKING]` Short corpora are silently uncalibrated, or lose nearly all power
- **Where:** `calibration.py:877`, `:1091`; `pipeline.py:667`, `:805`. The default block is 50 kb.
- **At or below 50 kb in one sequence:** the block jackknife cannot run, the scan falls back to nominal p-values, and the output still says `gc_block_jackknife+rao_scott` with no warning. Tandem repeats of 7-12 bp units: 200/200 false positives at 45 kb in the coordinator's repeat-heavy design, and 54/400 and 133/300 in the agent's lighter ones. At 600 kb: 9/200 and 17/400.
- **Just above 50 kb:** a planted `ACGT` was found in 40/40 runs at 45 kb, **0/40 at 75 kb** and 33/40 at 300 kb. Random sequence at 75 kb gave a false `diffuse` card in 44/100 scans.
- **Fix:** scale the block to corpus length and return NaN with a warning when there are too few blocks. In the agent's trial, 1 kb blocks and windows gave FWER 18/450 and power 119/120.
- **Confirmed:** re-tested.

### `[DMK-S4]` `[BLOCKING]` The `E1` exact test is uncalibrated but sits under "Calibrated background scan"
- **Where:** `pipeline.py:1593-1596`, `:314`, `:1090`.
- **Different null:** collapsing four letters to two lets ordinary neighbour dependence through. On a CpG-depleted first-order chain, r=3: 77/200 false positives at 20 kb and **100/100 at 100 kb**, against 3/100 for the default calibration. The proposal says this needs about 10^7 windows; it needs roughly 100 times fewer.
- **Palindromic masks:** on random two-strand sequence, 39/200 at r=2 and 38/200 at r=4 (6/200 at r=3).
- **Fix:** remove `E1` and Tarone from `scan_background`; keep `E1` only as a named diagnostic. Remove the advice at `pipeline.py:1090` to use it for sparse data.
- **Confirmed:** re-tested, and three agents.

### `[DMK-S5]` `[BLOCKING]` Differences in base composition between sequences are reported as interactions
Pooling sequences or windows of different composition creates a real-looking interaction even when every base is independent. The handoff discloses this only for `C6` and r=2 background scans.
- **Two-letter contrasts, real data:** with bases shuffled inside each CS2 read, r=2 contrasts reject in 20/20 runs. With random labels the figure is 1/20; at r=3 it is 2/20.
- **Two-letter contrasts, GC mismatch:** the benchmark's own null (strong mismatch) gives 31/400 at 40 per group and 17/150 at 150 per group; the agent's pooled estimate is 92/1000. Moderate and mild mismatch, and r=3, were nominal.
- **Trend test (`C5`):** the agent found the same at r=2, and at r=3 for masks in two synthetic designs (98/400, 70/400).
- **Background, r=3:** a 20 Mb genome with 400 GC-rich islands of 0.5-2 kb gives 9/24 runs with calls, against 1/24 with a 1 kb GC window (agent: 47/60 and 3/60). Effects are tiny (|delta| about .009). `min_effect_delta0=.02` removed them in the agent's runs (0/60).
- **Fix:** treat r=2 contrasts as descriptive, or subtract each read's exact shuffle expectation (the agent's prototype gave 4-7/100 and kept the real CS2 signal; tested on `C1` r=2 only). For genomes, extend the r=2 caveat to r=3 and recommend a minimum effect. Print a base-shuffled control beside every case study.
- **Confirmed:** re-tested, except the trend test, the minimum-effect result and the prototype (agent only).

### `[DMK-S6]` `[BLOCKING]` Within-sequence tests fail when a few sequences hold most of the data
- **Where:** `contrasts.py:2204`, `:2279`.
- **Evidence:** random sequence, r=3 words:

  | Design | `C7` | `C6` |
  |---|---|---|
  | three sequences of 3 kb | **161/200** | not re-tested |
  | one 20 kb + thirty 400 nt | **104/200** | **127/200** |
  | forty sequences of 2 kb | 12/200 | 8/200 |

- **Fix:** flip the raw scores without recentring, which removes code. The agent's prototype gave 21/400 and 17/400 on the long-sequence design with power unchanged.
- **Confirmed:** re-tested (fault); agent only (fix).

### `[DMK-S7]` `[BLOCKING]` Five-letter mask cards are wrong when cells are nearly empty
- **Where:** `calibration.py:930`, `pipeline.py:941` (the guard uses the average count, not the smallest).
- **Evidence:** random 500 x 200 nt, r=5: false non-null cards in **49/60** scans at GC .20, against 5/60 at GC .50.
- **Fix:** apply the per-cell floor to mask tests too (untested).
- **Confirmed:** re-tested.

### `[DMK-S8]` `[BLOCKING]` Masks that were never tested are labelled `null`
- **Where:** `decomposition.py:804`. A NaN p-value returns `null`, so every r=2 mask in a default GC-stratified scan is reported as null, including *E. coli* masks with Q/df above 3,000.
- **Fix:** return `untested`.
- **Confirmed:** by reading the code; numbers agent only.

### `[DMK-S9]` `[BLOCKING]` The `lsgkm` baseline on MAX is broken by our own clustering
- **Where:** `surrogates.py:1071`; `BENCHMARK_SUMMARY.md:72`. On 20-nt reads, sharing the motif is enough to join a cluster.
- **Evidence:** the default drops 6,505 of 8,000 reads, AUC .469. Exact de-duplication gives **.915**. The published figure is .578.
- **Fix:** exact de-duplication for random libraries and SELEX; raise an error when a large share is dropped; rerun B3.
- **Confirmed:** re-run.

### `[DMK-S10]` `[BLOCKING]` The MAX "cycle 0" control is a CTCF-selected library
- **Where:** `sandbox/validate_real_data.py:41`, `sandbox/run_cs04_triad_and_spikein.py:119`. The filter accepts any file name containing "0".
- **Evidence:** it picks `CTCF_full_AJ_TAGCGA20NGCT_1_ERR173154`. With the matched `ZeroCycle_TGACCT20NGA` file, 47 rejections become 43 and `hybrid` becomes `multi_motif`. The core motif still ranks top.
- **Fix:** name the file explicitly, as B3 does; rerun both drivers.
- **Confirmed:** file choice re-tested; new numbers from two agents.

## 3. Blocking steers: claims, fairness and framing

### `[DMK-D1]` `[BLOCKING]` "STREME 0 versus Damask 17" (B4) comes from running one direction
STREME was given only the high-expression class as positives. With classes swapped it finds `CCATBNYB`, held-out E = 2.7e-35. **Fix:** run both directions; delete the claim. *Confirmed: re-run.*

### `[DMK-D2]` `[BLOCKING]` The GC-mismatch benchmark (B2a) gives only Damask a GC correction
- `bench_incumbents.py:382` calls `homer2 denovo` directly, which skips HOMER's normalisation. At the benchmark's p <= 1e-10 threshold, HOMER goes from 10/10 to **0/10** false positives with `findMotifs.pl` defaults. At p <= .05 it gives 8/10, but that is an in-sample search p-value.
- With GC-matched negatives, `lsgkm` falls from 30/30 to 0/30 and STREME from 12/12 to 0/12. Unstratified Damask fails 83/100.
- **Fix:** normalised HOMER and a GC-matched arm for every tool, at least 100 replicates, with intervals. 0/10 is compatible with a true rate of 31%.
- *Confirmed: HOMER re-run on new seeds; the rest agent only.*

### `[DMK-D3]` `[BLOCKING]` CS1 does not show RNA pairing
The two halves name different axes at d=4. The axis is an untested maximum that null masks also receive. An upstream ATG is in 98% of the low class and 25% of the high class; among sequences without one, d=4 is significant in 2/10 subsamples and d=5 in 0/10. The library is random 50-mers, not human 5' UTRs. **Fix:** present CS1 as recovery of upstream start codons; delete the pairing claim. *Confirmed: two agents.*

### `[DMK-D4]` `[BLOCKING]` The CS5 5' splice-site result is mostly position-specific base frequency
Permuting each column within class removes all dependence and still gives 198 rejected words against 216 in the real data. The 3' site stands (3 against 79). **Fix:** drop the 5' claim, or report it against the column-permuted control. *Confirmed: re-tested.*

### `[DMK-D5]` `[BLOCKING]` The `CTAG`/`CAAG` advantage does not exist in the default scan
The default rejects both words, which is the behaviour criticised in the R'MES-style baseline. Aliasing appears only with calibration off, and then `CTAG`, the known signal, also gets p = NaN. **Fix:** withdraw the claim; revisit after `[DMK-S1]`. *Confirmed: re-run.*

### `[DMK-D6]` `[BLOCKING]` Regime labels should not carry a headline
Independent halves gave the same label for 2/6 masks in CS1, 5/9 in CS5 and 10/10 in CS2; 26/50 in reruns of CS1. Labels also move with sample size. One planted 10-mer is usually `multi_motif`. Labels were stable on simulated sequence of 1 Mb or more and largely stable on *E. coli*. **Fix:** report effect size, peeled share and number of words; keep at most two coarse labels; rename `multi_motif` to `multi_word`. *Confirmed: agent only.*

### `[DMK-D7]` `[BLOCKING]` Novelty claims need rewriting

| Claim | Verdict | Reason |
|---|---|---|
| `O1` | Narrow | Burge 1992 already uses all sub-words, including discontiguous ones |
| `O2` | Narrow | An application of Tatti 2008; needs a comparison with the Burge ratio |
| `O3` | **Drop** | Routine use of Tarone; SPASS (2022) discusses it for unlabelled data; its only code path is `[DMK-S4]` |
| `O4` | Narrow | Removes shadows only of contiguous words up to length m+1 |
| `O5` | Narrow | False as written: HOMER balances 1-3-mers by default |
| `O6` | **Drop** | Design rule, not novelty |
| `O7` | Narrow | Textbook construction; merge with `O5` |

*Agent only. Its searches were partly rate-limited, so "no prior art found" is weak evidence.*

## 4. Wording steers

| ID | Steer |
|---|---|
| `[DMK-S11]` | Small, skewed corpora run slightly high: r=4 113/1500 = .075, r=5 31/300 and 24/300. State it, or raise the count floor. |
| `[DMK-S12]` | The 0.5 pseudocount is added in every GC stratum. FWER reached 82/200 on short, near-deterministic chains; realistic chains were fine. |
| `[DMK-S13]` | `lsgkm` "zero near-duplicate leakage" is false for families diverged by 5% or more per copy (130/140 false rejections). Ask users for family IDs. |
| `[DMK-S14]` | The default Markov surrogate fits one model per short read: 102/200 false r=2 labels against 2/200 when pooled. Pool when reads are shorter than the block. |
| `[DMK-S15]` | With 8 or more classes, the default 500 permutations can never reach significance. |
| `[DMK-S16]` | Wiring: `ScanConfig()` turns a single-strand corpus into two-strand; `max_peel` does nothing in contrasts; IPF non-convergence is never reported; `p_min_effect` has no multiplicity control; API and CLI defaults differ. |
| `[DMK-D8]` | State the null exactly. Markov-2 and Markov-3 sequence is rejected 150/150, correctly, because `E3` conditions only on order min(r-1, span-2). |
| `[DMK-D9]` | Dispersed repeats and duplicated sequences are reported as signal. Add this to the README. |
| `[DMK-D10]` | USS 81x and DUS 319x are plain count ratios, not Damask output. The "core in top 10" gate passes by chance about 27-42% of the time, depending on motif and method. B4, CS1 and CS2 always report PASS; say "completed". |
| `[DMK-D11]` | CS2 is a designed set in which 71% of sequences have a one-base neighbour. The signal survives one-per-family, but the halves are not independent. |
| `[DMK-D12]` | References: [40] pages 36991-37012; [42] pages 93436-93487; [10] issue 4; [30] issue 1; [43] DOI is not registered. Handoff: `max_span=12` took 15.3 s, not 22.4 s. No key papers are cached, although the plan says so. |

## 5. What holds

- **Suite:** 395/395 tests pass (coordinator run).
- **Counting:** 10,470 brute-force comparisons with no mismatch. All C++ read; memory and undefined-behaviour checks clean.
- **Core statistics:** fitting, leverage, z and effects match an independent dense solver to about 1e-9 or better; the Markov prior matches full enumeration on 85 masks.
- **Default background scan:** word FWER .025-.070 on larger random, Markov-1, unequal-length and adequately blocked repeat designs, outside the exceptions above.
- **Contrasts at r=3:** 18-21/400 under length differences, GC shifts, class-specific Markov-1 and matched pairs.
- **Surrogates:** the dinucleotide shuffle matched full enumeration; the codon shuffle kept protein, codon counts and, when asked, junctions in 40/40.
- **Multiplicity:** Holm, (1+b)/(1+B) and the minimum-effect boundary are correct. NaN rows leave the family properly.
- **Reproducibility:** all nine result JSONs regenerate exactly, apart from timings. No hard-coded results found.
- **CS3:** the codon result survives its controls (48 rejections; 0 in 20/20 shuffle-versus-shuffle runs).
- **Packaging:** README CLI commands and a clean install work; CLI and API agree.

**Prior steers:** `P4R-1` and `P4R-2` hold on new seeds. `P4R-3` is closed by returning `uncalibrated`. `P4R-4` is only partly fixed (`[DMK-S9]`, `[DMK-S13]`). For `P4R-5`, gates were repaired but remain weak (`[DMK-D10]`).

## 6. Order of work

1. **Redesign the result tables once:** `S1`, `S2`, `S8`, `D6`.
2. **Close the calibration edges:** `S3`, `S5`, `S6`, `S7`; remove `E1` from the public scan (`S4`).
3. **Repair and rerun the evidence:** `S9`, `S10`, `D1`-`D5`.
4. **Rewrite the claims:** `D7` and the wording steers. This can start now as part of M0.
5. **Tag a new release candidate** and re-verify only the changed parts plus the null panel.

**Before M1, the paper also needs:** the Burge ratio and maximal-order Markov on the same corpora, real R'MES or a plain statement that it was not run, and one real, held-out result that fairly run incumbents miss.

## 7. Scope and limits

- **Not run:** R'MES, RSAT, YMF, ThreadSanitizer, rung 1/2 p-values, trend tests at r >= 4, `annotate_lowest_irreducible_order` by brute force, default span 12 at r=5.
- **Not read:** most paywalled papers, including the full text of Burge 1992, Haberman and Tarone.
- **Synthetic data:** most error rates come from simulation. Committed case studies were not rerun with the proposed fixes.
- **Read coverage:** each agent read its own modules in full and others in part. Per-file lists are in the agent reports.
- **Suggested fixes** are untested unless a prototype figure is given.
- **Working files:** agent reports and scripts are in `scratch/feature_complete_audit/` on the audit machine. That folder is gitignored, because the handoff asks for only this report to be committed.
