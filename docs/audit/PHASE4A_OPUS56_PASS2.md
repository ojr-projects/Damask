# Damask Phase 3 + 4A Audit, Pass 2: Re-check Before Phase 4B (Claude Opus 5.6)

| Field | Value |
|---|---|
| **Date** | 2026-12-22 |
| **Commit audited** | `33efb8d` (remediation `dd1f805`–`c8316f1`) |
| **Scope** | Were `P4-B1..B23` really fixed, and is the Phase 4B plan ready? Checked with new scripts and fresh seeds, by one auditor (no subagents). |
| **Repo state** | No library, test, driver or result file was changed. Suite: 382/382 passed. |
| **Scripts** | [`phase4a_opus56/repro/pass2/`](phase4a_opus56/repro/pass2/) |

> **Advisory.** New findings use `P4R-*` IDs. Promotion or waiver is O.J.R.'s decision.

## 0. Verdict

**Conditional go.** The background scan and the regime labels are now sound, and most Pass 1 findings are closed. Two are not: `P4-B20` (spike-in) and `P4-B11` (K ≥ 3 contrasts). Both are small fixes, and both sit directly under Phase 4B work. The 4B plan itself predates the simplification and should be cut down before anyone builds it.

- **Before any 4B work:** `P4R-1`, `P4R-2`, and the plan rewrite in §3.
- **Before the case studies (4B-2):** `P4R-3`, `P4R-4`, `P4R-5`.
- **Any time:** `P4R-6`, `P4R-7`.

## 1. What now holds up

| Check | Result |
|---|---|
| Default background scan, 8 nulls: i.i.d., random isochores (E2, and E3 both-strand), tandem repeats, isochores with repeats, one localised repeat, only 10 blocks, Markov-1 | Word FWER .020–.060 over 236–400 runs each. Mask FWER .004–.040. A repeat run with the archived script gave .020–.065. |
| B1: one planted word | `focal` in 20–24 of 24 runs in every calibrated mode (was 0/24). E4 with no calibration correctly returns `uncalibrated`. |
| Four-way diffuse signals (isotropic, Watson–Crick, SW) through the default pipeline | Right label and subtype 48/48 each (two effect sizes, two depths). |
| B3: word max-T, tandem repeats in the smaller class | 37/755 = .049 (was 49/60) |
| B4: r = 2 with random isochores | Descriptive at δ₀ = 0. With δ₀ = .01 or .05: 0/40. |
| B5: δ₀ = 1e-6, 10 blocks | 0/75 |
| B7: `rao_scott` under E4 / `gc_cmh` | Now takes effect (p ≈ 2e-7 → ≈ .75 on a tandem null) |
| B9: small E4 scans | 5/150 |
| B15: minimum-effect gate at true ε = δ₀ | 12/300 and 11/300 pass |
| B17: suppression | Never changes `rejected` (12/12) |
| B19: order 1–6 surrogates, 59-nt reads | GC within .002 |
| B21: `lsgkm`, independent sequences | 5/124 |
| Committed validation JSONs | Reproduce exactly, apart from the benchmark's run time |

B2, B8, B10, B12–B14, B16, B18 and B22 were read in the code, but not given a separate new experiment beyond the runs above.

## 2. What still needs work

| ID | Severity | Finding | Evidence | Fix |
|---|---|---|---|---|
| **P4R-1** (reopens `P4-B20`) | `[BLOCKING]` 4B | **The spike-in does nothing by default.** `n_seqs=None` sets k to the full foreground pool, so every sequence is chosen whatever ε is (`surrogates.py:887-906`). A recovery test would report zero power for any method. Tests pass because the one that checks ε sets `n_seqs=40`. | Foreground identical for ε = 0, 20, 200 and 1e6. With `n_seqs=150` it works. | Default k to half the pool, and raise if k equals the pool while ε ≠ 0. |
| **P4R-2** (reopens `P4-B11`) | `[BLOCKING]` 4B | **K = 3 contrasts give false positives when one class has repeats.** One pooled c_BF cannot correct a (K−1)-df statistic when only one class is overdispersed. The committed check uses equal, repeat-free classes. | Words 39/222 = .176 stratified, 45/223 = .202 unstratified. Masks .122–.126. Repeat-free: 10/223. | Test the K(K−1)/2 pairs with the existing binary C1 and Bonferroni: 102/2444 = .042, and **more** power (.52 vs .28 in one design). This also removes the K ≥ 3 branch, which is about 10–20× slower per permutation. |
| **P4R-3** | `[BLOCKING]` 4B-2 | **Mask-level contrast max-T is about twice nominal on short sequences** (160 nt, 4× tandem repeats in the smaller class). At 2,000 nt it is nearly nominal. Words are fine. Diffuse labels rest on this p-value, and CS1, CS2 and CS5 use short sequences. | 84/755 = .111 stratified, 93/769 = .121 not. Repeat-free .052–.060. 2,000 nt: .054–.067. | Try second-order scaling for c_BF. Failing that, return `uncalibrated` when `mask_bf_flag` is true. Neither was tested. |
| **P4R-4** | `[BLOCKING]` 4B-2 | **`lsgkm` baseline: near-duplicates still leak.** Only exact copies are removed. | Null families of four copies, each with one random substitution: 124/124 rejected. | Split by similarity cluster, not by sequence. Needed for SELEX, homologous promoters and splice sites. |
| **P4R-5** | `[BLOCKING]` 4B-2 | **The validation gates can hardly fail.** Most nulls use n = 20 and accept up to 10%. Missing data, or an exception in the MAX SELEX check, is recorded as `passed: True`. USS and DUS checks count words against one surrogate and never call a Damask scan. | A method with a true 10% error rate passes 68% of the time at n = 20 and 63% at n = 40, against 2% at n = 400. | n ≥ 400 for cheap nulls (feasible: about a minute each here). Report skips as `SKIPPED`, not `PASS`. Run USS and DUS through `scan_background`. |
| **P4R-6** | `[WORDING]` | **Oracle tests: much better, not yet stable.** The mask-level c_BF correction has no test guarding it. | 7 of 24 unseen seed streams fail at least one test (was 24 of 24); the log cites 5/5. 14 of 16 new mutants are killed. Survivors: mask-level c_BF removed (N06), palindromic factor in c_BF removed (N07). | Add a mask-level tandem null and a palindromic one. Loosen the E4 "critical 3" test, which causes 4 of the 8 failures. |
| **P4R-7** | `[WORDING]` | Two log claims need correcting. "Library trimmed ~3,200+ net lines" is 1,337 net (4,715 deleted, 3,378 added). `calibration.py` grew by 64 lines. `P4-B11` and `P4-B20` should not read `FIXED`. | `git diff --numstat 0f7f5bf..33efb8d -- src` | Correct the log. |

`mut2.py` was run in a copy without `bench/`, so `test_bench_kernels_quick_smoke` failed in every run, including the unmutated one. It is discounted above.

## 3. The Phase 4B plan

§4.2 of the implementation plan was written before the simplification. It still cites G0–G8 and "Pass 7", and assigns eight contrasts to two new modules. Most need no new statistics:

| Item | Recommendation | Basis |
|---|---|---|
| `C3` K classes | Pairwise C1 plus Bonferroni | Measured, `P4R-2` |
| `C4` matched pairs | **Already works:** put the pair ID in `corpus.strata` and call `scan_contrast`. Document and test it. | Measured with pair-specific GC: null 206/3902 = .053, power .99 |
| `C10` real vs generated | C1 with real/surrogate as the label. No new module. | Design argument. Real repeats against repeat-free surrogates is the `P4R-3` situation. |
| `C5` covariate, `C9` ordered rounds | One new function: a 1-df trend score, permuting y. C9 is C5 with y = round. | Design argument, not prototyped |
| `C6` position bins, `C7` strand | One within-sequence test. Labels belong to windows here, so **permuting whole sequences is not valid**. C7 needs a sign flip per locus. C6 needs its own null, chosen before coding. | Design argument, not prototyped |
| `C8` multi-genome | Defer. It is marked `[open]` and no CS1–CS5 case study uses it. | Plan text |

That leaves two new statistical functions instead of eight contrasts.

**Case studies.** Fix the primary mask, contrast and pass criterion for each before running it. Under GC stratification r = 2 is descriptive only, so any case study needing dinucleotide results must set a minimum effect in advance.

## 4. Suggested order

1. Fix `P4R-1` and `P4R-2`; correct the log (`P4R-7`).
2. Rewrite plan §4.2 along the lines of §3.
3. Build the trend and within-sequence tests, each with a null at n ≥ 400 first.
4. Fix `P4R-3` to `P4R-6`, then run CS1–CS5.

## 5. Limits

- All error rates are from synthetic data. Real genomes were only used by re-running the builder's own driver.
- `P4R-2` and `P4R-3` were each shown with 4× tandem repeats in the smaller class. Other forms of overdispersion may differ.
- The power gain for pairwise K = 3 comes from one design with repeats in one class. With clean classes the joint test may win.
- The C++ kernels were again not inspected.
- The scripts behind the B1, B4, B5, B7, B9, B15, B17 and B19 rows were lost when a temporary folder was cleared. Their results are reported from the run output. The rest are archived.
