# Phase 3 interim audit — S4 (2^r vs 4^r alphabet-collapse leak) and S7 (Tarone pruning)

Auditor: read-only external statistical audit (Opus 5.5 subagent). Commit audited: `906443a` (main).
No repo files edited. Scratch scripts: `/tmp/claude-1000/s/873360028418/scratchpad/{leak.py,fib.py,s7b_probe.py,probe.out}`.

## Verdict
- **S4:** The conclusion "keep 4^r primary" is **supported**, mainly by the synthetic CpG sweep, where the 4^r null holds exactly. There, E2 gives 0 Holm rejections at every N, while E1-only rejections grow with N: 1, 1, 8, 14, 21. The PASS gate is cosmetic: it checks only analytic identities, not any data. The real-data framing ("real vertebrate genomes", "strong dinucleotide or codon bias") is overstated: the yeast "negative control" leaks too, and the headline human number comes from GT-anchored splice windows.
- **S7:** The `p_min <= p` property holds, and the exact fibre is correct (independently checked against brute-force enumeration, C++ and Python). However: (i) the "asymptotic Tarone" arm misattributes its inflation, because **E2 with Holm alone (no Tarone) already has null FWER 0.167–0.20 on sparse nulls**, a real calibration failure of the default asymptotic path that no other experiment covers. (ii) "Genuine pruning gains" is true for family size but not for power: the gain is +0–5 pp, which is 0–2 extra detections out of 40, and is ≥ 0 by construction. (iii) The FWER gate (≤0.134, n=30) cannot tell 0.05 apart from 0.10.

## Findings

### S7

`[MAJOR] [BLOCKING] DMK-S-a: Asymptotic E2 background scan is anti-conservative on sparse nulls, and S7 blames this on Tarone.`
- Evidence: in `s07_tarone.json` → `section_7b_null_fwer.regimes`, `e2_asymptotic_empirical_fwer_holm` = **0.167** (sparse_uniform_N3k) and **0.200** (sparse_extreme_AT_N5k_GC19). These figures are E2 with **plain Holm, no Tarone**. `e2_asymptotic_empirical_fwer_tarone_asym` is 0.167 and **0.100**, so Tarone pruning *lowered* FWER in the GC19 regime. Under true FWER = 0.05, P(X≥5 of 30) = 0.016 and P(X≥6 of 30) = 0.0033, so this is statistically significant inflation.
- Probe (`s7b_probe.py`, seeds from the driver): the E2 rejection in sparse_uniform rep 6 is an r=5 word (mask 0,1,2,3,5, code 338). E2 asymptotic p = 1.9e-6 and z = 4.52; the exact E1 p for the same word is 4.1e-5, 21× larger. The Holm cutoff is 5.95e-6. This is a sparse-tail failure: 1024 cells and about 3 expected counts per cell.
- Key finding #3 says the result "confirm[s] exact E1 is required for strict Tarone FWER", and VALIDATION_SUMMARY §3 says "Do not enable asymptotic E2 + Tarone on sparse tables". Both point at the wrong cause. The data say **asymptotic E2/T2b itself fails FWER at N ≈ 3–5k with r up to 5**, with or without Tarone. S1 only tests N ≥ 160k (`run_s01_null_calibration.py:161,473,631`), so no Phase-3 experiment covers sparse-table calibration of the default path.
- A second problem with the design: the "asymptotic Tarone" arm combines **E2 asymptotic p-values with the E1 exact-fibre `p_min`** (`run_s07_tarone.py:244-246`). That is not a defined method, because E1's p_min is not a bound for E2's test. So the arm tests nothing interpretable about "asymptotic Tarone".
- Fix: re-word key finding #3 and the §3 row. Add a sparse-cell policy to the Phase-4 design lock, for example a minimum-expected-count / Cochran rule, or routing sparse masks/orders to exact E1 or a Monte-Carlo fibre. Add a sparse-N regime (N = 3k–20k, r up to 5) to S1. Either drop the hybrid arm or relabel it as "E2 p-values pruned by E1 p_min (heuristic)".

`[MAJOR] [WORDING] DMK-S-b: "Genuine pruning gains" overstates the power benefit.`
- Evidence: `section_7c_power_gain`. `power_gain_tarone_holm` = +0.05, +0.025, +0.05, +0.00, which is 2, 1, 2 and 0 extra detections out of 40 reps. This holds despite `threshold_relaxation_factor` ≈ 2.9–3.3: at M = 21,536 the Bonferroni z-cutoff moves from about 4.93 to about 4.68, only about 0.25 z-units. The moderate N=25k regime gains 0.
- Tarone-Holm can never reject fewer than Holm: any word Holm rejects has p_min ≤ p ≤ α/M ≤ α/R, so it is always in T. The gate `min_power_gain >= 0` is therefore tautological, and `max_power_gain > 0` only needs one extra detection across 160 runs.
- The family-size reductions are real: R/M = 0.31 in sparse GC19 and 0.23 at max_span=9, N=2k. Dense corpora saturate at R/M = 1.000, and the driver reports this honestly.
- Fix: say "substantial family-size reduction (R/M ≈ 0.2–0.4) in sparse/AT-rich regimes, translating into modest power gains (+0–5 pp; ≤ 2/40 reps)". Report power as a function of λ around the threshold, so the gain curve is visible.

`[MINOR] [WORDING] DMK-S-c: The FWER Monte-Carlo is too small to support "strictly controlled".`
- Evidence: n_reps = 30 per regime. The MC SE at 0.05 is 0.040. The gate `max(exact_fwers) <= 0.134` allows up to 4/30. If the true FWER were 0.10, a single regime would pass with probability 0.82, and all four with probability 0.46. Observed values were 0–1/30, which is fine but weak evidence.
- Fix: replace "strictly controlled" with "no evidence of FWER inflation (≤1/30 per regime)". Raise n_reps to at least 200 for sparse regimes, which takes about 1 min per regime. Report Clopper–Pearson upper bounds.

`[MINOR] [WORDING] DMK-S-d: "Strictly exact" for E1/Tarone is conditional on a multinomial-window model.`
- The fibre PMF ∝ 1/∏n! assumes independent windows. Overlapping windows from one sequence (7A/7B use a single contig, `generate_iid(1, n_bp)`) violate this, for the same reason the `fibre.py` header gives for palindromic double-strand tables. Empirically the effect is negligible on i.i.d. nulls (0–1/30).
- Fix: qualify "exact" as "exact under the multinomial window model; empirically calibrated on i.i.d. overlapping-window nulls".

`[MINOR] [BLOCKING-for-design-lock] DMK-S-e: E1+Tarone recommended as a default but never tested on a non-i.i.d. null.`
- All S7 nulls are i.i.d., where the 2^r collapse of a product table has exactly zero interaction, so there is no leak. S4 shows E1's null is false under Markov/CpG backgrounds. At sparse N the leak is far below detectability (min implied N ≈ 3.4e5–6e5), so in practice this is probably fine. Still, the default is recommended with no evidence on that kind of background.
- Fix: add a Markov-1 CpG-depleted null at N = 5k–50k to 7B.

`[NOTE] Tarone implementation verified correct.`
- `_compute_tarone_threshold` (`multiplicity.py:122-148`): R = min{k : #{p_min < α/k} ≤ k}, using the sorted-array condition s[k] ≥ α/k. Correct.
- Testable set T is p_min < α/R, so |T| ≤ R. Bonferroni over T with |T| or R is valid, conditional on margins.
- The strict `<` tie behaviour flagged in REVIEW_LOG Pass 3 is conservative: hypotheses with p_min exactly α/R are excluded and so can never be rejected.
- R_denom = |T|+1 in a few cells (e.g. 6490 vs 6489), which is consistent with the definition.

`[NOTE] Exact fibre p and p_min verified.`
- `fib.py` compared `exact_fibre_1d` (Python and C++) with brute-force enumeration of the 1D fibre on 300 random d = 2..4 tables. Max |Δ| = 8.7e-15 for both p and p_min; 0 violations of p_min ≤ p.
- The two-sided minlike p_min is taken at the less-likely endpoint, which is valid by log-concavity/unimodality. It uses the same tie tolerance as the observed p ("identical tail rule").

### S4

`[MAJOR] [WORDING] DMK-D-a: "Real vertebrate genomes" is materially overstated.`
- Evidence: the real vertebrate data are one 10 Mbp slice of D. rerio chr1 (`drerio_chr1_10mbp`) plus the human 5'SS file. I checked the 5'SS file directly: **all 62,968 windows, decoys included, contain GT at position 20**. It is a GT-anchored, splice-consensus-selected window set, not genome, and 540 windows are exact duplicates (62,428 unique).
- The S4 headline "q2_specialist_answer" attributes its largest leak (0.208 for decoys, 0.223 for all windows) to "real vertebrate genomes with CpG depletion". In this corpus the leak is at least partly driven by the fixed positional GT anchor and splice consensus.
- No real CDS/codon corpus was used, even though GFF3s are catalogued (`DEV_DATA_CATALOG.md:33,126`). "Codon bias leaks" is shown only on synthetic data. The other vertebrates the catalogue suggests (O. latipes, X. tropicalis) were not run.
- Fix: describe the evidence as "one 10 Mbp zebrafish slice + GT-anchored human 5'SS windows (not genomic background)". Drop the 5'SS number from the CpG headline, or label it as splice-window context. Optionally add an extracted real-CDS corpus and a second vertebrate.

`[MAJOR] [WORDING] DMK-S-f: The leak is generic, not limited to "strong" bias; the yeast control leaks too.`
- Evidence: in `real_scer_control.single_strand`, the yeast "non-CpG-depleted control" has min implied N for |z| = 5.3 of **1.96e6**, below its own 12 Mbp corpus. It has **40 E1-only Holm rejections**, against 60 for D. rerio. Its top discordant word, XXXX TGCA, has u_2r = −0.055, δ_4r = +0.001, p_E2 = 0.87 and p_E1 = 6e-11: a pure leak false positive in the control.
- So the narrative "strong dinucleotide or codon bias leaks into 2^r tables on large corpora" is too narrow. Ordinary dinucleotide structure leaks at multi-Mbp scale. This strengthens the 4^r-primary conclusion but weakens the claim that the leak is a vertebrate/CpG-specific phenomenon.
- The δ0 recommendation for non-CpG-depleted genomes is `0.05`, but 1 yeast word already has |u_leak| > 0.05 and will reject at larger N. Likewise 6 D. rerio words exceed 0.10 and 5 human-5'SS words exceed 0.15 (`min_effect_absorption.n_pure_leak_gt_delta0`).
- Fix: re-word as "any lower-order (dinucleotide) structure leaks at Mbp scale; magnitude scales with CpG/codon bias". State δ0 absorption as fractions (e.g. 99.4% of D. rerio words at 0.10), not as "absorbs the leak".

`[MINOR] [WORDING] DMK-S-g: The S4 PASS gate is cosmetic.`
- Evidence: `run_s04_alphabet_leak.py:589-590,640` sets status = PASS iff (a) the r=2 pure leak is < 1e-10, which is a mathematical identity because collapsing an independence table stays independent, and (b) the analytic r=3 oracle has min-N < 5e7. **Neither touches any empirical result.** Real-data quantification is reported but not gated.
- The plan criterion ("quantifies real-genome leak vs N", `IMPLEMENTATION_PLAN.md` S4 row) is met only partly. The N-sweep is synthetic; each real corpus is evaluated at one N, with N-dependence extrapolated through the implied-N formula.
- Fix: gate on empirical facts, e.g. synthetic CpG E2 Holm rejections = 0 at every N, E1-only rejections increasing in N, and real-data metrics present and finite. Optionally run a real-data N-subsample sweep, e.g. D. rerio at 1, 2, 5 and 10 Mbp.

`[MINOR] [WORDING] DMK-S-h: "Exact noise-free pure leak" on real data is a plug-in estimate.`
- `u_2r(m0_4r)` uses m0 fitted to the observed (r−1)-margins, so it is noise-free only in the analytic oracle. On the synthetic CpG sweep, the median pure leak falls from 0.011 to 0.0023 as N goes from 50k to 2M (true value ≈ 0, sampling noise). The maxima (≈ 0.14) are stable.
- Implied N uses multinomial Wald variance and ignores overlap/Markov design effects. It is an approximation, not an exact quantity.
- Fix: call it "plug-in pure leak"; note the noise floor.

`[MINOR] [WORDING] DMK-S-i: |u_2r − δ_4r| compares different parameters.`
- u_2r is the 2^r top-order log-OR; δ_4r = log(n_a / m1_extrap_a) is the single-cell effect (`stats.py:629,663`). Under a single-cell perturbation, u_2r ≈ δ + leak, so the difference is a reasonable proxy for the leak. The top discordant words confirm this: u_2r ≈ u_leak with δ_4r ≈ 0. It is a proxy, though, not an identity; label it as such.

`[MINOR] DMK-S-j: E1-only Holm counts on real/codon data mix leak with ordinary test disagreement.`
- Discordance is near-symmetric:
  - codon N=2M: E1-only 53 vs E2-only 58.
  - D. rerio: 60 vs 44.
  - yeast: 40 vs 38.
  - Only 19 of 53, 29 of 60 and 6 of 40 of the E1-only words have p_E2 ≥ 0.05.
- With 80–92% of words nominally significant under both tests, "E1-only" largely reflects borderline Holm ordering. The pure-leak metric is the valid quantity; the E1-only count should not be presented as a leak count. Report `e1_only_strict_p2_ge_005` as the headline instead.

`[NOTE] Analytic oracle independently reproduced.`
- `leak.py` rebuilt the Markov-1 CpG table (doubly stochastic; uniform stationary) and got max |u_2r| = 0.14362 at CCG, matching JSON 0.143624. The implied N at the max-|u| word is 5.4e5; the reported 4.49e5 is the minimum over all words, which is consistent.
- The formula N = z²·Σ(1/p_T)/u² is the correct multinomial delta-method expression. The 4^r null is exact for all S4 masks under Markov-1, because the marginal of a Markov chain on ordered positions is a chain, and E2 confirms this with 0 rejections at all N.
- Note: the proposal's [checked] A1 example (leak 0.01–0.03, about 1e7 windows) was not reproduced as a cross-check of the leak calculator. Recommend adding it.

`[NOTE] Numbers in VALIDATION_SUMMARY.md` (S4 and S7 sections, and §3 rows) match the JSON key findings verbatim. No hard-coded results were found; all figures are derived in code from simulation/data outputs. The 4.0 s S4 runtime is consistent with per-scan `elapsed_sec` of about 0.2–0.3 s.

## Assessment of the narrative claim
> "Full 4^r tables should remain primary… strong dinucleotide or codon bias leaks into 2^r tables on large corpora… exact 2^r fibres still earn their place for sparse-table confirmation and exact Tarone pruning (genuine pruning gains on sparse or AT-rich data, whereas asymptotic Tarone should be avoided there)."

- "4^r primary": **supported** (synthetic CpG oracle-fail is clean).
- "strong … bias … real vertebrate genomes": **overstated**. The leak is generic: the yeast control leaks, there is only one real vertebrate genome slice, the 5'SS corpus is GT-anchored, and codon evidence is synthetic only.
- "sparse-table confirmation": **not tested in S4/S7**. No experiment shows E1 rescuing a case where 4^r asymptotics fail, although S7's own E2 FWER inflation is circumstantial support.
- "genuine pruning gains": true for family size (R/M 0.2–0.4); **power gain is marginal** (≤ 2/40 reps).
- "asymptotic Tarone should be avoided": **right conclusion, wrong evidence**. The inflation comes from asymptotic E2 itself (Holm-only FWER 0.17–0.20), which is a broader issue for the default path on sparse data.

## Verified correct
- `collapse_2r` (three-term mismatch sum).
- `wald_2r` alternating sign (−1)^(d−|idx|).
- Exact fibre PMF/log-ratio, mode search, and two-sided minlike with matched tie rule, checked by brute force (Python and C++).
- p_min ≤ p (0/300 violations; 100% of S7 replicates).
- Tarone R/T computation, and validity of step-down Holm over T.
- Analytic CpG leak oracle and implied-N formula.
- Driver row alignment between E2 `words` and E1 `p_min` (checked in the probe).
- Summary ↔ JSON parity.

## Files inspected
- `sandbox/run_s04_alphabet_leak.py` (full)
- `sandbox/run_s07_tarone.py` (full)
- `sandbox/results/s04_alphabet_leak.json`, `sandbox/results/s07_tarone.json`
- `sandbox/VALIDATION_SUMMARY.md` (S4/S7 sections, §3 table)
- `src/damask/fibre.py` (lines 1–275, 319–680)
- `src/damask/multiplicity.py` (`_compute_tarone_threshold`, `tarone_fwer`)
- `src/damask/pipeline.py` (E1 path, lines 290–345)
- `src/damask/stats.py` (`delta_hat` definition via grep, ~629–680)
- `docs/IMPLEMENTATION_PLAN.md` (~190–225)
- `docs/REVIEW_LOG.md` (Tarone grep)
- `docs/DEV_DATA_CATALOG.md` (S4 rows)
- `source_data/sparse_kmer_lattice_tests_proposal.md` (Check A1 / S4 rows via grep)
- `tests/test_fibre.py` (grep only)
- Data: `chr7_chr9_5ss_L40.tsv.gz` (read to check GT anchoring and duplicates)

## Not inspected
- `src/damask/ipf.py`, `synth.py` (generators validated only indirectly), `calibration.py` (`minimum_effect_test` beyond its docstring), `counting.py`, `masks.py`, `contrasts.py`.
- C++ sources in `src/cpp` (parity checked empirically only).
- `sandbox/summarize_validation.py` (only the runtime extractor).
- Remaining `tests/`.
- All other S-drivers, except a grep of S1 N values.

Literature: Tarone (1990) validity conditional on margins, and the observation that LAMP-style uses treat margins as fixed, are [inference] from memory.
