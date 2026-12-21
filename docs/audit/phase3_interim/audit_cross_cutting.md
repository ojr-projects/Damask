# Damask Phase 3 — Cross-cutting integrity & reproducibility audit

Auditor: Claude Opus 5.5 (read-only sub-agent). Commit audited: `906443a` (main). Scope: whole-suite integrity (status gates, reproducibility, test-count claims, oracle-fail coverage, narrative vs evidence, locked-defaults table). Per-experiment statistics are being audited by sibling agents.

Every script and output is under `/tmp/claude-1000/s/873360028418/scratchpad/cross_cutting/`. No repo file was edited (`git status` clean at the end).

---

## 0. Headline verdict

The suite is **reproducible and honestly generated**:
- Seeds are fixed.
- Re-runs of S4, S6 and S8 are bit-identical apart from timing fields.
- VALIDATION_SUMMARY.md regenerates byte-identically from the JSONs.
- 335/335 tests pass under the canonical environment.

But the **"10 PASS / 0 FAIL" tally is produced by gates that are systematically more lenient than the plan's pass criteria**. Several are near-tautological or structurally unable to FAIL. Several headline narrative claims are overstated relative to the JSON numbers. These are the worst:
- the CTCF "recovery" is near chance level;
- "full genome scans in seconds" holds only for a curated subset of about 3% of the default family;
- "four fresh-context review passes" — only one pass covered Phase 3;
- S10 "restores calibration" rests on 1/10 and 2/10 FWER at nominal 0.05.

---

## 1. Status-gate table

| Exp | Exact gate (driver line) | Plan criterion (IMPLEMENTATION_PLAN §Phase 3) | Maps? | Lenient vs reported? | Can it fail / hard-coded? |
|---|---|---|---|---|---|
| S1 | `run_s01_null_calibration.py:893-919`: iid λ∈[0.90,1.10] & FWER≤0.14; Markov FWER≤0.16 (matched & E3), BJ λ r3-5 ∈[0.85,1.15], all BJ λ∈[0.75,1.30]; skew exact FWER≤0.15 & naive r5 FWER≥0.20 & naive rare λ≥1.5; palindromic ratios ∈[0.90,1.10], λ∈[0.85,1.15], T2b FWER≤0.12, naive checks | "empirical FWER ≤ nominal" | Partly | **Yes.** It tolerates FWER up to 0.14–0.16 (about 3× nominal) and BJ λ up to 1.30. Reported: Markov max 0.12, skew exact max 0.125. Pooled skew exact = 24/320 = 0.075, binomial p = 0.033 vs 0.05. | Can fail. Markov failure only downgrades to CAVEAT. |
| S2 | `run_s02_gap_shadows.py:661-669`: min E2 shadow rej ≥0.80 AND max clean E3/E4 rej ≤0.16 | "E2 rejects; E3/E4 do not" | Yes | Lenient (0.16 at nominal 0.05; reported max E4 0.12). The §2c E4 "elimination" (0.13 at n=15) is **not gated**. | Can fail |
| S3 | `run_s03_power_attenuation.py:519-555`: median emp ratio ∈[0.85,1.15], mean power err ≤0.08, pure-margin LIO exact, single-word LIO ∈[2,target], order-2 control | "Power tracks λ²E(3/4)^r; LIO recovered" | Yes | OK | The `single_word_all_detected_and_consistent` branch is **near-tautological**: LIO ∈[2,target] whenever any lower order rejects. |
| S4 | `run_s04_alphabet_leak.py:589-640`: `r2_leak < 1e-10` AND analytical `oracle_e1_fails_at_N_5e7` | "Quantifies leak vs N" | Weak | n/a | **Effectively cannot FAIL.** Both conjuncts are algebraic identities (r=2 has no leak; the analytic oracle uses N=5e7). None of the empirical real-genome numbers enters the gate. |
| S5 | `run_s05_gc_mixtures.py:~620-668`: unstratified λ large on synthetic; stratified λ<1.25 and 0 FPs on synthetic/matched-iid | "Stratification or δ0 restores calibration" | Synthetic only | λ<1.25 is lenient. Real genomes are excluded: 3-species real λ=207 after strata, S. cerevisiae λ=5.06. | Can fail |
| S6 | `run_s06_repeats_overlap.py:557-587`: r6 overlap theory, tandem-null BJ λ∈[0.5,1.6] **on mask[0] only**, i.i.d. deff ∈[0.75,1.35] | "Design-effect/BJ scaling restores calibration" | Partly | λ up to 1.6 accepted. Gapped mask {0,2,4,6} after BJ has λ 1.22–1.30 and 1–2 FPs; this is not gated and not reported. | **Cannot FAIL**: the else-branch is `"CAVEAT"`. SELEX and Pf parts are not gated. |
| S7 | `run_s07_tarone.py:441-459`: max exact FWER ≤0.134 & invariant; min power gain ≥0 & max gain >0 | "Reports effective family size & power gain" | Yes | FWER gate ≈2.7× nominal (reported 0.033, fine). `min gain ≥ 0` is **tautological**: Tarone-Holm can only shrink the family on identical p-values. `max > 0` passes on a 2/40-rep difference. | Power gate ~can't fail |
| S8 | `run_s08_peeling.py:500-507`: exact noise-free OK; dH1 FP OFF>50, ON ≤2/≤4; dual recovered, FP≤2; median δ err<0.08 | "Hamming-neighbour FPs removed" | Yes | Reasonable | Can fail |
| S9 | `run_s09_equal_freq_contrast.py:371-386`: C1 raw power ≥0.90, Bonf ≥0.80; R1 mean ≤0.05, max ≤0.10; pipeline rank-1; sign; null FPR ≤0.15 | "Detected by C1, missed by Rung-1" | Yes | Null FPR ≤0.15 is lenient (reported 0.00) | Can fail |
| S10 | `run_s10_contrast_calibration.py:774-792`: unstrat FWER ≥0.8; stratified/matched FWER ≤0.15, C2-10x ≤**0.20**; Pf perm 0 rej; e6 perm FWER ≤0.20; CTCF ≥5/10 top matching core | "Calibrated after matching/stratification" | Partly | **Yes.** n_reps=10. Strat perm 1/10, C2-10x 2/10 sits exactly at the 0.20 threshold; the 95% CI upper bound for 1/10 is 0.445. Real E. coli C1 λ up to 1.36; Pf C1 λ=2.01 is not gated. | CTCF conjunct ≈ chance (see F2) |
| S11 | `run_s11_real_genomes.py:707-766`: E. coli CTAG unpeeled, CCAG rank1, Chi GCTG/GGTG; USS/DUS ≥5/20 & best rank ≤5; promoters; caveat flags | "Recovers canonical words" | Partly | USS best rank = 5, exactly at the threshold | `rbfox2_direction_ok` is computed but **not in the gate**. Non-recovery of GATC/RBFOX2 and the CTAG z=0 under defaults are routed into `has_caveats`, so canonical-recovery failures become CAVEAT rather than FAIL. |

**Key-findings hard-coding:** nearly all `key_findings` strings are f-string interpolated from computed values (good). Exceptions:
- **S6 `key_findings[4]`** (`run_s06_repeats_overlap.py:621-626`) is a fully hard-coded recommendation. It includes literal numbers (B=100, d_+=45/117, 2·d_+(4)=90) and the claim "10k risks splitting long tandem tracts". The S6 data contradict that claim: the 10k block on the tandem null gives deff 3.99, λ 1.21, 0 FPs, equivalent to 50k.
- VALIDATION_SUMMARY §3 "Locked defaults" is entirely hard-coded strings (`summarize_validation.py:122-133`), while the header line claims "zero hard-coded metrics".

---

## 2. Findings

### F1 `[MAJOR] [BLOCKING]` PASS gates are systematically looser than the plan's "FWER ≤ nominal" criterion
- **Evidence:**
  - S1 ≤0.14/0.16 (`:893-897`); S2 ≤0.16 (`:662`); S7 ≤0.134 (`:450`); S10 ≤0.15/0.20 (`:779-784`); S9 null FPR ≤0.15; S5 λ<1.25; S6 λ≤1.6.
  - Small replicate counts make "≤ nominal" untestable: S10 n=10, S2c n=15, S1b n=25.
  - Pooled S1 skew exact-leverage FWER = 24/320 = 0.075 (one-sided binomial p=0.033 vs 0.05). That is mild but statistically detectable excess, whereas the narrative says "restore clean null calibration".
- **Why it matters:** "10 PASS / 0 FAIL" reads as "meets the plan criteria". It actually means "within ~3× nominal".
- **Fix:**
  - Pre-register gates as an exact binomial upper-confidence-bound test on pooled reject counts, e.g. Clopper–Pearson upper bound ≥ α and point estimate not significantly > α.
  - Increase reps (S10 ≥100, S2c ≥50).
  - Report pooled FWER with CIs in VALIDATION_SUMMARY.

### F2 `[MAJOR] [BLOCKING]` CTCF "recovery" (S10) is at near-chance level, and the r=5 scan finds nothing
- **Evidence:**
  - `_pattern_matches_consensus` (`run_s10:561-578`) counts a (mask, word) as matching if it fits any window of the 14-mer CCACCAGGGGGCGC or its reverse complement.
  - My enumeration (`cross_cutting/chance_match.py`) gives the chance match fraction over the scan family (orders 2–4, span ≤6): **r=2: 55%, r=3: 21%, r=4: 6.6%**.
  - The top-10 hits are CG, GC, CGC, A..G, AA, C....G, G....C, CT.G, CA.TA, AG.GG: six 2-mers, two 3-mers, two 4-mers. The chance expectation is ≈3.9 matches; observed 8.
  - The #1 hit, CG, is CpG enrichment in peaks, not CTCF.
  - The r=5 contiguous top-10 has 0/10 matches; the top word is TAATA.
  - The gate `n_top10_enriched_matching_ctcf_core >= 5` is therefore close to automatic.
- **Why it matters:** the narrative says "Damask recovers canonical contiguous and gapped motifs rapidly … CTCF ChIP-seq". That is not supported, and S10's PASS partly depends on this conjunct.
- **Fix:**
  - Restrict matching to r≥4 (or information-weighted PWM scores).
  - Report the chance baseline.
  - Drop CTCF from the "recovers" list, or report it honestly as "CpG/GC-rich enrichment; core not recovered at r=5".

### F3 `[MAJOR] [WORDING]` "Full multi-megabase genome scans finish in seconds" is true only for a curated family of about 3% of the library default
- **Evidence:**
  - The S11 E. coli 4.14 s E3 scan uses 23 masks and a 6,290-word family: r=2–4 to span 6 plus 5 hand-picked r=5 masks (`run_s11:170-186`, JSON `datasets.ecoli_k12_mg1655`).
  - Library default `ScanConfig` (`types.py:600-617`) is `max_span=12`, orders 2–5, E3.
  - My run of `run_background_scan(ecoli, ScanConfig(max_span=8 / 12))` (`cross_cutting/time_default.py`, log `time_default.log`):
    - max_span=8: **60 masks, 23,214 words, 389 s**
    - max_span=12: **306 masks, 192,150 words, 470 s**
  - Caveat: the machine was heavily oversubscribed (load average 55–115 on 24 cores, from sibling agents). Absolute times are inflated, likely by 5–30× judging from re-run S4/S8 (22 s vs 4 s; 144 s vs 4.5 s).
  - Even with that discount, the default scan is roughly tens of seconds to minutes, and it has never been timed by the project.
- **Fix:**
  - Time the default config on an idle machine and record config, mask count, family size and thread count.
  - Reword the claim to "seconds for targeted families; ~X min for the default max_span=12 family".

### F4 `[MAJOR] [WORDING]` "Verified by … four fresh-context review passes" overstates Phase 3 verification
- **Evidence:**
  - `docs/REVIEW_LOG.md` rows 1–4 cover Phase 0, Phase 1, Phase 2 and Phase 3 respectively. **Only Pass 4 reviewed Phase 3**, and it reviewed `d580345` (pre-fix).
  - Its resolution column still reads the placeholder `*(Pass 4 fix commit)*`. The fix commit `906443a` (+108 lines in pipeline.py, regenerated S10/S11) was **never re-reviewed**.
  - Passes 2–4 all used `gemini-4-neon-high`. Pass 1 used "`pro`" (model unstated). There is no independent model family.
- **Fix:**
  - Say "one fresh-context review pass on Phase 3 (pre-fix commit)".
  - Fill in the resolution hash.
  - Run a post-fix verification pass on `906443a`.

### F5 `[MAJOR] [WORDING]` S11's "single biological caveat" contains a default-config method limitation, and the GATC explanation contradicts its own numbers
- **CTAG evidence** (JSON `canonical_signals.Depleted_CTAG`):
  - Under the **library default (E3, max_peel=16)**, CTAG, E. coli's strongest depleted 4-mer, is reported with z=0.0, δ=0, not rejected.
  - Unpeeled it is z=−46.5.
  - The step-10 two-cell tie is algebraically genuine (REVIEW_LOG Pass 4). But it is a property of greedy peeling defaults, not biology.
- **GATC evidence** (`Dam_GATC`):
  - E3_unpeeled: z=−20.1, rejected. E3_peel16: z=−3.0, not rejected.
  - The 3-mer lattice is identical in both runs, so what removes the signal is **peeling of other cells**. That contradicts the key finding "absorbed by codon-enriched 3-mer sub-masks".
  - The gate `ec_gatc_cancelled_by_3mers = E3_unpeeled.delta_hat <= 0` (`run_s11:735`) tests only sign. It does not test absorption.
- **Fix:**
  - Reclassify as a method caveat.
  - Correct the GATC explanation.
  - Report default-config outcomes explicitly.
  - Consider whether peel depth should stop at fibre ties.

### F6 `[MAJOR] [WORDING]` S10 "restores false-positive control" is over-read
- **Evidence:**
  - Stratified permutation max-T has FWER 0.10 (1/10).
  - C2-10x has FWER 0.20 (2/10). The narrative and VALIDATION_SUMMARY describe it as "restore calibration".
  - E. coli null: C1 λ up to 1.36, FWER 1/10.
  - Pf3D7 asymptotic C1 λ=2.01 (3 Holm rejections) is not in the gate.
- **Fix:** run ≥100 reps and report a CI. Do not describe 0.20 at α=0.05 as calibrated.

### F7 `[MAJOR] [BLOCKING]` Some gates cannot FAIL or are tautological
- S4: both conjuncts are identities.
- S6: no FAIL branch.
- S7: the `min power gain ≥ 0` conjunct is guaranteed by construction.
- S3: the single-word LIO-range conjunct is near-tautological.
- S11: `rbfox2_direction_ok` is computed but excluded from the gate.
- **Fix:** every gate needs a FAIL branch tied to an empirical quantity that could plausibly go the wrong way.

### F8 `[MINOR] [WORDING]` The S6 block-size recommendation is hard-coded and not evidence-backed
- S6's own sweep shows 10k/50k/100k equivalent on the tandem null (deff 3.99/4.07/3.85; 0 FPs at mask[0]).
- On gapped mask {0,2,4,6}, all sizes leave λ 1.22–1.30 and 1–2 FPs. This is unreported because key_findings and the gate read only `masks[0]`.
- "10k risks splitting long tandem tracts" is asserted, not measured. 50k may be a fine default, but it is not "settled" by S6.

### F9 `[MINOR] [WORDING]` S7 "genuine pruning gains"
- Pruning (R/M 0.32–0.77) is real.
- The power gain is +0.000 to +0.050, i.e. 0–2 of 40 reps.
- VALIDATION_SUMMARY §3 says "big pruning gain", which is fine for family size but should not be read as power.

### F10 `[MINOR] [WORDING]` S5 recommendation cites an adaptive bin rule that is not implemented
- The recommendation string mentions "dynamic ceil((q99-q01)/0.06) clamped [4,12]" (`run_s05:653`).
- No such code exists in `src/damask/` (grep returns nothing).
- `calibration.stratified_cmh_scan` still defaults `n_strata=4`, while `pipeline.run_background_scan` defaults to 8 (changed in 906443a).
- Each S5 configuration is a single realisation, so FP counts are not FWER estimates.

### F11 `[MINOR] [WORDING]` S2 "E4 eliminates" wider-span gapped shadows
- E4 rejection is 0.13 on {0,2,4} (n=15) for both the planted and chain cases, not 0. That is ≈2.6× nominal, with a wide CI.

### F12 `[MINOR] [BLOCKING-for-reproducibility-docs]` Test entry point
- Bare `python -m pytest` (system python) fails `test_openmp_thread_invariance_1_vs_4_bit_identical`, because its subprocess does not inherit `pythonpath`: 1 failed / 243 passed with `-x`.
- `PYTHONPATH=src .venv/bin/python -m pytest -q` gives **335 passed in 33 s**.
- The "335" claim is **verified**. Commit messages say 332 (pre-fix), and 906443a added 3 tests, so they are consistent.
- The `.so` is not tracked in git, so reproduction requires `scripts/build.sh`. That is fine but should be stated.
- C++/Python parity tests exist (`tests/test_p1_verifier_parity.py:487-531`, atol 1e-11 to 1e-12, plus an OMP 1-vs-4 bit-identity test) and pass.

### F13 `[NOTE]` Reproducibility is good
- **Seeds:** all RNG is explicitly seeded. No `default_rng()` without arguments and no global `np.random` calls in `src/` or `sandbox/`. Sets are used only for membership.
- **Re-runs from scratch copies** (output redirected; diff via `cross_cutting/jdiff.py`, ignoring runtime keys): S4, S6 and S8 show **0 differences**. The S2 re-run timed out at 400 s under machine load and was not compared.
- **Summary:** `summarize_validation.py` re-run to scratch is byte-identical to the committed VALIDATION_SUMMARY.md.
- **"seed: fixed"** in the summary table for S3/S6/S8–S11 is cosmetic: those JSONs store a `seeds` dict or list, not `seed`.

### F14 `[NOTE]` Staleness of S1–S9 relative to 906443a
`git diff d580345 906443a -- src/` touches only `pipeline.py`:
- (a) block-jackknife peel gating, used only when `calibration_mode="block_jackknife"` with `max_peel>0`, plus `se_delta=NaN`;
- (b) `n_strata` forwarding (default 8) for `gc_cmh`;
- (c) C1 `max_t` observed statistic.

Exposure per experiment:
- S1 and S6 call `calibration.block_jackknife_variance` directly and are unaffected.
- S5's `gc_cmh` pipeline call uses existing strata (`use_existing_strata=True`), so `n_strata` is irrelevant.
- S9 uses Holm, not max_t.
- S11's BJ uses `max_peel=0`.
- S10 and S11 were regenerated at 906443a.

**No S1–S9 result is stale**, and this is confirmed empirically for S4, S6 and S8.

### F15 `[NOTE]` Recorded runtimes are unverifiable on a loaded machine
- My re-runs: S6 91.6 s vs 1.9 s recorded; S8 144 s vs 4.5 s; S4 22 s vs 4.0 s; S2 >400 s vs 8.2 s.
- Load average was 55–115 on 24 cores, so I attribute this to contention. The ratios vary (5–47×), so the recorded runtimes deserve an idle-machine re-check.
- Runtime fields also lack thread count for most experiments (`omp_num_threads` is null except S1/S2/S7).

### F16 `[NOTE]` Oracle-fail coverage per experiment

| Exp | Oracle-fail / baseline | Status |
|---|---|---|
| S1 | naive (3/4)^r leverage; naive unhalved 3^r palindromic | Present |
| S2 | E2 rejects shadows | Present |
| S3 | quadratic λ²E(3/4)^r vs exact-table NCP (0.033 vs 0.025 power error) | Weak; no estimator that clearly fails |
| S4 | E1 2^r vs E2 4^r discordant rejections (analytic oracle in gate) | Present |
| S5 | unstratified scans | Present |
| S6 | naive variance on tandem null; jackknife fooled by cross-seq duplicates | Present |
| S7 | asymptotic Tarone FWER up to 0.167 | Present but not gated |
| S8 | peeling OFF | Present |
| S9 | Rung-1 Fisher | Present |
| S10 | unstratified C1 / perm | Present |
| S11 | **No negative control** (e.g. shuffled / Markov-simulated genome of matched composition) | Missing |

**S11 is the only experiment with no oracle-fail and no null control.** Its motif-match chance baseline is also not reported. For USS/DUS the chance per-hit match rate is ≈0.3–0.6%, so 9/20 and 5/20 are genuinely far above chance. That is in contrast to CTCF (F2).

### F17 `[NOTE]` S11 uptake scans include motif-informed "targeted" masks
- 4 targeted masks per genome were chosen from the known USS/DUS (`run_s11:678-701`).
- Top hits come mostly from the generic span ≤7 masks, so the effect is small. Disclose it anyway; it is oracle-informed mask selection.

---

## 3. Locked-defaults table (VALIDATION_SUMMARY §3; hard-coded in `summarize_validation.py:122-133`) vs evidence

| Locked default | Supported? |
|---|---|
| Palindromic 0.5·G² on d_+(r), orbit blanking | Yes (S1d ratios 0.94–1.09) |
| Exact Haberman leverage always | Yes for the relative claim (naive r=5 FWER 0.25–0.28). The absolute claim is weaker: exact pooled FWER is 0.075 (p=0.03). |
| Default E3; E4 as strict confirmation, e4_max_span=8 | Mostly. "e4_max_span=8" is not tested at other values in S2. E4 is 0.13, not 0, on wider shadows. |
| E3 Pierce: "slightly conservative" | Yes (0.77–0.84 ratios) |
| 4^r primary; E1 + δ0 0.10–0.15 | Yes (S4) |
| gc_cmh ≤6–8% bin width, n_strata=8 | Partial. Continuous k=4 (13%) also gave 0 FPs. Single realisations. The adaptive rule is not implemented. Real-genome strata did not calibrate (expected, since real signal is present, but this is not a null test). |
| block_size=50k, dedup, lowercase mask | Dedup and mask are supported. **50k is not distinguished from 10k/100k by the data** (F8). |
| Exact-only Tarone | Yes for FWER. "Big pruning gain" applies to family size only (F9). |
| peel_alpha=1e-3, max_peel=16 | Weakly. 1e-3, 1e-2 and 1e-4 give identical FP removal (2 each), and 1e-4 has 13× fewer null peels (0.03 vs 0.38/mask). max_peel=16 is the setting that zeroes CTAG in E. coli (F5). The evidence slightly favours 1e-4 and does not support max_peel=16 uncritically. |
| C1 Rung 3 + GC-stratified perm max-T; C2 only when bg ≫ fg | Directionally yes; calibration is under-powered (F6). |

---

## 4. Files inspected

- **Drivers:** `sandbox/run_s01..s11_*.py` (status/gate/key_findings regions plus relevant helpers: S10 `_pattern_matches_consensus`, S11 `_run_uptake_genome`, `run_ecoli_genome`, main gate), `sandbox/summarize_validation.py`.
- **Outputs:** `sandbox/VALIDATION_SUMMARY.md`; all 11 `sandbox/results/s*.json` (status, key_findings, selected sub-sections).
- **Docs:** `docs/IMPLEMENTATION_PLAN.md` (lines ~185-217), `docs/REVIEW_LOG.md` (full).
- **Library:** `src/damask/pipeline.py` (`run_background_scan` signature and gc_cmh/BJ blocks), `src/damask/types.py` (ScanConfig defaults), `src/damask/calibration.py` (`stratified_cmh_scan` signature).
- **Diff:** `git diff d580345 906443a` (stat plus pipeline.py).
- **Tests and build:** `tests/test_p1_verifier_parity.py` (tolerances), `scripts/test.sh`, `pyproject.toml` pytest config, test inventory.

## 5. Not inspected

- Full bodies of the drivers' statistical simulation code (delegated to per-experiment auditors).
- `src/damask/{ipf,stats,priors,fibre,contrasts,multiplicity,counting,synth,io,masks}.py` internals.
- `src/cpp/*`.
- All tests other than the parity tolerances.
- The proposal `source_data/…proposal.md`; GOVERNANCE.md; DEV_DATA_CATALOG.md.
- External data files themselves.
- Re-runs of S1, S3, S5, S7, S9, S10 and S11 (too slow on the loaded machine). S2 re-run timed out.

## 6. Scratch artefacts

`/tmp/claude-1000/s/873360028418/scratchpad/cross_cutting/`:
- `chance_match.py` — motif-match chance baselines
- `s1_fwer.py`
- `jdiff.py`
- `rerun_s04/s06/s08*.json` and logs
- `time_default.py` / `time_default.log`
- `VALIDATION_SUMMARY.regen.md`
- `summ.py`
