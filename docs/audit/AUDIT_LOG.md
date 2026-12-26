# Damask External Model Audit Log (`docs/audit/AUDIT_LOG.md`)

> Canonical ledger for external model audits ([`docs/GOVERNANCE.md`](../GOVERNANCE.md) §2.2), including the **Full External Model Audit at Feature Completeness** (technical accuracy & statistical correctness) and `M1b` / `M0.1` editorial calibration steers.
>
> **Steer ID convention:**
> - `[DMK-S#]` — Technical / statistical correctness steer
> - `[DMK-D#]` — Domain / framing / incumbent-fairness steer
> - `[M1-S#]` / `[M1-D#]` — Manuscript `M1b` Carbon calibration audit steer
>
> **Severity tags:** `[BLOCKING]` (must resolve & re-verify before advancing), `[WORDING]` (tighten claims/prose/limitations), `[WAIVED — O.J.R.]` (applied **only** by O.J.R. with a 1-line rationale). Non-blocking specialist open questions go append-only to [`docs/SPECIALIST_QUESTIONS.md`](../SPECIALIST_QUESTIONS.md).

---

## Audit Pass Index

| Pass | Date | Scope / Trigger | Commit Audited | Auditor Model | Blocking | Wording | Waived | Verdict |
|---|---|---|---|---|---|---|---|---|
| 0 (Interim, advisory) | 2026-12-21 | Pre-Phase-4 interim audit of Phase 3 `S1`–`S11` ([`PHASE3_INTERIM_AUDIT.md`](PHASE3_INTERIM_AUDIT.md), `79ab1da`) | `906443a` | 7× Claude Opus 5.5 (read-only fleet) | 11 (`P3-C1..C4`, `P3-M1..M7`) | 17 (`P3-W1..W17`) | 0 | `REMEDIATED (Pass 5: PASS)` — `bd141ee`, `419404d`, `9a76140` |
| — (Design review, advisory) | 2026-12-21 | First adversarial review of diffuse contrast outcomes proposal v0.1 ([`DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md`](../DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md), `c6aa42e`); proposal only | `f9e5e0a` | Gemini Carbon (`High`) | 0 (advisory: `5 [CRITICAL]`) | 0 (advisory: `7 [IMPORTANT]`, `4 [MINOR]`) | 0 | `INTEGRATED INTO v0.2 / PLAN v1.3` — promotion to `[DMK-*]` pending O.J.R. |
| — (Design review, advisory) | 2026-12-21 | Second external review of diffuse contrast outcomes proposal v0.1 ([`DIFFUSE_OUTCOMES_REVIEW_FABLE.md`](DIFFUSE_OUTCOMES_REVIEW_FABLE.md), `fed5149`); proposal only, no library code audited | `f9e5e0a` (repo at `2aee1a1`) | Claude Fable 5.2 | 0 (advisory `DC-F1..F11`, not promoted) | 0 (advisory `DC-A1..A9`) | 0 | `INTEGRATED INTO v0.2 / PLAN v1.3` — Fable §3 order of work adopted; promotion pending O.J.R. |
| 1 (Interim, advisory) | 2026-12-22 | Phase 3 + 4A audit with simplification focus ([`PHASE4A_OPUS56_AUDIT.md`](PHASE4A_OPUS56_AUDIT.md)) | `2eb8c64` | 6× Claude Opus 5.6 (read-only) + coordinator re-tests | 23 (`P4-B1..B23`) | 9 (`P4-W1..W9`) | 0 | `REMEDIATED (Pass 7b: PASS WITH MINOR NOTES; 2 reopened by Pass 2)` — `dd1f805`–`c8316f1` |
| 2 (Interim, advisory) | 2026-12-22 | Pass 2 re-check of `P4-*` fixes & Phase 4B readiness ([`PHASE4A_OPUS56_PASS2.md`](PHASE4A_OPUS56_PASS2.md)) | `33efb8d` | Claude Opus 5.6 (read-only) | 5 (`P4R-1..P4R-5`) | 2 (`P4R-6..P4R-7`) | 0 | `REMEDIATED (Pass 8b Neon: PASS)` — `bf384ad`–`f267baf` |
| 3 (Feature-complete, §2.2) | 2026-12-23 | Full external audit of `v0.1.0-rc1` ([`FEATURE_COMPLETE_EXTERNAL_AUDIT.md`](FEATURE_COMPLETE_EXTERNAL_AUDIT.md)) | `0c67360` | 6× Claude Opus 5.6 (read-only) + coordinator re-tests | 17 (`DMK-S1..S10`, `DMK-D1..D7`) | 11 (`DMK-S11..S16`, `DMK-D8..D12`) | 0 | `REMEDIATED (Pass 11 & Pass 12 Neon verified, resolved in 00598e6) — v0.1.0-rc2` |
| 4 (rc2 re-verification, §2.2) | 2026-12-23 | Re-check of all 28 Pass 3 steers at `v0.1.0-rc2` ([`RC2_REVERIFICATION_OPUS56.md`](RC2_REVERIFICATION_OPUS56.md)) | `1ee1f52` | Claude Opus 5.6 (read-only) | 7 open: 5 partly fixed (`DMK-S1`, `S3`, `S5`, `S6`, `S10`) + 2 new (`DMK-S17`, `DMK-D13`) | 5 open: 2 partly fixed (`DMK-S12`, `D10`) + 3 new (`DMK-S18`, `S19`, `D14`) | 0 | `REMEDIATED (Passes 13–14 Neon verified, final code 776e3e0, results e25215f) — v0.1.0-rc3` |
| 5 (rc3 targeted check, interim) | 2026-12-23 | `DMK-S1`, `DMK-S17`, `DMK-D13`, `DMK-S5` only, at `v0.1.0-rc3` (section below) | `18a340f` | Claude Opus 5.6 (read-only) | 1 open (`DMK-S17`) | 1 new (`DMK-S20`) | 1 (`DMK-S1`) | `REMEDIATED (Pass 15 Neon: PASS WITH MINOR NOTES, final code afa2448, results d7ed720) — v0.1.0-rc4` |
| 6 (rc4 full re-verification, §2.2) | 2026-12-23 | All open steers and the null panel at `v0.1.0-rc4` ([`RC4_REVERIFICATION_OPUS56.md`](RC4_REVERIFICATION_OPUS56.md)) | `15a9f1e` | 3× Claude Opus 5.6 (read-only) + coordinator re-tests | 2 new (`DMK-S21`, `DMK-S22`); all earlier ones resolved | 7 new (`DMK-S23`..`S28`, `DMK-D15`) | 1 (`DMK-S1`) | `NOT CLEARED` — two local fixes, then a recheck of changed items only |
| 7 (signature mode, first external audit) | 2026-12-23 | `signature`/`project` on branch `signature-mode` ([`SIGNATURE_MODE_AUDIT_OPUS56.md`](SIGNATURE_MODE_AUDIT_OPUS56.md)) | `a617305` | 2× Claude Opus 5.6 (read-only) + coordinator tests | 6 new (`DMK-S29`..`S34`) | 4 new (`DMK-S35`..`S38`) | 0 | `NOT READY` — estimator sound; claims, shared units and decoy checks need repair before any real data |
| 8 (rc5 targeted re-check, §2.2) | 2026-12-24 | Changed items only at `v0.1.0-rc5` (section below) | `66b930c` (code `85aa07f`) | Claude Opus 5.6 (read-only) | 0 | 0 (`DMK-S28` closed at `c43f2ba`) | 1 (`DMK-S1`) | `CLEARED` for the scan and contrast statistics. `signature`/`project` are not part of rc5 and stay `NOT READY` |
| 9 (signature repairs check) | 2026-12-24 | `DMK-S29`..`S38` on `signature-mode` ([`HANDOFF_NEON_V1_BUILD.md`](HANDOFF_NEON_V1_BUILD.md) §1) | `1391e3f` | Claude Opus 5.6 (read-only) | 1 new (`DMK-S39`); `S29`..`S34` resolved | 0 (`S35`..`S38` accepted from the handoff, not separately tested) | 0 | `REPAIRS ACCEPTED` — frozen signatures and reproducibility still need the control subtracted. Not merged; no real data |
| 10 (exam script, partial check) | 2026-12-24 | False-positive, power and batch sections of `sandbox/v1_exam_suite.py`, prompted by [`ASTRA_V1_REVIEW.md`](../ASTRA_V1_REVIEW.md) ([`HANDOFF_NEON_V1_BUILD.md`](HANDOFF_NEON_V1_BUILD.md) §3.1). Read, not run; the rest of the v1.0 build is not yet audited | `b5949f8` | Claude Opus 5.6 (read-only) | 3 new (`DMK-S40`..`S42`) | 0 | 0 | `RESOLVED` at `bb1668c` (Pass 11) |
| 11 (v1.0 pre-exam check) | 2026-12-24 | Changes `b5949f8`..`bb1668c` to `signature.py` and the exam script, with coordinator simulations ([`HANDOFF_NEON_V1_BUILD.md`](HANDOFF_NEON_V1_BUILD.md) §3.2). `signature_explore.py`, `cli.py` and the guide not read | `bb1668c` | Claude Opus 5.6 (read-only) | 3 new (`DMK-S43`..`S45`), all in the exam script | 1 (`DMK-S46`) | 0 | `RESOLVED` at `22afdaf` (Pass 12) |
| 12 (exam fixes, difference only) | 2026-12-24 | `bb1668c`..`69b13c6`: exam script, wording and targeted rehearsal, with a coordinator repeat of the one high row ([`HANDOFF_NEON_V1_BUILD.md`](HANDOFF_NEON_V1_BUILD.md) §3.3). `signature_explore.py` and `cli.py` still not read; the guide read only where changed | `69b13c6` (code `22afdaf`) | Claude Opus 5.6 (read-only) | 0 new; `DMK-S43`..`S45` closed | 0 new; `DMK-S46` closed | 0 | `EXAM CLEARED` for its single run. Not a clearance of v1.0 |
| 13 (final exam and unread code) | 2026-12-25 | `v1_final_exam.json` and log, verdicts recomputed from raw counts; `signature_explore.py`, the signature commands in `cli.py` and the full guide read and run ([`HANDOFF_NEON_V1_BUILD.md`](HANDOFF_NEON_V1_BUILD.md) §3.4) | `d974e70` (code `22afdaf`) | Claude Opus 5.6 (read-only) | 1 new (`DMK-S47`, labels only) | 1 new (`DMK-S48`) | 0 | `EXAM PASSED`; both steers closed in Pass 14 |
| 14 (label fixes, merge) | 2026-12-25 | `d974e70`..`6545627`, then the merge into `main` (`7ff56d7`). Default outputs identical to `22afdaf` on 132 results; all label cases correct; 473 tests pass after the merge | `6545627` | Claude Opus 5.6 | 0 new; `DMK-S47` closed | 0 new; `DMK-S48` closed | 0 | `CLEARED` for the control gate ([plan §11.4](../SIGNATURE_TRANSFER_PLAN.md)) |
| 15 (control gate, freeze) | 2026-12-25 | One-time real-data gate, written and run by the coordinator, after one recorded crash ([plan §11.4](../SIGNATURE_TRANSFER_PLAN.md)). Merged code gives results identical to `22afdaf` in the same environment | `1624c00` | Claude Opus 5.6 | 0 | 0 | 0 | `GATE PASSED` (A1 at its limit, 6 of 80). Tagged `v1.0.0` |
| 16 (22-protein transfer test, job 1 check) | 2026-12-26 | `sandbox/run_transfer22.py`, `tests/test_transfer22.py`, rehearsal result, against `HANDOFF_NEON_TRANSFER22.md` | `27d764e` (branch `transfer-22`) | Claude Opus 5.6 (read-only) | 1 open (`DMK-S49`) | 0 | 0 | `JOB 2 CLEARED ONCE DMK-S49 IS FIXED`. `src/` equals `v1.0.0`; 481 tests passed; rehearsal met every limit (planted match passes, 0 of 20 no-match runs pass, scoring step 19 and 16 of 2,000 at p ≤ .01). Job 2 dry run on a made-up genome, peaks and reads in a throwaway clone: both stages ran, refused a dirty tree and a repeat, and left out the three planted drop-outs. Separate code reproduced the peak regions, background exclusions and matching (0 faults) and the ranks; permutation and sign-flip p-values matched full enumeration. **`DMK-S49` [BLOCKING, record only]:** a protein dropped for poor reproducibility loses its reason (`dropped:None`), because `info.update(sel)` in `_source_worker_job2` overwrites it. Fix: `info = {**sel, **info}`. Tried in the clone: the reason returns and all 20 signatures are unchanged apart from the recorded commit |
| 17 (22-protein transfer test, job 2 check) | 2026-12-26 | Result, sources, regions and ledger, rebuilt from the raw peak files and genome ([plan §11.2](../SIGNATURE_TRANSFER_PLAN.md)) | `1e4f744` (branch `transfer-22`) | Claude Opus 5.6 (read-only) | 0 (`DMK-S49` closed, `bdcfbd2`) | 0 | 0 | `RESULT CONFIRMED: PASS`, 14 proteins. Script differs from `27d764e` by the cleared line only; `src/` equals `v1.0.0`; sources committed before targets were scored. Peak regions, background exclusions and matching reproduced with separate code (0 faults), only the six allowed chromosomes in the outputs. The 14 target signatures, rebuilt with the library from the raw genome, gave identical cosine tables for Damask and all four comparators; ranks reproduced with separate code. The source signatures were checked by hash, not rebuilt |
| 18 (signature map check) | 2026-12-26 | Library, Part A, Part B, code, tests and ledger, against `HANDOFF_NEON_MAP.md` ([result](HANDOFF_NEON_MAP.md#7-result-and-check-26-december-2026-opus-56)) | `b7bcdfa` (branch `signature-map`) | Claude Opus 5.6 (read-only) | 0 | 0 open (`DMK-S50` closed before the merge) | 0 | `RESULTS CONFIRMED`. `src/` equals `v1.0.0`; library frozen before Part B. Separate code reproduced the 432 windows, covariates, all protein tracks, shown/not-shown decisions, cosine table and binding ranks. Three SELEX and three ChIP signatures rebuilt from raw data agree at .97 or better. 487 tests pass and 1 fails. **`DMK-S50` [WORDING, test only]:** `test_real_stage_guards` expects uncommitted files, so it fails on a clean checkout. Fake the git status instead |

---

## Feature-Complete External Audit Pass 3 Remediation (`DMK-*`, `v0.1.0-rc1` → `v0.1.0-rc2`)

> **Verification:** All 17 `[BLOCKING]` steers, 11 `[WORDING]` steers, and signed `C7` were remediated across `a5932eb` (Wave A), `d451354` (Wave B), `544357f` (Wave C), `5f02e55` (Wave D), `9fd9574` (post-peel `active_exp` fix + `CS4` rerun), `1a8206b` (Pass 11 fixes), and `00598e6` (Pass 12 one-line fixes), audited by fresh-context `Gemini Neon (High)` (**Pass 11** & **Pass 12** in [`../REVIEW_LOG.md`](../REVIEW_LOG.md)), and passed `pytest -q tests` (`419 passed, 31 warnings` at `OMP_NUM_THREADS=4` and `OMP_NUM_THREADS=1`). Handoff summary: [`HANDOFF_RC2_REVERIFICATION.md`](HANDOFF_RC2_REVERIFICATION.md).

| ID | Severity | Resolution Commit(s) | Status & Verified Evidence |
|---|---|---|---|
| `DMK-S1` | `[BLOCKING]` | `a5932eb`, `1a8206b` | `FIXED` (unpeeled stats exported; model-covariance 2-vs-2 tie-line detection + JK group test; collinear alias finite estimates + shared `p`; 100-rep default `scan_background()`: `TAG` `0/100` wrong-only / `0/100` grp, `TAG+TCG_mod` `0/100` / `100/100`, `TAG+TCG_str` `0/100` / `100/100`, `CACG+CATG` `0/100` / `100/100`; `NULL_peel1e-2` `alias_group=0/200`, `any_rej=7/200 = 3.5%`; *E. coli* `CCAG` `unpeeled_z=+48.80`, `p=5.14e-24`) |
| `DMK-S2` | `[BLOCKING]` | `a5932eb` | `FIXED` (permutation `mask_p_adj` exported in `ContrastScanResult.mask_results`; contrast `bh_q`, `top_phys_z`, `top_phys_p_adj` removed) |
| `DMK-S3` | `[BLOCKING]` | `d451354`, `1a8206b`, `00598e6` | `FIXED` (`_resolve_block_and_gc_sizes` auto-scale; `n_blk < 4` fails closed `NaN`/`insufficient_blocks`/warning on CMH & non-CMH incl. `<4 kb` `n_blocks=1`; 45 kb 7–12 bp tandem `3/60 = 5.0%`, 75 kb `ACGT` `40/40`) |
| `DMK-S4` | `[BLOCKING]` | `d451354` | `FIXED` (`E1` raises `ValueError` in `scan_background()` & calibrated CLI; warns in `run_background_scan()`; removed `E1` sparse advice) |
| `DMK-S5` | `[BLOCKING]` | `d451354`, `1a8206b` | `FIXED` (`gc_window_bp=1_000` across `calibration.py` + `pipeline.py`; `r=2` contrasts/trends descriptive by default, `--allow-r2` on `contrast` & `trend`; `auto_gc_strata=True` in `C5`; `generate_within_seq_base_shuffle_surrogate` run across `CS1`–`CS5`; `r=3` GC islands `1/40 = 2.5%`) |
| `DMK-S6` | `[BLOCKING]` | `d451354` | `FIXED` (`_within_sequence_rademacher_core` flips raw uncentered sequence scores; `C7` `3×3 kb` `5/100`, `1×20 kb+30×400 nt` `3/100`; Pass 11 check: `7/100`, `5/100`, `C6` `2/100`) |
| `DMK-S7` | `[BLOCKING]` | `d451354`, `9fd9574`, `1a8206b` | `FIXED` (per-cell `min_expected_cell` floor on mask omnibus over active/unpeeled cells only in CMH & non-CMH post-peel callback; sparse-excluded masks guarded out of `mask_max_null` in `C1`/`C5`/`C6`/`C7`; `r=5` GC=0.20 `0/20` non-`"untested"`) |
| `DMK-S8` | `[BLOCKING]` | `a5932eb` | `FIXED` (`"untested"` added to `RegimeLabel`; non-finite `p_mask_adj` -> `("untested", "none")`; excluded from `n_rejected`) |
| `DMK-S9` | `[BLOCKING]` | `d451354`, `544357f` | `FIXED` (`dedup_mode="auto"` exact dedup `<=25 bp`, `>50%` drop `ValueError` guard; `B3` MAX `lsgkm` `AUC=0.922, dropped=0`) |
| `DMK-S10` | `[BLOCKING]` | `544357f` | `FIXED` (`ZeroCycle_TAGCGA20NCG_0_0_ERR195858.fastq.gz` explicit matcher + `CTCF` assertion in `validate_real_data.py` & `run_cs04_triad_and_spikein.py`) |
| `DMK-S11`–`S12` | `[WORDING]` | `5f02e55` | `FIXED` (documented small skewed-corpus ~7% FP & `E3` per-stratum `0.5` pseudocount bias in `README.md:85`) |
| `DMK-S13` | `[WORDING]` | `d451354`, `5f02e55` | `FIXED` (`cluster_ids` param in `lsgkm_two_sample_test`; `>=~5%` divergence caveat documented) |
| `DMK-S14` | `[WORDING]` | `d451354` | `FIXED` (`generate_local_block_markov_surrogate` auto-pools short reads with warning; `0/60` false `r=2` hits) |
| `DMK-S15` | `[WORDING]` | `d451354` | `FIXED` (`permutation_max_t_c1` warns on `K>=3` when `n_pairs/(n_perm+1) > alpha`) |
| `DMK-S16` | `[WORDING]` | `d451354`, `1a8206b`, `00598e6` | `FIXED` (`ScanConfig.strand_mode=None` inherit; deprecated `max_peel`; `n_ipf_nonconverged` + warning across CMH, non-CMH bg, `explore()`, and contrasts; Holm `p_min_effect` persisted onto cards; CLI `--orders 2,3,4,5`, `--max-span 12`, `damask trend --allow-r2`) |
| `DMK-D1` | `[BLOCKING]` | `544357f` | `FIXED` (`B4` bidirectional `STREME`: `fg>bg sig=0`, `bg>fg CCATBNYB E=2.70e-35`) |
| `DMK-D2` | `[BLOCKING]` | `544357f` | `FIXED` (`B2a` GC-norm `findMotifs.pl` `0/12`, `n_fast=100` + Wilson 95% CIs; `B2a-matched` `9/100` confirmed binomial noise by Pass 11 400-rep check: `21/400 = 0.0525`, two-sided `p = 0.8180`) |
| `DMK-D3` | `[BLOCKING]` | `544357f` | `FIXED` (`CS1` `uATG` `98.4%` low vs `25.4%` high; `uATG`-filtered `r=4` `0` rej, `d=4,5` `0/2`; RNA base-pairing claim retracted) |
| `DMK-D4` | `[BLOCKING]` | `544357f` | `FIXED` (`CS5` column-permuted PWM control: `5'SS` obs `r3 G2=137.5` vs colperm `132.7`, `5` rej; `3'SS` `161.1` vs `61.0`, `0` rej; unpermuted `5'SS` claim retracted) |
| `DMK-D5` | `[BLOCKING]` | `544357f` | `FIXED` (default-scan `CTAG`/`CAAG` advantage claim withdrawn; honest post-`DMK-S1` output reported) |
| `DMK-D6` | `[BLOCKING]` | `a5932eb`, `9fd9574`, `1a8206b`, `00598e6` | `FIXED` (active labels simplified to `concentrated`/`diffuse`; quantitative metrics first; stale `four-label` comments scrubbed; `CS4` `ecoli`/`hinf`/`nmen` `diffuse` `f1=0.196–0.216`, `MAX` `concentrated` `f1=0.646`) |
| `DMK-D7` | `[BLOCKING]` | `5f02e55` | `FIXED` (`LITERATURE_INDEX.md`: `O1`/`O2`/`O4`/`O5` narrowed, `O3`/`O6` dropped, `O7` merged into `O5`) |
| `DMK-D8`–`D9` | `[WORDING]` | `5f02e55`, `1a8206b` | `FIXED` (`README.md`: exact `E3` order `min(r-1, span-2)`, dispersed repeats/duplicates warning; label typo fixed) |
| `DMK-D10` | `[WORDING]` | `544357f`, `1a8206b` | `FIXED` (USS/DUS raw count ratios clarified; exploratory runs `"COMPLETED"`; strict RFC-8259 JSON across all 9 `sandbox/results/*.json`) |
| `DMK-D11` | `[WORDING]` | `544357f` | `FIXED` (`CS2` `75.6%` reads in multi-seq clusters; one-per-family `n=3289`, `79` rej) |
| `DMK-D12` | `[WORDING]` | `5f02e55`, `1a8206b` | `FIXED` (refs `[10]`, `[30]`, `[40]`, `[42]`, `[43]` fixed; `HANDOFF_FEATURE_COMPLETE_AUDIT.md` `15.3 s` typo fixed; `IMPLEMENTATION_PLAN.md:307` updated to `scratch/literature/notes.md`; `DMK-D12` tags fixed) |
| Signed `C7` | Enhancement | `d451354` | `FIXED` (`bin_scores=[+1.0, -1.0]`, signed `word_obs_t`: `+t` fwd enriched, `-t` rev-comp enriched; two-sided p-value on `|t|`) |

---

## Interim Audit Pass 2 Steers (`P4R-*`, Opus 5.6, Pre-Phase-4B Re-Check)

> **Advisory notice:** Evidence and fixes come from [`PHASE4A_OPUS56_PASS2.md`](PHASE4A_OPUS56_PASS2.md), auditing `33efb8d`. Formal promotion or waiver is O.J.R.'s decision. `P4-B11` and `P4-B20`, marked `FIXED` in the Pass 1 table below, were reopened here, remediated in `bf384ad`–`f267baf`, and independently verified in Fresh-Context Review **Pass 8b** (`Gemini Neon (High)`: **`PASS`**, see [`../REVIEW_LOG.md`](../REVIEW_LOG.md)).

| ID | Severity | Summary | Commit(s) | Status & Evidence |
|---|---|---|---|---|
| `P4R-1` | `[BLOCKING]` 4B | Spike-in `n_seqs=None` selected the entire foreground pool regardless of `epsilon` (reopens `P4-B20`) | `bf384ad`, `bba6df9` | `FIXED` (default `k = max(1, pool_fg.n_seqs // 2)`; raises `ValueError` if `k >= pool_fg.n_seqs` with `abs(epsilon) > 0`; `CS4` default `n_seqs=None` transitions cleanly `False -> True` on `ACG` `eps=0..150`) |
| `P4R-2` | `[BLOCKING]` 4B | `K >= 3` pooled `c_BF` gave `.176/.202` word FWER under single-class repeats (reopens `P4-B11`) | `bf384ad`, `de93b67` | `FIXED` (pairwise binary `C1` max-T + Bonferroni across `K(K-1)/2` pairs; `k3_tandem_1class_pairwise` `4/200 = 0.020` in `validate_nulls.json`) |
| `P4R-3` | `[BLOCKING]` 4B-2 | Mask-level contrast max-T ~2× nominal on 160-nt 4× tandem smaller class | `de93b67` | `FIXED` (2nd-order Wishart `c_BF` tested at `.140–.190` on `n=200` and rejected; `classify_mask_regime` fails closed `behrens_fisher_flag is True -> ("uncalibrated", "none")`; also refreshes `min_effect_passed` under `joint_fwer_split`) |
| `P4R-4` | `[BLOCKING]` 4B-2 | `lsgkm_two_sample_test` only deduped exact copies; near-duplicate families leaked `124/124` | `de93b67`, `f267baf` | `FIXED` (canonical exact dedup + adaptive k-mer Jaccard `>= 0.20` + rep-anchored linear pass `max_local_reps=32` for `>max_freq` families + exact-only `<15 bp` w/ warning; 4-copy null `2/30`, 80-copy/class null `225 -> 82` clusters `p=0.8859`, `n=15` `1/15`; `CS1 AUC=0.914`, `CS2 AUC=0.995`) |
| `P4R-5` | `[BLOCKING]` 4B-2 | Validation gates underpowered (`n=20/40`), skips reported `passed=True`, USS/DUS never ran `scan_background` | `de93b67`, `f267baf` | `FIXED` (explicit `status` on every check across `validate_nulls.json` `24/24`, `validate_power_and_regimes.json` `8/8`, `validate_real_data.json` `6/6`; top-10 positive-enriched `|z|` USS/DUS core gate; all-skipped -> `SKIPPED`) |
| `P4R-6` | `[WORDING]` | 7/24 unseen seeds flaky on `test_pass7_*`; `N06`/`N07` survived `mut2.py` | `de93b67` | `FIXED` (multi-seed rate checks + `test_p4r6_kills_n06_mask_cbf_and_n07_pal_kappa_cbf`; `mut2.py` `16/16 KILLED`; `test_p4_diffuse_oracle_fail.py` `24/24` `SEED_OFFSET=0..23` PASSED; bare pytest `389/389` at `OMP=4` & `OMP=1`) |
| `P4R-7` | `[WORDING]` | Log line-count claim (`~3,200+` vs `1,337` net `src/`, `calibration.py +64`) and `P4-B11`/`P4-B20` status | `bf384ad` | `FIXED` (corrected below against `git diff --numstat 0f7f5bf..33efb8d -- src`; `P4-B11`/`P4-B20` marked reopened -> `P4R-2`/`P4R-1`) |

---

## Interim Audit Pass 1 Steers (`P4-*`, Opus 5.6, Phase 3 + 4A)

> **Advisory notice:** IDs come from [`PHASE4A_OPUS56_AUDIT.md`](PHASE4A_OPUS56_AUDIT.md), which holds the evidence and fixes. Promotion to `[DMK-S#]`/`[DMK-D#]` or `[WAIVED — O.J.R.]` is O.J.R.'s decision. "Reproduced" means the coordinator re-tested it with a separate script.

| ID | Severity | Summary | Commit(s) | Status & Evidence |
|---|---|---|---|---|
| `P4-B1` | `[BLOCKING]` | Post-peel residual never tested under `gc_cmh`/`E4`; `focal` unreachable | `ed1c0a8` | `FIXED` (`post_peel_omnibus_fn` callback via `stratified_cmh_core(blank_mask=...)`; `validate_power_and_regimes`: `gc_cmh` `8/8`, `E4` `8/8` focal; kills `M16`) |
| `P4-B2` | `[BLOCKING]` | Mask-level contrast max-T scored observed and permuted data differently | `886da1a` | `FIXED` (one-pass `permutation_max_t_c1` puts observed labels in column 0) |
| `P4-B3` | `[BLOCKING]` | Default word max-T ignored unequal class dispersion | `886da1a`, `d6c45ac` | `FIXED` (`sqrt(c_BF)` word scaling; `1:5` tandem `40 vs 200` `0/20` in `validate_nulls`, `1/40` diagnostic; kills `M20`) |
| `P4-B4` | `[BLOCKING]` | `gc_cmh` invalid at r = 2 when isochores do not align with windows | `d6c45ac` | `FIXED` (under GC strat with `delta0=0`, `r=2` emits `UserWarning`, `test_kind='descriptive_r2_gc'`, `p=NaN`; unaligned isochores `r=2` `0/40`, `r=3` `3/40`) |
| `P4-B5` | `[BLOCKING]` | Minimum-effect test dropped jackknife `t` reference | `d6c45ac` | `FIXED` (`df_t` & `word_se_jk` passed to `minimum_effect_test`; `fewblocks` `B=10` `delta0=1e-6` controlled) |
| `P4-B6` | `[BLOCKING]` | Background scans uncalibrated by default; no combined GC + repeat mode | `d6c45ac` | `FIXED` (`scan_background` defaults to `gc_block_jackknife+rao_scott`; `gcrep` `20/20` `explore` vs `1/20` `scan_background`) |
| `P4-B7` | `[BLOCKING]` | `rao_scott=True` had no effect on `E4`/`gc_cmh` scans | `886da1a`, `d6c45ac` | `FIXED` (unified `stratified_cmh_core` + `want_blocks` wired through `pipeline.py`) |
| `P4-B8` | `[BLOCKING]` | `Q_CMH` skipped one-block strata and did not centre block scores | `886da1a` | `FIXED` (all strata included, centred once globally; 7 single-seq tandem strata `2/60 = 0.033`) |
| `P4-B9` | `[BLOCKING]` | `E4` had no sparse-cell guard | `886da1a`, `d6c45ac` | `FIXED` (mean count/cell guard + pipeline `sparse_warned`; `sparse_e4_guard` PASS) |
| `P4-B10` | `[BLOCKING]` | `exact_e1` overwrote calibrated p-values | `dd1f805` | `FIXED` (`sparse_policy="exact_e1"` deleted) |
| `P4-B11` | `[BLOCKING]` | K ≥ 3 contrasts defaulted to unguarded asymptotic Holm | `d6c45ac` | `REOPENED -> P4R-2` (Pass 2: single pooled `c_BF` inflated `K=3` single-class repeats `.176/.202`; replaced with pairwise binary `C1` + Bonferroni) |
| `P4-B12` | `[BLOCKING]` | Raw jackknife function anticonservative on sparse cells | `d6c45ac` | `FIXED` (`min_expected_cell=5.0` inside `block_jackknife_variance`; `direct_bj_sparse_guard` PASS) |
| `P4-B13` | `[BLOCKING]` | G8 labelled ordinary motifs `compositional_domain` | `ed1c0a8` | `FIXED` (SW-majority rule: `>=3` rej, majority `SW_all >= 0.50`, 1 sign; motif `0`, GC-domain `4/4`) |
| `P4-B14` | `[BLOCKING]` | `epsilon_rms` biased low under overdispersion and palindromic masks | `ed1c0a8` | `FIXED` (`sqrt(max(0, (G^2 - c*df)/N_phys))`, `N_phys=n_loci` palindromic, `n_eff=N_phys/c` in `ncx2`) |
| `P4-B15` | `[BLOCKING]` | Minimum-effect gate compared point estimate; `p_min_effect` unused | `ed1c0a8` | `FIXED` (gates strictly on `p_min_effect <= alpha_m`) |
| `P4-B16` | `[BLOCKING]` | Admissibility gates failed open or were hard-coded | `ed1c0a8` | `FIXED` (fail-closed `calibrated` -> `'uncalibrated'`; `behrens_fisher_flag` from `perm_res.mask_bf_flag`) |
| `P4-B17` | `[BLOCKING]` | Diffuse suppression could hide real words | `ed1c0a8` | `FIXED` (flag-only `suppressed_diffuse_mask`; never mutates `rejected`) |
| `P4-B18` | `[BLOCKING]` | Regime labels changed with sequencing depth | `ed1c0a8` | `FIXED` (`X1` four-label tree cuts on `f_peel_star_1 < 0.50`) |
| `P4-B19` | `[BLOCKING]` | High-order Markov surrogates drifted towards uniform composition | `a991dd3` | `FIXED` (hierarchical back-off `mass=2.0`, `block_bp=None` pooled option; GC preserved on 5 kb & 59-nt reads) |
| `P4-B20` | `[BLOCKING]` | Spike-in at ε = 0 was not a null | `a991dd3` | `REOPENED -> P4R-1` (Pass 2: default `n_seqs=None` selected entire foreground pool regardless of `epsilon`; fixed to default half-pool + raise on full-pool `epsilon != 0`) |
| `P4-B21` | `[BLOCKING]` | `lsgkm` two-sample p-value invalid | `a991dd3` | `FIXED` (dedup exact seqs, 50/50 hold-out `mannwhitneyu`, raises on `NaN`, no hard-coded path) |
| `P4-B22` | `[BLOCKING]` | Second-order Rao–Scott missed level with one dominant direction | `47694db` | `FIXED` (studentized Rademacher WB `T=Q/tr(K)` for `nu>=16`, `F` fallback `nu<16`; rank-1 `B=24/64` `a=.0025` `1/400=0.0025`) |
| `P4-B23` | `[BLOCKING]` | Oracle tests tuned to their seeds | `47694db` | `FIXED` (rebuilt end-to-end `test_p4_diffuse_oracle_fail.py`, kills `M01/M07/M13/M14/M16/M20/M21/M25`, `5/5` `SEED_OFFSET`s) |
| `P4-W1..W9` | `[WORDING]` | Unread config fields, vacuous/stale experiments, benchmark provenance, misnamed checks | `dd1f805`–`c8316f1` | `FIXED` (dead config fields removed, `run_contrast_scan` guards/E4 wired, `Beta(5,3)` vs `Beta(30,50)`, committed `max_span=12` `15.22 s` bench w/ stratified CMH peeling, `k_max=max(2,d//3)`, pre-peel subtype, Bonferroni `irreducible_rung`; Pass-7b Carbon `PASS WITH MINOR NOTES`) |
| `P4-X1..X10` | `[SIMPLIFY]` | Four-label tree, 1 CMH core, 1-pass perm, drop C2/Meinshausen/tie guards/dead code, 3-call API, 3 validation drivers | `dd1f805`–`c8316f1` | `DONE` (corrected per `P4R-7`: **`1,337` net lines removed across `src/`** [`4,715` deleted, `3,378` added, `git diff --numstat 0f7f5bf..33efb8d -- src`]; `calibration.py` `+64` net; sandbox `11` drivers -> `3` + `val_common.py`, `-65,608` deleted lines in `47694db`; dead Rung-1 `seq_presence_counts` & stale docstrings scrubbed in `c8316f1`) |


---

## rc2 Re-Verification Pass 4 Remediation (`v0.1.0-rc2` → `v0.1.0-rc3`)

> Full audit: [`RC2_REVERIFICATION_OPUS56.md`](RC2_REVERIFICATION_OPUS56.md) (on `1ee1f52`). Where this table differs from the Pass 3 table above, this table is the later finding.
> **Verification:** Remediated across `793ce6a` (rc3 round 1), `b14c893` (Pass 13 fixes), and `776e3e0` (Pass 14 score-consistent JK `p`-value + minors), with all 9 JSONs and 3 summaries regenerated **after** `776e3e0` in `e25215f` (`"git_commit": "776e3e0"`, strict RFC-8259). Verified by fresh-context `Gemini Neon (High)` **Passes 13 & 14** ([`../REVIEW_LOG.md`](../REVIEW_LOG.md)) and `pytest -q tests` (`425 passed, 31 warnings` at `OMP_NUM_THREADS=4` and `OMP_NUM_THREADS=1`). Handoff: [`HANDOFF_RC3_REVERIFICATION.md`](HANDOFF_RC3_REVERIFICATION.md).

| ID | Severity | Resolution Commit(s) | Status & Verified Evidence |
|---|---|---|---|
| `DMK-S1` | `[BLOCKING]` | `793ce6a`, `b14c893`, `776e3e0` | `FIXED` (exact `1-vs-1 vs 2-vs-2` `1.05x` variance gate replacing `min_member_ratio=0.45`, individual departure gate `min_member_z=1.50` / `min_member_z_jk=1.50`, post-peel 2-vs-2 annotation + group rejection propagation; `TAG+TCG_4` wrong-only `26/200 -> 7/60`, `CACG+CATG_4` `36/200 -> 5/60`, `TAG+TCG_8` `1/100`, `CACG+CATG_8` `1/100`; non-CMH `block_jackknife` alias calibration & score-consistent `T2a` `p`-value: `10–50 bp` tandem `29/160 (18.1%) -> 7/160 (4.4%)`, `10 bp: 9/40 -> 1/40`) |
| `DMK-S3` | `[BLOCKING]` | `793ce6a`, `b14c893` | `FIXED` (Kish effective block count `B_eff = 1 / sum(w_b^2)` in `_resolve_block_and_gc_sizes`, `stratified_cmh_core`, and non-CMH `block_jackknife`; `45kb+7x300`, `100kb+8x1kb`, `45kb+10x4.5kb`, `3x49kb+6x300`, `200kb+6x2kb` all `0/60 (2/60) -> 30/30`; `b_eff < 4.0` fails closed with `NaN` + warning) |
| `DMK-S5` | `[BLOCKING]` | `793ce6a` | `FIXED` (vectorized `_seq_hypergeom_shuffle_expectations` in `contrasts.py` — evaluates forward and RC separately in `both`-strand mode — subtracted inside `permutation_trend_c5` before `g_act` projection; `pur_5pct_exp_1000_single` `4/100` mask / `5/100` word, `pur_20pt_unif_200_single` `6/100` / `6/100` (Pass 13 `n=200`: `15/200` / `10/200`), `pur_20pt_unif_200_both` `3/100` / `9/100`) |
| `DMK-S6` | `[BLOCKING]` | `793ce6a`, `b14c893` | `FIXED` (`alpha: float = 0.05` plumbed through `_within_sequence_rademacher_core`, `C7`, `C6`, `scan_within_sequence`, `cli._cmd_within`; relative tie tolerance `1e-9` + `1e-12` abs on `mask_p_marginal`, `word_p_adj`, `mask_p_adj`; fail-closed `NaN` + `UserWarning` when `2^-(n-1) > alpha`; `2x20kb`, `3x3kb`, `4x5kb` all `0/100`; `6x3kb` `C7_mask=6/100, C7_word=1/100, C6_word=3/100`) |
| `DMK-S10` | `[BLOCKING]` | `793ce6a`, `e25215f` | `FIXED` (exact `ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz` matcher + `TGACCT20NGA`/`CTCF` assertions in `validate_real_data.py` & `run_cs04_triad_and_spikein.py`; regenerated `MAX` `n_rejected=43`, `CS4` `concentrated f1=0.661, rej=43`) |
| `DMK-S17` | `[BLOCKING]` | `793ce6a`, `b14c893`, `776e3e0` | `FIXED` (per-word `z_score`/`p_value`/`g2_1`/`z_jk`/`p_jk` never overwritten; group stats exported separately in `alias_group_z`/`alias_group_p` on `WordScanTable`; individual departure gate `\|z_mod\|>=1.50` / `\|z_jk\|>=1.50` + matching signs; *E. coli* `436` rows `min\|own_z\|=1.568`, `max_diff=1.44e-8`; `zero.py` `0/160` unpeeled; `BackgroundScanResult` & `README.md` note group rejection propagation) |
| `DMK-D13` | `[BLOCKING]` | `776e3e0`, `e25215f` | `FIXED` (final code committed at `776e3e0` **before** regenerating all 9 JSONs & 3 summaries at `e25215f`; strict RFC-8259 + `"git_commit": "776e3e0"` verified on all 9 JSONs; honest `FAIL` reported on *N. men* DUS in `validate_real_data.json` & `bench_incumbents.json`; `CS4` updated: `ecoli f1=0.196 rej=101`, `hinf f1=0.207 rej=107`, `nmen f1=0.216 rej=106`, `MAX f1=0.661 rej=43`) |
| `DMK-S12` | `[WORDING]` | `793ce6a` | `FIXED` (`README.md` states the exact audited `82/200` false-positive rate for `E3` `0.5` per-stratum pseudocount on short near-deterministic chains) |
| `DMK-D10` | `[WORDING]` | `793ce6a`, `e25215f` | `FIXED` (`~27–42%` chance pass rate for top-10 canonical 4-mer core check added explicitly to `validate_real_data.py`, `VALIDATION_SUMMARY.md`, `bench_incumbents.py`, and `BENCHMARK_SUMMARY.md`) |
| `DMK-S18` | `[WORDING]` | `793ce6a` | `FIXED` (`README.md` documents `TWW` `119/200` & 3-of-4 `TAG`/`TCG`/`TGG` `98/100` equivalence caveat) |
| `DMK-S19` | `[WORDING]` | `793ce6a` | `FIXED` (CLI `contrasts.{tsv,parquet,json}` exports `rung3_p_nominal`; regression test in `tests/test_audit_rc3.py`) |
| `DMK-D14` | `[WORDING]` | `793ce6a`, `776e3e0` | `FIXED` (`classify_mask_regime` returns `("uncalibrated", "none")` when `f_peel_star_1 < 0.50` and `p_res_cal` is non-finite; `CS1` direct-count uATG & weak `n=96/grp` wording; `B2a`/`B2a-matched` Wilson 95% CIs + `homer2 (direct, un-normalised)` label on `B1`/`B2b`; `README.md` `E. coli` `max_span=12` runtime updated to `~29.2 s`, measured `29.187 s`) |

---

## rc5 Targeted Re-check Pass 8 (`v0.1.0-rc5`, `66b930c`)

> Changed items only, as set out in [`RC4_REVERIFICATION_OPUS56.md`](RC4_REVERIFICATION_OPUS56.md). Synthetic data; real-data drivers were not rerun. Test suite: 439 passed (one thread, six parts). Scripts: `scratch/rc5_check/` (gitignored).

| ID | Status | Finding |
|---|---|---|
| `DMK-S21` | `RESOLVED` | No "observed = expected" rejection in 800 repeat-only runs (rc4: 193). These masks now mostly return `NaN`, because the fit does not converge. Power is identical to rc4: `TAG` 161/200, `ACGT` 185/200. Neon reports no change in untested counts on three real genomes |
| `DMK-S22` | `RESOLVED` | r=2 is `NaN` with a warning in `C6` and `C7`, by API; the CLI warns for `C7`. r=3 null: masks 32/600, words 26/600 |
| `DMK-S23` | `RESOLVED` | rc4 and rc5 agree on 374 of 384 varied scans. In the other 10, only shared pair p-values changed, always upwards. No rejection count changed (340 each) |
| `DMK-S24`–`S27`, `DMK-D15` | `RESOLVED` | README, docstrings and warnings read as asked. Kernel hash matches. No statistic changed in the ten result files |
| `DMK-S28` | `RESOLVED` at `c43f2ba` (open at rc5) | The handoff says the missed faults are now covered. Six of the seven still pass all 439 tests. Caught: `explore()` dropping the group column, the leverage guard, and the r=2 rule |

**Faults still missed (`DMK-S28`), each needing one test that fails when it is reintroduced:** group rejection copied onto `rejected` under `block_jackknife` only; the full alpha used despite an error split; the group p-value overwriting a word's own p-value during peeling; diffuse-word suppression changing `rejected`; `git_dirty` ignoring `CMakeLists.txt` and `scripts/`; `git_dirty` hard-coded to `false`. This is test-only work on `main`. It needs no new release candidate, because the shipped code behaves correctly.

**Closed 24 December 2026 (`c43f2ba`, tests only).** Each of the six faults was put back in a private copy, and each is now caught by its own test. Full suite: 445 passed.

---

## rc3 Targeted Check Pass 5 (`v0.1.0-rc3`, `18a340f`)

> Interim check of four points, not the full re-verification requested in the handoff. Where it differs from the `FIXED` entries above, this section is the later finding. `DMK-S3`, `S6`, `S10` and the non-CMH jackknife fix were not re-tested. Test suite: 425 passed (run in six parts). Scripts: `scratch/rc3_check/` (gitignored).

rc2 and rc3 were run on the same simulated sequences (100 x 2 kb, default `scan_background`, 400 runs per row). "Own p" counts a word as rejected only if its own `p_adj` is at most .05.

| Planted (per word) | Wrong words only: rc2 | rc3 | rc3, own p | rc3 runs with a rejected word at `p_adj` > .05 | Such words / all rejected |
|---|---:|---:|---:|---:|---:|
| `TAG`+`TCG` (3) | 83 | 71 | 93 | 58 | 155/363 |
| `TAG`+`TCG` (4) | 80 | 60 | 103 | 200 | 450/965 |
| `CACG`+`CATG` (3) | 65 | 66 | 140 | 132 | 321/728 |
| `CACG`+`CATG` (4) | 42 | 51 | 118 | 270 | 484/1293 |

| ID | Severity | Status | Finding |
|---|---|---|---|
| `DMK-S1` | `[BLOCKING]` | `OPEN` at this pass; since `[WAIVED — O.J.R.]` (below) | No clear improvement on weak motifs. The log compares rc3's `CACG+CATG_4` 5/60 with 36/200, but 36/200 was the rate at 3 per word; at 4 it was 11/200. For `TAG+TCG_4`, 26/200 to 7/60 is 13% to 12%. The regression test limit was also raised from 2/20 to 3/20 |
| `DMK-S17` | `[BLOCKING]` | `PARTLY` | Own z and p are now kept. But `pipeline.py:1374-1380` marks a whole group rejected when one member is, so `rejected` contradicts `p_adj` (table above). Words with exactly zero true signal are rejected in 60/200 and 193/200 runs (effect .5, .9; rc2 84 and 195). Most of that is ordinary peeling (50 and 186 by own p). The handoff quotes only the unpeeled 0/160 |
| `DMK-D13` | `[BLOCKING]` | `RESOLVED` (provenance) | Code was committed before results; all nine files carry `776e3e0`; the DUS failure is reported as a failure. The drivers were not rerun here. The stamp does not detect uncommitted changes, so add a dirty flag |
| `DMK-S5` | `[BLOCKING]` | `RESOLVED` for composition | Purine shift null at r=3: masks 22/400, words 18/400 |
| `DMK-S20` | `[WORDING]` | `OPEN (new)` | The trend test does not correct for neighbouring-base shifts. CpG depletion following the covariate, r=3: masks 134/1600, words 140/1600, against 76/1600 and 78/1600 for random sequence. State this in the README and pair `C5` with a dinucleotide-shuffled control |

**`DMK-S1` disposition: `[WAIVED — O.J.R.]` (23 December 2026, decided by O.J.R., recorded here by the overseer).** Rationale: weak two-letter-degenerate motifs often cannot be told apart from counts alone, so Damask claims structure at mask level and lists words as leads. The waiver covers naming of weak degenerate motifs only. False-positive control, strong-motif naming and `DMK-S17` are not waived. With `rejected` following each word's own `p_adj`, wrong-words-only runs on the weak pairs are 93, 103, 140 and 118 of 400 ("own p" above). A follow-up run of 400 each gave 11 and 9 at 6 per word, 0 and 0 at 8 per word (`TAG`+`TCG`, `CACG`+`CATG`), and 8 and 6 for `TAG` or `CACG` alone at 4. Fixes are assigned in [`HANDOFF_NEON_RC4_AND_SIGNATURES.md`](HANDOFF_NEON_RC4_AND_SIGNATURES.md).

**Suggested fix for `DMK-S1` and `DMK-S17`.** Stop tuning the grouping thresholds. Make `rejected` follow each word's own `p_adj`, put group membership in a separate column, and claim significance for the mask or group, not for the named word. Accepting the remaining misnaming rate as a stated limit needs O.J.R.

### `v0.1.0-rc4` Remediation of Pass 5 Items (`afa2448`, results `d7ed720`, Pass 15 Neon: `PASS WITH MINOR NOTES`)

| ID | Severity | Resolution Commit(s) | Status & Evidence |
|---|---|---|---|
| `DMK-S1` | `[WAIVED — O.J.R.]` | — (grouping thresholds `1.05x`, `min_member_z`, `min_member_z_jk` untouched) | Preserved verbatim from O.J.R.'s 2026-12-23 waiver above (weak two-letter-degenerate motif naming only; false-positive control & strong/single naming not waived). Note on Pass 4 table above: rc3's `CACG+CATG_4` (`5/60`) should have been compared to rc2's rate at 4/seq (`11/200`), not 3/seq (`36/200`). Regenerated own-`p_adj` 400-run table (`sandbox/eval_dmk_s1_naming_table.py`, seed base `84000`) matches Opus's new-rule column across all 10 rows (`any_diff_p<0.01=False`, smallest `p=0.025`). |
| `DMK-S17` | `[BLOCKING]` | `afa2448`, `d7ed720` | `FIXED` (removed 2-vs-2 propagation from `rejected` in `pipeline.py`; `rejected` strictly equals `isfinite(p_adj) & (p_adj <= alpha_word)`, verified across `holm`/`bh`/`tarone`, JK, `joint_fwer_split`, and oracle-fail; added separate `alias_group_rejected` bool column across `WordTestResult`, `WordScanTable`, `BackgroundScanResult`, `explore()`, CLI `json`/`tsv`/`parquet`; `alias_group_z`/`p` documented descriptive/unadjusted; `README.md` uses required mask/lead wording + new-rule table; *E. coli* `max_span=12` `2140 -> 1660`, *H. inf* `107 -> 103`, *N. men* `106 -> 104` still `FAIL`) |
| `DMK-S20` | `[WORDING]` | `afa2448` | `FIXED` (`README.md` & `scan_trend` docstring disclose CpG dinucleotide leak `134/1600` masks, `140/1600` words vs `76/1600`, `78/1600` random and instruct pairing with `generate_dinucleotide_shuffle`; `C5` statistic untouched; unit test verifies covariate/label/strata/dinuc preservation) |
| `DMK-D13` follow-up | `[BLOCKING]` | `afa2448`, `d7ed720` | `FIXED` (`current_git_dirty()` checks modified & untracked `src/`, `CMakeLists.txt`, `pyproject.toml`, `scripts/`, `sandbox/*.py`, excludes `sandbox/results/` & summaries, returns `None` off-git; wired into `save_result_json()` & `bench_incumbents.py`; all 10 JSONs carry `"git_commit": "afa2448"` and `"git_dirty": false`, strict RFC-8259; `pytest` `429 passed` at `OMP=4` & `OMP=1`) |

---

## External Audit Pass 6 (`RC4_REVERIFICATION_OPUS56.md`, on `v0.1.0-rc4` / `15a9f1e`, code `afa2448`)

Source report: [`RC4_REVERIFICATION_OPUS56.md`](RC4_REVERIFICATION_OPUS56.md) (23 December 2026; 3 Opus 5.6 auditors + coordinator re-tests, synthetic data only). Verdict: **`NOT CLEARED`** — two new `[BLOCKING]` fixes (`DMK-S21`, `DMK-S22`) plus seven wording/warning/provenance/test items (`DMK-S23`–`DMK-S28`, `DMK-D15`). All earlier blocking steers (`DMK-S3`, `DMK-S5`, `DMK-S6`, `DMK-S10`, `DMK-S17`, `DMK-S20`, `DMK-D13`, non-CMH `T2a` JK at `r=3`, null panel) were verified `RESOLVED`; `DMK-S1` remained `[WAIVED — O.J.R.]`.

### `v0.1.0-rc5` Remediation of Pass 6 Items (`0ebea7c`, `85aa07f`, results `3eed1ff`, Pass 17 Neon: `PASS`)

| ID | Severity | Resolution Commit(s) | Status & Evidence |
|---|---|---|---|
| `DMK-S21` | `[BLOCKING]` | `0ebea7c`, `85aa07f`, `3eed1ff` | `FIXED` (raised `_LEVERAGE_GUARD` `1e-10 → 1e-3` in `calibration.py` & `stats.py` + `lev_s > _LEVERAGE_GUARD` in CMH `stratified_cmh_core`; fail-closed `NaN` mask/word/alias stats + mask-naming `UserWarning` on non-converged IPF across initial fit, `max_ev <= 0.0`, alias peel, single-word peel, post-peel `T2a` upgrade, CMH peel incl. `alias_group_z`/`p`, and `rao_scott_scale_t1` / `pipeline.py` guards; 4×1,000 repeat-only tandem runs: **`0/1000` bad `obs ≈ exp` rejections** in all 4 cells; planted power `TAG(4)` `80/100`, `TAG(6)` `100/100`, `ACGT(4)` `100/100`, `ACGT(6)` `100/100`; real-data untested delta **`+0 masks, +0 words, +0 non-converged`**) |
| `DMK-S22` | `[BLOCKING]` | `0ebea7c`, `85aa07f` | `FIXED` (`C6`/`C7` exclude `r=2` by default with `NaN` + warning and `allow_r2_inference` / `--allow-r2` opt-in across direct API, `pipeline.scan_within_sequence`, and CLI `damask within`; `r >= 3` bit-for-bit unchanged; fixed `within_sequence_strand_c7` & `within_sequence_bins_c6` docstrings, `README.md` Quick Start `--orders 3,4`, and `C6`/`C7` bullet) |
| `DMK-S23` | `[WORDING]` | `0ebea7c` | `FIXED` (collinear alias pairs share `max` instead of `min` finite p-value across `calibration.py`, `stats.py`, and `pipeline.py`; `README.md` updated) |
| `DMK-S24` | `[WORDING]` | `0ebea7c` | `FIXED` (docs only: `scan_trend` docstring & `README.md` disclose CpG leak scaling `729/1000` masks & `914/1000` words at `1,000 × 500 nt`, `8/100` moderate, `r=4` no leak, compare against many shuffles, ~10% skewed covariate; no statistic change) |
| `DMK-S25` | `[WORDING]` | `0ebea7c` | `FIXED` (`contrasts.py` emits `DMK-S25` `UserWarning` when `u_eff < 4.0` or `max_share > 0.50` in `C6`/`C7`, with `124/1000–222/1000` repeat-inflation note) |
| `DMK-S26` | `[WORDING]` | `0ebea7c` | `FIXED` (`calibration.py` emits `DMK-S26` `UserWarning` with dropped sparse GC strata count and retained window share `%`; `README.md` notes `<4 kb` `r=4` up to ~16%) |
| `DMK-S27` | `[WORDING]` | `0ebea7c` | `FIXED` (docs only: `README.md` notes both-strand `E2` symmetry requirement, `r=4` tandem repeat inflation `83, 89, 103/1000`, and `C1` `r=4` purine-skew inflation `236/600`; no statistic change) |
| `DMK-D15` | `[PROVENANCE]` | `0ebea7c`, `3eed1ff` | `FIXED` (`val_common.current_kernel_sha256()` stamped as `kernel_sha256` across all 10 JSONs: `8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0`; MAX cycle disclosed in `validate_real_data` = cycle `3`, `cs04` = cycle `3`, `bench_incumbents` = cycle `4`; all 10 JSONs strict RFC-8259, `git_commit="85aa07f"`, `git_dirty=false`) |
| `DMK-S28` | `[TESTS]` | `0ebea7c`, `85aa07f` | `FIXED` (`tests/test_audit_rc5.py`, 10/10 passing, covers `DMK-S21` initial & peel-step non-convergence + Rao–Scott guard + CMH `alias_group_z/p` + tandem repeat check, `DMK-S22`, `DMK-S23`, `DMK-S25`, `DMK-S26`, `DMK-D15`, peeled 2-vs-2 own-p, `block_jackknife`, `explore()`, and `joint_fwer_split`; full suite **`439 passed, 42 warnings`** at `OMP=4` & `OMP=1`) |

---

## Interim Audit Pass 0 Disposition (`P3-*`, Pre-Phase-4)

> **Advisory notice:** The IDs below (`P3-C1..C4`, `P3-M1..M7`, `P3-W1..W17`) come from [`PHASE3_INTERIM_AUDIT.md`](PHASE3_INTERIM_AUDIT.md) (`79ab1da`, auditing `906443a`). Formal promotion to `[DMK-S#]`/`[DMK-D#]` or `[WAIVED — O.J.R.]` remains O.J.R.'s decision. Remediation was independently verified in Fresh-Context Review **Pass 5** (`Gemini Carbon (High)`, see [`../REVIEW_LOG.md`](../REVIEW_LOG.md)).

### Tier 1 (`CRITICAL`) & Tier 2a (`MAJOR [BLOCKING]`)

| ID | Summary | Resolution Commit(s) | Status & Evidence |
|---|---|---|---|
| `P3-C1` | Block jackknife used `N(0,1)` instead of `t_{df_t}` | `bd141ee`, `419404d`, `9a76140` | `FIXED` (`calibration.py:df_t`, `min_blocks_warn=20` w/ ULP guard, `_LEVERAGE_GUARD=1e-10`, peeled BJ `v_emp<=0` NaN; `S6` 4× dup `0.025`/`0.050`; `S1` 1B Markov `B=40` `0.300 -> 0.096`, strictly `FAIL` vs `<=0.08` gate) |
| `P3-C2` | Peeling alias ties produced sign-flipped FPs; non-identifiable rows emitted `p=1` | `bd141ee`, `419404d`, `9a76140` | `FIXED` (`NaN` + `alias_group` + family-size exclusion, collinear Z + exact `d_H==1` symmetry-tie check, `peel_alpha=1e-4, max_peel=8`; *E. coli* `{CAAG, CTAG}` 0 false `CAAG`; `AAAA+CCCC` peel independently) |
| `P3-C3` | Asymptotic `C1` & sparse `E2` miscalibrated on real/sparse nulls | `bd141ee`, `419404d`, `9a76140` | `FIXED` (binary `C1` defaults to auto-GC-strat `max_t` `n_perm=500`: `e5` 80/80 `0.487 -> 0.050`, `e6` 200/200 `0.080 -> 0.055`; Cochran + per-cell `min_expected_cell=5.0` guard in `E2/E3` and `C2`, `S1` 1E `0.100 -> 0.033`) |
| `P3-C4` | Retract unsupported CTCF, Dcm, Chi, GATC, RBFOX2 & promoter claims | `bd141ee`, `419404d`, `9a76140` | `FIXED` (retracted in `S10`/`S11` JSONs & `VALIDATION_SUMMARY.md`; added MAX HT-SELEX `CACGTG` control, *E. coli* Markov-2 neg control `0` hits, chance-calibrated USS `9/20` / DUS `7/20`, RBFOX2 `NOT_TESTED`, `promos_with_randoms` relabeled real-vs-shuffle) |
| `P3-M1` | `gc_cmh` skipped stratification inside long contigs | `bd141ee` | `FIXED` (`_chunk_corpus_to_window` `gc_window_bp=5_000`, reconciled `n_strata=8`; `S5` `r=2 λ: 8864.2 -> 1.66`) |
| `P3-M2` | Pooled both-strand `E3` failed on strand-asymmetric Markov nulls | `bd141ee` | `FIXED` (`markov_mixture_prior_for_mask`; `S2` `markov2_both_asymmetric` `1.00 -> 1/120 = 0.008`) |
| `P3-M3` | Loose / non-failable status gates | `419404d` | `FIXED` (all `S1`–`S11` drivers have pre-registered CP95 `FAIL` branches; honest tally `4 PASS / 2 CAVEAT / 5 FAIL`) |
| `P3-M4` | `lowest_irreducible_order` misdescribed as generating-order estimator | `bd141ee`, `419404d` | `FIXED` (documented as lowest rejected sub-word order; `S3` gates on 10/10 pure parity) |
| `P3-M5` | `e6` sampled 10 copies of `ArcA` only | `419404d` | `FIXED` (`200` units across all `94/94` modules, `n_perm=250`: `max_t` `11/200 = 0.055`, `PASS`) |
| `P3-M6` | `E4` not composable with `gc_cmh` | `bd141ee` | `FIXED` (`E4_GC_CMH` GC × gap CMH; `S2` bimodal GC `40/40 -> 1/40 = 0.025, λ=1.08`) |
| `P3-M7` | `E1` + Tarone untested off i.i.d. | `419404d` | `FIXED` (`S7` adds CpG-depleted Markov-1 `n=200` at `N=5k, 20k`; `VALIDATION_SUMMARY.md` scopes `E1`/Tarone appropriately) |

### Tier 2b (`WORDING` — `P3-W1..W17`) & Key Tier-3 Minors

| ID Group | Summary | Resolution Commit(s) | Status |
|---|---|---|---|
| `P3-W1..W5` | Oracle vs deployable `E3` & `m` cap, `NullSpaceFisher` off-i.i.d. divergence, `ncp_exact`/`ncp_quad` & `r=2` excess, Pierce deflation (`3–23%`), `E4` cross-mask shadow | `bd141ee`, `419404d` | `FIXED` (disclosed & benchmarked in `S1`/`S2`/`S3` & `VALIDATION_SUMMARY.md`) |
| `P3-W6` | Joint `delta_hat` re-estimation for peeled dual motifs | `bd141ee` | `FIXED` (`init=None` joint refit; dual `d_H=1` err `0.5445 -> 1.22e-15`) |
| `P3-W7..W14` | Generic `2^r` leak (+ yeast & *E. coli* CDS), modest Tarone gain, `_equal_width_gc_bins`, *P. falciparum* descriptive GC/masking, non-grid 7k/15k block sweep, MD5 BARHL2 & synthetic dedup, `S9` stress nulls & delta curve, `S10` `n=100` bimodal GC + `Beta(5,3)/(3,5)` + `DMK-S10-10` warning | `bd141ee`, `419404d` | `FIXED` (all updated in code, JSONs, and `VALIDATION_SUMMARY.md`) |
| `P3-W15` | Default *E. coli* scan runtime & `OMP_NUM_THREADS` logging | `419404d` | `FIXED` (idle `max_span=12, orders=(2,3,4,5), E3, both, OMP=4`: `46.248 s` for `306` masks / `192,150` words) |
| `P3-W16` | Pass 4 hash (`906443a`) & non-Neon Pass 5 review | `9a76140` + this commit | `FIXED` (`REVIEW_LOG.md` updated) |
| `P3-W17` | `S11` caveat framing | `419404d` | `FIXED` (`CAAG` fixed, false claims retracted, `CAVEAT` explicit) |
| Tier-3 (`DMK-S9-7`, `DMK-S10-5/10`, `F8`, `F12`, `F17`) | Analytic depletion note, `C2` `n_bg < 10*n_fg` warning + `NaN`/sparse parity, `C1` auto-GC warning, `S1` 400-rep `r=2,3` check, bare pytest `PYTHONPATH`, generic-only `S11` masks | `bd141ee`, `419404d`, `9a76140` | `FIXED` (`349/349` bare pytest at `OMP=4` & `OMP=1`) |

---

## Diffuse Outcomes Design Reviews Cross-Reference (`v0.2` / Plan `v1.3`)

> **Advisory notice:** Carbon (`c6aa42e`) and Fable (`fed5149`) reviewed [`DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`](../DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md) `v0.1` (`f9e5e0a`). Per O.J.R.'s instruction (2026-12-21), Fable's §3 order of work and both Carbon's and Fable's findings are integrated into `v0.2` and [`IMPLEMENTATION_PLAN.md`](../IMPLEMENTATION_PLAN.md) `v1.3`. Formal promotion to `[DMK-S#]`/`[DMK-D#]` remains O.J.R.'s decision.

| Review ID(s) | Core Requirement | Phase-4 Deliverable / Target |
|---|---|---|
| `Carbon [CRITICAL-1]` | df-pivotalized `g2_mask_z` + `(n_masks, n_perm)` matrix + fix double-`df` $\mathcal{E}(S)$ | Wave 4A-0 (`contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#7` |
| `Carbon [CRITICAL-2]` + `[IMPORTANT-3]` | Closed-form $\tau$-adapted WH + Löwdin whitening, unconditional `κ=2` palindromic, exact $\chi^2_{\text{score,adj}}$, post-peel Rao, `r=2` `GU_wobble_orth`, `r=4` `WC_stack`/`GU_stack_orth`, `||w_v||` guard | Wave 4A-1 (`decomposition.py`), Oracles `#6`, `#9`, `#10` |
| `Carbon [CRITICAL-3]` + `[IMPORTANT-5,6]` | 2nd-order unbiased Wishart RS (`nu >= 10`), stratified omnibus `Q_CMH`, contrast `E4` (`span<=8`), `post_peel_fit`/`fisher_m0`/`v_mat` hooks, `ValueError` on `stratified=True, strata=None`, sparse floor | Wave 4A-0 (`stats.py`, `calibration.py`, `contrasts.py`), Oracle `#11` |
| `Carbon [CRITICAL-4]` + `[IMPORTANT-2]` | 1-df Fisher-collinear alias-class peeling in `f*_peel`, calibrated gate `min(1e-4, 0.05/|O|)`, order-adaptive `K_max(S)` | Wave 4A-0 (`stats.py`, `contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#8` |
| `Carbon [CRITICAL-5]` + `[MINOR-1,4]` | Repaired `CS1`–`CS5` (`trim_3p=9` & `total>=100` `GSM3130436`, junction-cropped splice + gene/GC perm, RegulonDB vs intergenic, 20-bp HT-SELEX `CTCF`, 5'→3' CDS, local `5–10 kb` Markov-$m$, 80 `e5` + ≥200 `e6`), delete linker histones / NDR creep, note `R'MES` absent | Wave 4A-1 (`surrogates.py`), Wave 4B-2 (`CS1`–`CS5`), Oracle `#12` |
| `Carbon [IMPORTANT-1,4,7]` + `[MINOR-2,3]` | Full-$4^r$ `n_eff_cell`, drop uncalibrated SVD, `$r$-way parity` wording, drop `rho_spread` gate, per-family closed testing + optional `joint_fwer_split=(0.75, 0.25)` | Proposal `v0.2` §§3.2, 3.4, 3.5; Wave 4A-1 (`decomposition.py`) |
| `Fable DC-F1`, `DC-A1` *(Order #1)* | Mask-level RMS effect size $\hat\epsilon^2_{\text{rms}}(S)$ + non-central $\chi^2$ min-effect null + 4×/16× down-sampling stability | Wave 4A-0 (`types.py`), Wave 4A-1 (`decomposition.py`), Oracle `#13`, `SPECIALIST_QUESTIONS.md Q3` |
| `Fable DC-F2`, `DC-F3`, `DC-F4` *(Order #1)* | Debiased $f^*_{\text{peel}}$, explicit 8-leaf partition tree, unbiased moment $\hat N_{\text{eff}}^{\text{WH}}$ (drop $\tilde H$), non-flaky #2 + **diffuse-mask word suppression** | Wave 4A-1 (`decomposition.py`), Wave 4A-2 (`pipeline.py`), Oracles `#2`, `#14`, `#18` |
| `Fable DC-F6`, `DC-A5` *(Order #2)* | Gate **`G8`** equal-order geometry exchangeability + `SW_all` cumulant sign check (`compositional_domain`); within-seq GC variance stratification | Wave 4A-0 (`contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#15` |
| `Fable DC-F5`, `DC-A3` *(Order #3)* | Unified rank-1 product-tensor peakedness theorem; drop `svd_top1_share`; rank-1 ALS/HOSVD `pos_peakedness` $(\pi_1\dots\pi_r)$ & `degenerate_iupac` flag | Proposal `v0.2` §§1.2, 3.2; Wave 4A-1 (`decomposition.py`), Oracle `#17` |
| `Fable DC-A7`, `DC-F9` *(Order #4)* | `surrogates.py` (local-block Markov-$m$, dinuc shuffle, synonymous-codon shuffle ± junction dinucleotides, spike-in resampler, split-sample) + **`lsgkm` classifier two-sample test** + MI/potts/WH/spectrum incumbent table | Wave 4A-1 (`surrogates.py`), Wave 4B-2 (`CS1`–`CS5`), Phase 5, `SPECIALIST_QUESTIONS.md Q4` |
| `Fable DC-F7`, `DC-F8`, `DC-F10`, `DC-F11` | Behrens–Fisher dispersion flag/check; 1–2 df 3-bp phase-class contrast (drop DFT/Nyquist claim); separate Rung 1–2 signals from Rung 3; symmetric quantiles + $a^{\otimes r}$ diagnostic | Wave 4A-0 (`contrasts.py`), Wave 4A-1 (`decomposition.py`), Oracle `#16` |
| `Fable DC-A2`, `DC-A4`, `DC-A6`, `DC-A8` *(Order #5)* | Amari hierarchical order decomposition; WH max scan + `ID_pair` + relational-sector test (`3/6/21/60` df); 2D word × geometry axis; causal MPRAs lead, codon-pair vs junction dinucleotides, variable-spacer dyads, bacterial repeats, G4 spacing | Wave 4A-1 (`decomposition.py`), Wave 4B-1/4B-2 (`C3`–`C10`, `CS1`–`CS5`) |
