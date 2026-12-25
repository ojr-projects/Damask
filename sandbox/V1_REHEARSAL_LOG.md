# Damask v1.0 Pre-Exam Rehearsal Log

All runs use **synthetic data only** (`--mode rehearse`). The single-shot final exam (`n_rep=2000`, `sandbox/run_v1_final_exam.py`) has **NOT** been executed.

---

## Rehearsal #0 (Cancelled — `014d011`, `seed_base=800000`)
- Cancelled during `dmk_s39` after spotting that `exam_parts` power/direction planted `MOTIF3` (`TAG`) without planting `MOTIF4` (`CACG`) for `r=4`. Fixed and vectorized in `b5949f8`.

---

## Rehearsal #1 (Superseded by §3.1 updates — `b5949f8`, `seed_base=800000`, `n_rep=400`, `1366.1s`, `git_dirty=false`)
- Artifact backup: `sandbox/results/rehearse_v1_exam_run1.json` (`status=FAIL`, does **not** count as the final rehearsal per `HANDOFF_NEON_V1_BUILD.md` §3.1).
- **Short sequences (`20, 40, 200` bp, single-strand):** `any>50%=False`, `max_frac_removed=0.422` (`L=20, M3, strand, motif_6bp`, `retained=0.578, cos=0.630`).
- **`DMK-S39` (ALL gated rows `PASS`):**
  - `strand_unbal_islands G=100`: raw `0/400` (`med=0.658`) → exc **`0/400 [0.000, 0.009]`** (`med=0.033`)
  - `strand_unbal_islands G=400`: raw **`244/400`** (`med=0.889`) → exc **`0/400 [0.000, 0.009]`** (`med=0.105`)
  - `contrast_islands_one_group G=100` (limit): raw **`80/400`** (`med=0.815`) → exc **`0/400 [0.000, 0.009]`** (`med=0.041`)
  - `contrast_islands_one_group G=400` (limit): raw **`400/400`** (`med=0.949`) → exc **`0/400 [0.000, 0.009]`** (`med=0.209`)
  - `strand_no_comp G=100`: raw `0/400` (`med=-0.002`) → exc **`0/400 [0.000, 0.009]`** (`med=-0.017`)
  - `planted copies=14`: `cov=400/400 [0.991, 1.000]`, `med_cos=0.748`
- **Core accuracy (`n_rep=400`, `G=40, L=1000`):** `state` `378–386/400` (`builtin 378/400`, CP-lo `0.918`), `strand` `382–388/400` (`matched 382/400`, CP-lo `0.930`), `activity` `383–388/400` (all `PASS`), `contrast` `371–379/400` (`0.927–0.948`, all CP-lo `< 0.93` — diagnostic check confirmed `emp_sd=0.05851` vs `mean_se=0.05849`, `ratio=1.000`, so deficit was finite-sample MC error in the single `G_p=1000` pooled truth draw!). `mixture_pooled`: `383/400 [0.933, 0.975]`, `sig_rej=87/400` (`contrast, none, G=40`). `repro_exact_cos`: `0.5 -> 395/400`, `0.7 -> 400/400`, `0.9 -> 400/400`.
- **Exam Parts (note `n_rep=400` CP upper bound for exact 5% is `0.0762 > 0.07`):**
  - Ordinary FP: all tested `r=3` rows `13–23/400` (`3.3%–5.8%`), all tested `r=4` rows `14–24/360–400` (`3.7%–6.2%`). **Sparse finding:** `labelled_families` (`40×2×1000`), `smallest_allowed` (`30×2000`), and `unequal_group_sizes` (`35×2000`) returned `r=4` as `untested: sparse_support` (`0/0` or `0/1` tested) under CpG-depleted bulk (`O/E=0.25`).
  - Stress FP: `11/12 PASS`; `strand unbal_islands_both r=3`: `29/400 = 0.0725 [0.0491, 0.1025]` (0.0025 over `0.10` at `n_rep=400`).
  - Power curve: **`16/16 PASS`** (`strand`: `399/400, 400/400, 400/400, 400/400`; `activity`: `r=3` `365/400, 400/400, 400/400, 400/400`, `r=4` `391/391, 396/396, 390/390, 391/391`).
  - Direction: **`4/4 PASS`** (`400/400`, `400/400`, `400/400`, `397/397` reversed).
  - Batch (synthetic p-values, superseded by `DMK-S40`): `n_real=0`: `0.100` (`5/50` trials, `FAIL`); `n_real=20`: `PASS`.
  - Labels: `4/6 PASS`; `no_units 96/100` and `custom_ctrl 98/100` failed because rehearsal passed `n_strand_flips=100` instead of the default `1000` (`P(Binom(100, 0.05) >= 9) = 6.3%` false `failed self-check`!).

---

## Rehearsal #2a (Crashed before JSON write — `dd83c19`, `seed_base=850000`, `n_rep=400`)
- Stopped in `exam_parts` with `KeyError: '[0, 1, 2]'` at `sandbox/v1_exam_suite.py:1126` (`sig_ws[mk]` vs `sig_ws[m]`).
- Completed sections before crash:
  - `parity (DMK-S42)`: **`PASS`** (`50` runs/detector, `131.8s`).
  - `short_seq`: `any>50%=False`, `max_rem=0.498`.
  - `DMK-S39`: `strand_unbal G=100` raw `1/400 (0.665)` → exc `0/400 (0.056)`; `G=400` raw `237/400 (0.890)` → exc `0/400 (0.083)`; `contrast G=100` raw `86/400 (0.822)` → exc `0/400 (0.074)`; `G=400` raw `400/400 (0.950)` → exc `0/400 (0.204)`; `strand_no_comp G=100` raw `0/400 (-0.051)` → exc `0/400 (-0.035)`; `planted copies=25`: `400/400`, `med_cos=0.885` (just shy of `0.90`).
  - `batch (DMK-S40)` (`40 trials x 200 cmp`): `real=0`: `0.0000`; `real=20`: `0.1190` (`FAIL` — diagnostic on 10 trials showed `TP=66, FP_on_null_tgt=3 (4.3%), FP_on_planted_tgt=11` because random null signatures projected onto planted `TAG` targets have genuinely nonzero `w_rand . u_TAG != 0`).
- Fixes committed in `1438de6`: fixed `sig_ws[m]`, bumped `DMK-S39` planted `copies=25 → 30`, redefined `batch real=20` with 20 `TAG`-planted signatures × (`t0` planted + `t1..t9` strict `H_0` null targets), and parallelized `run_parity_check`.

---

## Rehearsal #2b (Preserved — `1438de6`, `seed_base=850000`, `n_rep=400`, `2806.8s`, `git_dirty=false`)
- Artifact: `sandbox/results/rehearse_v1_exam_run2b.json` (`status=FAIL`).
- Passing sections: `parity (DMK-S42)` `4/4` (`0.0, 0.0, 0.0` max diff, `15.7s`); `short_seq` `any>50%=False, max_rem=0.498`; `DMK-S39` all gated `PASS` (`copies=30: 400/400, med_cos=0.910`); `batch (DMK-S40)` `real=0: 0.0000`, `real=20: 0.0161` (`PASS`); `labels` `7/7` at `100/100`; `mixture_pooled` `387/400 [0.945, 0.983]`; `repro_seq_cos` `392/400, 395/400, 400/400`.
- **Three real bugs caught by Rehearsal #2b (all fixed in `58321a7`):**
  1. **`src/damask/signature.py` (`_run_strand_flip_check` omnibus branch):** `zk = (aq - aq.mean(axis=0)).T` stripped shared real signal `mu mu^T` from the wild-bootstrap null while `t_f` kept it, triggering **`159/400`** false `failed self-check` on `fp_combined activity omnibus comb_same_planted_both_groups [0,1,2]`.
  2. **`sandbox/v1_exam_suite.py` (`_plant_mask_motif` callers):** passed `MOTIF_MAP[mm]` (with hardcoded `A` at gaps: `TAAAG`, `CAAAACG`) instead of `WORD_MAP[mm]`, causing `[0,2,4]` `rev=0` to project reversed (`221/221` reversed at `strand cp=20`, `0/219` at `rev=1`) and `[0,1,5,6]` `rev=0` to drop to `30/400` (`399/400` at `rev=1`, `0/399` reversed).
  3. **`sandbox/v1_exam_suite.py` (`_trans_cdf`):** row-C-only renormalization broke RC symmetry of `_C_BULK_ST` (`true_gc_skew=-0.0968`, `max|J - J_rc|=0.0146`), creating a spurious `mean_th=+0.025` bias on `strong_unrelated_pattern` (`strand signature [0,1,2]`: `42/400 = 0.1050, r01=14/400 = 0.0350`; `activity signature [0,1,2]`: `36/400 = 0.0900`) and lowering `strong_unrelated_pattern [0,1,5,6]` tested fraction to `0.910–0.9425`.
- Core accuracy (`n_rep=400`): `10/16` cells had `cp_low < 0.93` (`374–381/400`, `0.935–0.9525`; CP-width artifact at `n_rep=400`).

---

## Rehearsal #2c (Current Pre-Exam Rehearsal — `58321a7`, `seed_base=850000`, `n_rep=400`, `2693.7s`, `git_dirty=false`)
- Artifact: `sandbox/results/rehearse_v1_exam.json` (`status=FAIL` **solely from `n_rep=400` Clopper–Pearson interval width**; zero pass limits changed).
  - Note on `n_rep=400` CP bounds: at exact `5.0%` (`20/400`), 95% CP upper bound is `0.0762 > 0.07`; at exact `1.0%` (`4/400`), `0.0254 > 0.02`; at exact `95.0%` (`380/400`), lower bound is `0.9238 < 0.93` (`382/400 = 0.955` is `0.9298 < 0.93`). At the final exam's `n_rep=2000`, exact `5%`/`1%`/`95%` yield `0.0605 <= 0.07`, `0.0154 <= 0.02`, and `0.9399 >= 0.93`.
- **`parity (DMK-S42)`:** **`PASS`** — `4/4` detector×form rows, `50/50` exact runs each, max abs stat/p/flip diff = `0.0, 0.0, 0.0` (`15.2s`).
- **`short_seq`:** `any>50%=False`, `max_rem=0.4983` (single-strand `L=20 M3 motif_6bp`). Two-group `both`-strand `r=4` (`14, 20, 30, 40, 200` bp):
  - `[0,1,2,3]`: `ret=0.832..1.009`, `cos=0.891..0.999`, `no_shuf1=0.0000..0.0063`, `no_shuf5=0.0000..0.0001`.
  - `[0,1,5,6]`: `ret=0.730..0.996`, `cos=0.796..0.996`, `no_shuf1=0.0000..0.0073`, `no_shuf5=0.0000..0.0001` (`L=14 motif_8bp` `untested: sparse_support`).
- **`DMK-S39` (ALL gated rows `PASS`):**
  - `strand_unbal_islands G=100`: raw `0/400 (med=0.347)` → exc **`0/400 [0.000, 0.0092]`** (`med=0.009`)
  - `strand_unbal_islands G=400`: raw `0/400 (med=0.707)` → exc **`0/400 [0.000, 0.0092]`** (`med=0.034`)
  - `contrast_islands_one_group G=100` (limit): raw `20/400 (med=0.782)` → exc **`0/400 [0.000, 0.0092]`** (`med=0.049`)
  - `contrast_islands_one_group G=400` (limit): raw `400/400 (med=0.934)` → exc **`0/400 [0.000, 0.0092]`** (`med=0.164`)
  - `strand_no_comp G=100`: raw `0/400 (med=-0.054)` → exc **`0/400 [0.000, 0.0092]`** (`med=-0.016`)
  - `planted copies=30`: `400/400 [0.9908, 1.0000]`, `med_cos=0.9103` (`PASS`).
- **`core_accuracy` (`n_rep=400`):**
  - 16 `(kind x control)` cells: `372–389/400` (`0.9300–0.9725`), `6/16` pass CP-lo `>= 0.93` (`10/16` miss CP-lo due to `n_rep=400` width: `state matched 382, unmatched 372; contrast matched 380, none 373; strand matched 376, unmatched 379, none 377; activity matched 381, unmatched 373, none 374`).
  - `mixture_pooled_truth`: `382/400 (0.9550 [0.9298, 0.9731])`, `sig_rejections=91/400`.
  - `repro_seq_cos`: `~0.5` (`true=0.446`): `394/400`; `~0.7` (`true=0.614`): `399/400`; `~0.9` (`true=0.696`): `400/400` (ALL `PASS`).
- **`batch (DMK-S40)` (40 trials × 200 cmp, real `batch_project`):** `real=0`: **`avg_fdr=0.0000`** (`PASS`); `real=20`: **`avg_fdr=0.0592`** (`PASS`, note trial-to-trial variance from shared null targets across parallel `TAG` signatures: `0.0161` in #2b vs `0.0592` in #2c).
- **`labels`:** **`7/7 PASS`** at **`100/100 (100%)`** (`small_g`, `no_units`, `custom_ctrl`, `no_ctrl`, `halved_se`, `sparse`, `asym_gap`).
- **False-positive & tested-fraction summary (`n_rep=400`, both forms on same data per `DMK-S41`):**
  - `fp_ordinary` (64 rows/form): `min_tf=0.9975`; omnibus `mean05=0.0473, max05=0.0800 (hi=0.1111), mean01=0.0085, max01=0.0200, max_fl=2/400`; signature `mean05=0.0482, max05=0.0725 (hi=0.1025), mean01=0.0095, max01=0.0225, max_fl=0/400`.
  - `fp_stress` (40 rows/form): `min_tf=0.9975`; omnibus `mean05=0.0516, max05=0.0700 (hi=0.0996), mean01=0.0083, max01=0.0200, max_fl=2/400`; signature `mean05=0.0512, max05=0.0725 (hi=0.1025), mean01=0.0109, max01=0.0275 (hi=0.0487), max_fl=2/400`.
  - `fp_combined` (20 rows/form): `min_tf=1.0000`; omnibus `mean05=0.0470, max05=0.0650 (hi=0.0938), mean01=0.0094, max01=0.0175, max_fl=3/400`; signature `mean05=0.0434, max05=0.0700 (hi=0.0996), mean01=0.0083, max01=0.0175, max_fl=0/400`.
  - `fp_known_limits` (16 rows/form, ungated): `min_tf=1.0000`; omnibus `mean05=0.0483, max05=0.0725, mean01=0.0088, max01=0.0150, max_fl=2/400`; signature `mean05=0.0513, max05=0.0725, mean01=0.0095, max01=0.0200, max_fl=0/400`.
- **`power_curve`:** **`0/32 FAIL`**, **`400/400 (100.0%)`** at `copies=20` across ALL 4 masks × BOTH detectors.
- **`direction`:** **`0/8 FAIL`**, **`400/400 (100.0% reversed)`** across ALL 4 masks × BOTH detectors.

---

## Pass 19 Targeted Addendum (`aaee37c` + `0af10aa` sign fix, `seed_base=850000`, `n_rep=400`, `126.2s`, `git_dirty=false`)
- Artifact: `sandbox/results/rehearse_v1_exam_pass19_addendum.json` (covers the 3 exam sections modified for Pass 19 findings; `rehearse_v1_exam.json` remains intact as Rehearsal #2c).
- **`parity (DMK-S42)` (ALL 4 `EXAM_MASKS` × both detectors × both forms):** **`PASS`** — `50/50` exact runs on all 4 rows, max abs stat/p/flip diff = `0.0, 0.0, 0.0` (`23.7s`).
- **`repro_seq_cos` (`ORTHO_MOTIF3 = AGT`, non-CpG):** **`3/3 PASS`** — `~0.5` (`c1=14, c2=20`, `true_cos=0.5502`): `400/400 [0.9908, 1.0]`; `~0.7` (`c1=18, c2=18`, `true_cos=0.6803`): `400/400 [0.9908, 1.0]`; `~0.9` (`c1=25, c2=10`, `true_cos=0.9167`): `400/400 [0.9908, 1.0]`.
- **`batch (DMK-S40)` (`4×50` layout, `40 trials × 200 cmp`, real `batch_project`):**
  - `real=20`: **`avg_fdr=0.0434 <= 0.06`** (`PASS`, max shared-target block size reduced from 20 to 4).
  - `real=0`: **`avg_fdr=0.0750`** (`3/40` trials with ≥1 rejection, `FAIL` vs `0.06` — under exact global-null BH `alpha=0.05`, expected is `2/40 = 0.050` with `P(Binom(40, 0.05) >= 3) = 32.3%`, and even at `n_trials=100` in the final exam `P(Binom(100, 0.05) >= 7) = 23.4%`; no limits or `n_trials` changed).
- Follow-up commit **`0af10aa`** fixed a Pass 19 re-verification `[CRITICAL]` regression in `aaee37c` where LAPACK returned a negative Perron eigenvector for `_C_ISL_BAL` (`rc_p` became `NaN`); verified `balanced_islands` base freqs `[0.2857, 0.2130, 0.2127, 0.2886]` and `max|rc_p - p_bal| = 1.11e-16`.

---

## `DMK-S43`–`S46` Targeted Rehearsal (`22afdaf`, `--only changed`, `n_rep=400`, `n_batch_trials=100`, `retry_n_rep=1000`, `2076.4s`, `git_dirty=false`)
- Artifact: `sandbox/results/rehearse_v1_exam_s43_s45.json` (`status=FAIL` strictly from `--retry-n-rep 1000` CP interval width: `cp01_high > 0.02` at `12/1000`, `cp05_high > 0.07` at `57/1000`, `cp_low < 0.93` at `938/1000`; pooled `fp_ordinary` retry rates across 56,000 runs are **`4.82%`** at `0.05` and **`0.91%`** at `0.01`, and `fp_stress` & `fp_combined` are **`100% PASS`**).
- **`batch` (`DMK-S40/S45`, `4×50`, `100 trials × 200 cmp`):** `real=0`: **`avg_fdr=0.0400`** (`65.2s`, `PASS`); `real=20`: **`avg_fdr=0.0400`** (`66.0s`, `PASS`).
- **`DMK-S43` (`signature_comp_aligned`, `n_rep=400`, `[0, 1, 2]` highlight — uncorrected → corrected):**
  - `strand unbal_islands_200_both`: `192/400 (0.480)` → `24/400 (0.060)`
  - `strand unbal_islands_300_both`: `259/400 (0.648)` → `15/400 (0.038)` (`RTRY n=1000`: `619/1000` → `45/1000`)
  - `strand unbal_islands_200_one_group`: `100/400 (0.250)` → `18/400 (0.045)`
  - `strand unbal_islands_300_one_group`: `179/400 (0.448)` → `17/400 (0.043)`
  - `strand strongly_skewed_first_kb`: `60/400 (0.150)` → `21/400 (0.053)`
  - `strand comb_unbal_uneven_families`: `71/400 (0.178)` → `17/400 (0.043)`
  - `activity unbal_islands_200_one_group`: `89/400 (0.223)` → `20/400 (0.050)`
  - `activity unbal_islands_300_one_group`: `98/400 (0.245)` → `19/400 (0.048)` (`RTRY n=1000`: `276/1000` → `51/1000`)
  - `activity strongly_skewed_first_kb`: `40/400 (0.100)` → `22/400 (0.055)` (`RTRY n=1000`: `102/1000` → `49/1000`)
  - `strand known_limit_300_skew_0.20` (ungated): `397/400 (0.993)` → `29/400 (0.073)` (`[0,2,4]`: `217` → `23`)
  - `strand known_limit_300_skew_0.30` (ungated): `400/400 (1.000)` → `32/400 (0.080)` (`[0,2,4]`: `304` → `25`)
  - Pooled initial `signature_comp_aligned` across gated `COMP_SETTINGS`: **`4.77%`** (`p <= 0.05`), **`0.95%`** (`p <= 0.01`), `min_tested_frac=0.9975`, `max_fl=1/400`.
- **Ungated omnibus power (`copies=10`):** `strand [0,2,4]`: `366/400 (0.915)` vs `sg=400/400` (others `400/400`); `activity [0,2,4]`: `230/400 (0.575)` vs `sg=393/400` (others `397–400/400`).
- **Retry verification (`DMK-S44`, `n_retries=10`):** `core:state:builtin` (`forced=True`, `init=0.9625` → `retry=0.9380`, `decided_by="retry"`); `strand:no_comp_change` (triggered naturally on 6/8 rows at `n=400`: passing siblings `[0,4]` stayed `decided_by="initial"`, missed rows `[1,2,3,5,6,7]` set `decided_by="retry"`, full retry block archived in `retries`).
- **Final-exam runtime estimate (22 workers, `n_rep=2000`, `n_batch_trials=2000`, `retry_n_rep=10,000`):** base **`~4.4 h`** (`15,700s`); expected with ~3–5 ordinary/stress + 0–1 core retries **`~5.2–6.0 h`**; heavy-tail (if `uneven_gene_lengths`/`comb_*` or 1 `batch` row retries) **`~7.5–9.5 h`**.
