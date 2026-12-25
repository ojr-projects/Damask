# Handoff: Damask v1.0 Pre-Exam (`signature-mode` @ `0af10aa`)

**24 December 2026.** Branch: `signature-mode` in `/home/oliver/code/Damask-signature-mode` (rebased on `v0.1.0-rc5` / `66b930c`). **Not merged, not tagged. Final exam NOT executed. Zero real data opened. Zero pass limits changed.**

---

## 1. What Was Built

- **Unified control engine (`DMK-S39`, Spec §§1–2, `src/damask/signature.py`, schema `damask.signature.v3`):** single `_get_or_prepare_span_cache` → `_estimate_dataset_mask` path used by `build_signature`, split-half, permuted-source decoys, `reproducibility_cosine`, `project_signatures`, `detect_strand`, `detect_activity`, and `batch_project`. Stores raw, control, and excess vectors with excess covariance; excess is default everywhere. Supports `ControlSpec` (`builtin`, `matched`, `unmatched`, `none`), `CompositionMatch` with far-off warning, `< window_bp` whole-sequence handling + provenance (`short_sequence_used_whole`, `n_short_sequences`), and order-invariant content-hash span caching.
- **Calibrated detectors (`Spec §3`):** `detect_strand` and `detect_activity` (disjoint & paired shared-unit deletion), both supporting omnibus and frozen-signature forms. Pass 19 fixed `detect_strand`/`detect_activity` signature-mode mask-subset Holm filtering (`masks=mask_list`), unequal X/Y unit metrics & `raw_norm`/`control_norm` forwarding, and `DetectorResult.to_dict()` `decoy_ranks` serialization.
- **Checks, labels & warn-do-not-block (`Spec §3`):** vectorized 1,000-flip `StrandFlipCheck` (`> 8%` → `failed self-check`), including the Rehearsal #2b fix computing the omnibus wild-bootstrap null with the exact same uncentered per-group formula as `t_f` (so shared real signal does not trigger false self-check failures). All 5 labels (`calibrated`, `outside calibrated scope`, `untested`, `failed self-check`, `no control`), uniform asymmetric-gap refusal (`asymmetric_gap_not_supported_in_strand_mode`), and `_check_strong_local_skew` warning (`window_bp=300, skew>=0.25, frac>=0.15, min_gc=165`).
- **Exploration view & ledger (`Spec §4`, `src/damask/signature_explore.py`):** `EXPLORATION_CAUTION` on every output/lead/ledger row, union-find word grouping (`rc_conjugate`, `collinear_covariance`, `balanced_2v2_line`, `effect_magnitude_tie`), and RFC-8259 `ExplorationLedger` with BH FDR.
- **Batch table (`src/damask/signature.py`):** `TargetSpec`, `BatchProjectionTable`, and `batch_project` (Holm for `confirm`, BH + caution for `explore`).
- **CLI & docs (`src/damask/cli.py`, `src/damask/__init__.py`, `README.md`, `docs/SIGNATURE_V1_GUIDE.md`):** added `detect-strand`, `detect-activity`, `explore-signature`, `batch-project`; pooled-composition statement + `400 of 400` demo at top of README and guide; 5 synthetic worked examples; asymmetric-gap refusal and 300-bp skew known limit documented in both README and guide.
- **Exam suite (`sandbox/v1_exam_suite.py`, `sandbox/run_v1_final_exam.py`):** upgraded for `DMK-S40` (real sequence-level `batch_project`), `DMK-S41` (both `omnibus` and `signature` on identical data in every FP setting), `DMK-S42` (exact 4-mask parity check vs public `detect_strand`/`detect_activity`), `p <= 0.01` counts, 3 combined settings, `>= 95%` untested-run gate, `n_flips=1000`, symmetric gapped masks (`[0, 2, 4]`, `[0, 1, 5, 6]`), Sinkhorn Markov chains, `WORD_MAP` motif planting, proper RC transition flipping (`isl_flip_prob > 0`) with Perron eigenvector sign guard, and `14/20/30/40/200` bp two-group `both`-strand `r=4` short-sequence rows.

---

## 2. Verification & Review Status

- **Scope isolation:** `git diff --stat v0.1.0-rc5..0af10aa -- src/` touches only `__init__.py`, `cli.py`, `signature.py`, and `signature_explore.py`. Zero edits to existing scan modules (`pipeline.py`, `stats.py`, `contrasts.py`, `calibration.py`, `decomposition.py`, `ipf.py`, `counting.py`, `surrogates.py`).
- **Full test suite:** `465 passed, 59 warnings` at `OMP_NUM_THREADS=4` (`61.28s`) and `OMP_NUM_THREADS=1` (`65.02s`).
- **Pass 19 fresh-context review (`Gemini Neon (High)`, logged in `docs/REVIEW_LOG.md`):** initial `NEEDS FIXES` (3 `[IMPORTANT]`, 3 `[MINOR]`) → fixed in `aaee37c` + Perron sign regression fix in `0af10aa` → final verdict **`PASS`**.
- **Final exam wrapper (`sandbox/run_v1_final_exam.py`):** guarded by `--confirm-single-shot` + `--i-am-ready-for-single-final-exam`; **NOT executed** (`sandbox/results/v1_final_exam.json` does not exist).

---

## 3. Short-Sequence Signal Retention (Rehearsal #2c, `58321a7`)

`any_gt_50pct_removed = False`, `max_frac_removed = 0.4983` (`L=20, [0, 1, 2], strand, single, motif_6bp`).

### 3.1 Two-Group `both`-Strand `r=4` (`14, 20, 30, 40, 200` bp, §3.1)

| `L` | Mask | Regime | Retained | Removed | `cos(raw, exc)` | `no_shuf_1` | `no_shuf_all5` |
|---:|---|---|---:|---:|---:|---:|---:|
| 14 | `[0, 1, 2, 3]` | `single_motif` | 0.832 | 0.168 | 0.891 | 0.0051 | 0.0000 |
| 20 | `[0, 1, 2, 3]` | `single_motif` | 0.940 | 0.060 | 0.962 | 0.0001 | 0.0000 |
| 30 | `[0, 1, 2, 3]` | `single_motif` | 0.954 | 0.046 | 0.980 | 0.0000 | 0.0000 |
| 40 | `[0, 1, 2, 3]` | `single_motif` | 0.945 | 0.055 | 0.991 | 0.0000 | 0.0000 |
| 200 | `[0, 1, 2, 3]` | `single_motif` | 0.996 | 0.004 | 0.995 | 0.0000 | 0.0000 |
| 14 | `[0, 1, 2, 3]` | `motif_6bp` | 0.955 | 0.045 | 0.961 | 0.0063 | 0.0000 |
| 20 | `[0, 1, 2, 3]` | `motif_6bp` | 0.963 | 0.037 | 0.982 | 0.0000 | 0.0000 |
| 30 | `[0, 1, 2, 3]` | `motif_6bp` | 0.990 | 0.010 | 0.993 | 0.0000 | 0.0000 |
| 40 | `[0, 1, 2, 3]` | `motif_6bp` | 0.987 | 0.013 | 0.997 | 0.0000 | 0.0000 |
| 200 | `[0, 1, 2, 3]` | `motif_6bp` | 0.989 | 0.011 | 0.998 | 0.0000 | 0.0000 |
| 14 | `[0, 1, 2, 3]` | `motif_8bp` | 0.903 | 0.097 | 0.951 | 0.0050 | 0.0001 |
| 20 | `[0, 1, 2, 3]` | `motif_8bp` | 0.940 | 0.060 | 0.987 | 0.0000 | 0.0000 |
| 30 | `[0, 1, 2, 3]` | `motif_8bp` | 1.009 | -0.009 | 0.996 | 0.0000 | 0.0000 |
| 40 | `[0, 1, 2, 3]` | `motif_8bp` | 0.992 | 0.008 | 0.996 | 0.0000 | 0.0000 |
| 200 | `[0, 1, 2, 3]` | `motif_8bp` | 0.994 | 0.006 | 0.999 | 0.0000 | 0.0000 |
| 14 | `[0, 1, 5, 6]` | `single_motif` | 0.730 | 0.270 | 0.845 | 0.0061 | 0.0001 |
| 20 | `[0, 1, 5, 6]` | `single_motif` | 0.831 | 0.169 | 0.874 | 0.0000 | 0.0000 |
| 30 | `[0, 1, 5, 6]` | `single_motif` | 0.911 | 0.089 | 0.796 | 0.0000 | 0.0000 |
| 40 | `[0, 1, 5, 6]` | `single_motif` | 0.881 | 0.119 | 0.915 | 0.0000 | 0.0000 |
| 200 | `[0, 1, 5, 6]` | `single_motif` | 0.892 | 0.108 | 0.917 | 0.0000 | 0.0000 |
| 14 | `[0, 1, 5, 6]` | `motif_6bp` | 0.854 | 0.146 | 0.960 | 0.0073 | 0.0000 |
| 20 | `[0, 1, 5, 6]` | `motif_6bp` | 0.807 | 0.193 | 0.929 | 0.0001 | 0.0000 |
| 30 | `[0, 1, 5, 6]` | `motif_6bp` | 0.944 | 0.056 | 0.914 | 0.0000 | 0.0000 |
| 40 | `[0, 1, 5, 6]` | `motif_6bp` | 0.860 | 0.140 | 0.926 | 0.0000 | 0.0000 |
| 200 | `[0, 1, 5, 6]` | `motif_6bp` | 0.982 | 0.018 | 0.923 | 0.0000 | 0.0000 |
| 14 | `[0, 1, 5, 6]` | `motif_8bp` | `untested` (`sparse_support`) | — | — | 0.0045 | 0.0001 |
| 20 | `[0, 1, 5, 6]` | `motif_8bp` | 0.917 | 0.083 | 0.959 | 0.0000 | 0.0000 |
| 30 | `[0, 1, 5, 6]` | `motif_8bp` | 0.950 | 0.050 | 0.984 | 0.0000 | 0.0000 |
| 40 | `[0, 1, 5, 6]` | `motif_8bp` | 0.983 | 0.017 | 0.987 | 0.0000 | 0.0000 |
| 200 | `[0, 1, 5, 6]` | `motif_8bp` | 0.996 | 0.004 | 0.996 | 0.0000 | 0.0000 |

Note: `14 bp [0, 1, 5, 6] motif_8bp` is a structural zero (`GATAAGTA` has no `C`, its RC `TACTTATC` has no `CC`, and every span-7 mask in 14 bp overlaps the 8-bp motif, making `CC..CC` count 0). For single-strand `20/40/200` bp (`strand` & `contrast`), all 36 rows are `tested`, `no_shuf_1 <= 0.0003`, `no_shuf_all5 = 0.0000`, and retained signal ranges `0.502–1.103` (minimum `0.502` at `L=20 M3 strand motif_6bp`, `0.719–0.967` for `diffuse_m2`).

---

## 4. Rehearsal #2c (`58321a7`) & Pass 19 Addendum (`aaee37c` / `0af10aa`) Summary

Artifacts: `sandbox/results/rehearse_v1_exam.json` (`n_rep=400`, `seed_base=850000`, `2693.7s`, `git_dirty=false`) and `sandbox/results/rehearse_v1_exam_pass19_addendum.json` (`126.2s`, `git_dirty=false`). Full history in `sandbox/V1_REHEARSAL_LOG.md`.

### 4.1 `DMK-S42` Parity (Pass 19 Addendum, all 4 `EXAM_MASKS`)
- `strand omnibus`, `strand signature`, `activity omnibus`, `activity signature`: **`50/50` exact runs each**, max abs `stat/p/flip` diff = **`0.0, 0.0, 0.0`** (`PASS`).

### 4.2 `DMK-S39` Excess Reproducibility (Rehearsal #2c)

| Design | `G` | Gated | Raw `LCL >= 0.7` (med cos) | Excess `LCL >= 0.7` (CP-hi, med cos) | Verdict |
|---|---:|---|---|---|---|
| `strand_unbal_islands` | 100 | Yes | 0/400 (0.347) | **0/400** (0.0092, 0.009) | `PASS` |
| `strand_unbal_islands` | 400 | Yes | 0/400 (0.707) | **0/400** (0.0092, 0.034) | `PASS` |
| `contrast_islands_one_group` | 100 | No (limit) | 20/400 (0.782) | **0/400** (0.0092, 0.049) | Reported |
| `contrast_islands_one_group` | 400 | No (limit) | 400/400 (0.934) | **0/400** (0.0092, 0.164) | Reported |
| `strand_no_comp` | 100 | Yes | 0/400 (-0.054) | **0/400** (0.0092, -0.016) | `PASS` |
| Planted (`copies=30`, `true=1.0`) | 100 | Yes | — | **400/400** `[0.9908, 1.0000]`, med cos `0.9103` | `PASS` |

### 4.3 Core Accuracy (Rehearsal #2c + Pass 19 `repro_seq_cos`)
- 16 `(kind x control)` cells (`n_rep=400`): coverage `372–389/400` (`0.9300–0.9725`), `6/16` pass `cp_low >= 0.93` (`10/16` miss `cp_low` due to `n_rep=400` CP width — exact `380/400 = 0.950` has `cp_low = 0.9238 < 0.93`; non-builtin average `94.48%` vs `96.31%` builtin — watch cells near `93.0%–93.5%` at `n_rep=2000`).
- `mixture_pooled_truth` (`contrast, none`): `382/400` (`0.9550 [0.9298, 0.9731]`, `sig_rejections=91/400`).
- `repro_seq_cos` (Pass 19 addendum, `ORTHO_MOTIF3 = AGT`): `~0.5` (`true=0.5502`): **`400/400 [0.9908, 1.0]`**; `~0.7` (`true=0.6803`): **`400/400 [0.9908, 1.0]`**; `~0.9` (`true=0.9167`): **`400/400 [0.9908, 1.0]`** (`3/3 PASS`).

### 4.4 `DMK-S40` Real Sequence-Level Batch FDR (Pass 19 Addendum, `4×50` layout, `40 trials × 200 cmp`)
- `real=20`: **`avg_fdr = 0.0434 <= 0.06`** (`PASS`; max shared-target block size reduced from 20 to 4).
- `real=0`: **`avg_fdr = 0.0750`** (`3/40` trials with `>= 1` rejection, `FAIL` vs `0.06`). Note: under exact global-null BH at `alpha=0.05`, expected FDR equals FWER = `0.05` (`P(Binom(40, 0.05) >= 3) = 32.3%`, and at final exam `n_trials=100`, `P(Binom(100, 0.05) >= 7) = 23.4%`). No pass limits or `n_trials` were changed.

### 4.5 `DMK-S41` False Positives, Tested Fraction, & Strand-Flip Check (Rehearsal #2c, `n_rep=400`)

| Section | Form | Rows | Min Tested Frac | Mean (Max) `p <= 0.05` | Max CP-hi `0.05` | Mean (Max) `p <= 0.01` | Max CP-hi `0.01` | Max Flip-Fail |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `fp_ordinary` | `omnibus` | 64 | 0.9975 | 0.0473 (0.0800) | 0.1111 | 0.0085 (0.0200) | 0.0390 | 2/400 |
| `fp_ordinary` | `signature` | 64 | 0.9975 | 0.0482 (0.0725) | 0.1025 | 0.0095 (0.0225) | 0.0423 | 0/400 |
| `fp_stress` | `omnibus` | 40 | 0.9975 | 0.0516 (0.0700) | 0.0996 | 0.0083 (0.0200) | 0.0390 | 2/400 |
| `fp_stress` | `signature` | 40 | 0.9975 | 0.0512 (0.0725) | 0.1025 | 0.0109 (0.0275) | 0.0487 | 2/400 |
| `fp_combined` | `omnibus` | 20 | 1.0000 | 0.0470 (0.0650) | 0.0938 | 0.0094 (0.0175) | 0.0357 | 3/400 |
| `fp_combined` | `signature` | 20 | 1.0000 | 0.0434 (0.0700) | 0.0996 | 0.0083 (0.0175) | 0.0357 | 0/400 |
| `fp_known_limits` | `omnibus` | 16 | 1.0000 | 0.0483 (0.0725) | 0.1025 | 0.0088 (0.0150) | 0.0324 | 2/400 |
| `fp_known_limits` | `signature` | 16 | 1.0000 | 0.0513 (0.0725) | 0.1025 | 0.0095 (0.0200) | 0.0390 | 0/400 |

- **`fp_known_limits` range (ungated):** 300-bp skew `0.20` gave `10–29/400` (`2.5%–7.25%` at `0.05`; `1–8/400` at `0.01`); skew `0.30` gave `13–28/400` (`3.25%–7.0%` at `0.05`; `1–7/400` at `0.01`).
- Overall Rehearsal #2c `status=FAIL` reflects `n_rep=400` CP interval width: exact `5%` (`20/400`) has CP-hi `0.0762 > 0.07`, exact `1%` (`4/400`) has CP-hi `0.0254 > 0.02`, exact `95%` (`380/400`) has CP-lo `0.9238 < 0.93`. At `n_rep=2000`, those tighten to `0.0605 <= 0.07`, `0.0154 <= 0.02`, and `0.9399 >= 0.93`.

### 4.6 Power, Direction, & Labels (Rehearsal #2c)
- **Power (`copies=5, 10, 15, 20`, 0/32 fail):**
  - `strand`: `cp=5`: `398, 331, 400, 400 / 400`; `cp=10/15/20`: **`400/400` on all 4 masks (`[0,1,2]`, `[0,2,4]`, `[0,1,2,3]`, `[0,1,5,6]`)**.
  - `activity`: `cp=5`: `345, 233, 396, 397 / 400`; `cp=10`: `400, 393, 400, 400 / 400`; `cp=15/20`: **`400/400` on all 4 masks**.
- **Direction (`copies=20, rev=1`, 0/8 fail):** **`400/400` (100.0% reversed)** across ALL 4 masks × BOTH detectors.
- **Labels (7/7 `PASS`):** `small_g`, `no_units`, `custom_ctrl`, `no_ctrl`, `halved_se`, `sparse`, `asym_gap` all **`100/100 (100%)`**.

---

## 5. Every Failure Observed Across Rehearsals

1. **Rehearsal #0 (`014d011`, cancelled):** `r=4` power/direction didn't plant `MOTIF4`. Fixed in `b5949f8`.
2. **Rehearsal #1 (`b5949f8`, superseded by §3.1):** `r=4` sparse in 3 ordinary settings (fixed via longer lengths); `strand unbal_islands_both r=3` `29/400` (CP-hi `0.1025`); synthetic `batch real=0` `0.100`; labels `no_units 96/100` & `custom_ctrl 98/100` (used `n_strand_flips=100` instead of `1000`); `contrast` core cells `371–379/400` (single-draw `G_p=1000` MC error).
3. **Rehearsal #2a (`dd83c19`, crashed):** `KeyError: '[0, 1, 2]'` (`sig_ws[mk]` vs `sig_ws[m]`); `DMK-S39` `copies=25` `med_cos=0.885` (bumped to `30`); `batch real=20` `avg_fdr=0.1190` (non-null `(s_rand, t_planted)` pairs). Fixed in `1438de6`.
4. **Rehearsal #2b (`1438de6`, preserved as `rehearse_v1_exam_run2b.json`):** surfaced 3 bugs — (a) centered WB null in `_run_strand_flip_check` (`159/400` false `failed self-check` on `comb_same_planted_both_groups`), (b) `MOTIF_MAP` hardcoded-`A` gaps in `_plant_mask_motif` (`[0,2,4]` reversed, `[0,1,5,6]` `30/400` at `rev=0`), (c) non-symmetric `_trans_cdf` (`strong_unrelated_pattern` `42/400` & `36/400` FP, `[0,1,5,6]` `tested_frac` `0.910–0.9425`). Fixed in `58321a7`.
5. **Rehearsal #2c (`58321a7`, `status=FAIL`):** `n_rep=400` CP-width misses only (no systematic FP, flip, power, direction, label, or untested failures).
6. **Pass 19 Addendum (`aaee37c`):** `batch real=0` `avg_fdr=0.0750` (`3/40` vs `0.06` gate; see §4.4).
7. **Pass 19 Re-Verify (`aaee37c` → `0af10aa`):** caught negative Perron eigenvector in `_C_ISL_BAL` `rc_p` (`NaN` `isl_rc`). Fixed in `0af10aa` and verified live (`BAL_ISL_WORKER_OK`).

---

## 6. Spec Clarifications & Notes for Overseer Before Single-Shot Final Exam

1. **`batch` `real=0` vs `0.06` gate (`Spec §5`):** under exact global-null BH `alpha=0.05`, `E[FDP] = FWER = 0.05`, so even at `n_trials=100` there is a `23.4%` chance of `>= 7/100` (`>= 0.07 > 0.06`). Recommend confirming whether to keep `real=0` gated at `0.06` as written (we left it untouched).
2. **`order=2` + `builtin` dinuc shuffle & identical matched control:** produce identically zero excess variance → `untested: zero_unit_variance`.
3. **22-protein control choice (`§3.1`):** at `14–200` bp two-group `both`-strand `r=4`, built-in dinucleotide shuffle preserves `73.0%–100.9%` of planted signal with `no_shuf_1 <= 0.0073` and `no_shuf_all5 <= 0.0001`.
4. **Core accuracy `n_rep=2000` watch item:** non-builtin cells averaged `94.48%` coverage at `n_rep=400` (vs `96.31%` builtin); monitor cells near `93.0%–93.5%` in the final exam.
5. **Runtime estimate for final exam (`n_rep=2000`, `22` workers):** ~`3.5–4` hours wall time (Rehearsal #2c at `n_rep=400` took `44m54s`).

**Ready for overseer inspection before executing `sandbox/run_v1_final_exam.py --confirm-single-shot`.**

---

## 7. `DMK-S43`–`S46` Update (`22afdaf`, per `HANDOFF_NEON_V1_BUILD.md` §3.2)

- **Zero library statistic changes:** `git diff bb1668c..22afdaf -- src/` touches only docstrings and `StrandFlipCheck.note` wording (`DMK-S46`). No pass limits changed.
- **Closure status:**
  - **`DMK-S43`:** added `signature_comp_aligned` (unit antisymmetric raw strand vector from an independent 1,500-gene corpus per composition setting across all 10 `COMP_SETTINGS`, reused for `strand` and `activity`, same bounds as parent setting) plus ungated `uncorr_*` rates on every composition row.
  - **`DMK-S44`:** added single automatic `10,000`-run retry (`RETRY_SEED_OFFSET = 50_000_000`) for `fp_ordinary`, `fp_stress`, `fp_combined`, gated `power_curve`, `direction`, `core_accuracy`, and `batch` (no retry for `labels`, `parity`, `short_seq`, or ungated rows). Both runs are published; only missed rows are decided by retry.
  - **`DMK-S45`:** final-exam `batch` default set to **`2,000` trials** (`avg_fdr <= 0.06` unchanged). All 5 `--mode final` CLI refusal guards verified (`exit 2`).
  - **`DMK-S46`:** updated `src/damask/signature.py` (`StrandFlipCheck`, `_run_strand_flip_check`, `detect_strand`, `detect_activity`), `README.md`, and `docs/SIGNATURE_V1_GUIDE.md` to state that omnibus strand-flip detects only mislabelled families, neither form detects unlabelled copies or composition bias, and published exam power is for a frozen signature matching the planted pattern exactly.
  - **Ungated omnibus power:** reported beside exact-match signature power across all 4 copy levels × 4 masks × 2 detectors (`gated=False, passed=None`).
- **Targeted rehearsal (`sandbox/results/rehearse_v1_exam_s43_s45.json`, `22afdaf`, `git_dirty=false`, `2076.4s`):**
  - **Batch (`100 trials × 200 cmp`, `4×50`):** `real=0`: **`0.0400`** (`65.2s`, `PASS`); `real=20`: **`0.0400`** (`66.0s`, `PASS`).
  - **`DMK-S43` `[0, 1, 2]` contrast (`raw` → `corrected`, `n_rep=400`):** `strand unbal_200_both`: `192 → 24`; `strand unbal_300_both`: `259 → 15` (`n=1000`: `619 → 45`); `strand unbal_200_one`: `100 → 18`; `strand unbal_300_one`: `179 → 17`; `strand first_kb`: `60 → 21`; `strand comb_unbal`: `71 → 17`; `activity unbal_200_one`: `89 → 20`; `activity unbal_300_one`: `98 → 19` (`n=1000`: `276 → 51`); `activity first_kb`: `40 → 22` (`n=1000`: `102 → 49`); `strand known_limit 0.20`: `397 → 29`; `0.30`: `400 → 32`. Pooled initial gated `signature_comp_aligned`: **`4.77%`** (`p <= 0.05`), **`0.95%`** (`p <= 0.01`), `min_tf=0.9975`, `max_fl=1/400`.
  - **Ungated omnibus power (`copies=10`):** `strand [0,2,4]`: `366/400 (0.915)` vs `sg=400/400`; `activity [0,2,4]`: `230/400 (0.575)` vs `sg=393/400` (all other masks `397–400/400`).
  - **Retry trace (`n_retries=10`):** `core:state:builtin` (`forced=True`, `init=0.9625` → `retry=0.9380`, `decided_by="retry"`); `strand:no_comp_change` (natural partial miss at `n=400`: passing siblings `[0,4]` stayed `decided_by="initial"`, missed `[1,2,3,5,6,7]` switched to `decided_by="retry"`).
  - **Tests & Pass 20 review:** `465 passed, 59 warnings` at `OMP=4` (`62.69s`) and `OMP=1` (`66.43s`); **Pass 20: `PASS`** (0 `[CRITICAL]`, 0 `[IMPORTANT]`, 4 cosmetic `[MINOR]` notes; 0 seed collisions across all 45 exam settings × initial/retry × `n_workers ∈ {1,4,22}`).
- **Updated Final-Exam Runtime Estimate (`22` workers, `n_rep=2000`, `n_batch_trials=2000`, `retry_n_rep=10,000`):**
  - **Base run (0 retries):** `parity` `~24s` + `short_seq` `~15s` + `dmk_s39` `~2,630s` + `core_accuracy` `~650s` + `batch (2,000 trials × 2)` `~2,624s` + `exam_parts` `~9,755s` ≈ **`15,700s` (~4.4 hours)**.
  - **Expected total (with ~3–5 ordinary/stress retries + 0–1 core retry, 0 batch retries):** **`~5.2–6.0 hours`** (`strand` retry ~9 min each, `activity` retry ~19 min each, `core` retry ~1 min).
  - **Heavy-tail / bad-luck case:** **`~7.5–9.5 hours`** if `uneven_gene_lengths` / `comb_unbal_uneven_families` (`~60–67 min`) or 1 `batch` row (`~1.8 h` per `10,000`-trial retry) triggers a retry.
