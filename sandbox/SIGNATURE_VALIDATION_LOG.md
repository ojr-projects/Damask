# Signature Mode Validation Log (`signature-mode` branch)

All runs below use **synthetic data only** (zero real sequences, zero hold-out chromosomes). No changes were made to existing scan statistics or result schemas.

## 1. Dev Calibration Sweep (separate dev seeds `1000..3999`)

Executed prior to freezing `src/damask/signature.py` (`min_cell_count` sweep on strongly skewed independent `0.44/0.40/0.08/0.08` vs uniform `0.25^4`, 20 units, `n_rep=600`):

| Check | `n_tested` | Size (95% CP CI) | Coverage (95% CP CI) |
|---|---:|---:|---:|
| `min_cell_count=5`, `sz=1270` | 583/600 | `0.0480 [0.032, 0.069]` | `0.9520 [0.931, 0.968]` |
| `min_cell_count=10`, `sz=1758` | 537/600 | `0.0391 [0.024, 0.059]` | `0.9609 [0.941, 0.976]` |
| **`min_cell_count=15`, `sz=2246`** *(chosen)* | **468/600** | **`0.0256 [0.013, 0.044]`** | **`0.9744 [0.956, 0.987]`** |
| `min_cell_count=20`, `sz=2734` | 403/600 | `0.0323 [0.017, 0.055]` | `0.9677 [0.945, 0.983]` |
| Unequal units (`max_share=0.226`, `G_eff=6.99`, Dirichlet=120): `V_sum` (HC3-equiv) | 600/600 | `0.0200 [0.010, 0.035]` | `0.9800` (`df_Satt=4.91`) |
| Unequal units: `V_sum * (G-1)/G` | 600/600 | `0.0250 [0.014, 0.041]` | `0.9750` |
| Strong orthogonal interaction (`amp=0.8`, 30 × 1500): `V_sum` | 600/600 | `0.0467 [0.031, 0.067]` | `0.9533` |

**Choice:** `DEFAULT_MIN_CELL_COUNT = 15` and `V_sum` (exact delete-one jackknife sum, HC3-equivalent leverage protection) with Satterthwaite `df = (sum s_g^2)^2 / sum s_g^4 - 1` (Welch–Satterthwaite across classes for unpaired contrasts).

## 2. Final Validation Panel Run History

### Run #1 — `a491b39`, `seed_base=500000`, `n_rep=2000` (ABORTED)
- Command: `PYTHONPATH=src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python sandbox/validate_signature_project.py --n-rep 2000 --seed-base 500000`
- Outcome: crashed (exit 1, `91 s`) due to two script-only bugs in `sandbox/validate_signature_project.py` (no changes to `src/damask/signature.py`):
  1. `_markov2_stationary_and_mask_prob` did not flip an all-negative eigenvector before clamping `np.maximum(pi2, 0.0)` (`0/0 = NaN`).
  2. `_run_case8_large_target_unrelated_source` passed a 64-element triplet vector to `rng.choice(4, ...)` instead of sampling via Markov-2.
- Fixed in `e1fc0d5`.

### Run #2 — `e1fc0d5`, `seed_base=500000`, `n_rep=2000` (`status=FAIL`, `92.6 s`)
- Command: same as Run #1.
- Provenance: `git_commit="e1fc0d5"`, `git_dirty=false`, `elapsed_sec=92.648`.
- **All 7 broad-null settings + `case4b` + `case5` + `case6` + `case8` PASSED:**
  - `case1`: `0.0465 [0.0377, 0.0567]`, cov `0.9535 [0.9433, 0.9623]`, flawed raw `1.000`
  - `case2`: `0.0435 [0.0350, 0.0534]`, cov `0.9565 [0.9466, 0.9650]`, flawed omni (real WB) `1.000`
  - `case2b`: `0.0475 [0.0386, 0.0578]`, cov `0.9525 [0.9422, 0.9614]`, flawed omni (real WB) `0.9965`
  - `case4a`: `0.0155 [0.0106, 0.0219]` (conservative), cov `0.9845 [0.9781, 0.9894]`, flawed indep `0.738`
  - `overlap_r3_contig_single_strand_null`: `0.0480 [0.0391, 0.0583]`, cov `0.9520 [0.9417, 0.9609]`
  - `overlap_r3_gapped_both_strand_state_null`: `0.0485 [0.0395, 0.0588]`, cov `0.9515 [0.9412, 0.9605]`
  - `overlap_r4_contig_both_contrast_null`: `0.0445 [0.0359, 0.0545]`, cov `0.9555 [0.9455, 0.9641]`
  - `case4b`: `PASS` (`untested`, `dominant_unit`, `max_unit_share=0.6788`)
  - `case5`: `PASS` (`exact=True`, paired `83/2000`, flawed unpaired 4× dup `667/2000`)
  - `case6`: `PASS` (`holm 92/2000`, flawed unadj best `756/2000`)
  - `case8`: `PASS` (`p_adj=2.692e-32`, `unrelated_rank_p=0.5238 (N=20)`, `transfer_claim_supported=False`)
- **2 items marked `passed=False` (validation-design weaknesses, zero changes to `src/damask/signature.py`):**
  1. `case3` (`n_rep=1000` per row): `theta=+0.15` coverage `0.942 [0.9257, 0.9557]` (lower CP bound `0.0043` below `0.93` due to `n_rep=1000` interval width).
  2. `case7`: Damask returned `untested` on `2000/2000 (100%)`, while the flawed `+0.5` pseudocount comparator only rejected `94/2000 (4.7%)` because `w` was a random direction in `V_3` where uniform pseudocount bias largely cancelled across rare cells.
- Fixed validation script only in `34ff917` (`case3` matched at `n_rep=2000`; `case7` aligns `w` with the deterministic `+0.5` pseudocount distortion while keeping `theta_true = 0` identically).

### Run #3 — `34ff917`, `seed_base=600000`, `n_rep=2000` (**`status=PASS`**, `97.5 s`)
- Command: `PYTHONPATH=src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python sandbox/validate_signature_project.py --n-rep 2000 --seed-base 600000`
- Provenance: `git_commit="34ff917"`, `git_dirty=false`, `elapsed_sec=97.459`, JSON: `sandbox/results/validate_signature_project.json`.

| Setting | `n_tested` | Size / Rate (95% CP CI) | Coverage (95% CP CI) | Flawed Comparison (95% CP CI) | Status |
|---|---:|---:|---:|---:|---|
| `case1_r3_lower_order_shift_only_vs_raw` | 2000 | `0.0570 [0.0472, 0.0681]` | `0.9430 [0.9319, 0.9528]` | Raw uncentred: `1.000 [0.9982, 1.000]` | **PASS** |
| `case2_r3_strong_orthogonal_vs_omnibus` | 2000 | `0.0455 [0.0368, 0.0556]` | `0.9545 [0.9444, 0.9632]` | Omnibus (real WB): `1.000 [0.9982, 1.000]` | **PASS** |
| `case2b_r4_gapped_strong_orthogonal` | 2000 | `0.0555 [0.0459, 0.0665]` | `0.9445 [0.9335, 0.9541]` | Omnibus (real WB): `0.995 [0.9908, 0.9976]` | **PASS** |
| `case4a_r3_very_unequal_units_vs_indep` | 2000 | `0.0185 [0.0131, 0.0254]` *(conservative)* | `0.9815 [0.9746, 0.9869]` | Window-indep: `0.7445 [0.7248, 0.7635]` | **PASS** |
| `overlap_r3_contig_single_strand_null` | 2000 | `0.0430 [0.0345, 0.0528]` | `0.9570 [0.9472, 0.9655]` | — | **PASS** |
| `overlap_r3_gapped_both_strand_state_null` | 2000 | `0.0420 [0.0336, 0.0517]` | `0.9580 [0.9483, 0.9664]` | Window-indep: `0.0495 [0.0404, 0.0599]` *(note: weak lag<=3 autocorr)* | **PASS** |
| `overlap_r4_contig_both_contrast_null` | 2000 | `0.0490 [0.0400, 0.0594]` | `0.9510 [0.9406, 0.9600]` | Window-indep: `0.0715 [0.0606, 0.0837]` *(note: weak lag<=3 autocorr)* | **PASS** |
| `case3` (`theta=-0.30`) | 2000 | Power `1.000 [0.9982, 1.000]` | `0.9620 [0.9527, 0.9699]` | Sign acc `1.000`; unsigned missed `2000/2000` | **PASS** |
| `case3` (`theta=-0.15`) | 2000 | Power `0.9290 [0.9169, 0.9399]` | `0.9445 [0.9335, 0.9541]` | Sign acc `1.000`; unsigned missed `1858/2000` | **PASS** |
| `case3` (`theta= 0.00`) | 2000 | Size `0.0390 [0.0309, 0.0484]` | `0.9610 [0.9516, 0.9691]` | — | **PASS** |
| `case3` (`theta=+0.15`) | 2000 | Power `0.9245 [0.9120, 0.9357]` | `0.9585 [0.9488, 0.9668]` | Sign acc (all/sig) `0.9995 / 1.000` | **PASS** |
| `case3` (`theta=+0.30`) | 2000 | Power `1.000 [0.9982, 1.000]` | `0.9585 [0.9488, 0.9668]` | Sign acc `1.000` | **PASS** |
| `case4b_one_dominant_unit_untested` | 1 | `untested` (`dominant_unit`, `max_share=0.6788`) | — | Threshold `0.35` | **PASS** |
| `case5_strand_and_dup_invariance` | 2000 | `exact=True`; paired `100/2000` (`0.0500 [0.0409, 0.0605]`) | — | Unpaired 4× dup: `704/2000` (`0.3520 [0.3310, 0.3734]`) | **PASS** |
| `case6_multi_signature_fwer_M10` | 2000 | Holm `67/2000` (`0.0335 [0.0261, 0.0424]`) | — | Best unadj: `640/2000` (`0.3200 [0.2996, 0.3409]`) | **PASS** |
| `case7_sparse_support_vs_pseudocount` | 2000 | `untested=2000/2000 (100%)` | — | `+0.5` pseudocount: `831/2000` (`0.4155 [0.3938, 0.4375]`) | **PASS** |
| `case8_large_target_unrelated_source_decoys` | 1 | `p_adj=3.388e-29`, `align=0.8958`, `supported=False` | — | `unrelated_rank_p=0.6667 (N=20)`, `permuted_rank_p=0.0476` | **PASS** |

### Run #4 — `43a9345`, `seed_base=600000`, `n_rep=2000` (**`status=PASS`**, `99.0 s`, post-Pass-16 verification)
- Applied fresh-context Pass 16 fixes in `43a9345` (`unrelated_decoys` coordinate validation, symmetric `V_r^+` subspace for `random_directions` on palindromic `both`-strand targets, `(1 - w_g)` block-score scaling in `_target_omnibus_wb`, strict RFC-8259 `load_signature`, fast decoy ranking path, fail-fast validation).
- Re-ran the exact panel once at `43a9345` (`git_commit="43a9345"`, `git_dirty=false`, `elapsed_sec=99.0 s`): `PASS` across every setting (*correction per Auditor D-5: `case2b_r4_gapped_strong_orthogonal` omnibus count moved `1990 -> 1995` of 2,000, not bit-identical*).

### Run #5 — `7d8bdab`, `seed_base=700000`, `n_rep=1000` (`status=FAIL`, `1026.5 s`, v2 audit remediation)
- Command: `PYTHONPATH=src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python sandbox/validate_signature_project.py --n-rep 1000 --seed-base 700000`
- Provenance: `schema_version="damask.signature.v2"`, `git_commit="7d8bdab"`, `git_dirty=false`, `kernel_sha256="8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0"`, `elapsed_sec=1026.452`, JSON: `sandbox/results/validate_signature_project.json`.
- **Per `SIGNATURE_MODE_AUDIT_OPUS56.md` §4.4, frozen code `7d8bdab` was NOT altered and Run #5 was NOT re-run to force `PASS`.** Tally: **15/17 checks `PASS` (including ALL `DMK-S29` and `DMK-S33` acceptance gates, Replaced Case 8, and Omnibus null), 2/17 checks `FAIL` (both documented below with exact verified causes).**

#### A. Broad nulls, power, sparsity, dominant-unit, and FWER
| Check | `n_tested` | Size / Rate (95% CP CI) | Coverage (95% CP CI) | Comparator / Notes | Status |
|---|---:|---:|---:|---|---|
| `case1_r3_lower_order_shift_vs_uncentred_source` | 1000 | `0.047 [0.035, 0.062]` | `0.953 [0.938, 0.965]` | Uncentred source `w`: `1000/1000` | **PASS** |
| `case2_r3_strong_orthogonal_vs_omnibus` | 1000 | `0.045 [0.033, 0.060]` | `0.955 [0.940, 0.967]` | Omnibus WB: `1000/1000` | **PASS** |
| `case2b_r4_gapped_strong_orthogonal` | 1000 | `0.039 [0.028, 0.053]` | `0.961 [0.947, 0.972]` | Omnibus WB: `999/1000` | **PASS** |
| `case4a_r3_very_unequal_units_vs_indep` | 1000 | `0.020 [0.012, 0.031]` | `0.980 [0.969, 0.988]` | Window-indep SE: `761/1000` | **PASS** |
| `overlap_r3_contig_single_strand_null` | 1000 | `0.043 [0.031, 0.057]` | `0.957 [0.943, 0.969]` | Markov-2 overlapping | **PASS** |
| `overlap_r3_gapped_both_strand_state_null` | 1000 | `0.051 [0.038, 0.067]` | `0.949 [0.933, 0.962]` | Markov-2 overlapping | **PASS** |
| `overlap_r4_contig_both_contrast_null` | 1000 | `0.054 [0.041, 0.070]` | `0.946 [0.930, 0.959]` | Markov-2 overlapping | **PASS** |
| `case3_aligned_reversed_power_and_coverage` | 1000/row | `-0.30`: `1.000`; `-0.15`: `0.885`; `0.00`: `0.051`; `+0.15`: `0.872`; `+0.30`: `1.000` | `0.947–0.959` | Sign acc (sig): `1.000` on all non-zero rows | **PASS** |
| `case4b_one_dominant_unit_untested` | 1 | `untested` (`dominant_unit`, `max_unit_share=0.6780`) | — | Refused cleanly | **PASS** |
| `case5_strand_and_dup_invariance` | 1000 | `paired=48/1000 [0.036, 0.063]` | — | `exact_invariance_4x_dup=false`; flawed unpaired `350/1000` | **FAIL** *(see cause 1)* |
| `case6_multi_signature_fwer_M10` | 1000 | Holm `49/1000 [0.036, 0.064]` | — | Unadjusted best: `366/1000` | **PASS** |
| `case7_sparse_support_vs_pseudocount_worst_dir` | 1000 | `untested=1000/1000` | — | `+0.5` pseudocount (worst dir): `415/1000` | **PASS** |
| `omnibus_null_panel` (`contrast` / `strand`) | 1000/row | `34/1000 [0.024, 0.047]` / `27/1000 [0.018, 0.039]` | — | Gate `<= 0.07` | **PASS** |

#### B. `DMK-S29` windowed dinucleotide-shuffle correction (`W=100 nt`, `S=5`, `n=1000/row`, `n_tested=1000`)
| Kind | Design | Plant | Role | Raw (95% CP) | Excess (95% CP) | Gate | Status |
|---|---|---:|---|---|---|---|---|
| `strand` | `island_strand_balanced` | 0 | gated null | `38/1000` (`0.038`) | `42/1000` (`0.042 [0.030, 0.056]`) | `<= 0.10` | **PASS** |
| `strand` | `island_gc_skew_0.10` | 0 | gated null | `861/1000` (`0.861`) | `79/1000` (`0.079 [0.063, 0.097]`) | `<= 0.10` | **PASS** |
| `strand` | `first_kb_mild_skew` | 0 | gated null | `40/1000` (`0.040`) | `51/1000` (`0.051 [0.038, 0.067]`) | `<= 0.10` | **PASS** |
| `strand` | `first_kb_strong_gc_skew_0.20` | 0 | gated null | `83/1000` (`0.083`) | `59/1000` (`0.059 [0.045, 0.075]`) | `<= 0.10` | **PASS** |
| `strand` | `constant_skew_no_regions` | 0 | gated null | `41/1000` (`0.041`) | `41/1000` (`0.041 [0.030, 0.055]`) | `<= 0.07` | **PASS** |
| `strand` | `constant_skew_no_regions` | 10 | power | `919/1000` (`0.919`) | `867/1000` (`0.867 [0.844, 0.887]`) | — | reported |
| `contrast` | `none` | 0 | gated null | `41/1000` (`0.041`) | `41/1000` (`0.041 [0.030, 0.055]`) | `<= 0.07` | **PASS** |
| `contrast` | `between` (10% island) | 0 | limit (not pass) | `1000/1000` (`1.000`) | `51/1000` (`0.051 [0.038, 0.067]`) | — | limit |
| `contrast` | `within_half` (1 kb region) | 0 | limit (not pass) | `995/1000` (`0.995`) | `70/1000` (`0.070 [0.055, 0.088]`) | — | limit |
| `contrast` | `within` (200-nt island) | 0 | limit (not pass) | `1000/1000` (`1.000`) | `130/1000` (`0.130 [0.110, 0.152]`) | — | limit |
| `contrast` | `none` | 10 | power | `846/1000` (`0.846`) | `790/1000` (`0.790 [0.763, 0.815]`) | — | reported |
| `contrast` | `none` | 20 | power | `1000/1000` (`1.000`) | `1000/1000` (`1.000 [0.996, 1.000]`) | — | reported |
| `contrast` | `within` (200-nt island) | 10 | power | `1000/1000` (`1.000`) | `823/1000` (`0.823 [0.798, 0.846]`) | — | reported |

#### C. `DMK-S31` shared units (`G=40`, `n=1000/row`)
| Relation | Paired (95% CP) | Flawed indep (95% CP) | Gate | Status |
|---|---|---|---|---|
| `opposite` | `60/1000` (`0.060 [0.0461, 0.0766]`) | `144/1000` (`0.144 [0.123, 0.167]`) | `<= 0.07` | **FAIL** *(see cause 2)* |
| `different_genes` | `51/1000` (`0.051 [0.0382, 0.0665]`) | `47/1000` (`0.047 [0.035, 0.062]`) | `<= 0.07` | **PASS** |
| `same` | `53/1000` (`0.053 [0.0399, 0.0688]`) | `0/1000` (`0.000 [0.000, 0.004]`) | `<= 0.07` | **PASS** |

#### D. `DMK-S33` independent-replicate cosine one-sided 95% LCL coverage (`amp=1.0`, `n=1000/cell`, gate lower CP `>= 0.93`)
| Subspace | `G=30, ρ=0.5` | `G=30, ρ=0.7` | `G=30, ρ=0.9` | `G=100, ρ=0.5` | `G=100, ρ=0.7` | `G=100, ρ=0.9` |
|---|---:|---:|---:|---:|---:|---:|
| Full | `989/1000` (`[0.980, 0.994]`) | `997/1000` (`[0.991, 0.999]`) | `1000/1000` (`[0.996, 1.000]`) | `984/1000` (`[0.974, 0.991]`) | `981/1000` (`[0.970, 0.989]`) | `999/1000` (`[0.994, 1.000]`) |
| Antisymmetric | `983/1000` (`[0.973, 0.990]`) | `984/1000` (`[0.974, 0.991]`) | `1000/1000` (`[0.996, 1.000]`) | `973/1000` (`[0.961, 0.982]`) | `970/1000` (`[0.957, 0.980]`) | `989/1000` (`[0.980, 0.994]`) |

All 12/12 cells **PASS** (lowest lower 95% CP bound: `0.9574 >= 0.93`).

#### E. Replaced Case 8 (`n=1000/row`, separately generated sources, target, and `N=19` unrelated decoys)
- `M1_unrelated`: `p<=0.05` `498/1000`, `decoy_rank<=0.05` `31/1000`, `both` **`31/1000` (`0.031 [0.021, 0.044]`)** — **PASS**
- `M10_unrelated` *(unadjusted across signatures; reported honestly per `DMK-S30`)*: `any_of_10_both` **`366/1000` (`0.366 [0.336, 0.397]`)**, per-sig `539/10000` (`0.0539`)
- `true_cos_1.0`: `both` **`1000/1000` (`1.000 [0.996, 1.000]`)**, `reversed=0` — **PASS**
- `true_cos_0.7`: `both` **`974/1000` (`0.974 [0.962, 0.983]`)**, `reversed=0` — **PASS**
- `reversed_cos_-1.0`: `both` `1000/1000`, **`reversed_direction_count=1000/1000`** — **PASS**
- `duplicate_decoy_refused`: **`True`**

#### F. Exact Verified Causes of the 2 `FAIL` Flags (No Code Altered)
1. **`case5_strand_and_dup_invariance` (`exact_invariance_4x_dup=false`):** In a direct check on the same seed (`709000`), `theta_raw` is machine-precision invariant (`base=1.254205000183`, `dup=1.254205000183`, `diff=1.11e-15`), whereas `theta_composition` differed (`0.045911517080` vs `0.024769568526`, `diff=0.0211`, `theta_excess` `diff=0.0211`, `se_theta` `diff=0.0170`). Cause: `generate_dinucleotide_shuffle` draws an independent shuffle for each duplicated row, so `c_dup` (4× copies sharing `unit_ids`) averages over 4× as many independent shuffles per unit as `c_base`. This is a genuine implementation detail noted for Opus/O.J.R.
2. **`dmk_s31_shared_units_paired_vs_indep` (`opposite`: `60/1000 [0.0461, 0.0766]` vs `upper_limit=0.07`):** Exact binomial tail `P(X >= 60 | n=1000, p=0.05) = 0.088` — ordinary sampling fluctuation at `n=1000` (0.0066 above the `0.07` upper-CI gate). A separate diagnostic on fresh seed `99931` (`n=2000`, not replacing Run #5) gave **`83/2000 = 0.0415 [0.0332, 0.0512]`**.

### Run #5b — `82af58d`, `seed_base=750000`, `n_rep=1000` (**`status=PASS`**, `26.0 s`, v2 excess-omnibus addendum)
- Command: `PYTHONPATH=src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python sandbox/validate_signature_project.py --only-omnibus-excess --n-rep 1000 --seed-base 750000`
- Addresses Pass 18 `[IMPORTANT-2]` by validating the v2 **`signature._target_excess_omnibus_wb`** directly on windowed dinucleotide-shuffled nulls (`W=100 nt`, `S=5`, `G=20`, `L=2000`), leaving Run #5 (`sandbox/results/validate_signature_project.json` at `7d8bdab`) untouched.
- Provenance: `git_commit="82af58d"`, `git_dirty=false`, `kernel_sha256="8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0"`, JSON: `sandbox/results/validate_signature_omnibus_excess.json`.
  - `contrast` (`subspace="full"`): **`42/1000 = 0.0420 [0.0304, 0.0564]`** (`<= 0.07`, **PASS**)
  - `strand` (`subspace="antisymmetric"`): **`31/1000 = 0.0310 [0.0212, 0.0437]`** (`<= 0.07`, **PASS**)
