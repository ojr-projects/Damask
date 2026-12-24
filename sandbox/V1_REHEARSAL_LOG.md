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
