# Damask `signature-mode` v2 Audit Remediation Handoff (`damask.signature.v2`)

- **Branch:** `signature-mode` (**NOT merged** into `main`)
- **Rebase base:** `v0.1.0-rc5` (`66b930c`)
- **Frozen v2 code commit (Run #5):** `7d8bdab`
- **Run #5 results commit:** `776a13f` (`sandbox/results/validate_signature_project.json`, untouched per `SIGNATURE_MODE_AUDIT_OPUS56.md` §4.4)
- **Pass 18 fix commits:** `dc9adad` (code/tests/exports), `82af58d` (`_cnt_triplets_windowed` helper)
- **Run #5b excess-omnibus addendum commit:** `ef0bfc4` (`sandbox/results/validate_signature_omnibus_excess.json`)
- **Compiled kernel SHA-256:** `8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0`
- **Internal fresh-context audit (`Signature Mode V2 Reviewer`, `Gemini Neon (High)`):** Pass 18 (`7d8bdab`/`776a13f` `NEEDS FIXES` → fixed in `dc9adad`/`82af58d`/`ef0bfc4` → **`PASS`**), logged in [`../REVIEW_LOG.md`](../REVIEW_LOG.md).
- **Test suite:**
  - `OMP_NUM_THREADS=4 .venv/bin/pytest -q tests` → **`451 passed, 42 warnings`**
  - `OMP_NUM_THREADS=1 .venv/bin/pytest -q tests` → **`451 passed, 42 warnings`**
  - `tests/test_signature.py` → **`12 passed`**
- **Scope:** Zero changes to existing Damask scan statistics on `main`. Synthetic data only.

## 1. Summary of Changes (`DMK-S29`–`DMK-S38`)

| ID | Summary of Change |
|---|---|
| `DMK-S29` | `project_signatures` reports `theta_raw`, `theta_composition` (mean over `n_composition_shuffles=5` dinucleotide shuffles in `composition_window_bp=100`-nt non-overlapping windows on identical raw/shuffled windows), and **`theta_excess = theta_raw - theta_composition`** (primary). Paired unit delete-one jackknife removes each unit together with all its shuffles; strict no-pseudocount support check on raw and every shuffle; omnibus WB runs on `u_excess`. |
| `DMK-S30` | Completely removed `transfer_claim_supported`, `transfer_claim_reasons`, and `decoy_alpha`. Output reports evidence only (`theta_excess`, CI, `p_adj`, `alignment_cos`, `direction` in `{"aligned", "reversed", "zero", "untested"}`, `family_size`, `decoy_rank_note`, `multiplicity_note`, unpooled decoy ranks with `N`). |
| `DMK-S31` | Shared `unit_ids` across contrast classes now trigger paired deletion (`set(lx) == set(ly)` reordered to match, `paired_units=True`) across `_delete_one_cov_matrix`, `_split_half_reproducibility`, `_precompute_excess_loo`, `_jackknife_theta_and_se`, `_target_excess_omnibus_wb`, and `df_units`. Zero overlap stays unpaired; partial overlap raises `ValueError`. |
| `DMK-S32` | Refuses (`ValueError`) duplicate `content_hash`, duplicate `input_hash`, duplicate `raw_vector` (within `1e-12`), and decoys sharing a source `input_hash`/`content_hash`. Stores `n_decoys_requested` and `decoy_details` (name, hashes, unit counts, reproducibility, status); emits `UserWarning` when decoys are less reproducible than source. Optional `required_n_permuted_decoys` / `required_n_unrelated_decoys` refuse to rank (`rank_p=NaN`, `refused_reason`) when fewer survive. Default `n_decoys=99`. |
| `DMK-S33` | Added `reproducibility_cosine(sig_a, sig_b)` (also re-exported from `damask`) returning full and antisymmetric (`order >= 3` palindromic) cosine with one-sided `1 - alpha` lower confidence limit on the `atanh` scale from stored delete-one covariances and Welch–Satterthwaite df (`df_units`). Refuses shared `input_hash`/`content_hash` and mismatched coordinates/`kind`. |
| `DMK-S34` | Expanded `tests/test_signature.py` to cover all 12 applicable missed mutants from Auditor E (the 3 `transfer_claim_supported` mutants are removed by `DMK-S30`) plus all v2 steers. Replaced Case 8 with separately generated sources, target, and `N=19` unrelated decoys (`M=1`, `M=10`, `cos=1.0/0.7/-1.0`, dup refusal). Added Run #5 (`DMK-S29`, `S31`, `S33`, Case 8, broad nulls) and Run #5b (v2 `_target_excess_omnibus_wb` null). |
| `DMK-S35` | Corrected "lower orders removed by construction" wording in `signature.py`, `README.md` (including general `C1` contrast mixture note), and `docs/SIGNATURE_TRANSFER_PLAN.md` (§8 & §8.1). |
| `DMK-S36` | Schema bumped to `damask.signature.v2`. Records `unit_mode`, `unit_kind="block"` when `unit_mode="block"`, `block_size`, `n_splits`, `signature_content_hash`, `signature_input_hash`, `target_input_hash` (including `Corpus.labels` & `label_x`/`label_y` after Pass 18 fix `dc9adad`), `seed`, `composition_window_bp`, `n_composition_shuffles`, `min_cell_count`, `git_commit`, `git_dirty`. Identical units return `untested: zero_unit_variance` (checking both `se_excess` and `se_raw`). CLI catches `KeyError` (exit 2). Non-palindromic strand masks return `untested: non_palindromic_mask`. |
| `DMK-S37` | Documented limits in `README.md` and `signature.py`: separate `project` calls not adjusted together, decoy ranks not adjusted across signatures/masks, rare long repeats with unbalanced classes (`149/1000`), low power near `max_unit_share`. |
| `DMK-S38` | All RNG seeds derived via `np.random.SeedSequence` (order-invariant per-mask `mask_tag` after `dc9adad`), so neighbouring seeds share zero decoys. `aligned=True` on unequal-length sequences emits a `UserWarning` on fallback to `within_seq_base_shuffle`. |

## 2. Final Validation Panel Results (Full details in [`../../sandbox/SIGNATURE_VALIDATION_LOG.md`](../../sandbox/SIGNATURE_VALIDATION_LOG.md))

### Run #5 (`7d8bdab`, `seed_base=700000`, `n_rep=1000`, `1026.5 s`, `status=FAIL`: 15/17 `PASS`, 2/17 `FAIL` logged honestly)

- **`DMK-S29` (`W=100 nt`, `S=5`, `n=1000/row`) — ALL gated nulls `PASS`:**
  - Strand `island_strand_balanced`: raw `38/1000` → excess **`42/1000 (0.042 [0.030, 0.056])`** (`<= 0.10`, **PASS**)
  - Strand `island_gc_skew_0.10`: raw **`861/1000`** → excess **`79/1000 (0.079 [0.063, 0.097])`** (`<= 0.10`, **PASS**)
  - Strand `first_kb_mild_skew`: raw `40/1000` → excess **`51/1000 (0.051 [0.038, 0.067])`** (`<= 0.10`, **PASS**)
  - Strand `first_kb_strong_gc_skew_0.20`: raw `83/1000` → excess **`59/1000 (0.059 [0.045, 0.075])`** (`<= 0.10`, **PASS**)
  - Strand `constant_skew_no_regions`: raw `41/1000` → excess **`41/1000 (0.041 [0.030, 0.055])`** (`<= 0.07`, **PASS**)
  - Strand power (`constant_skew_no_regions`, 10 `TAG`/gene): raw `919/1000` → excess **`867/1000 (0.867)`**
  - Contrast `none`: raw `41/1000` → excess **`41/1000 (0.041 [0.030, 0.055])`** (`<= 0.07`, **PASS**)
  - Contrast **limits (not passes)**: `between` raw `1000/1000` → excess `51/1000 (0.051)`; `within_half` raw `995/1000` → excess `70/1000 (0.070)`; `within` raw `1000/1000` → excess `130/1000 (0.130)`
  - Contrast power: `none (10)`: raw `846/1000` → excess `790/1000`; `none (20)`: `1000/1000` → `1000/1000`; `within (10)`: raw `1000/1000` → excess `823/1000`
- **`DMK-S33` (`amp=1.0`, `n=1000/cell`, 12 cells: `full`/`antisymmetric` × `G=30,100` × `ρ=0.5,0.7,0.9`):** **12/12 `PASS`**, coverage **`0.970–1.000`**, lowest lower 95% CP **`0.9574 >= 0.93`**.
- **Replaced Case 8 (`n=1000`, `N=19` independent decoys):** `M1_unrelated` **`31/1000 [0.021, 0.044]`** (`PASS`), `M10_unrelated` any-of-10 unadjusted **`366/1000`** (per-sig `539/10000`), `true_cos_1.0` **`1000/1000`**, `true_cos_0.7` **`974/1000`**, `reversed_cos_-1.0` **`1000/1000` reversed**, `duplicate_decoy_refused=True`.
- **Broad nulls, `case3`, `case4b`, `case6`, `case7`:** all `PASS` (`case1` `47/1000`, `case2` `45/1000`, `case2b` `39/1000`, `case4a` `20/1000`, overlaps `43/51/54` of `1000`, `case3` cov `0.947–0.959`, `case4b` `dominant_unit`, `case6` Holm `49/1000` vs unadj `366/1000`, `case7` `untested=1000/1000` vs worst-dir `+0.5` `415/1000`).
- **Two logged `FAIL` rows in Run #5 (exact causes verified; frozen code NOT altered):**
  1. **`case5_strand_and_dup_invariance`** (`exact_invariance_4x_dup=false`; `paired=48/1000` `PASS`, flawed unpaired `350/1000`): `theta_raw` is machine-precision invariant (`diff=1.11e-15`), while `theta_composition` (and thus `theta_excess`/`se_theta`) differed by `0.0211` because `generate_dinucleotide_shuffle` draws an independent shuffle per duplicated input row (4× copies average 4× more shuffles per unit). Noted as a genuine implementation detail for Opus/O.J.R.
  2. **`dmk_s31_shared_units_paired_vs_indep`** (`opposite`: `60/1000 = 0.060 [0.0461, 0.0766]` vs `<= 0.07`; `different_genes` `51/1000` `PASS`; `same` `53/1000` `PASS`; flawed indep `144/1000` / `0/1000`): binomial sampling fluctuation at `n=1000` (`P(X >= 60 | 1000, 0.05) = 0.088`; separate `n=2000` fresh-seed diagnostic gave **`83/2000 = 0.0415 [0.0332, 0.0512]`**).

### Run #5b (`82af58d`, `seed_base=750000`, `n_rep=1000`, `26.0 s`, **`status=PASS`**)

- v2 `_target_excess_omnibus_wb` null (`W=100 nt`, `S=5`, `G=20`, `L=2000`, Run #5 untouched):
  - `contrast` (`subspace="full"`): **`42/1000 = 0.0420 [0.0304, 0.0564]`** (**PASS**)
  - `strand` (`subspace="antisymmetric"`): **`31/1000 = 0.0310 [0.0212, 0.0437]`** (**PASS**)

> **Note:** Correction from Auditor D-5 applied to Run #4 logs (`case2b` omnibus moved `1990 → 1995` of `2,000`, not bit-identical). `signature-mode` remains unmerged pending Opus re-verification and O.J.R.'s decision.
