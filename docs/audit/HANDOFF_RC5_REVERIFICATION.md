# Damask `v0.1.0-rc5` Targeted Re-Verification Handoff

- **Release candidate tag:** `v0.1.0-rc5`
- **Final code commit (stamped in all 10 JSONs):** `85aa07f` (initial `rc5` commit `0ebea7c`, Pass 17 fix commit `85aa07f`)
- **Regenerated results commit:** `3eed1ff`
- **Compiled kernel SHA-256 (`DMK-D15`):** `8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0`
- **Base commit (`RC4_REVERIFICATION_OPUS56.md`):** `330bb98` (prior `v0.1.0-rc4`: tag `15a9f1e`, code `afa2448`, results `d7ed720`)
- **Internal fresh-context audit (`Gemini Neon (High)`):** Pass 17 (`0ebea7c`/`d3fe967` `NEEDS FIXES` → fixed in `85aa07f`/`3eed1ff` → **`PASS`**), logged in [`../REVIEW_LOG.md`](../REVIEW_LOG.md).

## 1. Provenance, Scope & Test Gate

- **Code-before-results discipline:** Final code commit `85aa07f` was committed and pushed **before** regenerating any JSON or summary.
- **Strict RFC-8259 & provenance (`DMK-D15`):** All 10 `sandbox/results/*.json` pass strict RFC-8259 parsing (rejecting `NaN`/`Infinity`) and carry `"git_commit": "85aa07f"`, `"git_dirty": false`, and `"kernel_sha256": "8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0"`.
- **Scope:** Fixed only what `RC4_REVERIFICATION_OPUS56.md` §4 listed. Changed no other statistic and tuned no threshold beyond `_LEVERAGE_GUARD = 1e-3`. Documented limits (`DMK-S24`, `DMK-S27`) were not altered statistically. `signature-mode` branch was not merged or modified. Control gate (`CG1`–`CG6`) was not run. `DMK-S1` remains `[WAIVED — O.J.R.]` (no new steers waived).
- **Test suite:**
  - `OMP_NUM_THREADS=4 .venv/bin/pytest -q tests` → **`439 passed, 42 warnings`**
  - `OMP_NUM_THREADS=1 .venv/bin/pytest -q tests` → **`439 passed, 42 warnings`**
  - `tests/test_audit_rc5.py` → **`10 passed`**

## 2. Steers Addressed in `v0.1.0-rc5`

| ID | Severity | Commit(s) | Change & Evidence |
|---|---|---|---|
| `DMK-S21` | `[BLOCKING]` | `0ebea7c`, `85aa07f`, `3eed1ff` | Raised `_LEVERAGE_GUARD` from `1e-10` → `1e-3` in `calibration.py` & `stats.py`, added matching `lev_s > _LEVERAGE_GUARD` in CMH `stratified_cmh_core`. Failed closed (`NaN` mask, word, and alias stats + mask-naming `UserWarning`) on non-converged IPF across initial fit, `max_ev <= 0.0`, alias peel, single-word peel, post-peel `T2a` upgrade, CMH peel (incl. `alias_group_z`/`p`), and `rao_scott_scale_t1` / `pipeline.py` guards. Verified in §3 below and `test_dmk_s21_peel_step_nonconvergence_fails_closed`. |
| `DMK-S22` | `[BLOCKING]` | `0ebea7c`, `85aa07f` | `C6` and `C7` exclude `r = 2` masks (`NaN` + warning) by default via direct API, `pipeline.scan_within_sequence`, and CLI `damask within`, with `allow_r2_inference` / `--allow-r2` opt-in. `r >= 3` results are bit-for-bit unchanged. Corrected `within_sequence_strand_c7` & `within_sequence_bins_c6` docstrings, `README.md` Quick Start (`--orders 3,4`), and `README.md` `C6`/`C7` bullet. |
| `DMK-S23` | `[WORDING]` | `0ebea7c` | Collinear alias pairs (`T2a_aliased`/`T2b_aliased`) now share the **larger** (`max`, not `min`) finite p-value across `calibration.py`, `stats.py`, and `pipeline.py`; `README.md` updated to state pairs share one conservative p-value. |
| `DMK-S24` | `[WORDING]` | `0ebea7c` | Docs only (`scan_trend` docstring + `README.md`): full CpG leak grows to `729/1000` masks and `914/1000` words at `1,000 × 500 nt` (`8/100` moderate; `r = 4` no leak); absence from one shuffle does not clear a hit (compare with many shuffles); mask p-values ~10% under strongly skewed covariate. |
| `DMK-S25` | `[WORDING]` | `0ebea7c` | `C6`/`C7` emit a `UserWarning` when 1–2 sequences dominate (`effective_n_units < 4.0` or `max_unit_share > 0.50`), noting reduced power and `124/1000–222/1000` repeat inflation. |
| `DMK-S26` | `[WORDING]` | `0ebea7c` | `stratified_cmh_core` warns whenever sparse GC strata are dropped, reporting the dropped count and retained sequence window `%`; `README.md` notes `<4 kb` (`r = 4`) mask p-values can reach ~16%. |
| `DMK-S27` | `[WORDING]` | `0ebea7c` | Docs only (`README.md`): both-strand `E2` requires strand-symmetric sequence; `r = 4` false word calls reach `8–10%` on 25–50% tandem repeat (`83`, `89`, `103` of `1,000`); `C1` at `r = 4` inflates with strongly skewed purine content (`236/600` masks). |
| `DMK-D15` | `[PROVENANCE]` | `0ebea7c`, `3eed1ff` | Added `val_common.current_kernel_sha256()`, stamped in all 10 JSONs (`8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0`). Disclosed MAX HT-SELEX cycle in each driver: **`validate_real_data` = cycle 3** (`MAX_TGACCT20NGA_Y_3_ERR195307.fastq.gz`), **`cs04` = cycle 3** (`MAX_TGACCT20NGA_Y_3_ERR195307.fastq.gz`), **`bench_incumbents` B3 = cycle 4** (`MAX_TGACCT20NGA_Y_4_ERR195308.fastq.gz`). |
| `DMK-S28` | `[TESTS]` | `0ebea7c`, `85aa07f` | Added `tests/test_audit_rc5.py` (10 tests) covering `DMK-S21` (initial & peel-step non-convergence, Rao–Scott guard, CMH `alias_group_z/p`, tandem repeat check), `DMK-S22`, `DMK-S23`, `DMK-S25`, `DMK-S26`, `DMK-D15`, peeled 2-vs-2 own-p, `block_jackknife`, `explore()`, and `joint_fwer_split=(0.75, 0.25)`. |

## 3. `DMK-S21` Acceptance Results & Real-Data Untested Counts

### 3.1 Repeat-only tandem acceptance (1,000 reps each, `20 × 2 kb`, default `scan_background`, `E2`, `single`)

| Sequence | Order | Rejected `obs ≈ exp` (within 0.1%) | Any-rejection runs | Non-converged runs |
|---|---|---:|---:|---:|
| All 20-nt tandem repeats | `r = 3` | **`0/1000`** (`0` words) | `9/1000` | `902/1000` |
| All 20-nt tandem repeats | `r = 4` | **`0/1000`** (`0` words) | `0/1000` | `1000/1000` |
| All 10-nt tandem repeats | `r = 3` | **`0/1000`** (`0` words) | `2/1000` | `959/1000` |
| All 10-nt tandem repeats | `r = 4` | **`0/1000`** (`0` words) | `0/1000` | `1000/1000` |

### 3.2 Planted power check (100 reps each, `100 × 2 kb`, default `scan_background`, `E2`, `single`)

| Planted motif (rate/seq) | Target hits | Any-rejection runs |
|---|---:|---:|
| `TAG` (`rate = 4`) | `80/100` | `83/100` |
| `TAG` (`rate = 6`) | `100/100` | `100/100` |
| `ACGT` (`rate = 4`) | `100/100` | `100/100` |
| `ACGT` (`rate = 6`) | `100/100` | `100/100` |

### 3.3 Real-data untested count comparison (`_LEVERAGE_GUARD = 1e-10` vs `1e-3`, plus `n_ipf_nonconverged`)

| Corpus & scan | Masks | Words | `n_ipf_nonconverged` | `rc4` (`1e-10`) `m_nan / w_nan / w_ni / rej` | `rc5` (`1e-3`) `m_nan / w_nan / w_ni / rej` | Delta |
|---|---:|---:|---:|---|---|---|
| *E. coli* `max_span=12`, `orders=(3,4)` | `125` | `23,080` | `0` | `0 / 14 / 14 / 1660` | `0 / 14 / 14 / 1660` | **`+0 / +0 / +0 / +0`** |
| *E. coli* `r = 4` | `1` | `136` | `0` | `0 / 1 / 1 / 100` | `0 / 1 / 1 / 100` | **`+0 / +0 / +0 / +0`** |
| *H. influenzae* `r = 4` | `1` | `136` | `0` | `0 / 0 / 0 / 103` | `0 / 0 / 0 / 103` | **`+0 / +0 / +0 / +0`** |
| *N. meningitidis* `r = 4` | `1` | `136` | `0` | `0 / 0 / 0 / 104` | `0 / 0 / 0 / 104` | **`+0 / +0 / +0 / +0`** |

Zero masks and zero words became untested on any real genome.

## 4. Complete Diff of Regenerated Results vs `v0.1.0-rc4` (`d7ed720`)

Across all 10 regenerated JSONs at `85aa07f` (committed at `3eed1ff`), **zero statistical or numeric outputs changed** (ignoring wall-clock timing and provenance stamps `git_commit`, `git_dirty`, `kernel_sha256`, `timestamp_utc`, `platform`, `omp_num_threads`):

- `cs01_utr5_mpra.json` (`COMPLETED`): **0 non-volatile diffs**
- `cs02_vaishnav_mpra.json` (`COMPLETED`): **0 non-volatile diffs**
- `cs03_c10_surrogates_e5_e6.json` (`PASS`): **0 non-volatile diffs**
- `cs05_splice_sites.json` (`COMPLETED`): **0 non-volatile diffs**
- `dmk_s1_naming_table.json` (`PASS`): **0 non-volatile diffs**
- `validate_nulls.json` (`PASS`): **0 non-volatile diffs**
- `validate_power_and_regimes.json` (`PASS`): **0 non-volatile diffs**
- `cs04_triad_and_spikein.json` (`PASS`): added `bg_file`, `fg_file`, `max_selex_cycle: 3`, and cycle/filename text in `key_findings[3]` only (metrics identical: `ecoli f1=0.196 rej=100`, `hinf f1=0.207 rej=103`, `nmen f1=0.216 rej=104`, `MAX f1=0.661 rej=43`).
- `validate_real_data.json` (`FAIL` — unchanged *N. men* DUS `core_top10=False`): added `max_selex_cycle: 3` and cycle/filename text in `key_findings[5]`, plus wall-clock time `28.85 s → 29.37 s` in `key_findings[2]` (counts identical: `125` masks, `1660` rej, `hinf 103`, `nmen 104`, `MAX 43`).
- `bench_incumbents.json` (`FAIL` — unchanged *N. men* DUS `core_top10=False`): added `max_selex_cycle: 4` in `tasks.B3.datasets.max_selex` plus `mean_elapsed_sec` runtime variation only.

## 5. Targeted Re-Check Requested

Per `RC4_REVERIFICATION_OPUS56.md` §1, only the changed items need re-checking:
1. `DMK-S21` (`_LEVERAGE_GUARD = 1e-3`, CMH `lev_s` check, non-converged IPF fail-closed `NaN` + warning across initial, alias peel, single-word peel, post-peel `T2a` upgrade, `max_ev <= 0.0`, CMH peel, and `rao_scott_scale_t1` / `pipeline.py` guards).
2. `DMK-S22` (`C6`/`C7` default `r = 2` exclusion across API and CLI + `--allow-r2` opt-in + docstrings/README).
3. `DMK-S23`–`DMK-S28` and `DMK-D15` wording, warnings, `kernel_sha256`, MAX cycle disclosure, and `tests/test_audit_rc5.py`.

> **Control gate (`CG1`–`CG6`), `signature-mode`, and Stage `M1`:** remain closed/separate pending targeted `v0.1.0-rc5` clearance and O.J.R.'s decision.
