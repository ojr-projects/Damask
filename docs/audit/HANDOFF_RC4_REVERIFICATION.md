# Damask `v0.1.0-rc4` Full External Re-Verification Handoff

- **Release candidate tag:** `v0.1.0-rc4`
- **Final code commit (stamped in all 10 JSONs):** `afa2448`
- **Regenerated results commit:** `d7ed720`
- **Base commit (prior handoff & O.J.R. waiver):** `71b71d9`
- **Internal fresh-context audit (`Gemini Neon (High)`):** Pass 15 (`PASS WITH MINOR NOTES`, 0 `[CRITICAL]`, 0 `[IMPORTANT]`, 3 `[MINOR]`), logged in [`../REVIEW_LOG.md`](../REVIEW_LOG.md).

## 1. Provenance & Test Gate

- **Code-before-results discipline:** Final code commit `afa2448` was committed and pushed **before** regenerating any JSON or summary.
- **Dirty-tree stamp (`DMK-D13` follow-up):** All 10 `sandbox/results/*.json` pass strict RFC-8259 parsing and carry `"git_commit": "afa2448"` and `"git_dirty": false`.
- **Grouping thresholds untouched:** `1.05x`, `min_member_z=1.50`, and `min_member_z_jk=1.50` were not modified.
- **Test suite:**
  - `OMP_NUM_THREADS=4 .venv/bin/pytest -q tests` → **`429 passed, 31 warnings`**
  - `OMP_NUM_THREADS=1 .venv/bin/pytest -q tests` → **`429 passed, 31 warnings`**

## 2. Steers Covered in `v0.1.0-rc4`

| ID | Severity | Change | Verified Evidence |
|---|---|---|---|
| `DMK-S1` | `[WAIVED — O.J.R.]` | Waiver covers naming of **weak two-letter-degenerate motifs** only (2026-12-23); FP control and strong/single naming remain active. Note: rc3's `CACG+CATG_4` (`5/60`) compared against rc2's rate at `3/seq` (`36/200`) rather than `4/seq` (`11/200`). | See new-rule 400-run table below (`sandbox/eval_dmk_s1_naming_table.py`, seed base `84000`, `0` contradictions, `any_diff_p<0.01=False`). |
| `DMK-S17` | `[BLOCKING]` | Removed 2-vs-2 propagation from `rejected` in `pipeline.py`; added separate `alias_group_rejected` bool column (`WordTestResult`, `WordScanTable`, `BackgroundScanResult`, `explore()`, CLI `json`/`tsv`/`parquet`); documented `alias_group_z`/`p` as descriptive (no FWER adjustment); updated `README.md` with exact mask/lead wording and new-rule table. | `rejected == (isfinite(p_adj) & (p_adj <= alpha_word))` verified across `holm`, `bh`, `tarone`, with/without JK, `joint_fwer_split=(0.75, 0.25)`, plus oracle-fail test. |
| `DMK-S20` | `[WORDING]` | Documented dinucleotide leak (`134/1600` masks, `140/1600` words vs `76/1600`, `78/1600` random) and `generate_dinucleotide_shuffle` control in `README.md` and `scan_trend` docstring (`C5` test statistic untouched). | Unit test verifies exact per-sequence covariate, label, strata, endpoint, and dinucleotide preservation. |
| `DMK-D13` follow-up | `[BLOCKING]` | Added `current_git_dirty()` in `sandbox/val_common.py` (tracks modified & untracked `src/`, `CMakeLists.txt`, `pyproject.toml`, `scripts/`, `sandbox/*.py`; excludes `sandbox/results/` and summaries; returns `None` off-git), wired into `save_result_json()` and `bench_incumbents.py`. | All 10 JSONs carry `"git_commit": "afa2448"` and `"git_dirty": false`; unit tests cover clean, modified, untracked, excluded, and off-git cases. |

## 3. Regenerated Own-`p_adj` 400-Run Naming Table (`sandbox/results/dmk_s1_naming_table.json`)

Default `scan_background` (`E2`, `gc_block_jackknife`, `holm`, `alpha=0.05`, `peel_alpha=1e-4`), 100 × 2 kb, 400 runs/row, fresh seeds (base `84000`), `n_padj_contradictions = 0` on every row. Compared against Opus's rc3 own-`p_adj` reference column (same design, same rate):

| Planted (per word, per seq) | Any rejection | Wrong words only (95% CP CI) | Opus new-rule ref | 2-sided `p_diff` |
|---|---:|---:|---:|---:|
| `TAG`+`TCG` (3) | 183/400 | 104/400 `[0.218, 0.306]` | 93/400 | 0.367 |
| `TAG`+`TCG` (4) | 293/400 | 82/400 `[0.166, 0.248]` | 103/400 | 0.078 |
| `CACG`+`CATG` (3) | 275/400 | 159/400 `[0.349, 0.447]` | 140/400 | 0.165 |
| `CACG`+`CATG` (4) | 381/400 | 112/400 `[0.237, 0.327]` | 118/400 | 0.639 |
| `TAG`+`TCG` (6) | 397/400 | 24/400 `[0.039, 0.088]` | 11/400 | 0.025 |
| `CACG`+`CATG` (6) | 400/400 | 7/400 `[0.007, 0.036]` | 9/400 | 0.614 |
| `TAG`+`TCG` (8) | 400/400 | 2/400 `[0.001, 0.018]` | 0/400 | 0.157 |
| `CACG`+`CATG` (8) | 400/400 | 1/400 `[0.000, 0.014]` | 0/400 | 0.317 |
| `TAG` alone (4) | 346/400 | 10/400 `[0.012, 0.045]` | 8/400 | 0.634 |
| `CACG` alone (4) | 388/400 | 4/400 `[0.003, 0.025]` | 6/400 | 0.524 |

## 4. Verbatim Regenerated Suite Results & Changes vs `v0.1.0-rc3` (`e25215f`)

- **`validate_nulls.json`:** **`PASS`** (`24/24`, `26.7 s`) — unchanged vs rc3.
- **`validate_power_and_regimes.json`:** **`PASS`** (`8/8`, `4.3 s`, `X1` `95/105 = 0.9048`, `subtype` `35/35 = 1.0`) — unchanged vs rc3.
- **`validate_real_data.json`:** **`FAIL`** (`31.2 s`, solely on *N. meningitidis* DUS `core_top10=False`, `~27–42%` chance rate noted):
  - `ecoli_max_span12_bench`: `28.85 s`, `125` masks, **`1660` rej** *(was `2140` with rc3 propagation)*
  - `hinf_uss_enrichment`: `PASS`, **`103` rej** *(was `107`)*, `core_top10=True`
  - `nmen_dus_enrichment`: **`FAIL`**, **`104` rej** *(was `106`)*, `core_top10=False`
  - `max_selex_cacgtg`: `PASS`, `43` rej, `ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz` — unchanged vs rc3.
- **`cs01`–`cs05`:** `cs01` `COMPLETED`, `cs02` `COMPLETED` (`79` one-per-family rej), `cs03` `PASS` (`e5` `2/80`, `e6` `10/200`), `cs05` `COMPLETED` — unchanged vs rc3.
  - **`cs04` (`PASS`):** `ecoli` `diffuse f1=0.196` **`rej=100`** *(was `101`)*, `hinf` `diffuse f1=0.207` **`rej=103`** *(was `107`)*, `nmen` `diffuse f1=0.216` **`rej=104`** *(was `106`)*, `MAX` `concentrated f1=0.661 rej=43`.
- **`bench_incumbents.json`:** **`FAIL`** (`598.36 s`, solely on *N. meningitidis* DUS `core_top10=False`; `B1`–`B4` unchanged; `B5b` *H. inf* `103` rej, *N. men* `104` rej).

## 5. Full External Re-Verification Requested

Please perform the **full** external check at tag **`v0.1.0-rc4`**:
1. `DMK-S3` (effective block count on uneven contigs)
2. `DMK-S5` (`C5` purine-shift null with base-shuffle centering)
3. `DMK-S6` (`C6`/`C7` small-$n$ tie tolerance and fail-closed rule)
4. `DMK-S10` (matched `ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz` control)
5. `DMK-S17` (`rejected` strictly follows own `p_adj`, `alias_group_rejected` separate, descriptive `alias_group_z`/`p`)
6. `DMK-S20` (dinucleotide leak disclosure & `generate_dinucleotide_shuffle` control)
7. `DMK-D13` (`git_commit` + `git_dirty: false` provenance across all 10 JSONs; honest DUS `FAIL`)
8. Non-CMH `T2a` jackknife fix (`776e3e0`)
9. Full null panel
10. Note `DMK-S1` as `[WAIVED — O.J.R.]` with the regenerated own-`p_adj` table above.

> **Control gate (`CG1`–`CG6`) & Stage `M1`:** remain closed until `v0.1.0-rc4` clears external re-verification and O.J.R. approves the `CG5`(b) binomial rule (and invokes `/swarm` before `M1`).
