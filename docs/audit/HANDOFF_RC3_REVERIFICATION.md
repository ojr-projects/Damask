# Damask `v0.1.0-rc3` External Re-Verification Handoff

- **Release candidate tag:** `v0.1.0-rc3`
- **Final code commit (stamped in all 9 JSONs):** `776e3e0`
- **Regenerated results commit:** `e25215f`
- **Remediation chain from `v0.1.0-rc2` (`1ee1f52`):** `793ce6a` → `66bd624` → `b14c893` → `d139af0` → `776e3e0` → `e25215f`
- **Prior external report:** [`RC2_REVERIFICATION_OPUS56.md`](RC2_REVERIFICATION_OPUS56.md) (verdict: `CONDITIONAL GO`, 7 `[BLOCKING]` + 5 `[WORDING]`)
- **Internal fresh-context audits (`Gemini Neon (High)`):** Pass 13 (`66bd624` → `b14c893`) & Pass 14 (`d139af0` → `776e3e0`), logged in [`../REVIEW_LOG.md`](../REVIEW_LOG.md).

## 1. Provenance & Test Gate

- **Code-before-results discipline:** Final code commit `776e3e0` was committed and pushed **before** running any validation, case-study, or benchmark script.
- **Strict RFC-8259 & SHA check:** All 9 `sandbox/results/*.json` pass strict RFC-8259 parsing (`NaN`/`Infinity` rejected) and carry `"git_commit": "776e3e0"`.
- **Test suite:**
  - `OMP_NUM_THREADS=4 .venv/bin/pytest -q tests` → **`425 passed, 31 warnings`**
  - `OMP_NUM_THREADS=1 .venv/bin/pytest -q tests` → **`425 passed, 31 warnings`**
- **Pass 14 non-CMH `block_jackknife` `10–50 bp` tandem repeat null (`20 × 2 kb`, `n=40` each, `alpha=0.05`):**
  - `period=10bp`: `1/40 (2.5%)` *(was `9/40 = 22.5%` before `776e3e0`)*
  - `period=20bp`: `3/40 (7.5%)`
  - `period=25bp`: `2/40 (5.0%)`
  - `period=50bp`: `1/40 (2.5%)`
  - Total: **`7/160 (4.4%)`** *(was `29/160 = 18.1%`)*

## 2. Summary of the 12 `RC2_REVERIFICATION_OPUS56.md` Items

| ID | Severity | Change | Key Verified Result |
|---|---|---|---|
| `DMK-S1` (§3.1) | `[BLOCKING]` | Exact `1-vs-1 vs 2-vs-2` (`1.05x`) gate + `min_member_z=1.50` / `min_member_z_jk=1.50` + post-peel 2-vs-2 annotation & rejection propagation; non-CMH JK alias calibration + score-consistent `T2a` `p`-value | `TAG+TCG_4` wrong-only: `7/60` *(was `26/200`)*; `CACG+CATG_4`: `5/60` *(was `36/200`)*; `TAG+TCG_8`: `1/100`; `CACG+CATG_8`: `1/100`; `10–50 bp` tandem null: `7/160` |
| `DMK-S3` (§3.2) | `[BLOCKING]` | Kish effective block count `B_eff = 1 / sum(w_b^2)` in `_resolve_block_and_gc_sizes`, `stratified_cmh_core`, and non-CMH `block_jackknife` | `45kb+7x300`, `100kb+8x1kb`, `45kb+10x4.5kb`, `3x49kb+6x300`, `200kb+6x2kb`: all `30/30` *(were `0/60`, `2/60`)*; `B_eff < 4` fails closed (`NaN` + warning) |
| `DMK-S5` (§3.3) | `[BLOCKING]` | Exact analytic hypergeometric per-sequence base-shuffle expectation (`_seq_hypergeom_shuffle_expectations`, forward and RC evaluated separately in `both` mode) subtracted inside `permutation_trend_c5` | `pur_5pct_exp_1000_single`: `4/100` mask, `5/100` word; `pur_20pt_unif_200_single`: `6/100` / `6/100` *(Pass 13 `n=200`: `15/200` / `10/200`)*; `pur_20pt_unif_200_both`: `3/100` / `9/100` *(were `48–51/200` masks)* |
| `DMK-S6` (§3.4) | `[BLOCKING]` | `alpha=0.05` plumbed through Rademacher core / `C6` / `C7` / CLI; relative tie tolerance `1e-9` (+ `1e-12` abs) on `mask_p_marginal`, `word_p_adj`, `mask_p_adj`; fail-closed `NaN` + warning when `2^-(n-1) > alpha` | `2×20 kb`, `3×3 kb`, `4×5 kb`: all `0/100` (`NaN` + warning); `6×3 kb`: `C7_mask=6/100`, `C7_word=1/100`, `C6_word=3/100` |
| `DMK-S10` (§3.5) | `[BLOCKING]` | Exact `ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz` matcher + `TGACCT20NGA`/`CTCF` assertions | `validate_real_data.json` & `cs04_triad_and_spikein.json` both match `ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz` (`43` rej, `concentrated f1=0.661`) |
| `DMK-S17` | `[BLOCKING]` | Per-word `z_score`/`p_value`/`g2_1`/`z_jk`/`p_jk` never overwritten; group stats exported in `alias_group_z`/`alias_group_p`; individual departure gate (`|z_mod|>=1.50`, `|z_jk|>=1.50` + matching signs) | *E. coli* `436` grouped rows: `min|own_z|=1.568`, `max_diff=1.44e-8`; `zero.py` unpeeled `0/160`; `BackgroundScanResult` & `README.md` document rejection propagation |
| `DMK-D13` | `[BLOCKING]` | Full regeneration of all 9 JSONs & 3 summaries at final code commit `776e3e0` | `9/9` JSONs match `"git_commit": "776e3e0"`, strict RFC-8259; honest `FAIL` reported on *N. meningitidis* DUS |
| `DMK-S12` | `[WORDING]` | Exact audited `E3` `0.5` pseudocount bias figure in `README.md` | States `82/200` false positives on short near-deterministic chains |
| `DMK-D10` | `[WORDING]` | Top-10 core check chance rate surfaced in scripts & summaries | States `~27–42%` chance pass rate in `VALIDATION_SUMMARY.md` & `BENCHMARK_SUMMARY.md` |
| `DMK-S18` | `[WORDING]` | Multi-degenerate equivalence caveat in `README.md` | States `TWW` `119/200` and 3-of-4 `TAG`/`TCG`/`TGG` `98/100` |
| `DMK-S19` | `[WORDING]` | Rename uncalibrated CLI column | `contrasts.{tsv,parquet,json}` exports `rung3_p_nominal` |
| `DMK-D14` | `[WORDING]` | Label fail-closed, `CS1`, `B1`/`B2a`/`B2b`, and runtime wording | `f_peel_star_1 < 0.50` + non-finite `p_res_cal` → `("uncalibrated", "none")`; `B2a` Wilson 95% CIs; `homer2 (direct, un-normalised)`; `E. coli` `max_span=12` `29.187 s` (`~29.2 s` in `README.md`) |

## 3. Verbatim Regenerated Suite Results (`git_commit = "776e3e0"`, commit `e25215f`)

- **`validate_nulls.json`:** **`PASS`** (`24/24`, `27.1 s`, `OMP=4`)
  - `gcrep_oracle_explore=119/120`, `gcrep_r3_scan_background=7/120`
  - `beta_gc_mismatch_unstratified=78/100`, `beta_gc_mismatch_stratified=6/100`
  - `unaligned_isochores_r2_descriptive=0/80`, `unaligned_isochores_r3_gc_bj=3/80`
- **`validate_power_and_regimes.json`:** **`PASS`** (`8/8`, `4.3 s`, `OMP=4`)
  - `s9_joint_max_t_null=0/25`, `s9_joint_max_t_power=25/25`
  - `p4_b1_gc_cmh_focal=8/8`, `p4_b1_e4_focal=8/8`
  - `x1_four_label_accuracy=0.9048` (`95/105`), `x1_pre_peel_subtype_accuracy=1.0` (`35/35`)
- **`validate_real_data.json`:** **`FAIL`** (`31.5 s`, `OMP=4`) — *solely on `nmen_dus_enrichment` (`core_top10=False`, `~27–42%` chance rate)*
  - `ecoli_ctag_caag_alias`: `PASS` (`T2a_alias_group`, `ccag_unpeeled_z=68.4001`)
  - `ecoli_markov2_neg_ctrl`: `PASS` (`n_rejected=0`)
  - `ecoli_max_span12_bench`: `PASS` (`elapsed_sec=29.187`, `n_masks=125`, `n_words=23080`, `n_rejected=2140`)
  - `hinf_uss_enrichment`: `PASS` (`obs=1545`, `mk2_exp=19`, `fold=81.3158`, `scan_n_rejected=107`, `core_top10=True`)
  - `nmen_dus_enrichment`: **`FAIL`** (`obs=1915`, `mk2_exp=6`, `fold=319.1667`, `scan_n_rejected=106`, `core_top10=False`)
  - `max_selex_cacgtg`: `PASS` (`bg_file=ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz`, `n_rejected=43`, `top=['CACG', 'ACGT', 'CGCG', 'CGTA', 'CGCA', 'CGTC']`)
- **`cs01_utr5_mpra.json`:** `COMPLETED` (`9.4 s`; `245504` UTRs, disc/conf/shuf `r>=3` `rej=0`, direct-count uATG `98.4%` vs `25.4%`, filtered `n=96/grp` `r=4 rej=0`, `lsgkm AUC=0.914`)
- **`cs02_vaishnav_mpra.json`:** `COMPLETED` (`8.3 s`; `71103` promoters, disc `200`, conf `190`, shuf `0`, one-per-family `n=3289` `rej=79`, `lsgkm AUC=0.995`)
- **`cs03_c10_surrogates_e5_e6.json`:** **`PASS`** (`16.5 s`; `e5` `2/80 = 0.025`, `e6` `10/200 = 0.050`)
- **`cs04_triad_and_spikein.json`:** **`PASS`** (`1.9 s`; `ecoli`: `diffuse f1=0.196 rej=101`, `hinf`: `diffuse f1=0.207 rej=107`, `nmen`: `diffuse f1=0.216 rej=106`, `MAX`: `concentrated f1=0.661 rej=43`)
- **`cs05_splice_sites.json`:** `COMPLETED` (`1.6 s`; 5'SS disc `8`, conf `3`, colperm `5`; 3'SS disc `7`, conf `6`, colperm `0`)
- **`bench_incumbents.json`:** **`FAIL`** (`604.47 s`, `OMP=4`) — *solely on `nmen_dus_enrichment` (`core_top10=False`)*
  - `B1` (`PASS`, `20.11 s`): `damask_c1` null `0.000`, planted `1.000`, `ACNG` `1.000`
  - `B2a` (`COMPLETED`): `damask_gc_stratified_c1` `5/100 = 0.050 [0.022, 0.112]`; `B2a-matched` `9/100 = 0.090 [0.048, 0.162]`; `B2b` (`PASS`): `0/10`
  - `B3` (`PASS`, `70.26 s`): `MAX` `concentrated f1=0.632 rej=277` (`lsgkm AUC=0.922, dropped=0`); `CTCF` `diffuse f1=0.153 rej=303` (`lsgkm AUC=0.924, dropped=0`)
  - `B4` (`COMPLETED`, `26.75 s`): `CS1` `rej=0`, `STREME` bidir `fg>bg sig=0 / bg>fg sig=1`; `CS2` `rej=148`
  - `B5` (`FAIL`, `1.43 s`): `B5a` `0/20` vs `E2 oracle 20/20`; `B5b` *E. coli* `CTAG z=-46.46, CAAG z=-48.88, rej=65` vs `rmes 129`; *H. inf* `core_top10=True, rej=107`; *N. men* **`FAIL`** (`core_top10=False, rej=106` vs `rmes 118`)

## 4. Scope of Re-Verification Requested

Re-verify only the 7 blocking items (`DMK-S1` §3.1, `DMK-S3` §3.2, `DMK-S5` §3.3, `DMK-S6` §3.4, `DMK-S10` §3.5, `DMK-S17`, `DMK-D13`), the Pass 14 `T2a` non-CMH `block_jackknife` fix (`776e3e0`), and the null panel at tag `v0.1.0-rc3`.

> **Known separate item:** `src/damask/regions.py` and `tests/test_regions.py` were outside the 28 steers of Pass 3 and were audited separately in internal **Pass 10** (`REVIEW_LOG.md`). Stage **M1** remains closed until external re-verification clears `GO` and O.J.R. invokes `/swarm` per `AGENTS.md` §4.
