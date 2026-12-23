# Damask — `v0.1.0-rc2` Remediation Summary & External Re-Verification Handoff

> **Target Tag:** `v0.1.0-rc2` (supersedes `v0.1.0-rc1` `0c67360`).
> **Source Audit:** [`FEATURE_COMPLETE_EXTERNAL_AUDIT.md`](FEATURE_COMPLETE_EXTERNAL_AUDIT.md) (Pass 3 by 6× Claude Opus 5.6, verdict `CONDITIONAL GO`: 17 `[BLOCKING]`, 11 `[WORDING]`).
> **Status Ledger:** [`AUDIT_LOG.md`](AUDIT_LOG.md).

---

## 1. Summary of Remediation Waves

| Wave | Steers Resolved | Key Changes |
|---|---|---|
| **Wave A** (`a5932eb`) | `[DMK-S1]`, `[DMK-S2]`, `[DMK-S8]`, `[DMK-D6]` | Added `unpeeled_delta_hat`/`unpeeled_z_score` on `WordScanTable`. Implemented pre-peel 2-vs-2 degenerate tie-line grouping (`1.05 * max|z_i|`, `3*r` multiplicity-adjusted group p-value) and preserved finite estimates + shared 1-df p-value on collinear alias groups (`calibration.py`, `stats.py`). Exported permutation mask p-values in `ContrastScanResult.mask_results`; deleted contrast `bh_q`, `top_phys_z`, and `top_phys_p_adj`. Added `"untested"` to `RegimeLabel`; simplified active labels to `"concentrated"` / `"diffuse"`, placing quantitative metrics first in `decomposition.tsv`. |
| **Wave B** (`d451354`) | `[DMK-S3]`–`[DMK-S7]`, `[DMK-S9]`, `[DMK-S11]`–`[DMK-S16]`, signed `C7` | Added `_resolve_block_and_gc_sizes` auto-scaling and fail-closed `n_blk < 4` (`NaN` + warning + `insufficient_blocks`). Removed `E1` from `scan_background()` and calibrated CLI `damask background`. Defaulted `gc_window_bp=1_000`; made `r=2` contrasts descriptive by default (`allow_r2_inference=False`); defaulted `auto_gc_strata=True` in `permutation_trend_c5`; added `generate_within_seq_base_shuffle_surrogate`. Switched `_within_sequence_rademacher_core` to uncentered raw score flips and signed `C7` `word_obs_t` (`+t` = fwd, `-t` = rev-comp). Applied per-cell `min(exp) < min_expected_cell` to mask omnibus tests. Added `cluster_ids`, `dedup_mode="auto"` (exact `<= 25 bp`), and `>50%` drop guard in `lsgkm_two_sample_test`; auto-pooled short-read `generate_local_block_markov_surrogate`; warned on pairwise `C3` when `n_pairs/(n_perm+1) > alpha`; inherited `ScanConfig.strand_mode=None -> corpus.strand_mode`; deprecated unused contrast `max_peel`; tracked `n_ipf_nonconverged`; Holm-adjusted `p_min_effect`; aligned CLI defaults. |
| **Wave C** | `[DMK-S9]`, `[DMK-S10]`, `[DMK-D1]`–`[DMK-D5]`, `[DMK-D10]`, `[DMK-D11]` | Fixed `ZeroCycle` matcher in `validate_real_data.py` & `run_cs04_triad_and_spikein.py`. Updated `B2a` (GC-normalised `findMotifs.pl`, GC-matched arm, `n_fast=100`, Wilson 95% CIs), `B3` (exact dedup `lsgkm` on MAX: `AUC=0.922`), `B4` (bidirectional `STREME`: `bg>fg CCATBNYB E=2.7e-35`), `B5b` (post-`DMK-S1` honest *E. coli* report). Added within-read base-shuffled controls across `CS1`–`CS5`, `uATG` confounding + filtered control in `CS1` (retracted RNA base-pairing), one-per-family check in `CS2`, and column-permuted PWM control in `CS5` (retracted unpermuted 5′SS claim). Relabelled exploratory runs `"COMPLETED"`. Clarified USS/DUS raw count ratios. |
| **Wave D** | `[DMK-D7]`, `[DMK-D8]`, `[DMK-D9]`, `[DMK-D12]` | Updated `docs/LITERATURE_INDEX.md` (`O1`/`O2`/`O4`/`O5` narrowed, `O3`/`O6` dropped, `O7` merged into `O5`, refs `[10]`, `[30]`, `[40]`, `[42]`, `[43]` fixed). Updated `README.md` (exact `E3` order `min(r-1, span-2)`, dispersed repeats/duplicates warning, `[DMK-S11]`/`[DMK-S12]`, `E1` excluded from calibrated scan, 2-label decomposition). Fixed `max_span=12` timing typo (`15.3 s`) in `HANDOFF_FEATURE_COMPLETE_AUDIT.md`. |
| **Wave E** | Verification & Pass 11 | Full `pytest -q tests` at `OMP_NUM_THREADS=4` and `OMP_NUM_THREADS=1`, multi-seed oracle-fail sweep, fresh-context `Gemini Neon (High)` independent audit (Pass 11), `REVIEW_LOG.md` & `AUDIT_LOG.md` updated, tagged `v0.1.0-rc2`. |

---

## 2. Key Re-Verification Numbers

- **`[DMK-S1]` 2-vs-2 tie-peeling:** `TAG` `(0 wrong-only, 100/100 detected, 0 grouped)`, `TAG+TCG` mod `(0, 100/100, 100 grouped)`, `TAG+TCG` str `(0, 100/100, 100 grouped)`, `CACG+CATG` `(0, 100/100, 100 grouped)`; `T2a_alias_group` null FP at `peel_alpha=1e-2` = `2/200 (1.0%)`; *E. coli* `CCAG` unpeeled `z = +48.80` (finite `p = 5.14e-24` in default GC scan, `T2b_aliased`).
- **`[DMK-S3]` Short corpora:** 45 kb 7–12 bp tandem repeats FP = `3/60 (5.0%)`; pure 7–12 bp tandem FP = `3/60 (5.0%)`; 75 kb `ACGT` power = `40/40 (100%)`; 1 kb single sequence fails closed (`insufficient_blocks`, all `NaN`, warned).
- **`[DMK-S5]` `r=3` GC islands:** 0.5–2 kb alternating 25%/75% GC islands at default `gc_window_bp=1_000` gave `1/40 (2.5%)`.
- **`[DMK-S6]` + signed `C7`:** `3×3 kb` FP = `5/100 (5.0%)`; `1×20 kb + 30×400 nt` FP = `3/100 (3.0%)`; `ACG` fwd-planted `t = +4.39` vs `CGT` fwd-planted `t = -4.39` (post sign-convention `[+1, -1]`).
- **`[DMK-S7]` `r=5` GC=0.20:** `0/20` non-null cards (all `"untested"`).
- **`[DMK-S14]` short-read Markov-2 pooled:** `0/60 (0%)` false `r=2` hits.
- **`[DMK-S9]` / `B3` MAX `lsgkm`:** `AUC = 0.922`, `dropped = 0`.
- **`[DMK-S10]` MAX cycle-0:** `ZeroCycle_TAGCGA20NCG_0_0_ERR195858.fastq.gz`.
- **`[DMK-D1]` `B4` `CS1` bidirectional `STREME`:** `fg>bg` `sig=0`; `bg>fg` `sig=1` (`CCATBNYB`, `E = 2.70e-35`).
- **`[DMK-D2]` `B2a`:** `damask_gc_stratified_c1 (r=3)` `5/100`; `homer_findmotifs` (`p<=1e-10`) `0/12`; `B2a-matched` `damask` `9/100`, `lsgkm` `5/100` (`AUC=0.494`).
- **`[DMK-D3]` `CS1`:** `uATG` prevalence `98.4%` low vs `25.4%` high; `uATG`-filtered `r=4` `0` rej, `d=4,5` `0/2`; base-shuffled ctrl `0` rej.
- **`[DMK-D4]` `CS5`:** 5′SS `obs r3 G2=137.5` vs `colperm=132.7` (`5` rej); 3′SS `obs r3 G2=161.1` vs `colperm=61.0` (`0` rej); both base-shuffled ctrl `0` rej.

---

## 3. Re-Verification Checklist for External Auditor

1. Confirm all 17 `[BLOCKING]` steers (`[DMK-S1]`–`[DMK-S10]`, `[DMK-D1]`–`[DMK-D7]`) are resolved with no regressions.
2. Confirm `v0.1.0-rc2` clears `GO` for Stage **M1** (after `/swarm` `M1b` calibration audit).
3. Remember: never open `local_maxent_models/maxent.py`, never modify external datasets, maintain Corduroy (`../weft-phase`) nucleosome exclusion.
