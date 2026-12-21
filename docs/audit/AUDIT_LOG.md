# Damask External Model Audit Log (`docs/audit/AUDIT_LOG.md`)

> Canonical ledger for external model audits ([`docs/GOVERNANCE.md`](GOVERNANCE.md) §2.2), including the **Full External Model Audit at Feature Completeness** (technical accuracy & statistical correctness) and `M1b` / `M0.1` editorial calibration steers.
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
| — (Design review, advisory) | 2026-12-21 | Second external review of diffuse contrast outcomes proposal v0.1 ([`DIFFUSE_OUTCOMES_REVIEW_FABLE.md`](DIFFUSE_OUTCOMES_REVIEW_FABLE.md)); proposal only, no library code audited | `f9e5e0a` (repo at `2aee1a1`) | Claude Fable 5.2 | 0 (advisory `DC-F1..F11`, not promoted) | 0 (advisory `DC-A1..A9`) | 0 | `REVISE BEFORE PHASE-4 LOCK` — promotion to `[DMK-*]` pending O.J.R. |
| — | — | — | — | — | 0 | 0 | 0 | *(Feature-complete §2.2 external audit still pending.)* |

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
