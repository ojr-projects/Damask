# Damask Phase 3 interim audit — S1 (null calibration) & S3 (power attenuation / lowest_irreducible_order)

Auditor: read-only external statistical audit, commit `906443a` (main). No repo files edited. Scratch scripts: `/tmp/claude-1000/s/873360028418/scratchpad/lev.py`, `/tmp/claude-1000/s/873360028418/scratchpad/bj.py`.

## Findings

### F1 `[CRITICAL] [BLOCKING]` Block-jackknife p-values use a Normal reference, so they are anti-conservative at Holm-scale thresholds. The S1 JSON shows this, but the PASS gate and the key findings leave it out.
- **Code:** `src/damask/calibration.py:323-326`. `z_cal = (obs-exp)/sqrt(var_emp)` is converted with `_norm_two_sided_p` (erfc). There is no t_{B-1} reference, Satterthwaite df or minimum-block guard (`types.py:655` only requires `max_blocks >= 2`).
- **S1 evidence** (`section_1b_markov_1_to_5.by_strand_mode.*.markov_*.matched_markov_prior.empirical_fwer_global_holm_block_jackknife`): the 40-block BJ global Holm FWER is **0.84, 0.44, 0.36, 0.32, 0.20** (single strand, m=1..5) and **0.40, 0.16, 0.24, 0.28, 0.08** (both strands). The nominal-variance FWER on the same data is 0.00–0.12. Per-order BJ `frac_lt_05` is 0.050–0.067, consistently above 0.05. The driver gates only on BJ λ_GC (`run_s01:897-898`), which is a median statistic and cannot see tail inflation. The BJ FWER is absent from the key findings and from VALIDATION_SUMMARY.md.
- **Independent reproduction** (i.i.d. null, 30 reps, per-mask Holm): with 40 blocks × 5 kb, r=5 FWER is 2/30 nominal, **10/30 BJ-Normal** and 3/30 BJ with a t_{39} reference. With 4 blocks × 50 kb, FWER is **30/30, 30/30, 28/30** (r=5, 4, 3) with BJ-Normal and 0/30, 5/30, 1/30 with t_3.
- **Tail arithmetic at |z|=5:** Normal 5.7e-7; t_91 (E. coli ≈ 92 × 50 kb blocks) 2.8e-6, about 5× higher; t_255 1.1e-6, about 2× higher.
- **Why it matters:** VALIDATION_SUMMARY.md:107 locks `block_jackknife` (50 kb) as the default, and the narrative says the jackknife "neutralizes" repeat and overlap variance. Small or medium corpora (fewer than ~100 blocks) get invalid FWER. This needs cross-checking against S6.
- **Fix:** use a t_{B_eff-1} reference (B_eff = `effective_blocks`). Enforce or warn on a minimum number of blocks. Add BJ FWER to the S1 gate and report it.

### F2 `[MAJOR] [BLOCKING]` The S1 PASS thresholds are 2.4–3.2× nominal and the design is underpowered, so the plan criterion "empirical FWER ≤ nominal" is not actually tested.
- **Gates** (`run_s01:893-912`): i.i.d. FWER ≤ 0.14, Markov ≤ 0.16, exact-skew ≤ 0.15, palindromic T2b ≤ 0.12, all at α = 0.05. With n=25, a cell with a true FWER of 0.10 passes the ≤ 4/25 gate with probability 0.90 (0.68 if the true FWER is 0.15). With n=40 and a true FWER of 0.10, the pass probability is also 0.90.
- **Single cells:** 3/25 = 0.12 is not individually significant (binomial P(X≥3) = 0.13). The thresholds look like MC slack, but they are not documented as such.
- **Pooled tallies:**
  - Matched-Markov global FWER 10/250 = 0.040 (p = 0.81). OK.
  - Native E3 on valid masks 9/200 = 0.045. OK.
  - **Exact-leverage skewed i.i.d. 24/320 = 0.075, one-sided binomial p = 0.033** — borderline anti-conservative. r=2 `frac_lt_05` is 0.072 (gc30) and 0.0625 (gc70). The naive comparator shows the same r=2/3 excess. Because the exact leverage equals the closed form here (F4), the excess is not a leverage effect; it needs investigation (finite-sample or overlap) with more reps.
- **Fix:** report a pooled Clopper–Pearson upper bound per section, increase reps (≥200 for FWER claims), and gate on "upper 95% CI bound ≤ ~0.08" or similar, stated explicitly.

### F3 `[MAJOR] [WORDING]` "Clean null calibration across Markov backgrounds" rests on an **oracle** prior. The default E3 explainer fails outright when the background Markov order exceeds E3's order.
- **Oracle prior:** the matched prior is `exact_markov_marginal_for_mask(m, pi_m, t_m)`, built from the **true generating chain** (`run_s01:297-300, 339-340`). This checks the test statistic given a correct prior. It does not test a procedure a user can run.
- **E3:** the realistic E3 path is exercised only on masks where its order is sufficient: gapped r ≥ m+1, contiguous r ≥ m+2 (`run_s01:311-316`). There it is fine: pooled 9/200, per-order λ_GC 0.81–1.24.
- **Markov-5 at r=5 under E3:** rejection rate **1.00 in both strand modes**, word λ_GC **23.8 / 25.1**, 69% of words with p < 0.05 (`native_e3_order_excess_m5_on_r5`). This is "expected" by construction, but it means calibration with the default explainer requires background dependence order < r−1 (contiguous) or < r (gapped). Real genomes have long-range dependence.
- **Fix:** reword to: "calibrated under the true prior, and under E3 whenever the background Markov order ≤ min(r−1, span−2). Higher-order backgrounds produce massive excess (λ_GC ≈ 24)." Add an estimated-matched-order-prior arm (for example E3 with the order forced to m), which is the deployable analogue.

### F4 `[MAJOR] [WORDING]` The S1C "exact vs naive leverage" comparison uses a straw man, so it does not show that the null-space machinery is necessary.
- **Exact equals closed form on i.i.d. tables:** for any i.i.d. product table, the exact Haberman leverage equals the closed form ∏_j(1−p_{a_j}). Verified with `stats.build_null_space_fisher` at p = (.35,.15,.15,.35), r=2..5: max |lev − ∏(1−p)| ≤ 7.2e-16. The naive comparator is the **uniform** constant (3/4)^r (`run_s01:534-537`). S1C therefore shows that the uniform constant is wrong on skewed composition. It does not show that the SVD/kernel construction is needed, because a one-line product formula would give identical results on every S1C table.
- **Where naive actually fails:** at r=2 and 3, naive is no worse than exact (r=2 FWER: naive 0.05/0.025 vs exact 0.10/0.075). Overall naive λ_GC is 0.90–1.02. The failure is stratum-level (rare-base λ_GC 1.63–2.09, abundant 0.45–0.75) and shows up in FWER only at r ≥ 4 (0.12–0.28).
- **Wording:** "naive approximations break down badly" is accurate only at r ≥ 4 and against the uniform constant.
- **Fix:** add arms where exact leverage differs from the product formula (Markov or E3 priors, structural zeros, blanked or peeled cells, CMH strata) and compare against ∏(1−p) as well. Reword the claim to say what was actually tested.

### F5 `[MAJOR] [BLOCKING]` S3 recovers the "lowest irreducible order" in 0 of 5 single-word plants. The gate that passes this is tautological.
- **Results:** moderate-SNR cases give `lowest_irreducible_order` = **2, 2, 3, 3** for targets 3, 3, 4, 4. The high-SNR case gives 2 for a target of 3 (`lowest_irreducible_order_recovery.planted_single_word_cases`).
- **The design predicted the opposite:** the driver's own comment (`run_s03:400-404`) says moderate SNR leaves sub-words below Holm, so lio == r.
- **Tautological gate** (`run_s03:480-489`): it accepts `2 <= lio <= target` whenever any lower-order rejection exists. By construction lio ≤ target (`pipeline.py:471-482`), so the gate reduces to "target detected".
- **Only the parity constructs recover the order:** recovery (4/4) happens only in `_generate_pure_interaction_corpus`, whose lower margins are exactly uniform by construction.
- **Interpretation:** for a single planted word, the sub-words are genuinely enriched (z²_{r−1} ≈ z²_r/3), so lio < r is the correct output of the annotation as defined. The annotation reports the lowest *rejected sub-word* order, not the generating order. The plan criterion is therefore not met as written, and the key-finding wording ("faithfully credited lower-order sub-words") turns a failed prediction into a pass.
- **Replication:** each case is a single seed with no replicates.
- **Fix:** either redefine and reword (lio is descriptive and not an estimator of the generating order), or report recovery rates across replicates and SNR. Remove the tautological gate and correct the design comment.

### F6 `[MAJOR] [WORDING]` S3's "power tracks λ²E(3/4)^r closely" claim is gated against the wrong reference, diluted by saturated cells, and hides a systematic r=2 discrepancy.
- **Reference:** the gate (`run_s03:466-497`) uses `ratio_g2_1_minus1_over_ncp_exact`. The comparator is the **same test applied to the noise-free planted table**, not the λ²E(3/4)^r law. The quadratic-law ratio (`ratio_g2_1_minus1_over_ncp_quad`) is never gated. Its median over cells with NCP ≥ 10 is **1.14**, and at r=2 it ranges **1.10–1.53**.
- **Exact tables:** G²/(λ²E(3/4)^r) = 1.033–1.170. The relative excess is linear in λ (≈0.42λ at r=2, ≈0.22λ at r=5) and extrapolates to 1.00 at λ→0. The law is therefore correct to leading order and conservative at finite λ.
- **Empirical r=2:** (E[G²]−1)/NCP_exact averages **1.22** (contiguous 1.205, gapped 1.242), δ̂/λ = 1.04–1.18, and r=2 power error reaches up to 0.20. [inference] The overwrite-based renewal planter probably adds flanking-base structure at r=2, so the generator does not realize the nominal λ there.
- **Power-error dilution:** 37 of 72 cells are saturated (empirical and predicted power ≥ 0.99), which deflates the mean |error| of 0.025. Over unsaturated cells, mean |error| is **0.051** (exact) / **0.067** (quadratic), max **0.20**. At α = 1.3e-7, unsaturated mean |error| is 0.055, max 0.27.
- **MC precision:** MC standard errors of the mean G² ratios are about 3–6% per cell (n = 20–30), which is adequate for ratios but not for power.
- **Fair statement:** "λ²E(3/4)^r is a leading-order, conservative approximation. It under-predicts G² by 3–17% in exact tables and by 10–50% at r=2 under sequence planting. Exact-table NCP predicts power within ~0.05 on average (max 0.2–0.27)."
- **Additional gap:** the law assumes uniform composition. Power guidance for skewed genomes needs λ²E·∏(1−p_{a_j}). S3 tested only uniform i.i.d. backgrounds.

### F7 `[MINOR] [WORDING]` Palindromic results: some variance and tail excess is not gated, and naive "breakdown" is even-r only.
- **Variance and tails:** at r=2 (masks 0,1 and 0,2), T1 `var_g2_over_2df` is **1.30 / 1.25**. [inference] The SE is about 0.18 for χ²_6 with n=120, so this is about 1.5 SE. `rej_rate_05` is 0.083 / 0.075. Only the mean ratio is gated (`run_s01:906`).
- **Naive comparator:** odd-r unhalved-3^r rejection is only 0.075–0.083. The driver restricts the "naive fails" gate to even r (`run_s01:873-877`). "Break down badly" holds for even r (0.21–0.29) and for the variance ratio (1.77–3.45).
- **Fix:** gate the variance ratio and the rejection rate, and state the even/odd asymmetry.

### F8 `[MINOR] [BLOCKING-lite]` Both-strand Markov at r=2 with the oracle prior is inflated.
- **Evidence:** `both.markov_1` r=2: T1 g2/df **1.297**, about +3.6 SE (50 T1 values, d_+=6), word λ_GC 1.187, frac p<.05 0.096, order-Holm FWER 0.12. `both.markov_4` r=2: T1 1.194, frac 0.072.
- **Single-strand counterparts are fine** (0.93–1.07).
- **Possible cause:** [inference] overlap dependence is not absorbed when r ≤ m+1, combined with strand-orbit doubling.
- **Why it doesn't flip PASS:** the r=2 BJ λ_GC window is 0.75–1.30 and is lenient. With n=25 the evidence is weak, but there is a pattern.
- **Fix:** rerun with ≥200 reps for both-strand r=2 and r=3 at m ≥ r−1.

### F9 `[MINOR] [WORDING]` The plan asks for QQ plots, but S1 provides only five quantiles plus λ_GC.
- `sandbox/VALIDATION_SUMMARY.md` and `sandbox/results/` contain no plots.
- λ_GC is a median statistic and is insensitive to the 1e-5 tail that matters for Holm.
- **Fix:** add tail-focused diagnostics, for example observed vs expected count of p < 1e-3 and 1e-4 pooled across reps.

### F10 `[NOTE]`
- **T2a vs T2b λ_GC:** they are identical for r=2,3 (0.876 / 1.082). This is consistent with LR ≈ score at E ≈ 10⁴ per cell, not a copy bug. They differ at r=4,5.
- **S3 "O(λ³)" wording:** correct for the absolute G² error. The relative error is O(λ).
- **S3 δ̂/λ = 1.0000 on exact tables:** tautological, since the exact tilted table's u-term is λ. This is fine as a unit check but is not evidence of estimator accuracy on data.

## Verified correct
- **Palindromic df:** the d_+(r) formula. I derived trace(τ on C^{⊗r}) = (−1)^r·3^{⌊r/2⌋}, giving d_+ = (3^r + (−1)^r 3^{⌊r/2⌋})/2 = 6, 12, 45, 117. This matches `masks.palindromic_sym_df` and the JSON `df_d_plus`. The naive unhalved mean ratios (1.33/1.46 at r=2, 0.84–0.90 at r=3) match the theoretical 2d_+/3^r.
- **Variance formula:** `build_null_space_fisher` computes diag B_+(B_+ᵀM⁻¹B_+)⁻¹B_+ᵀ with support restriction via ker(B[S_0]). This is the correct Haberman residual covariance identity. The palindromic ×2 matches Σ_aa + Σ_{a,rc(a)}.
- **Exact leverage on i.i.d. tables:** exact Haberman leverage equals ∏(1−p_{a_j}) to machine precision.
- **Null generators:**
  - Stationary initial state (`synth._compute_stationary_markov`, `_sample_initial_states`).
  - Strand-symmetric chain built by symmetrizing the (m+1)-mer joint, with de Bruijn flow and RC errors asserted < 1e-13.
  - Exact transfer-matrix marginal over gaps.
  - The E3 valid-mask rule matches m_E3 = min(r−1, span−2).
  - No leakage: per-rep seeds are distinct and the chain is fixed per m.
- **i.i.d. baseline is clean:** λ_GC 0.944–1.038, global Holm FWER 1/30 and 0/30, T1 g2/df 0.976–1.022.
- **Pooled matched-Markov and valid-E3 FWER** (0.040 / 0.045) are consistent with the nominal 0.05.
- **Summary matches the JSONs:** every number in VALIDATION_SUMMARY.md lines 11, 13 and 25–41 matches the JSON `key_findings` verbatim, and the status strings match.

## Narrative claim verdict
"Exact geometry and null calibration work as derived … naive approximations break down badly, whereas exact null-space Haberman leverage and palindromic orbit symmetry restore clean null calibration across both i.i.d. and Markov backgrounds."
- **Palindromic:** supported (d_+ and halving correct; naive fails at even r).
- **Leverage:** the leverage values are correct, but the "exact null-space" machinery is not shown to be necessary (F4).
- **Markov:** overstated. Calibration holds only under the oracle prior, or under E3 within its order limit. The default explainer fails at λ_GC ≈ 24 beyond that limit (F3).
- **Skewed-composition exact FWER:** borderline, 0.075 pooled (F2).
- **Block-jackknife calibration:** anti-conservative and unreported (F1).

## Files inspected
- `sandbox/run_s01_null_calibration.py` (full)
- `sandbox/run_s03_power_attenuation.py` (full)
- `sandbox/results/s01_null_calibration.json`
- `sandbox/results/s03_power_attenuation.json`
- `sandbox/VALIDATION_SUMMARY.md` (lines 1–49, 95–110)
- `docs/IMPLEMENTATION_PLAN.md` (lines 190–217)
- `src/damask/stats.py` (`build_null_space_fisher`, lines 233–328)
- `src/damask/calibration.py` (lines 76–78, 105–155, 180–336)
- `src/damask/pipeline.py` (`annotate_lowest_irreducible_order` lines 464–524, `run_background_scan` signature and calibration branches)
- `src/damask/synth.py` (grep: stationary init, `generate_markov`, `plant_word` signature)
- `src/damask/types.py` (lines 610–660)

## Not inspected
- `src/damask/ipf.py`, `priors.py`, `fibre.py`, `counting.py`, `masks.py` (beyond use via the library), `multiplicity.py`, `contrasts.py`, `src/cpp/*`
- `synth.plant_word` body (the r=2 generator-bias hypothesis is therefore [inference])
- `stats._build_effective_basis`, `score_words_t2b`, `test_word_t2a` bodies
- `sandbox/summarize_validation.py`, the other S-drivers, `tests/`, `docs/REVIEW_LOG.md`, the proposal
- I did not run pytest.
