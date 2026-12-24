# Damask Implementation Plan (`docs/IMPLEMENTATION_PLAN.md` — v1.6)

> *Drafted 2026-12-21 from [`source_data/sparse_kmer_lattice_tests_proposal.md`](../source_data/sparse_kmer_lattice_tests_proposal.md) and [`source_data/sparse_kmer_claim_checks.py`](../source_data/sparse_kmer_claim_checks.py).*
> ***v1.1 revision (2026-12-21):** Incorporates all `4 [CRITICAL]`, `8 [IMPORTANT]`, and `5 [MINOR]` findings and the 8-item Phase-0 contract checklist from Carbon's independent review ([`docs/archive/PLAN_REVIEW_CARBON.md`](archive/PLAN_REVIEW_CARBON.md), verdict: `APPROVE WITH REVISIONS`).*
> ***v1.2 revision (2026-12-21):** Adds **§1.4 Hardware Architecture & Early-Optimization Proviso** — pulls the C++20/OpenMP/`nanobind` scaffold into **Phase 0** and the three hot kernels (`count_kernels`, `ipf_kernels`, `fibre_kernels`) directly into **Phase 1** alongside compact pure-NumPy reference oracles (`< 1e-10` parity).*
> ***v1.3 revision (2026-12-21):** Locks **Phase 3 validated defaults** (post-`S1`–`S11`, Opus interim audit `79ab1da`, and Carbon Pass 5 `2aee1a1`, **`349/349`** bare pytest at `OMP=4` & `OMP=1`) and specifies **Phase 4** in full parallel-swarm detail, integrating [`docs/archive/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`](archive/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md) (`v0.2`), **Gemini Carbon's** review ([`docs/archive/DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md`](archive/DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md)), and **Claude Fable 5.2's** review & §3 Order of Work ([`docs/audit/DIFFUSE_OUTCOMES_REVIEW_FABLE.md`](audit/DIFFUSE_OUTCOMES_REVIEW_FABLE.md)). *Only work directly conflicting with **`Corduroy`** (`../weft-phase`: ~10.3-bp rotational/translational nucleosome phasing, `S2_nucleosome_map.bed` dyad overlays, and multi-turn helical-period curvature `> max_span=12`) is excluded; short-range (`<= 12 bp`) A-tract/DNA-shape effects and `CS2` yeast Rung-1/2 `poly(dA:dT)` accessibility context are permitted.*
> ***v1.4 revision (2026-12-22):** Integrates **Claude Opus 5.6's Phase 3 + 4A audit & simplification** ([`docs/audit/PHASE4A_OPUS56_AUDIT.md`](audit/PHASE4A_OPUS56_AUDIT.md), commits `dd1f805`–`47694db`): deleted `C2`, `exact_e1`, Meinshausen/`order_holm`, tie guards, PCG, and unused diagnostics; merged one `stratified_cmh_core` (with studentized Rademacher wild bootstrap for `nu >= 16` resolving `P4-B22`) and one-pass `K >= 2` `permutation_max_t_c1` (obs in col 0, `sqrt(c_BF)` word scaling); added the clean 3-call public API (`scan_background` default `gc_block_jackknife`, `scan_contrast` default `max_t`, `explore` labeled `nominal_uncalibrated`) + exploratory `bh_q`; replaced `decomposition.py` (`2,290 -> ~690` lines) with the `X1` four-label tree, post-peel stratified residual callback (`P4-B1`), SW-majority `G8` (`P4-B13`), corrected `N_phys/c` `epsilon_rms` (`P4-B14`), fail-closed gates (`P4-B15`/`B16`), and flag-only diffuse indicator (`P4-B17`); repaired `surrogates.py` (`P4-B19`/`B20`/`B21`, S3 codon MCMC `20_000`, `group_duplicates=True`); consolidated 11 sandbox drivers into 3 (`validate_nulls.py`, `validate_power_and_regimes.py`, `validate_real_data.py` + `val_common.py`, all **PASS 34/34**); rebuilt multi-seed end-to-end `tests/test_p4_diffuse_oracle_fail.py` (**5/5 `SEED_OFFSET`s**, **`375/375`** bare pytest at `OMP=4` & `OMP=1`). **Phase 4B (`C3`–`C10`, `CS1`–`CS5`) remains paused pending Pass-7 Carbon sign-off.*
> ***v1.5 revision (2026-12-23):** Records completion of the **Feature-Complete External Audit** of `v0.1.0-rc1` ([`docs/audit/FEATURE_COMPLETE_EXTERNAL_AUDIT.md`](audit/FEATURE_COMPLETE_EXTERNAL_AUDIT.md), verdict **`CONDITIONAL GO`**, 17 blocking steers), consolidates the two-model 40-dataset triage & Waves 1–3 execution plan into [`docs/DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md) (moving superseded planning/triage docs to `docs/archive/`), and marks Manuscript Stage **`M0`** as **`DONE / SKIPPED (SUPERSEDED)`** in [`manuscript/M0_RESCOPE.md`](../manuscript/M0_RESCOPE.md).*
> ***v1.6 revision (2026-12-24):** Records external clearance of `v0.1.0-rc5` scan/contrast statistics (`92d0c9c`, plus `DMK-S28` tests in `c43f2ba`), logs the first external audit of `signature-mode` ([`docs/audit/SIGNATURE_MODE_AUDIT_OPUS56.md`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md), `DMK-S29`–`DMK-S38`), archives the retired three-wave safari plan at [`docs/archive/DATASET_SAFARI_PLAN_WAVES1_3.md`](archive/DATASET_SAFARI_PLAN_WAVES1_3.md), and aligns Phase 5 / Stage `M1` prerequisites with O.J.R.'s approved reduced signatures-first programme in [`docs/DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md) and [`docs/SAFARI_SIGNATURE_REVIEW.md`](SAFARI_SIGNATURE_REVIEW.md).*
> *All substantial new legs require a **fresh-context review agent** pass logged in [`docs/REVIEW_LOG.md`](REVIEW_LOG.md), and feature completeness requires a **full external model audit** logged in [`docs/audit/AUDIT_LOG.md`](audit/AUDIT_LOG.md) before Manuscript Stage `M1` ([`docs/GOVERNANCE.md`](GOVERNANCE.md) §2).*

---

## 1. Proposal Review & Verified Mathematical Baseline

### 1.1 Verified Algebraic Claim Checks (Appendix A)
`source_data/sparse_kmer_claim_checks.py` was executed with `/home/oliver/code/HGSSE/.venv/bin/python` (NumPy 2.5.5) on 2026-12-21 (exit code 0) and matched Appendix A of `source_data/sparse_kmer_lattice_tests_proposal.md` verbatim:

| Check | Result verified locally | Matches Appendix A |
|---|---|---|
| **A. Alphabet-collapse leak** ($4^3$ CpG-like pairwise only) | Full $4^3$ `max |u_S| = 0.0`; collapsed $2^3$ log-ORs: `(A,T,A) = -0.0101` ($N=3.75\times 10^7$), `(C,G,A) = +0.0276` ($1.39\times 10^7$), `(A,C,G) = +0.0276` ($1.39\times 10^7$), `(C,C,G) = -0.0000` ($\infty$) | Yes |
| **B. Gap shadows** (random Markov chains) | Order-2 on `{1,2,4}`: $G^2/\text{win} = 0.03289$ (contiguous `{1,2,3}`: `0.39927`); order-1 on `{1,3,5}`: `max|u_S| = 7.77e-16`; order-1 on `{1,3}`: $G^2/\text{win} = 0.13993$ | Yes |
| **C. Prior-initialised IPF** | `max|u_S(m) - u_S(q)| = 6.70e-14`; margins matched to `2.78e-17` | Yes |
| **D. Single-word spike** ($\lambda=0.2, E=2000$) | $r=2..5$: $G^2_1 = 48.80, 36.22, 26.77, 19.81$; $2^r$ Wald $z^2 = 49.43, 36.42, 26.83, 19.83$; $\lambda^2 E(3/4)^r = 45.00, 33.75, 25.31, 18.98$; $d/G^2_1 = 0.536, 0.389, 0.284, 0.208$; $r=5$ mean rel. residual by Hamming distance: `{0: 0.0423, 1: -0.0162, 2: 0.0055, 3: -0.0018, 4: 0.0006, 5: -0.0002}` | Yes |

### 1.2 Unified Statistical Architecture
Every core test in Damask is one mathematical object—the **I-projection** of a prior $q$ onto the polytope of distributions matching all $(r-1)$-order sub-mask margins of a mask $S$:

$$\tilde m^{\,q} = \arg\min_m \mathrm{KL}(m \,\|\, q) \quad \text{s.t.} \quad m_{S\setminus\{i\}} = n_{S\setminus\{i\}} \ \forall i \in S, \qquad u_S(\tilde m^{\,q}) = u_S(q).$$

- **Uniform $q$ (`E2`):** Classical no-$r$-way-interaction background test.
- **Markov-marginalised $q$ (`E3`):** Removes contiguous gap shadows using Markov order $m = \min(r-1,\ \mathrm{span}(S)-2)$.
- **Reference corpus $q$ (`C2`):** One-sample contrast against a large background corpus.
- **Extra lattice coordinate (`C1`, `C3`):** Stack $K$ corpora into $X_S \times L$ (order $r+1$); testing homogeneity of $u_S$ across $L$ is the identical no-top-interaction model.
- **Secondary collapsed $2^r$ / $2^r \times 2$ (`E1`):** Exact 1D fibre test for sparse cells, fast screening, and strictly valid Tarone pruning (exact on single-strand and asymmetric masks; see §1.3 #6 for palindromic double-strand tables).
- **Gap-stratified (`E4`):** Stratify on all unobserved gap bases inside the span and combine scores (Cochran–Mantel–Haenszel form), capped at `e4_max_span = 8` via contiguous $L_{\mathrm{span}}$-mer reshape (Phase 2).

### 1.3 Seven Critical Mathematical, Numerical & Memory Safeguards (v1.1)
1. **IPF convergence, boundary/face zeros & dual log-potentials (`[CRITICAL-3]`, `[IMPORTANT-1]`):**
   - Never use a blind fixed iteration count or unfloored relative iterate change (which stalls on cells converging geometrically/algebraically to zero). Converge primarily on relative margin error $\max_i \|m_{S\setminus\{i\}} - n_{S\setminus\{i\}}\|_\infty \le \mathrm{tol} \cdot \max(1,\ N/4^{r-1})$ paired with scale-floored iterate change $\max_x |m_x^{(t+1)} - m_x^{(t)}| / \max(m_x^{(t)},\ \mathrm{tol} \cdot N/4^r) \le \mathrm{tol}$ (`tol=1e-10`). Classify cells with $\tilde m_x \le \epsilon_{\mathrm{zero}}$ (e.g., $10^{-11} N/4^r$) after margin convergence as `has_boundary_zeros = True` and include them in $S_0$ below.
   - Maintain cumulative log-scaling potentials $\alpha_i(x_{-i})$ inside `ipf.py` (applying `mask` only when summing active denominators, with log-domain updates when margins are extreme) and expose `extrapolated_expected` ($\tilde m_{\mathrm{extrap}}(x) = q(x)\exp(\sum_i \alpha_i(x_{-i}))$) and `log_potentials` in `IPFResult`. Because primal IPF zeros blanked cells, `extrapolated_expected` is mandatory to compute exact $\hat\delta_a = \log(n_a / \tilde m_1^{(-a)}(a))$ at all peel depths (`peel_step >= 2`), under palindromic orbit blanking $O(a)$, and for gauge-invariant `C1`/`C3` contrasts.
   - When $n_a = 0$ or blanking cell $a$ yields a zero sub-margin ($G^2_1$ remains finite while unconstrained MLE $\hat\delta_a = \pm\infty$, `se_delta = inf`), flag `delta_is_boundary = True` and supply a Haldane–Anscombe (`+0.5`) regularised or signed-score fallback so minimum-effect testing (`min_effect_delta0`) never yields `NaN`.
   - Generalise `ipf()` with optional `margins: Sequence[tuple[int, ...]] | None = None` (defaulting to all $(d-1)$-subsets) so `contrasts.py` Rungs 1–3 share one solver, and warm-start blanked $\mathcal{M}_1$ IPF from `init = m0` (`3–6` iterations vs `~40`).
2. **Exact Haberman leverage under zero/blanked cells (`[CRITICAL-2]`):**
   - On strictly positive unblanked tables, $W = \operatorname{diag}(\tilde m)$ gives exact $1 - h_a = \tilde m_a^{-1} [B (B^\top W^{-1} B)^{-1} B^\top]_{aa}$ ($B = C^{\otimes r}$, $C^\top C = I_3$, $C^\top \mathbf{1} = 0$, verified against primal GLM to `6.7e-16`).
   - Under zero or blanked cells $S_0 = \{x : \neg\text{mask}_x \lor \tilde m_x \le \epsilon_{\mathrm{zero}}\}$ and $S_+ = \Sigma^r \setminus S_0$, **NEVER** naively slice `B[S_+, :]` (which leaves rank too high and produces large leverage errors, e.g. `0.163` at $r=3$). Instead, compute an orthonormal basis $N_0 \in \mathbb{R}^{3^r \times d_{\mathrm{eff}}}$ for $\ker(B[S_0, :])$ via SVD, set $\tilde B_+ = B[S_+, :] N_0$, and compute:
     $$\Sigma_+ = \tilde B_+ (\tilde B_+^\top W_+^{-1} \tilde B_+)^{-1} \tilde B_+^\top, \qquad 1 - h_a = \tilde m_a^{-1} (\Sigma_+)_{aa}\quad (a \in S_+),$$
     with $d_{\mathrm{eff}} = \operatorname{ncol}(N_0) = 3^r - \operatorname{rank}(B_0)$ (or $\dim(\ker(B_0) \cap V_+)$ on double-strand palindromic tables; verified against primal `pinv` to `1.6e-15`). Guard `T2a`/peeling with $1 - h_a > 10^{-10}$ (cells with $1 - h_a = 0$ are deterministically fixed by margins).
3. **`E3` Markov prior via exact forward DP, pseudocounts & Pierce variance deflation (`[IMPORTANT-2]`):**
   - Use $m = \min(r-1,\ \mathrm{span}(S)-2)$ (contiguous $r=2 \implies m=0$ returns uniform $q$; gapped masks get $m = r-1$). Never materialise $4^{\mathrm{span}}$ or raise $T$ to naive gap powers that mis-handle overlapping $m$-mer windows: run the exact forward DP starting at $\pi_m(x_0\dots x_{m-1})$, stepping $t = m-1 \dots s_r - 1$ by multiplying $T(x_{t+1} \mid x_{t-m+1\dots t})$ and summing out axis $(t-m+1)$ iff $(t-m+1) \notin S$, then summing out remaining non-$S$ tail axes (`<= 2 MB` at $r=5, m=4$).
   - Default to `prior_pseudocount: float = 0.5` (Jeffreys/Dirichlet) in both `E3` and `C2` so $\operatorname{supp}(n) \subseteq \operatorname{supp}(q)$ holds (avoiding `G^2 = +inf`).
   - Under `strand_mode == "both"`, fit `E3` $(m+1)$-mers on both strands and symmetrise $q_S \leftarrow \frac{1}{2}(q_S + \tau q_S)$ on palindromic masks.
   - Note **Pierce (1982) in-sample variance deflation** (~15–20% lower null `mean(G^2)` when $\hat q_S$ is estimated from the same overlapping sequence); pass contiguous $(m+1)$-mer block counts to `calibration.py` so `S2` explicitly compares fixed-$\hat q$ vs leave-one-block-out $\hat q^{(-b)}$ variance scaling.
4. **`C1`/`C3` blanked-fibre equivalence & nested Rungs 1–3 (`[IMPORTANT-5]`):**
   - Blanking the entire label fibre `mask[a, :] = False` in $4^r \times K$ matches the exact $\mathrm{df} = K-1$ Poisson GLM LR test (verified to `6.0e-10` for $K=3$; mandatory for $K \ge 3$).
   - Express Rungs 1–3 via the exact same `ipf(..., margins=...)` + `mask[a, :] = False` engine:
     - **Rung 1 (window mode):** margins `{ (r,), (0,...,r-1) }` (paired with per-sequence presence $2\times 2$ Fisher exact whenever $\min_\ell N_{\mathrm{seq},\ell} \ge 20$).
     - **Rung 2 (composition-adjusted):** margins `{ (0,r), (1,r), ..., (r-1,r), (0,...,r-1) }`.
     - **Rung 3 (full lattice `C1`/`C3`):** all $r$-way margins of the $(r+1)$-way table.
   - Define `joint_delta_diff` explicitly as the gauge-invariant $\mathcal{M}_1$ log-odds contrast (matching `g2_contrast`), while optionally storing `quick_delta_diff = delta_fg - delta_bg` separately.
5. **Exact 1D fibre ($2^r$ and $2^r \times 2$) mode search, tie tolerance & Tarone safety (`[IMPORTANT-6]`):**
   - Evaluate $\log w(t) = -\sum_T \log \Gamma(n_T(t)+1)$ in log-space with strict log-concavity; find exact integer mode $t^*$ via $O(r \log(t_{\max}-t_{\min}+1))$ binary search on $\log r(t) = \sum_{s_T=-1} \log n_T(t) - \sum_{s_T=+1} \log(n_T(t)+1) \ge 0$, expanding outward until geometric remainder bounds are $< 10^{-16} \sum_{\mathrm{kept}} w(t)$.
   - Add relative tie tolerance `log_w(t) <= log_w(t_obs) + 1e-12` for minlike two-sided sums.
   - Compute `p_min_tarone` with the **identical tail rule** as `p_value` (asserting `p_min_tarone <= p_value + 1e-15`), and forbid `mid_p=True` when `tarone_mode == "exact"`.
6. **Palindromic double-strand table involution across BOTH odd and even $r$ (`[CRITICAL-1]`):**
   - Palindromic masks ($S = \bar S$, e.g., all contiguous masks `{0,1}`, `{0,1,2}`, … and symmetric gapped masks `{0,2}`, `{0,2,4}`, `{0,1,3,4}`, …) occur at **both odd and even $r$**. When `strand_mode == "both"`, $n_{\mathrm{both}}(\mathrm{rc}(x)) \equiv n_{\mathrm{both}}(x)$ deterministically, inducing $\operatorname{Cov}_{\mathrm{both}}(n_{\mathrm{both}} - \tilde m_{\mathrm{both}}) = \Sigma_{\mathrm{nom}} + \Sigma_{\mathrm{nom}} P_\tau$ even without forward-strand Chargaff parity:
     - **`T1`:** Use $G^2_{\mathrm{adj}} = \frac{1}{2} G^2(S; q)$ on $\mathrm{df} = d_+(r)$, where $d_+(r) = (3^r + 3^{r/2})/2$ (even $r$: `r=2->6`, `r=4->45`) and $(3^r - 3^{(r-1)/2})/2$ (odd $r$: `r=3->12`, `r=5->117`), or $\dim(\ker(B_0) \cap V_+)$ under zero/blanked cells. (Verified: $r=2$ i.i.d. empirical `mean=12.20, var=47.50`, matching $2\chi^2_6$ `[12, 48]` and failing $\chi^2_9$.)
     - **`T2a` & Peeling:** Always blank the **full conjugate orbit** $O(a) = \{a, \mathrm{rc}(a)\}$ (`1` cell if self-conjugate, `2` cells otherwise) and set $G^2_1 = \frac{1}{2}[G^2(\mathcal{M}_0) - G^2(\mathcal{M}_1^{O(a)})] \sim \chi^2_1$. (Single-cell blanking biases $\hat\delta_a$ by 37% on $d_H=1$ pairs like `AAT`/`ATT`!)
     - **`T2b`:** Use $(\Sigma_{\mathrm{nom}})_{aa} + (\Sigma_{\mathrm{nom}})_{a, \mathrm{rc}(a)}$ for **all** words (automatically yielding `2x` for self-conjugate words, `2/3` on `AAT`/`ATT`, `10/9` on `AC`/`GT`).
     - **`T2c`:** Halve summed orbit deviance: $d_{\mathrm{both}}(a) = \frac{1}{2}\sum_{x\in O(a)} d(x) \le G^2_1(S, a)$.
     - **`E1` / Tarone:** Exact 1D fibre + Tarone $p_{\min}$ is strictly exact on `strand_mode == "single"` and asymmetric canonical masks ($S \ne \bar S$). On palindromic double-strand tables, either collapse unique forward-strand locus indicators for $\{a \lor \mathrm{rc}(a)\}$ or restrict to asymptotic strand-corrected LR/Wald.
7. **Memory bounds & Wishart-safe Rao–Scott (`[CRITICAL-4]`):**
   - **`E4`:** Unconstrained $4^{L_{\mathrm{span}}}$ tables OOM at $w=13$ (536 MB/mask). Defer `E4` to Phase 2 `calibration.py`, counting one contiguous $L_{\mathrm{span}}$-mer table reshaped per mask, gated by `e4_max_span: int = 8` (max 512 KB).
   - **Macro-blocked `BlockCountTables` & streaming `MaxTAccumulator`:** Store `block_counts` as `int32`/`uint32` capped at `max_blocks: int = 256` balanced whole-sequence macro-blocks (`<= 1 MB` per $r=5$ mask, invariant `block_counts.sum(axis=0) == counts`). Stream sequence-label permutations **one mask at a time** from a pre-drawn `(n_seqs, n_perm)` matrix into a `MaxTAccumulator` (`< 8 MB` total RAM).
   - **Rao–Scott Wishart rank protection:** At $r=5$ ($d=243$) with $B=50$ blocks, naive plug-in Satterthwaite collapses $\widehat{\mathrm{df}}_{\mathrm{eff}}$ from `243` to `40.6`. Center block scores as $u_b - \frac{N_b}{N} u_{\mathrm{tot}}$ (factor $\frac{B}{B-1}$); use **1st-order Rao–Scott** ($\bar\lambda = \operatorname{tr}(\hat M)/d$) whenever $B - 1 < 2d$, and the unbiased Wishart U-statistic $\widehat{\operatorname{tr}(\Lambda^2)} = \frac{\nu^2}{(\nu-1)(\nu+2)}[\operatorname{tr}(\hat M^2) - \frac{1}{\nu}(\operatorname{tr}\hat M)^2]$ (with variance-floor guard) when 2nd-order Satterthwaite is requested.

### 1.4 Hardware Architecture & Early-Optimization Proviso (v1.2)
- **Why Damask is CPU-native on this workstation:**
  - **Ryzen 9 7900X** (12 Zen 4 cores / 24T, AVX-512, BMI2 `_pext_u64`, 32 KB L1d/core) delivers ~1.5–1.8 TFLOPS FP64, whereas the **RTX 4070** (Ada Lovelace, 1:64 FP64 ratio) delivers only ~0.45 TFLOPS FP64—making the CPU **3–4× faster for FP64** with zero PCIe transfer latency.
  - Every $4^r$ table ($r \le 5$) is `128 B` to `8 KB` (`16 KB` for $4^5 \times 2$ contrasts), fitting entirely inside a single Zen 4 core's 32 KB L1d cache with zero cross-thread contention.
  - Damask's inner loops (`N`-in-gap bitmasks, data-dependent IPF stopping, orbit peeling, binary-search 1D fibres, and `243 × 243` Cholesky/SVD solves) are FP64, branchy, and cache-bound; GPU histogramming also suffers atomic contention on repeat-rich or extreme AT-rich genomes (*P. falciparum*).
- **Only narrow future GPU candidate (profile-gated in Phase 4/5):** Large Westfall–Young max-T sequence-label permutation sweeps ($P = 1,000\text{–}10,000$ across $10^4\text{–}10^5$ ChIP/SELEX/MPRA reads $\times$ 561–793 masks) or multi-Gb $w \ge 14$ scans. Do **not** complicate Day 1 with CUDA unless profiling proves a genuine GPU-friendly bottleneck.
- **Low-hanging-fruit early-optimization proviso:**
  - **Phase 0** includes the full `CMakeLists.txt` + `nanobind` C++20/OpenMP build scaffold (`scripts/build.sh`, `scripts/test.sh`, `src/cpp/{core.hpp,core.cpp,bindings.cpp}`).
  - **Phase 1** builds all three compiled hot kernels directly alongside compact (~50–100 line) pure-NumPy reference oracles verified to `< 1e-10` parity:
    1. **`count_kernels`:** 2-bit sliding `uint64_t` + **BMI2 `_pext_u64`** (1 cycle/mask on Zen 4, MSB-first matching C-order `(4,)*r`) + rolling **`uint64_t`** `N`-bitmask (supports `span <= 32`) + thread-local L1 `uint32` histograms; optional contiguous $w$-mer histogram + hierarchical marginalisation tree for $w \le 12$ total counts; sparse per-sequence window lists for short-read permutations.
    2. **`ipf_kernels`:** L1-resident precomputed-stride C++20/OpenMP batched IPF with `init = m0` warm-starting (`3–6` iters), cumulative log-potentials, and `T2b` screening (`t2a_screen_z = 2.5`).
    3. **`fibre_kernels`:** Precomputed **`lgamma` lookup table** ($n \le 10^5$) + binary mode search + geometric tail cutoff in OpenMP.
    4. **Linear algebra (`stats.py` / `calibration.py`):** Cache $B = C^{\otimes r}$ once per order $r$, use BLAS/LAPACK `dsyrk`/`dpotrf` for $B^\top W^{-1} B$, and compute linearised block-jackknife variance for all $4^r$ words in one `dgemm` per mask.
  - **Standing micro-benchmark gate:** Benchmark every kernel on realistic `(w=12, k=5)` 5 Mb genome + 10k-peak ChIP workloads as it lands; profile & optimize anything exceeding `~2 s` per scan or `~30 s` per `S1`–`S11` replicate batch immediately.

---

## 2. Software Architecture & Parallel Swarm Ownership

### 2.1 Technology Stack & Strict Acyclic Module DAG
- **Package & Build:** Python $\ge 3.10$, `pyproject.toml` with `scikit-build-core` + `nanobind` (matching neighbor `HGSSE`), `numpy`, `scipy`, `pytest`, `cmake`, `ninja`, `matplotlib`; optional `pyarrow` for Parquet export. Note: ensure `.venv/bin` (where `cmake`/`ninja` live in `HGSSE/.venv`) is on `PATH` during native builds.
- **Reference-First + Compiled Hot Kernels:** Pure-NumPy/SciPy reference implementations for every module PLUS C++20 + OpenMP compiled hot kernels (`src/cpp/`) parity-tested to `< 1e-10` against the Python references. Local workstation: 24 CPU cores, ~15 GB visible WSL RAM, RTX 4070 12 GB (optional CUDA deferred until profiling justifies it).
- **Strict Acyclic Import DAG (`[MINOR-3]`, updated v1.3):**
  `types -> masks -> io -> counting -> {ipf, priors, fibre} -> stats -> {calibration, contrasts, surrogates} -> {decomposition, contrasts_ext, contrasts_meta, multiplicity} -> pipeline -> cli`
  *(Pass pre-counted contiguous `k`-mer tables from `counting` into `priors` rather than importing `counting` inside `priors`; share `NullSpaceFisher` from `stats` to `calibration`, `contrasts`, `decomposition`, and `contrasts_ext`. `surrogates` depends only on `types`/`masks`/`io`/`counting`/`priors` and sits cleanly upstream of `decomposition`, `contrasts_ext`, and `pipeline`.)*

### 2.2 Repository Layout & Exclusive Ownership Map
```text
Damask/
├── CMakeLists.txt                # Phase 0 (C++20 + OpenMP + -O3 -march=native + nanobind _core)
├── pyproject.toml                # Phase 0 (scikit-build-core + nanobind package metadata)
├── scripts/
│   ├── build.sh                  # Phase 0 (one-command Ninja dev build -> src/damask/_core*.so)
│   └── test.sh                   # Phase 0 (build + pytest runner)
├── source_data/                  # Original proposal & claim-check script (immutable reference)
├── docs/                         # GOVERNANCE, IMPLEMENTATION_PLAN, PLAN_REVIEW_CARBON, DEV_DATA_CATALOG, REVIEW_LOG, audit/, templates/
├── src/
│   ├── damask/
│   │   ├── __init__.py
│   │   ├── types.py              # Phase 0 (frozen CSR, orbit, SoA, IPF, Fisher & config contracts)
│   │   ├── masks.py              # Phase 0 (anchoring, MSB-first bitmasks, odd/even palindromic & orbits)
│   │   ├── io.py                 # Phase 1 [io-counter] (.gz, FASTA/FASTQ, CRLF, RNA U->T, soft-mask, dedup, trim)
│   │   ├── counting.py           # Phase 1 [io-counter] (NumPy oracle + C++ count_kernels dispatch)
│   │   ├── ipf.py                # Phase 1 [ipf-priors] (NumPy oracle + C++ ipf_kernels dispatch)
│   │   ├── priors.py             # Phase 1 [ipf-priors] (E2 uniform, E3 forward-DP Markov, C2 ref, pseudocounts)
│   │   ├── fibre.py              # Phase 1 [fibre-exact] (NumPy oracle + C++ fibre_kernels dispatch)
│   │   ├── stats.py              # Phase 1 [stats-peel] (cached B, BLAS dsyrk/dpotrf, NullSpaceFisher, T1/T2, peeling)
│   │   ├── synth.py              # Phase 1 [synth-gen] (nulls, planted words, CpG/codon, GC mix, repeats, S9 contrast)
│   │   ├── calibration.py        # Phase 2 [calibration] (single-dgemm jackknife, t_{df_t}, Wishart-safe RS, GC/E4 CMH, Q_CMH, min-effect)
│   │   ├── multiplicity.py       # Phase 2 [multiplicity] (Holm, BH, Tarone, Meinshausen, WY max-T, MultiplicitySummary)
│   │   ├── contrasts.py          # Phase 2 [contrasts-core] (C1/C2, nested Rungs 1-3, sparse perm MaxT, g2_mask_z)
│   │   ├── surrogates.py         # Phase 4A [surrogates-ctrl] (local-block Markov-m, dinuc/codon-junction shuffles, spike-in, split-sample)
│   │   ├── decomposition.py      # Phase 4A [decomp-core] (tau-WH, f*_peel, N_eff_wh, rank-1 peakedness, G8, post-peel Rao, 8-leaf card)
│   │   ├── contrasts_ext.py      # Phase 4B [contrasts-ext] (C3 K-class, C4 CMH matched, C5 covariate, C6 landmark, C7 strand, C9 rounds, C10)
│   │   ├── contrasts_meta.py     # Phase 4B [contrasts-meta] (C8 multi-genome random-effects meta-analysis + phylo correlation)
│   │   ├── pipeline.py           # Phase 3/4A (background & contrast orchestrator, lowest_irreducible_order, diffuse card + suppression)
│   │   └── cli.py                # Phase 5 (CLI & Arrow/Parquet/TSV export)
│   └── cpp/                      # C++20 + OpenMP via nanobind
│       ├── core.hpp              # Phase 0 (CPU feature detection & shared helpers)
│       ├── core.cpp              # Phase 0 (core_info & smoke_count_valid)
│       ├── bindings.cpp          # Phase 0 (nanobind module entry; coordinator wires Phase 1 bind_* hooks)
│       ├── count_kernels.hpp/cpp # Phase 1 [io-counter] (BMI2 _pext_u64, N-bitmask, w-mer tree, sparse reads)
│       ├── ipf_kernels.hpp/cpp   # Phase 1 [ipf-priors] (L1 batched IPF, log-potentials, warm-start)
│       └── fibre_kernels.hpp/cpp # Phase 1 [fibre-exact] (lgamma LUT, binary mode search, Tarone p_min)
├── bench/                        # Phase 2 [contrasts-core] (realistic 5 Mb genome + 10k ChIP benchmarks)
├── tests/                        # Unit, parity, edge-case, verifier-owned parity & oracle-fail suites (incl. P4A 18-test suite & P4B)
└── sandbox/                      # Phase 3 S1–S11 validation + Phase 4B repaired case studies CS1–CS5 + summaries
```

### 2.3 Frozen Phase-0 Data Contracts (`src/damask/types.py` — Complete 8-Item Checklist)
All parallel workers build strictly against these immutable contracts:
- **Alphabet encoding:** `uint8` with `A=0, C=1, G=2, T=3` (`U/u -> 3`), `255` for ambiguous/`N`/masked bases; `rc(b) = 3 - b`.
- **`Mask`:** frozen tuple `positions: tuple[int, ...]` with `positions[0] == 0`, strictly increasing; properties `order` ($r$), `span` ($s_r + 1$), `gaps`, `mirror()`, `is_palindromic` (works for **both odd and even $r$**).
- **`CanonicalMaskMap`:** canonical masks plus complete orbit metadata: `rc_word_perm: np.ndarray` (`uint16`, shape `(4**r,)`), `canonical_orbits` / index arrays, `is_self_conjugate: np.ndarray` (`bool`, shape `(4**r,)`).
- **`Corpus` (Contiguous CSR):** `concat_bases: np.ndarray` (`uint8`), `offsets: np.ndarray` (`int64`, shape `(n_seqs + 1,)`), `seq_ids`, optional `labels`, `covariates`, `strata`, `strand_mode: Literal["single", "both"]`.
- **`MaskCountTable`:** `mask: Mask`, `counts: np.ndarray` shape `(4,)*r` (or `(4,)*r + (K,)` for contrasts), `n_windows: int`, `n_loci: int` (distinct from `counts.sum()`), `strand_mode: Literal["single", "both"]`, optional `label_levels: tuple[str, ...] | None`.
- **`BlockCountTables`:** `mask: Mask`, `block_counts: np.ndarray` (`int32`/`uint32`, shape `(B,) + (4,)*r`, capped at `max_blocks=256` macro-blocks), `block_windows: np.ndarray` (`int64`, shape `(B,)`), `block_unit: str` (`"chunk" | "sequence" | "macro_block"`), `n_loci: int`, `strand_mode: Literal["single", "both"]`, invariant `block_counts.sum(axis=0) == counts`.
- **`IPFResult`:** `expected: np.ndarray`, `extrapolated_expected: np.ndarray`, `log_potentials: tuple[np.ndarray, ...] | None`, `converged: bool`, `n_iter: int`, `max_margin_err: float`, `max_rel_change: float`, `has_boundary_zeros: bool`, `disconnected: bool`, `effective_df: int`, `top_u_diff: float | None`.
- **`NullSpaceFisher` (`stats.py` → `calibration.py`, `contrasts.py`):** frozen dataclass holding `active_mask`, `eff_basis` ($\tilde B_+ = B[S_+] N_0$ with $N_0 = \operatorname{null}(B[S_0])$), `chol_inv_fisher`, `diag_var` (already incorporating $\Sigma_{aa} + \Sigma_{a,\mathrm{rc}(a)}$ on palindromic double-strand tables), and `effective_df` ($d_+(r)$-adjusted when palindromic double-strand).
- **`WordScanTable` & `ContrastScanTable` (Vectorized SoA) + scalar views:** Columnar arrays (`mask_idx: int32`, `order: uint8`, `word_code: uint16`, `obs`, `exp`, `delta_hat`, `delta_is_boundary: bool`, `se_delta`, `kirkwood_log_ratio`, `z_score`, `g2_1`, `deviance_bound`, `leverage_1_minus_h`, `p_value`, `p_min_tarone`, `peel_step`, `is_self_conjugate`, `test_kind`; contrast table adds `rung1_p`, `rung2_p`, `rung3_p`, `delta_fg`, `delta_bg`, `joint_delta_diff`, `quick_delta_diff`, `se_diff`, `g2_contrast`, `df`, `irreducible_rung`), zero-copy Arrow convertible; keep `WordTestResult` / `ContrastResult` for single-word helpers and top-hit iteration.
- **`MaxTAccumulator`:** streaming permutation accumulator (`shape (n_perm,)`) updated one mask at a time.
- **`MultiplicitySummary`:** `family_size_raw`, `family_size_tarone`, `bonferroni_p`, `holm_cutoff_p`, `bh_cutoff_p`, `order_budgets` (enables exploration-mode threshold overlays).
- **`ScanConfig`:** `max_span: int`, `orders: tuple[int, ...]` (enforce `min(orders) >= 2`), `explainer: Literal["E1","E2","E3","E4"]`, `strand_mode`, `lowercase_policy: Literal["upper", "mask"] = "upper"`, `dedup_sequences: bool = False`, `trim_5p: int = 0`, `trim_3p: int = 0`, `prior_pseudocount: float = 0.5`, `t2a_screen_z: float = 2.5`, `max_blocks: int = 256`, `e4_max_span: int = 8`, `block_size`, `ipf_tol`, `ipf_max_iter`, `peel_alpha`, `min_effect_delta0`, `seed: int`.

---

## 3. Detailed Phased Roadmap (Early Phases 0–3)

> **Operational note for swarm workers (`[MINOR-5]`):** Windows PowerShell 5.1 is the outer shell (do not use `&&`/`||` outside `wsl -- bash -c '...'`). Parallel pytest and benchmark workers should set `OMP_NUM_THREADS=4` to respect the 24-core / 15 GB WSL workstation budget (`GOVERNANCE.md` §6.2).

### Phase 0 — Project Scaffold, C++20 Build & Frozen Contracts *(Sequential Gate, 1 worker + fresh review)*
- **Deliverables:** `pyproject.toml`, Damask `.venv` (`numpy`, `scipy`, `pytest`, `nanobind`, `scikit-build-core`, `cmake`, `ninja`, `matplotlib`, `pyarrow`), `CMakeLists.txt`, `scripts/build.sh`, `scripts/test.sh`, `src/cpp/{core.hpp,core.cpp,bindings.cpp}` (exposing `core_info()` with OpenMP/BMI2/AVX2/AVX-512 feature flags and `smoke_count_valid()`), `src/damask/__init__.py`, `src/damask/types.py` (all §2.3 contracts, **MSB-first C-order bitmasks** documented explicitly for `_pext_u64`), `src/damask/masks.py`, `tests/test_masks.py`, `tests/test_claim_checks_parity.py` (locking Appendix A Checks A–D as automated pytest regressions).
- **Key checks:** Clean C++20/OpenMP/`nanobind` compile with zero warnings; `core_info()` reports OpenMP & BMI2; exact mask count $\binom{w-1}{r-1}$; anchoring at 0; MSB-first `bitmask_2bit`/`bitmask_1bit` alignment; odd & even palindromic orbit invariants; family sizes `(12, 5) -> 383,856` and `(13, 5) -> 567,616`; Claim Checks A–D exact parity.
- **Review gate:** Fresh-context reviewer checks `types.py` contract completeness, MSB-first bitmask convention, `masks.py` canonicalization/orbit edge cases, and CMake/build scaffold (`docs/REVIEW_LOG.md`).

### Phase 1 — Core Statistical Engine + C++20 Hot Kernels *(5 Parallel Swarm Workers + Fresh-Context Verifier)*

*(Each C++ worker exposes a `bind_*_kernels(nb::module_ &m)` function; the coordinator wires `CMakeLists.txt` and `src/cpp/bindings.cpp` once all 5 workers finish — zero file collisions.)*

| Swarm Worker | Exclusive Files | Scope & Core Responsibilities |
|---|---|---|
| `io-counter` | `src/damask/io.py`, `src/damask/counting.py`, `src/cpp/count_kernels.{hpp,cpp}`, `tests/test_io_and_counting.py` | Transparent `.gz`, FASTA/FASTQ, `\r\n` stripping, RNA `U/u -> T`, `lowercase_policy`, `dedup_sequences`, `(trim_5p, trim_3p)` into CSR `Corpus`. **Frozen `N`-in-gap rule** (mask offsets `< 4` for `E1`–`E3`; span-wide for `E4`), `t // block_size` macro-blocking (`max_blocks=256`). Compact NumPy oracle + **C++20/OpenMP kernel** (2-bit sliding `uint64_t` + BMI2 `_pext_u64` + rolling `uint16_t` `N`-bitmask + L1 `uint32` histograms + contiguous $w$-mer marginalisation tree for $w \le 12$ total counts + sparse per-sequence window lists), `< 1e-10`/exact-integer parity. |
| `ipf-priors` | `src/damask/ipf.py`, `src/damask/priors.py`, `src/cpp/ipf_kernels.{hpp,cpp}`, `tests/test_ipf.py`, `tests/test_priors.py` | Margin-subset IPF (`margins=...`), warm-starting (`init=m0`), cumulative log-scaling potentials (`extrapolated_expected`, `log_potentials`), scale-floored convergence + boundary/face-zero & disconnected-margin detection, `0 log(0/m) = 0`. Compact NumPy oracle + **C++20/OpenMP L1-resident batched IPF kernel** (`< 1e-10` parity). `E2` uniform prior; `E3` exact forward-DP Markov contraction ($m = \min(r-1, \mathrm{span}-2)$) with `prior_pseudocount=0.5`, double-strand fitting + palindromic symmetrisation; `C2` smoothed reference-corpus prior (accepting pre-counted tables from `counting`). |
| `stats-peel` | `src/damask/stats.py`, `tests/test_stats_and_peeling.py` | Cached orthonormal $B = C^{\otimes r}$ per order $r$ + BLAS/LAPACK `dsyrk`/`dpotrf`; `NullSpaceFisher` using $\ker(B[S_0, :])$ (never naive `B[S_+, :]` slicing!) + palindromic $\Sigma_{aa} + \Sigma_{a,\mathrm{rc}(a)}$ and $d_+(r)$; `T1` (halved on palindromic double-strand); `T2b` exact Haberman score for all words; `T2a` warm-started orbit-blanked LR (`t2a_screen_z=2.5`, settable to `0.0` for exhaustive tests) + exact $\hat\delta_a$ via `extrapolated_expected` + `delta_is_boundary` fallback; `T2c` deviance screen (halved orbit sum); descriptive `kirkwood_log_ratio`; sequential orbit peeling with `1 - h_a > 10^{-10}` guard; outputs `WordScanTable`. |
| `fibre-exact` | `src/damask/fibre.py`, `src/cpp/fibre_kernels.{hpp,cpp}`, `tests/test_fibre.py` | $2^r$ and $2^r \times 2$ collapse, closed-form Wald; compact NumPy oracle + **C++20/OpenMP fibre kernel** (precomputed `lgamma` LUT for $n \le 10^5$, binary mode search, geometric remainder tail bounds `< 1e-16`), `< 1e-10` parity, minlike tie tolerance `+1e-12`, identical tail rule for `p_min_tarone` and `p_value` (forbidding `mid_p=True` with `tarone_mode="exact"`). Document exact validity on single-strand & asymmetric masks vs forward-strand-locus collapse / asymptotic fallback on palindromic double-strand tables. |
| `synth-gen` | `src/damask/synth.py`, `tests/test_synth.py` | Deterministic CSR `Corpus` generators: i.i.d., contiguous Markov $m=1..5$, empirical Markov shuffle, planted contiguous/gapped words ($\lambda$), CpG-depleted & codon-structured, GC mixtures, tandem & interspersed repeats, and equal-frequency differential-interaction contrasts (`S9`). |

- **Phase 1 Gate:** Wire C++ `bind_*_kernels`, rebuild via `scripts/build.sh`, run fresh-context verifier (`verifier-p1`, exclusive file `tests/test_p1_verifier_parity.py`) independently auditing math, C++ UB/thread-invariance (`OMP_NUM_THREADS=1` vs `4`), `< 1e-10` C++/NumPy parity on edge cases, IRLS/Newton GLM parity on small tables (incl. `C1`/`C3` $K=3$ full-fibre blanking), $\ker(B_0)$ leverage under blanking, palindromic double-strand involution ($2\chi^2_{d_+(r)}$ and `AAT`/`ATT` pair-blanking), `E3` forward-DP parity vs brute-force $4^{\mathrm{span}}$, and exact fibre vs brute-force enumeration. Logged in `docs/REVIEW_LOG.md`. Commit & push.

### Phase 2 — Calibration, Multiplicity, Core Contrasts (`C1`–`C2`) & Benchmarks *(3 Parallel Swarm Workers + Fresh-Context Verifier)*

| Swarm Worker | Exclusive Files | Scope & Core Responsibilities |
|---|---|---|
| `calibration` | `src/damask/calibration.py`, `tests/test_calibration.py` | Linearised block-jackknife per-word variance via single `dgemm` per mask $r^{(b)} = \tilde B_+ (\tilde B_+^\top W_+^{-1} \tilde B_+)^{-1} u_b$ (optional LOO-IPF check for top hits); Wishart-safe Rao–Scott (unequal-length block centering, 1st-order when $B-1 < 2d$, unbiased U-statistic 2nd-order when $B-1 \ge 2d$); `E3` leave-one-block-out $\hat q^{(-b)}$ diagnostic for `S2`; GC-stratified CMH score; **`E4` gap-stratified CMH** via single contiguous $L_{\mathrm{span}}$-mer table reshape capped at `e4_max_span=8`; minimum-effect null $H_0: |\delta| \le \delta_0$ (safe on `delta_is_boundary`); parametric bootstrap from $\tilde m$. |
| `multiplicity` | `src/damask/multiplicity.py`, `tests/test_multiplicity.py` | Global & order-budgeted Holm FWER; BH FDR; Tarone FWER pruning (strictly exact mode rejecting `mid_p=True`, plus clearly flagged asymptotic mode); Meinshausen mask-then-word hierarchical gate (forbidding order-$r$ gating on order $r-1$); Westfall–Young max-T consuming `MaxTAccumulator`; returns `MultiplicitySummary` for exploration-mode cutoff plots. |
| `contrasts-core` | `src/damask/contrasts.py`, `tests/test_contrasts.py`, `bench/bench_kernels.py` | `C1` binary $4^r \times 2$ lattice (full label-fibre blanking `mask[a, :] = False` + exact $2^r \times 2$ fibre); `C2` smoothed reference-corpus prior; nested Rung 1–3 contrast ladder via `ipf(..., margins=...)` (plus per-sequence $2\times 2$ Fisher on Rung 1 when $\min_\ell N_{\mathrm{seq},\ell} \ge 20$); `joint_delta_diff` vs `quick_delta_diff`; streaming per-mask sequence-label permutation max-T using sparse per-sequence window lists into `MaxTAccumulator`; outputs `ContrastScanTable`. Realistic micro-benchmark suite (`(w=12, k=5)` 5 Mb genome + 10k-peak ChIP; thread-invariance check `OMP_NUM_THREADS=1` vs `4`; flags whether any CUDA permutation kernel is warranted). |

- **Phase 2 Gate:** Fresh-context verifier (`verifier-p2`, exclusive file `tests/test_oracle_fail.py`) audits calibration, multiplicity, contrast-ladder, and C++ UB/memory/parity safety + runs **oracle-fail tests**:
  - Naive uncalibrated variance fails on overlapping/repeat-rich nulls (`S6`).
  - Naive `T1` $\chi^2_{3^r}$ & single-cell blanking fail on palindromic double-strand tables (`[CRITICAL-1]`).
  - Naive `B[S_+, :]` slicing fails leverage under blanking (`[CRITICAL-2]`).
  - Naive plug-in 2nd-order Rao–Scott fails DF calibration when $B=50, d=243$ (`[CRITICAL-4]`).
  - `E2` uniform prior rejects gapped Markov nulls (`S2`).
  - Unpeeled testing flags Hamming-neighbour false positives (`S8`).
  - Rung-1 Fisher misses an equal-frequency differential interaction (`S9`).
  - Naive $1 - h_a = (3/4)^r$ miscalibrates skewed tables vs exact Haberman leverage.
  - Logged in `docs/REVIEW_LOG.md`. Commit & push.

### Phase 3 — Pipeline Integration & Sandbox Validation Suite (`S1`–`S11`)
- Wire `src/damask/pipeline.py` (end-to-end background scan & `C1`/`C2` contrast scan, returning `WordScanTable`/`ContrastScanTable` + `MultiplicitySummary`, plus descriptive post-scan **`lowest_irreducible_order`** annotation — strictly descriptive, never gating order-$r$ tests on order $r-1$).
- Run all 11 proposal §8 validation experiments (`sandbox/run_s01_*.py` … `sandbox/run_s11_*.py`) in parallel across swarm workers using the starter smoke pack in [`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) §4 (noting caveats: SELEX PCR duplicates, CRLF in `promos_with_randoms`, 61% soft-masked lowercase in *P. falciparum* 3D7, fixed adapters in Vaishnav MPRA).
- Generate `sandbox/VALIDATION_SUMMARY.md` (with 1–2 concise diagnostic plots per milestone) settling the proposal's **`[open]`** design questions:

| Experiment | Real/Synth Input | Pass Criterion (Proposal §8) | `[open]` Design Choice Settled |
|---|---|---|---|
| **S1** | i.i.d. & Markov orders 1–5 nulls | QQ plots on diagonal per order; empirical FWER $\le$ nominal | Baseline calibration; palindromic double-strand orbit/variance check; exact vs approx leverage |
| **S2** | Gapped masks on Markov nulls (`E2` vs `E3` vs `E4` + span-ordered gapped explainers) | `E2` rejects (gap shadows); `E3` and `E4` do not | `E3` vs `E4` default; Pierce estimated-prior variance correction; smaller-span gapped explainer question (`[MINOR-1]`) |
| **S3** | Planted contiguous & gapped words ($\lambda, E, r$) | Power tracks $\lambda^2 E (3/4)^r$; lowest irreducible order recovered | Power/sample-size guidance & reporting threshold |
| **S4** | CpG-depleted, codon-structured & real vertebrate (`2^r` vs `4^r`) | Quantifies real-genome alphabet-collapse leak vs $N$ | Role of §4.4 exact $2^r$ test vs primary $4^r$ table |
| **S5** | GC mixtures (synthetic & multi-species/chromosomal) | Stratification or $\delta_0$ restores calibration | Default GC-stratification bin width & $\delta_0$ recommendation |
| **S6** | Self-overlapping words, tandem & planted repeat families + SELEX dups | Design-effect / block-jackknife scaling restores calibration | Default block size; Rao–Scott vs block jackknife vs repeat masking/dedup |
| **S7** | Tarone on vs off across $r$ | Reports effective family size & power gain | Exact vs asymptotic Tarone validity & default status |
| **S8** | Peeling on vs off around strong planted word | Hamming-neighbour false positives removed | Stopping alpha & max-peel-depth defaults |
| **S9** | Planted differential interaction at equal word frequency | Detected by `C1`, missed by Rung-1 Fisher | Confirms core contrast value proposition |
| **S10** | Label permutation with composition mismatch (`data/e5`, `e6`, `chip`) | Calibrated after matching/stratification | Default matching/stratification policy for contrasts |
| **S11** | Real genome sanity check (*E. coli* Dam/Dcm/Chi, *H. influenzae* USS, *N. meningitidis* DUS, RBFOX2 `UGCAUG`) | Recovers canonical over-/under-represented words | Real-data biological sanity & runtime profile |

- **Phase 3 Gate:** Fresh-context review agent audits `pipeline.py` and `sandbox/` scripts for zero hard-coded outputs, leakage, or misconfigured null generators. Commit & push.

---

## 4. Phase 4 (Design-Locked v1.3) & Remaining Phases (Phases 5–6)

> Phases 0–3 are **complete and verified** at `2aee1a1` (`349/349` bare pytest at `OMP=4` and `OMP=1`; `S1`–`S11` remediated under strict un-loosened Clopper–Pearson gates: `4 PASS / 2 CAVEAT / 5 FAIL`; Carbon Pass 5: `PASS`). Phase 4 is now **design-locked** from [`archive/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`](archive/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md) (`v0.2`), integrating both **Gemini Carbon** ([`archive/DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md`](archive/DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md)) and **Claude Fable 5.2** ([`audit/DIFFUSE_OUTCOMES_REVIEW_FABLE.md`](audit/DIFFUSE_OUTCOMES_REVIEW_FABLE.md)) in **Fable's §3 Order of Work**.

### 4.0 Locked Phase-3 Statistical Defaults (Baseline for Phase 4)

| Design Choice | Locked Default | Evidence / Audit Basis |
|---|---|---|
| **Palindromic double-strand correction** | `0.5 * G^2` on `d_+(r)` (`T1`), orbit blanking `{a, rc(a)}` (`T2a`/peeling), `Sigma_aa + Sigma_{a,rc(a)}` (`T2b`) | `S1`, `S8`, Pass 1/5 |
| **Haberman leverage** | Exact `NullSpaceFisher` (`ker(B[S_0])`); never `(3/4)^r` | `S1` (`0.5085` off-i.i.d. divergence) |
| **Block jackknife** | Finite-sample Student-`t_{df_t}` (`df_t = max(B_eff - 1, 1)`), `min_blocks_warn=20` (`-1e-9` ULP tol), `_LEVERAGE_GUARD=1e-10`, `v_emp<=0 -> NaN` on peeled & unpeeled rows | `S1`, `S6`, `P3-C1`, Pass 5 |
| **Background `E3` & `E4`** | Mixture-aware `markov_mixture_prior_for_mask` for `both`-strand `E3`; composable `E4 + gc_cmh` (`e4_max_span=8`) | `S2`, `P3-M2`, `P3-M6` |
| **GC stratification** | Automatic chunking `gc_window_bp=5_000`, equal-width `n_strata=8` bins | `S5`, `P3-M1` (`8864.2 -> 1.66`) |
| **Full `4^r` & sparse policy** | Full `4^r` primary; `min_expected_cell=5.0`, `sparse_policy="mask_nan"` (Cochran + per-cell guard in `E2`/`E3`/`C2`); exact `E1`/Tarone reserved for sparse-cell confirmation | `S1` 1E, `S4`, `S7`, `P3-C3`, Pass 5 |
| **Peeling & alias classes** | `peel_alpha=1e-4`, `max_peel=8`, joint `init=None` `delta_hat` refit; collinear Z + exact `d_H == 1` tie guard emitting `T2a_aliased`/`T2b_aliased` (`NaN`, unique cross-mask `alias_group`, excluded from `family_size`) | `S8`, `S11`, `P3-C2`, `P3-W6`, Pass 5 |
| **Binary `C1` & `C2` defaults** | Binary `C1`: auto-GC-stratified `max_t` (`n_perm=500`, `n_strata=8`); `C2`: warn when `n_bg < 10 * n_fg`, preserve `NaN` across `min_effect_delta0`, defaults `(1e-4, 8)` | `S9`, `S10` (`e5` `0.050`, `e6` `0.055`), `P3-C3`, Pass 5 |
| **Runtime baseline** | Idle *E. coli* K-12 full default (`max_span=12, orders=2..5, E3, both, OMP=4`): **`46.248 s`** (`306` masks, `192,150` words) | `S11`, `P3-W15` |

### 4.1 Phase 4A — Diffuse Outcome Core & Prerequisite Hooks *(Fable §3 Order of Work)*

#### Wave 4A-0 — Sequential Contract & Prerequisite Hook Gate *(1 worker)*
Freeze contracts and add the minimal upstream hooks required by `decomposition.py` and `G0`–`G8` before fanning out:
- **`src/damask/types.py`:** Add frozen `MaskDecompositionCard` (with all `v0.2` §3.5 fields: `epsilon_rms`, `epsilon_rms_ci`, `p_min_effect`, `downsampling_stable`, `amari_order_kl`, `f_peel_star_1`, `f_peel_star_kmax`, `k_peeled`, `n_aliased_peels`, `alias_flag`, `g2_res_kmax`, `p_res_cal`, `k_max_used`, `n_eff_wh`, `n_eff_wh_ci`, `n_eff_cell`, `rank1_var_frac`, `pos_peakedness`, `pred_best_word_share`, `top_phys_*`, `wh_max_*`, `relational_sector_p`, `global_epistasis_r2`, `regime` [8-leaf enum], `diffuse_subtype`, `geometry_family`, `geometry_concentration`, `admissibility_flags`), `DecompositionSummary`, and `suppressed_diffuse_mask` flag plumbing.
- **`src/damask/stats.py`:**
  - Optional `return_post_peel_fit: bool = False` in `scan_mask_with_peeling` returning `(cur_m0, cur_fisher, blank_mask, g2_init, g2_res_trace, peel_g2_trace, n_aliased_peels)`.
  - **1-df Fisher-collinear alias-class peeling option** for the mask decay curve (`|cos| >= 1 - 1e-8`, blanking one representative drops 1 df cleanly while keeping word-level `NaN`/`alias_group` intact; `Carbon [CRITICAL-4]`).
- **`src/damask/calibration.py`:**
  - Expose `v_mat: np.ndarray | None = None` (`L^{-1} U_tilde`, shape `(d_eff, B)`) on `BlockVarianceResult` for $O(d_{\text{eff}} B)$ template jackknife variance (`Carbon [IMPORTANT-6]`).
  - Switch `rao_scott_scale_t1(..., order="auto")` to **2nd-order unbiased Wishart Satterthwaite** whenever `nu >= 10` (removing the `nu < 2*d` 1st-order collapse on anisotropic genome confounders; `Carbon [CRITICAL-3]`).
  - Add stratified omnibus **Mantel–Haenszel null-space quadratic form `stratified_q_cmh`** ($Q_{\text{CMH}} = u_{\text{CMH}}^\top \Sigma_{\text{CMH}}^+ u_{\text{CMH}}$ on global canonical $B_0$) composable with `block_jackknife`/2nd-order RS for both `gc_cmh` and `E4` (`[Q2]`, `P3-M6`).
- **`src/damask/contrasts.py`:**
  - Add **df-pivotalized `stat="g2_mask_z"`** (Wilson–Hilferty normal score using $\hat c_S = \mathrm{mean}(G^2_{\text{perm}})/\mathrm{df}_{\text{eff}}$) and optional **`return_perm_matrix: bool = False`** returning `(n_masks, n_perm)` `float64` matrix to `permutation_max_t_c1` (`Carbon [CRITICAL-1]`).
  - Raise `ValueError` in `permutation_max_t_c1` when `stratified=True` and `corpus.strata is None` (unless `auto_gc_strata=True`), and support optional **within-sequence GC variance** joint stratification (`DC-F6`).
  - Return optional `fisher_m0` from `test_contrast_c1_mask`, add **generalized $K \ge 2$ `peel_contrast_mask_curve`** (`[Q3]`, calibrated peel gate `min(1e-4, 0.05/|O|)`, order-adaptive `K_max(S) = min(8, max(2, d_base // 3))`), add binary `C1` gap-stratified `E4` CMH (`span <= 8`), and add an optional **Behrens–Fisher per-class block-covariance dispersion check** (`DC-F7`).

#### Wave 4A-1 — Two Parallel Swarm Workers *(Disjoint Files, Fable §3 Steps 1–5)*

| Swarm Worker | Exclusive Files | Scope (Mapped to Fable §3 Order of Work) |
|---|---|---|
| `decomp-core` | `src/damask/decomposition.py`, `tests/test_decomposition.py` | **Step 1 (`DC-F1`–`DC-F4`, `DC-A1`):** mask-level $\hat\epsilon^2_{\text{rms}}(S)$ + non-central $\chi^2$ minimum-effect test + 4×/16× down-sampling stability; noise-debiased $f^*_{\text{peel}}(k)$ + order-adaptive `K_max` + 1-df alias-class peeling; unbiased moment $\hat N_{\text{eff}}^{\text{WH}}$ (w/ CI & zero-denom suppression) + full-$4^r$ `n_eff_cell`. **Step 2 (`DC-F6`/`DC-A5`):** `G8` equal-order geometry-exchangeability test + `SW_all` cumulant sign check (`compositional_domain`). **Step 3 (`DC-F5`/`DC-A3`):** exact closed-form $\tau$-adapted WH basis $B_{\text{WH},\tau}$ + Löwdin whitening + rank-1 (and rank-$R$) ALS/HOSVD factor fit returning `rank1_var_frac`, `pos_peakedness` $(\pi_1\dots\pi_r)$, `pred_best_word_share` (no `svd_top1_share`, `rho_spread`, or $\tilde H$). **Step 5 (`DC-A2`, `DC-A4`, `DC-A6`, `DC-F8`, `DC-F11`):** post-peel exact 1-df Rao projections ($\kappa=2$ unconditionally when palindromic `both`, $\chi^2_{\text{score,adj}} = \frac{1}{\kappa}\|u_{\text{dual}}\|_2^2$, $\|w_v\|_2 > 10^{-10}\|v_+\|_2$ guard, $t_{df_t}$ JK via `v_mat`): `SW_all`/`RY_all`/`KM_all` ($r$-way parity), `global_epistasis_diag` ($a^{\otimes r}$), $r=2$ `WC_pair`/`GU_wobble_orth`/`ID_pair`, $r=4$ `WC_stack`/`GU_stack_orth`/`CpG_coupling`; WH-coordinate max scan + relational-sector test (`3/6/21/60` df); Amari Pythagorean order-decomposition profile; direct 1–2 df 3-bp phase-class contrast on corrected $\mathcal{E}(S)$; explicit 8-leaf decision tree + 2D word × geometry aggregator + order-balanced closed-testing FWER (`per-family` default + optional `joint_fwer_split=(0.75, 0.25)`). |
| `surrogates-ctrl` | `src/damask/surrogates.py`, `tests/test_surrogates.py` | **Step 4 (`DC-A7`, `Carbon [CRITICAL-5]`):** (a) **local `5–10 kb` block Markov-$m$ (`m=1..5`)** surrogate generator (preserving GC isochores and `+`/`-` block skew); (b) **dinucleotide-preserving shuffle** wrapper/pure-NumPy Altschul–Erikson Eulerian sampler (cross-checked vs `fasta-dinucleotide-shuffle` in `envs/meme`); (c) **synonymous-codon shuffle** generator keeping protein sequence & codon usage fixed (both **free-junction** and **junction-dinucleotide-preserving** modes); (d) **importance-resampling spike-in** generator (`w ∝ exp(ε v(x))`) on real background; (e) **split-sample** block/chromosome half-split helper; (f) **`lsgkm` classifier two-sample test wrapper** (`held-out AUC + label-perm p-value`, `DC-F9`). |

#### Wave 4A-2 — Pipeline Integration & Fresh-Context Non-Neon Verifier (`verifier-p4a`)
- Wire optional `compute_decomposition=False` (or `decomposition_config`) into `src/damask/pipeline.py`, enforcing **diffuse-mask word suppression** (`suppressed_diffuse_mask=True`, `DC-F4`) whenever a mask hits leaf `"diffuse"` under `meinshausen_mask_then_word`, plus exposing `Q_CMH` in `mask_results` under `gc_cmh`/`E4`.
- Fresh-context **non-Neon** verifier (`verifier-p4a`, exclusive file `tests/test_p4_diffuse_oracle_fail.py`) implements and runs **all 18 mandatory adversarial oracle-fail tests** (`#1`–`#18` in [`archive/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`](archive/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md) §7.2), verifying mathematical parity, `OMP=1` vs `4`, and zero regressions across the existing `349+` suite. Log **Pass 6** in [`docs/REVIEW_LOG.md`](REVIEW_LOG.md). Commit & push.

### 4.2 Phase 4B — Simplified Contrasts (`C3`–`C10`) & Pre-Registered Empirical Case Studies (`CS1`–`CS5`)

*(Updated 2026-12-22 per [`docs/audit/PHASE4A_OPUS56_PASS2.md`](audit/PHASE4A_OPUS56_PASS2.md) §3. Replaces the pre-simplification `contrasts_ext.py` / `contrasts_meta.py` split with two new statistical functions reusing existing calibrated cores.)*

#### Wave 4B-1 — Contrast Coverage (`contrasts.py` & `pipeline.py`, Zero Bloat)

| Contrast | Implementation | Calibration & Null Check |
|---|---|---|
| **`C3`** ($K \ge 3$ classes) | **Pairwise binary `C1` + Bonferroni** inside `permutation_max_t_c1` (`P4R-2`) | Reuses exact binary `C1` `c_BF` & `max_t`; `n=400` single-class `4×` tandem repeat null |
| **`C4`** (matched / stratified pairs) | **Already works:** put pair ID in `corpus.strata` and call `scan_contrast` | Documented & tested; `n=400` pair-specific GC null |
| **`C10`** (real vs generated) | **Already works:** binary `C1` (`scan_contrast`) with real/surrogate label | Consumes `surrogates.py` local-block Markov-$m$, dinuc shuffle, synonymous-codon ± junction dinucleotides. Note: real repeats vs repeat-free surrogates trigger `behrens_fisher_flag` (`P4R-3`). |
| **`C5` / `C9`** (continuous covariate / ordered rounds) | **One new function:** `permutation_trend_c5` (+ `pipeline.scan_trend`) — 1-df HC0 studentized trend score permuting `y` within strata | `n=400` nulls: i.i.d. continuous `y`, `4×` tandem repeats in round 4, GC-correlated `y` (stratified) |
| **`C6` / `C7`** (position bins / strand) | **One new function:** `_within_sequence_rademacher_core` wrapped by `within_sequence_strand_c7` and `within_sequence_bins_c6` (+ `pipeline.scan_within_sequence`) — exact Rung-3 influence-score studentized Rademacher wild bootstrap (unit = sequence/block) | `n=400` nulls: `C7` strong G-skew (`0.35`/`0.15`) + `4×` tandem; `C6` steep GC gradient (`0.30 → 0.70`) ± `4×` tandem |
| **`C8`** (multi-genome meta-analysis) | **Deferred** (`[open]`; no `CS1`–`CS5` case study uses it) | Revisit post-Phase 4B if needed |

- **Review gate:** Fresh-context **`Gemini Neon (High)`** audit agent reviews all Pass-2 fixes (`P4R-1..P4R-7`), `C5/C9`, `C6/C7`, `C4`, `mut2.py` (`16/16`), `24/24` seeds, `n=400` validation suite, and `CS1`–`CS5` results. Log **Pass 8** in [`docs/REVIEW_LOG.md`](REVIEW_LOG.md). Commit & push.

#### Wave 4B-2 — Pre-Registered Empirical Case Studies (`CS1`–`CS5`)

Every case study runs read-only on verified local paths ([`DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md)), uses **split-sample confirmation** (discover on half, confirm on held-out half), reports cluster-split `lsgkm_two_sample_test` alongside Damask (`P4R-4`), and records `skipped`/`error` honestly (never `passed=True` on missing data, `P4R-5`). **Important (`P4-B4`):** any GC-stratified background test needing `r=2` must set `min_effect_delta0 > 0`.

| ID | Dataset & Prep | Pre-Registered Primary Mask(s) & Contrast | Pre-Registered Pass / Outcome Criterion |
|---|---|---|---|
| **`CS1`** | `GSM3130436_egfp_unmod_2.csv.gz` (`trim_3p=9`, `total >= 100`, `strand_mode="single"`, symmetric top vs bottom `rl` deciles) | `C1` (`scan_contrast`) on `r=2` `(0,d)` (`d=1..8`) & `r=4` dinuc-pair `(0,1,d,d+1)`; `C5` trend on continuous `rl` | Confirm held-out direction of `uAUG`/Kozak and any `WC_pair`/`GU_wobble_orth`/`WC_stack` RNA structure signal vs cluster-split `lsgkm`; report `behrens_fisher_flag` honestly if triggered |
| **`CS2`** | Vaishnav yeast random promoters test set (`trim_5p=17, trim_3p=13`, `strand_mode="single"`, symmetric top vs bottom expression deciles) | `C1` (`scan_contrast`) on `orders=(2,3,4), max_span=6` + `C5` trend on continuous expression + Amari order decomposition | Separate Rung-1/2 composition effects from irreducible Rung-3 cis-regulatory grammar; compare honestly against cluster-split `lsgkm` |
| **`CS3`** | *E. coli* K-12 MG1655 genome + CDS vs local-block Markov-$m$ (`m=2,3`, `block_bp=5_000`), dinuc shuffle, and synonymous-codon shuffle (± junction dinucs) + `e5` (80/80) & `e6` (`>=200` module-diverse) null screens | `C10` (`scan_contrast` real vs surrogate) on `(0,1,3), (0,1,2,3)` + `scan_background` (`min_effect_delta0=0.05` when `r=2` included); `C1` `max_t` on `e5`/`e6` | Quantify exact `(order, span, axis)` residual surviving Markov-$m$ / junction-dinuc controls; `e5`/`e6` empirical FWER within Wilson 95% CI of `0.05` |
| **`CS4`** | Focal (`USS` *H. influenzae*, `DUS` *N. meningitidis*, *E. coli* `CTAG`, deduped 20-bp HT-SELEX `CTCF`/`MAX`) / Hybrid (oriented RegulonDB promoters vs intergenic) / Diffuse (5'→3' *E. coli* CDS vs intergenic) + semi-synthetic spike-in recovery (`P4R-1`, `n_seqs = pool//2`) | `scan_background` (`orders=(4,), E3`) for single genomes; `C1` (`scan_contrast`) for HT-SELEX / RegulonDB / CDS / spike-in | Clean regime separation across triad (`focal` on positive controls; report true surviving regime on RegulonDB/CDS); monotonic spike-in recovery with `epsilon` |
| **`CS5`** | Junction-cropped human 5'/3' splice sites (`chr7_chr9_{5ss,3ss}_L40.tsv.gz`, data only — never open `maxent.py`; deduped, cropped to junction, gene+GC stratified) | `C1` (`scan_contrast`) on `orders=(2,3), max_span=6` (`strand_mode="single"`) + `C5` trend on MaxEnt score | Unanchored recovery of splice-junction epistasis with held-out split-sample confirmation vs cluster-split `lsgkm` |

- Optionally add CUDA acceleration only if profiling shows CPU OpenMP bottlenecks on large permutation sweeps (`P = 1,000–10,000`).

### Phase 5 — Production CLI, Packaging, External Model Audits & Signatures-First Empirical Programme *(Scan/contrast engine `CLEARED` at `v0.1.0-rc5`; `signature-mode` & empirical stages tracked in [`DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md))*
- Build `src/damask/cli.py` (background scan, contrast scan, `MaskDecompositionCard`, surrogates, calibration diagnostics, TSV/Arrow/Parquet export), `src/damask/regions.py` (`damask windows`, Pass 10b `PASS`), and polish packaging/docs (`README.md`, API reference). *(Done.)*
- Run fair matched-input benchmarks against **locally installed** motif incumbents ([`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) §3): `STREME`/`DREME`/`MEME 5.5.9` (`envs/meme`), `HOMER v5.1` (`envs/homer`), and `lsgkm v0.1.1` (`envs/gkm`) — **PLUS real diffuse comparators (`DC-F9`)** (`lsgkm` two-sample test, Markov/Burge baselines, dinucleotide & synonymous-codon shuffles). *(Done and remediated for `[DMK-S9]`/`[DMK-S10]`/`[DMK-D1]`/`[DMK-D2]`/`[DMK-D7]` through `v0.1.0-rc5`; retained in Supplement per [`docs/SAFARI_SIGNATURE_REVIEW.md`](SAFARI_SIGNATURE_REVIEW.md) §4.)*
- Complete literature novelty check on open claims `O1`–`O7` (proposal §10) and signature-transfer prior art ([`docs/SIGNATURE_TRANSFER_PLAN.md`](SIGNATURE_TRANSFER_PLAN.md) §8.1), recorded in gitignored `scratch/literature/notes.md` + `docs/LITERATURE_INDEX.md`. *(Done.)*
- Complete iterative **Full External Model Audits** (`docs/GOVERNANCE.md` §2.2, logged in [`docs/audit/AUDIT_LOG.md`](audit/AUDIT_LOG.md)):
  - **Core scan & contrast engine (`v0.1.0-rc1` $\to$ `v0.1.0-rc5`):** **`CLEARED`** on 24 December 2026 (`92d0c9c`, with `DMK-S28` fault-coverage tests closed on `main` in `c43f2ba`; `DMK-S1` weak-degenerate-motif naming `[WAIVED — O.J.R.]`).
  - **Signature & transfer engine (`signature-mode` branch):** Resolve `DMK-S29`–`DMK-S38` ([`docs/audit/SIGNATURE_MODE_AUDIT_OPUS56.md`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md)) on synthetic data, obtain external re-verification clearance, and merge onto `main` **before** opening any real dataset.
- **Reduced Signatures-First Empirical Programme ([`docs/DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md)):** Replaces the retired six-gate `CG1`–`CG6` veto, three-front crucible, and Waves 1–3 safari (archived at [`docs/archive/DATASET_SAFARI_PLAN_WAVES1_3.md`](archive/DATASET_SAFARI_PLAN_WAVES1_3.md)):
  1. Pass the one-time **Small Two-Part Real-Data Control Gate** (Arm A: `e5` 80-unit AT-rich FWER + false-transfer challenge; Arm B: `D1.4` APARENT upstream `TGTA` `#1` recovery with `0` column-permuted hits).
  2. Freeze non-pilot sources clearing `DMK-S33` one-sided $\mathrm{LCB}_{0.95}(\cos) \ge 0.70$ (`D1.4` APARENT downstream Comparator 1; pre-target $\mathcal{T}_{\text{mut}}$ germline mutation Comparator 2 trained on `chr1, 3, 17, 20, 21, 22`; fixed-count decoys $N_{\text{perm}} \ge 99$ and ENCODE RBNS $N_{\text{unrelated}} \ge 19$).
  3. Execute the Stage 2 discovery contest, decoy comparison, paired 3′ UTR-half challenge, and localisation checks on uninspected `chr5, 7, 9, 11` **strictly before** conditional `GSE250342` functional cleavage validation (Stage 3), followed by one-shot joint confirmation on the 8-chromosome vault (`chr6, 8, 10, 12, 14, 16, 18, 19`) at Holm $\alpha = 0.01$ (plus separately budgeted pre-registered pairs `D5.1` and `M6`).

### Phase 6 — Manuscript Creation & Release (`M0`–`M7`)
Execute [`docs/GOVERNANCE.md`](GOVERNANCE.md) §4 verbatim:
- **`M0` [`DONE / SKIPPED — SUPERSEDED` (2026-12-23 / updated 2026-12-24)]:** Purpose reflection & narrative rescoping superseded per O.J.R. by the signatures-first review ([`docs/SAFARI_SIGNATURE_REVIEW.md`](SAFARI_SIGNATURE_REVIEW.md)) and reduced execution plan ([`docs/DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md)); recorded in [`manuscript/M0_RESCOPE.md`](../manuscript/M0_RESCOPE.md). **`M1` stays closed until `signature-mode` clears external re-verification and Stages 0–4 of [`docs/DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md) complete.**
- **`M1`** Remind O.J.R. to use `/swarm` → `M1a` fresh Strategic-PI `Gemini Neon` (`OUTLINE.md`, `FIGURE_SPEC.md` §1, `REFERENCES_SEED.md`) → `M1b` `Gemini 4 Carbon` swarm calibration audit.
- **`M2`** `Claude Opus 5.5` publication composites + baked-in `weft-phase` legends + visual audit.
- **`M3`** `Gemini Neon` standalone process-free scientific draft (`Oliver J. Rimington`, British English, Sentence case, de-peppered prose, Main + Supplementary Tables, plain-prose `Supplementary Note 1` if needed, closing exact-version AI declaration).
- **`M4`** Fresh `Gemini Neon` big-picture sense & de-peppering review.
- **`M5`** `Claude Fable 5.2 / Opus 5.5 ↔ Gemini Neon` editorial/visual loop (with Salt-Grain filter).
- **`M6`** Dual independent reference checks (Opus + Neon) with paywall triage.
- **`M6.5`** `Claude Opus 5.5` deterministic single-PDF compilation via `tectonic`/XeLaTeX + [`docs/templates/MANUSCRIPT_PREAMBLE.tex`](templates/MANUSCRIPT_PREAMBLE.tex) + automated lint gate + page-by-page visual audit.
- **`M7`** O.J.R. deep read, Zenodo DOI minting, and release.
