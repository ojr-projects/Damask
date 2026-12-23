# Damask Adversarial Technical & Architectural Plan Review (`docs/PLAN_REVIEW_CARBON.md`)

- **Reviewer:** `plan-reviewer` (Gemini 4 Carbon, independent read-only swarm audit)
- **Date:** 2026-12-21
- **Inputs Audited:** [`docs/IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md), [`source_data/sparse_kmer_lattice_tests_proposal.md`](../source_data/sparse_kmer_lattice_tests_proposal.md), [`source_data/sparse_kmer_claim_checks.py`](../source_data/sparse_kmer_claim_checks.py), [`AGENTS.md`](../AGENTS.md), [`docs/GOVERNANCE.md`](GOVERNANCE.md), [`docs/REVIEW_LOG.md`](REVIEW_LOG.md), [`docs/audit/AUDIT_LOG.md`](audit/AUDIT_LOG.md), and [`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md).
- **Verification Method:** Analytical log-linear / information-geometry derivations paired with standalone numerical & Monte Carlo spot checks (using `/home/oliver/code/HGSSE/.venv/bin/python`) for dual leverage projections, blanked-fibre GLMs, double-strand contingency involutions, `E3` estimated-prior covariance, and Wishart Rao–Scott rank deficiency.

---

## 1. Executive Verdict

**Verdict: `APPROVE WITH REVISIONS`** (`4 [CRITICAL]`, `8 [IMPORTANT]`, `5 [MINOR]`)

### High-Level Assessment
1. **Core Unification & Phasing Are Sound:** Unifying `E2`, `E3`, `C2`, and extra-coordinate contrasts `C1`/`C3` through prior-initialised I-projection (`u_S(\tilde m^q) = u_S(q)`), pairing a pure-NumPy/SciPy reference layer with C++20/OpenMP `nanobind` hot kernels, gating statistical policy locks in Phases 4–6 on empirical outcomes of `S1`–`S11`, and enforcing [`docs/GOVERNANCE.md`](GOVERNANCE.md) (zero hillclimbing/split-vault machinery, mandatory fresh-context leg reviews, oracle-fail tests, and a feature-complete external model audit before `M1`) are well designed.
2. **Verified Exact Formulas (Confirmed Correct on Interior Full-Rank Tables):**
   - **Haberman dual leverage weight:** On strictly positive unblanked tables ($\tilde m_x > 0\ \forall x$), $W = \operatorname{diag}(\tilde m)$ with $W^{-1}$ inside $1 - h_a = \tilde m_a^{-1} [B (B^\top W^{-1} B)^{-1} B^\top]_{aa}$ ($B = C^{\otimes r}$, $C^\top \mathbf{1} = 0$, $C^\top C = I_3$) is **exact** under both Poisson and multinomial sampling (because $\mathbf{1} \in \operatorname{col}(X) \perp \operatorname{col}(B)$), matching primal GLM projection $1 - \tilde m_a [X(X^\top W X)^{-1} X^\top]_{aa}$ to `6.7e-16`.
   - **`C1`/`C3` blanked-fibre equivalence:** Blanking the full label fibre `mask[a, :] = False` in a $4^r \times K$ table matches the exact $\mathrm{df} = K - 1$ Poisson GLM likelihood-ratio test for word-by-label homogeneity (verified to `6.0e-10` against BFGS GLM optimization for $K = 3$; for $K = 2$, `mask[a, :] = False` and single-cell `mask[a, 0] = False` yield identical $G^2_1$ because the fixed pooled word margin forces $\tilde m_1(a, 1) = n(a, 1)$, whereas for $K \ge 3$ full-fibre blanking is mandatory).
   - **Exact 1D fibre log-concavity:** On single-strand or asymmetric-mask tables, $w(t) = \prod_T 1/n_T(t)!$ has strictly decreasing adjacent ratio $r(t) = w(t+1)/w(t)$, guaranteeing strict log-concavity and exact endpoint attainment of Tarone $p_{\min}$.
3. **Why Revisions Are Required Before Launching Phase 1 Workers:** Four **`[CRITICAL]`** mathematical and data-contract defects—(i) palindromic double-strand table involution breaking `T1`, `T2a`/peeling, `T2b`, and `E1` far beyond self-conjugate words; (ii) naive row-slicing of $B$ failing on zero/blanked cells; (iii) primal IPF zeroing out blanked cells so $\hat\delta_a$ cannot be computed from `IPFResult`; and (iv) multi-GB RAM blowups in `E4` and sequence-level `BlockCountTables` plus 6-fold Wishart DF collapse in 2nd-order Rao–Scott—must be fixed in Phase 0 contracts and Phase 1–2 module specs before parallel coding begins.

---

## 2. Detailed Findings by Severity

### 2.1 `[CRITICAL]` Findings (Must Resolve Before Phase 1 Fan-Out)

#### `[CRITICAL-1]` Palindromic Double-Strand Symmetry Involution Breaks `T1`, `T2a`/Peeling, `T2b`, and `E1` Across Both Odd and Even Orders
- **Where:** `IMPLEMENTATION_PLAN.md` §1.3 #6 (line 41), §2.3 `CanonicalMaskMap` & `MaskCountTable` (lines 90, 92), §3 `stats-peel` & `calibration` (lines 115, 125); Proposal §3 (line 54).
- **Technical Problem:** The plan assumes palindromic masks ($S = \bar S$) only need canonical word list halving plus a `2x` variance factor on self-conjugate words ($a = \mathrm{rc}(a)$, which exist only at even $r$). In reality:
  1. **Palindromic masks occur at BOTH odd and even $r$** (every contiguous mask `{0,1}`, `{0,1,2}`, `{0,1,2,3}`, `{0,1,2,3,4}` and every reversal-symmetric gapped mask `{0,2}`, `{0,2,4}`, `{0,1,3,4}`, etc.). While asymmetric canonical masks ($S \ne \bar S$, mirror $\bar S$ dropped) have no internal table symmetry and retain full nominal $\mathrm{df} = 3^r$ (confirmed by simulation on `{0,1,3}`: $\mathrm{mean}(G^2) = 27.04$ vs $\mathrm{df}=27$), **every palindromic mask counted with `strand_mode == "both"` satisfies the deterministic involution $n_{\mathrm{both}}(\tau(x)) \equiv n_{\mathrm{both}}(x)$** where $\tau(x) = \mathrm{rc}(x)$.
  2. **Exact double-strand residual covariance:** Writing $n_{\mathrm{both}} = (I + P_\tau) n_{\mathrm{fwd}}$, diagonal matrix algebra gives the exact identity $(I + P_\tau) W_{\mathrm{fwd}} (I + P_\tau) \equiv W_{\mathrm{both}} (I + P_\tau)$ **even when the forward strand violates Chargaff parity**. Propagating through the linearized I-projection operator yields, for independent loci:
     $$\operatorname{Cov}_{\mathrm{both}}\bigl(n_{\mathrm{both}} - \tilde m_{\mathrm{both}}\bigr) = \Sigma_{\mathrm{nom}} + \Sigma_{\mathrm{nom}} P_\tau, \qquad \Sigma_{\mathrm{nom}} = B (B^\top W_{\mathrm{both}}^{-1} B)^{-1} B^\top.$$
  3. **Four concrete failures if unaddressed:**
     - **`T1` mask $G^2$ miscalibration:** $P_\tau$ splits $\operatorname{col}(B)$ into a $\tau$-antisymmetric subspace $V_-$ with **zero variance** and a $\tau$-symmetric subspace $V_+$ with eigenvalue **2**. Thus $G^2(S; q) \xrightarrow{d} 2\,\chi^2_{d_+(r)}$ rather than $\chi^2_{3^r}$, with exact closed-form degrees of freedom:
       $$d_+(r) = \begin{cases} \dfrac{3^r + 3^{r/2}}{2} & r \text{ even } (r=2 \to 6,\ r=4 \to 45), \\[6pt] \dfrac{3^r - 3^{(r-1)/2}}{2} & r \text{ odd } (r=3 \to 12,\ r=5 \to 117). \end{cases}$$
       *(Verified by i.i.d. Monte Carlo at $r=2$: empirical $\mathrm{mean}(G^2) = 12.20,\ \mathrm{var}(G^2) = 47.50$, matching $2\chi^2_6$ `[12, 48]` and failing $\chi^2_9$ `[9, 18]`.)*
     - **`T2b` non-self-conjugate variance error:** $\operatorname{Var}_{\mathrm{both}}(n_a - \tilde m_a) = (\Sigma_{\mathrm{nom}})_{a,a} + (\Sigma_{\mathrm{nom}})_{a, \mathrm{rc}(a)}$ for **all** words $a$. On uniform tables this equals $[1 + (-1/3)^{d_H(a, \mathrm{rc}(a))}] (\Sigma_{\mathrm{nom}})_{a,a}$: `2` when $a = \mathrm{rc}(a)$ ($d_H=0$), **`2/3 = 0.667`** when $d_H=1$ (e.g. `AAT`/`ATT` at $r=3$; Monte Carlo naive $\mathrm{mean}(z^2) = 0.639$ vs corrected `0.960`), `10/9` when $d_H=2$ (e.g. `AC`/`GT`; Monte Carlo `1.132`), `8/9` for `ACGA`/`TCGT`, etc.
     - **`T2a` single-cell blanking & peeling corruption:** On a palindromic mask, $a$ and $\mathrm{rc}(a)$ sit in the *same* $4^r$ table and represent one hypothesis. Blanking only cell $a$ leaves $\mathrm{rc}(a)$ active; when $d_H(a, \mathrm{rc}(a)) = 1$ (`AAT`/`ATT`), $\mathrm{rc}(a)$ shares an $(r-1)$-margin with $a$, biasing $\hat\delta_a$ by **37%** on a noise-free planted spike ($\hat\delta_a = 0.2511$ vs true $\lambda = 0.4000$), deflating null $G^2_1$ to `0.640`, and leaving the twin spike at $\mathrm{rc}(a)$ unpeeled!
     - **`E1` ($2^r$ exact 1D fibre & Tarone $p_{\min}$) breakdown:** On raw `n_both` palindromic tables, self-conjugate words have even-integer counts $2 n_{\mathrm{fwd}}(a)$ (inflating $2^r$ Wald $z^2$ to `2.02` on `ACGT` and invalidating the hypergeometric factorial PMF), while $d_H < r$ pairs (`AAT`/`ATT`) increment two cells of the $2^r$ table simultaneously per locus ($z^2 = 0.64$).
     - **Contract omission:** `MaskCountTable` and `BlockCountTables` do not record `strand_mode` / `is_strand_folded`, so `stats.py` and `fibre.py` cannot distinguish a single-strand table from a double-strand palindromic table.
- **Recommended Fix:**
  1. Add `strand_mode: Literal["single", "both"]` and `n_loci: int` (distinct from `counts.sum()`) to `MaskCountTable` and `BlockCountTables`, and add `rc_word_perm: np.ndarray` (length $4^r$) + `canonical_orbits: tuple[tuple[int, ...], ...]` to `CanonicalMaskMap`.
  2. Whenever `mask.is_palindromic and strand_mode == "both"`:
     - **`T1`:** Report $G^2_{\mathrm{adj}} = \frac{1}{2} G^2(S; q)$ tested against $\chi^2_{\mathrm{df}}$ with $\mathrm{df} = d_+(r)$ (or $\dim(\ker(B_0) \cap V_+)$ when cells are zero/blanked).
     - **`T2a` & Peeling:** Always blank the full conjugate orbit $O(a) = \{a, \mathrm{rc}(a)\}$ (`1` cell if self-conjugate, `2` cells otherwise) and set $G^2_1(S, a) = \frac{1}{2}[G^2(\mathcal{M}_0) - G^2(\mathcal{M}_1^{O(a)})] \sim \chi^2_1$ (verified exact: $\hat\delta_a = 0.4000$, null mean `0.960`). Halve `T2c` cell deviance on self-conjugate words ($d_{\mathrm{both}}(a) = \frac{1}{2}\sum_{x \in O(a)} d(x) \le G^2_1(S, a)$).
     - **`T2b`:** Use $(\Sigma_{\mathrm{nom}})_{a,a} + (\Sigma_{\mathrm{nom}})_{a, \mathrm{rc}(a)}$ for every word on a palindromic double-strand table (which automatically yields $2 (\Sigma_{\mathrm{nom}})_{a,a}$ for self-conjugate words, making a separate ad-hoc `2x` patch in `calibration.py` unnecessary except for empirical overlap validation).
     - **`E1` / Tarone:** Flag strict exact 1D fibre + Tarone $p_{\min}$ as exact on `strand_mode == "single"` and on asymmetric masks ($S \ne \bar S$); for palindromic masks in `strand_mode == "both"`, either collapse forward-strand unique-locus indicators for $\{a \lor \mathrm{rc}(a)\}$ or restrict to asymptotic strand-corrected Wald/LR in `S1`/`S7`.

---

#### `[CRITICAL-2]` Dual Null-Space Basis `B` Under Zero or Blanked Cells: Row-Slicing `B[active]` Gives Wrong Leverage and Wrong DF
- **Where:** `IMPLEMENTATION_PLAN.md` §1.3 #2 (line 37) and §3 `stats-peel` (line 115).
- **Technical Problem:** The plan instructs: *"When zero/blanked cells exist, restrict the design/null-space to positive support (SVD/QR fallback) so $1 - h_a$ remains exact."* Because $B = C^{\otimes r}$ spans the **null space** $\ker(X^\top)$ of the primal design matrix $X$, restricting $X$ to active positive support $S_+$ ($X_+ = X[S_+, :]$) does **not** correspond to slicing rows $B_+ = B[S_+, :]$. By $X^\top v = X_+^\top v_+ + X_0^\top v_0$, a vector $v_+ \in \mathbb{R}^{S_+}$ lies in $\ker(X_+^\top)$ iff its zero-padded extension $(v_+, 0)$ lies in $\operatorname{col}(B)$—meaning $v_+ = B_+ \gamma$ **subject to $B_0 \gamma = 0$**, where $B_0 = B[S_0, :]$ are the rows on zero/blanked cells $S_0$. Naively using `B[S_+, :]` after blanking 2 cells at $r = 3$ retains column rank `27` instead of `25` and produces a leverage error of `0.163`.
- **Recommended Fix:**
  1. Let $S_0 = \{x : \neg\text{mask}_x \lor \tilde m_x \le \epsilon_{\mathrm{zero}}\}$ and $S_+ = \Sigma^r \setminus S_0$.
  2. Compute an orthonormal basis $N_0 \in \mathbb{R}^{3^r \times d_{\mathrm{eff}}}$ for $\ker(B[S_0, :])$ via SVD of $B[S_0, :]$ (dimension $|S_0| \times 3^r \le 1024 \times 243$, `< 0.5 ms`).
  3. Set $\tilde B_+ = B[S_+, :] N_0$ and $\Sigma_+ = \tilde B_+ (\tilde B_+^\top W_+^{-1} \tilde B_+)^{-1} \tilde B_+^\top$, so $1 - h_a = \tilde m_a^{-1} (\Sigma_+)_{a,a}$ for $a \in S_+$ (verified against primal `pinv(X_+.T @ W_+ @ X_+)` to `1.6e-15`).
  4. Use $d_{\mathrm{eff}} = \operatorname{ncol}(N_0) = 3^r - \operatorname{rank}(B_0)$ (or $\dim(\ker(B_0) \cap V_+)$ on double-strand palindromic tables) as the exact `IPFResult.effective_df`, and guard `T2a` / peeling with $1 - h_a > 10^{-10}$ (if $1 - h_a = 0$, cell $a$ is already deterministically fixed by margins, $\Delta\mathrm{df} = 0$, and $\delta_a$ is unidentifiable).

---

#### `[CRITICAL-3]` Primal IPF Zeros Blanked Cells (`expected[a] == 0`), Blocking $\hat\delta_a$, `se_delta`, and `C1`/`C3` Contrast Effect Sizes
- **Where:** `IMPLEMENTATION_PLAN.md` §2.3 `IPFResult` (line 94), §3 `ipf-priors` / `stats-peel` / `contrasts-core` (lines 114–115, 127); `source_data/sparse_kmer_claim_checks.py` (line 29).
- **Technical Problem:**
  1. In `sparse_kmer_claim_checks.py`, structural-zero blanking sets `m = m * mask`, so `IPFResult.expected[a]` is `0.0` on every blanked cell. Yet `stats.py` must compute $\hat\delta_a = \log(n_a / \tilde m_1^{(-a)}(a))$ ("the log ratio of $n_a$ to what the lower-order terms fitted on the other cells predict for cell $a$", Proposal §4.2).
  2. One cannot recover $\tilde m_1^{(-a)}(a)$ post-hoc by applying `top_interaction(log(expected))` whenever two or more cells are blanked (which happens immediately at `peel_step >= 2`, under palindromic orbit blanking `O(a)`, and under `C1`/`C3` full-fibre blanking `mask[a, :] = False`) or whenever any face/margin zero exists (`log(0) = -inf`).
  3. Furthermore, when $n_a = 0$ or when $n_a = \min_i n_{S\setminus\{i\}}(a_{-i})$ (so blanking cell $a$ leaves a zero sub-margin $n_{S\setminus\{i\}}^{(-a)}(a_{-i}) = 0$), $G^2_1$ remains finite and valid, whereas the unconstrained MLE is $\hat\delta_a = \pm\infty$ (`se_delta = inf`), which will produce `inf / inf = NaN` in minimum-effect testing $z = (|\hat\delta| - \delta_0)/\mathrm{SE}$ (`calibration.py`) and meta-analysis (`C8`).
- **Recommended Fix:**
  1. Maintain cumulative log-scaling potentials $\alpha_i(x_{-i})$ for each fitted margin $i$ inside `ipf.py` (applying `mask` only when summing active denominators, or updating in log-domain when margins are extreme), and add `extrapolated_expected: np.ndarray` ($\tilde m_{\mathrm{extrap}}(x) = q(x)\exp(\sum_i \alpha_i(x_{-i}))$) and `log_potentials: tuple[np.ndarray, ...] | None` to `IPFResult`.
  2. In `C1`/`C3` with `mask[a, :] = False`, note that the pooled word potential $\alpha_L(a)$ has `0/0` margin (arbitrary gauge), while differential interaction contrasts across labels $\hat\Delta_{a,\ell - \ell'} = \log(n_{a,\ell}/n_{a,\ell'}) - [\log(q_{a,\ell}/q_{a,\ell'}) + \sum_{i=1}^r (\alpha_i(a_{-i},\ell) - \alpha_i(a_{-i},\ell'))]$ are gauge-invariant and exact.
  3. Add `delta_is_boundary: bool` to `WordTestResult` and define a clean Haldane–Anscombe (`+0.5`) regularized fallback (or signed score-test fallback) when $n_a = 0$ or $\tilde m_1^{(-a)}(a) = 0$ so `min_effect_delta0` never produces `NaN`.

---

#### `[CRITICAL-4]` RAM OOMs in `E4` Gap-Stratified Tables & Sequence-Level `BlockCountTables`, Plus 6× Wishart DF Collapse in 2nd-Order Rao–Scott
- **Where:** `IMPLEMENTATION_PLAN.md` §2.3 `BlockCountTables` (line 93), §3 `io-counter` (line 113), `calibration` (line 125), `contrasts-core` (line 127).
- **Technical Problem:**
  1. **`E4` gap-stratified table explosion in Phase 1:** A mask $S$ of order $r$ and span $L_{\mathrm{span}} \le w$ has $g = L_{\mathrm{span}} - r$ gaps, requiring $4^g \times 4^r = 4^{L_{\mathrm{span}}}$ cells. At $w = 13$, **one** mask table takes $4^{13} \times 8\text{ B} = \mathbf{536\text{ MB}}$ (`> 100 GB` across span-13 masks, exceeding the 15 GB WSL machine). Statistically, for $w = 12, r = 2$ ($4^{10} = 1,048,576$ strata), a 4.64 Mbp *E. coli* genome averages **4.4 windows per $4\times 4$ stratum** (`0.27` per cell), leaving >99% of strata singular. Moreover, `MaskCountTable` has no shape contract for `E4`, and every mask of span $L_{\mathrm{span}}$ is simply an axis permutation/reshape of one contiguous $L_{\mathrm{span}}$-mer table.
  2. **Dense `BlockCountTables` OOM when `block_unit == "sequence"`:** Storing `(B,) + (4,)*r` in `float64` across 330 $r=5$ masks takes **27 GB** for $B = 10,000$ ChIP peaks (`DEV_DATA_CATALOG.md` Item 6) and **192–324 GB** for $B = 71,103\text{–}120,000$ MPRA/SELEX sequences (Items 7, 9).
  3. **2nd-order Rao–Scott Wishart rank collapse:** At $r = 5$ ($d = 3^5 = 243$) with $B_{\mathrm{blocks}} = 50$ genomic 100-kb blocks ($\nu = 49 < d$), the empirical score covariance matrix $\hat M_{\mathrm{RS}}$ has rank $\le 49$ (at least 194 zero eigenvalues). Under Wishart theory, $E[\operatorname{tr}(\hat M^2)] = (1 + \frac{1}{\nu})\operatorname{tr}(\Lambda^2) + \frac{1}{\nu}(\operatorname{tr}\Lambda)^2$; even under pure i.i.d. data ($\Lambda = I_{243}$), naive plug-in Satterthwaite $\widehat{\mathrm{df}}_{\mathrm{eff}} = (\operatorname{tr}\hat M)^2 / \operatorname{tr}(\hat M^2)$ collapses from **$243$ to $40.6$** (and at $B_{\mathrm{blocks}} = 250$, to **$122.7$**—still off by $2\times$!).
- **Recommended Fix:**
  1. **`E4`:** Remove unconstrained `E4` table materialization from Phase 1 `io-counter`. Implement `E4` in Phase 2 `calibration.py` by counting a single contiguous $L_{\mathrm{span}}$-mer table and reshaping per mask, gated by `ScanConfig.e4_max_span: int = 8` (or `e4_max_gaps: int = 4`, max $4^8 \times 8\text{ B} = 512\text{ KB}$), which covers all `S2` gapped Markov benchmarks while raising an explicit error/warning on unviable large spans.
  2. **`BlockCountTables` & Sequence-Permutation Max-T:** Store `block_counts` as `int32`/`uint32` and cap `max_blocks: int = 256` (deterministically grouping whole sequences into $\le 256$ balanced macro-blocks when `n_seqs > max_blocks`; max `1 MB` per $r=5$ mask). For `contrasts.py` sequence-label permutation max-T, pre-draw the `(n_seqs, n_perm)` label matrix once from `seed` and stream **one mask at a time**, updating a lightweight `MaxTAccumulator` (`shape (n_perm,)`, `< 8 MB` total RAM).
  3. **Rao–Scott:** Center block scores with unequal-block-length weights $u_b - \frac{N_b}{N} u_{\mathrm{tot}}$ (with factor $\frac{B}{B-1}$ on summed block deviations); use **1st-order Rao–Scott** ($\bar\lambda = \operatorname{tr}(\hat M)/d$, unbiased for all $B \ge 2$) whenever $B - 1 < 2 d$, and use the unbiased Wishart U-statistic estimator $\widehat{\operatorname{tr}(\Lambda^2)} = \frac{\nu^2}{(\nu-1)(\nu+2)}[\operatorname{tr}(\hat M^2) - \frac{1}{\nu}(\operatorname{tr}\hat M)^2]$ (with variance-floor guard) when 2nd-order Satterthwaite is requested.

---

### 2.2 `[IMPORTANT]` Findings (Should Fix in Phase 0 Contracts & Phase 1–2 Specs)

#### `[IMPORTANT-1]` IPF Relative-Change Stopping Rule Fails to Terminate Cleanly on Boundary / Face Zeros
- **Where:** `IMPLEMENTATION_PLAN.md` §1.3 #1 (line 34), §3 `ipf-priors` (line 114).
- **Technical Problem:** For $r \ge 3$, positive $(r-1)$-margins can still yield boundary/face zeros where $m_x^{(t)} \to 0$ geometrically (e.g. $m_x^{(t+1)} \approx 0.5\, m_x^{(t)}$) or algebraically $O(1/t)$ (Darroch & Ratcliff 1972; Fienberg & Rinaldo 2012). On any cell converging to zero, raw relative iterate change $|m_x^{(t+1)} - m_x^{(t)}| / m_x^{(t)} \approx 0.5$ **never falls below `tol=1e-10`** until float64 underflow (`~1074` iterations), falsely marking valid fits as `converged=False`.
- **Recommended Fix:** Converge primarily on relative margin error $\max_i \|m_{S\setminus\{i\}} - n_{S\setminus\{i\}}\|_\infty \le \mathrm{tol} \cdot \max(1, N / 4^{r-1})$ paired with scale-floored iterate change $\max_x |m_x^{(t+1)} - m_x^{(t)}| / \max(m_x^{(t)},\ \mathrm{tol} \cdot N / 4^r) \le \mathrm{tol}$. Classify cells with $\tilde m_x \le \epsilon_{\mathrm{zero}}$ (e.g. $10^{-11} N / 4^r$) after margin convergence as `has_boundary_zeros = True` and include them in $S_0$ for `[CRITICAL-2]`.

#### `[IMPORTANT-2]` `E3` Transfer-Matrix State Contraction, Prior Support Positivity (`E3` & `C2`), Double-Strand Symmetry, and Pierce Variance Deflation
- **Where:** `IMPLEMENTATION_PLAN.md` §1.3 #3 (line 38), §3 `ipf-priors` & `calibration` (lines 114, 125).
- **Technical Problem:**
  1. **Partial-overlap contraction bug risk:** When $m = \min(r-1, \mathrm{span}-2) \ge 2$ (note: $m = r - 2$ for contiguous masks—giving $m = 0$ i.i.d. independence for $r=2$ contiguous—and $m = r - 1$ for *every* gapped mask), consecutive mask positions can satisfy $s_{j+1} - s_j < m$, overlapping inside the $m$-mer state. Raising a transition matrix to gap powers without tracking in-window observed bases causes subtle indexing bugs.
  2. **Zero-prior support crash (`G^2 = +inf`) in `E3` and `C2`:** Csiszár I-projection requires $\operatorname{supp}(n) \subseteq \operatorname{supp}(q)$. In `C2` (background corpus as prior $q$) or unsmoothed `E3` on small corpora, any word with $q(x) = 0$ and $n_{\mathrm{fg}}(x) > 0$ forces $\tilde m_x = 0$, yielding `n * log(n / 0) = +inf`.
  3. **Double-strand symmetry in `E3`:** Under `strand_mode == "both"`, fitting $\hat T$ on forward strand only (or edge asymmetry between initial $\pi_m$ and final $m$-mer margins on short 20–40 bp reads) breaks $q_S(\mathrm{rc}(x)) = q_S(x)$ on palindromic masks.
  4. **In-sample estimated-prior variance deflation (`S2`):** Numerical simulation of `E3` on order-1 ($S=\{0,2\}$, $\mathrm{df}=9$) and order-2 ($S=\{0,1,3\}$, $\mathrm{df}=27$) Markov sequences shows that plugging in-sample $\hat q_S$ **deflates** null $G^2$ by ~15–20% ($\mathrm{mean}(G^2) = 7.71$ vs `9.48`, and `22.17` vs `26.79`) because $\hat q_S$ and $n_S$ share positively correlated overlapping windows (Pierce 1982). Holding $\hat q_S$ fixed during block jackknife misses $\operatorname{Cov}(n_S^{(b)}, \hat q_S^{(b)})$.
- **Recommended Fix:**
  1. Implement `E3` marginalization as the exact 10-line forward DP: start from $\pi_m(x_0 \dots x_{m-1})$ (returning uniform $q$ immediately when $m = 0$); for $t = m-1 \dots s_r - 1$, multiply by $T(x_{t+1} \mid x_{t-m+1 \dots t})$ and sum out axis $(t - m + 1)$ iff $(t - m + 1) \notin S$; finally sum out remaining $\{s_r - m + 1 \dots s_r - 1\} \setminus S$ (`<= 2 MB` tensor at $r=5, m=4$).
  2. Default to positive Jeffreys/Dirichlet pseudocount $\alpha = 0.5$ in both `E3` and `C2` (`prior_pseudocount: float = 0.5` in `ScanConfig`), asserting $q(x) > 0$ on $\operatorname{supp}(n)$.
  3. Under `strand_mode == "both"`, fit `E3` $(m+1)$-mers on both strands and symmetrize $q_S \leftarrow \frac{1}{2}(q_S + \tau q_S)$ on palindromic masks.
  4. Pass contiguous $(m+1)$-mer block counts to `calibration.py` in `E3` mode so `S2` can compare fixed-$\hat q$ vs leave-one-block-out $\hat q^{(-b)}$ variance scaling.

#### `[IMPORTANT-3]` Unspecified `N`-in-Gap Skipping & Chunk-Boundary Semantics Between Python, C++20, Soft-Masking, and `E4`
- **Where:** `IMPLEMENTATION_PLAN.md` §3 `io-counter` (line 113) and `cpp-kernels` (line 128).
- **Technical Problem:** If base $x_{t+g}$ is ambiguous/masked (`255`) at an *unobserved gap* $g \notin S$ while all mask bases $\{x_{t+s_j} : s_j \in S\}$ are valid `{0..3}`, checking all `span(S)` bases vs checking only mask offsets `s_j in S` changes table counts. If `counting.py` checks only `s_j in S` while `count_kernels.cpp` uses a span-wide `N`-free rolling bitmask, `< 1e-10` C++/Python parity will fail on every sequence containing `N`s or soft-masked repeats. Similarly, chunk-boundary window assignment must guarantee `block_counts.sum(axis=0) == counts` identically.
- **Recommended Fix:** Freeze in Phase 0: (i) for `E1`–`E3`, a window start $t$ (`0 <= t <= L - span(S)`) is valid for mask $S$ iff `x[t + s_j] < 4` for all `s_j in S` (matching Proposal §3 line 52; encode in C++ via a rolling `uint16_t` invalid-base bitmask tested against `mask_bitpattern`); (ii) for `E4`, all bases in `0..span(S)-1` must be `< 4`; (iii) assign window $t$ to block `t // block_size` (within each contig) so `block_counts.sum(axis=0) == counts` holds identically.

#### `[IMPORTANT-4]` `T2a` Full-Scan & Leave-One-Block-Out IPF Bottlenecks (Need `T2b` Screening, $\tilde m_0$ Warm-Start, and Linearized Jackknife)
- **Where:** `IMPLEMENTATION_PLAN.md` §3 `stats-peel` (line 115), `calibration` (line 125), `cpp-kernels` (line 128).
- **Technical Problem:** At $(w, k) = (13, 5)$, there are $793$ masks and $567,616$ words.
  - Running cold-started blanked `T2a` IPF on all $567,616$ words takes ~14 minutes in pure NumPy and ~2–3 hours across 1,000 permutation/bootstrap replicates even in C++.
  - Running leave-one-block-out blanked `T2a` IPF across 200 blocks in `calibration.py` would require $1.1 \times 10^8$ IPF fits.
- **Recommended Fix:**
  1. Compute exact `T2b` Haberman score $z_a$ for **all** words from the single $\mathcal{M}_0$ fit per mask ($793$ IPF fits + $793$ Cholesky solves of size $\le 243 \times 243 \implies \sim 1\text{ s}$ in NumPy, `< 50 ms` in C++).
  2. Add `t2a_screen_z: float = 2.5` to `ScanConfig` (settable to `0.0` for exhaustive small-family tests) so exact blanked `T2a` IPF (`g2_1`, `delta_hat`) runs only on candidate words with $|z_a| \ge z_{\mathrm{screen}}$ and during peeling.
  3. **Warm-start $\mathcal{M}_1$ IPF at `init = m0`** rather than `init = q`: because $\tilde m_0(x) = q(x)\prod_i \psi_i^{(0)}(x_{-i})$ already lies in the same exponential family fiber ($u_S(\tilde m_0) = u_S(q)$), warm-starting blanked IPF from $\tilde m_0$ converges to the **exact same I-projection** $\tilde m_1^q$ in 3–6 iterations instead of ~40.
  4. In `calibration.py`, compute per-word block-jackknife variance for all $4^r$ words simultaneously via one matrix product per mask using the linearized influence operator $r^{(b)} = \tilde B_+ (\tilde B_+^\top W_+^{-1} \tilde B_+)^{-1} u_b$ (`~1 ms/mask`), reserving LOO-IPF refits for optional top-hit verification.

#### `[IMPORTANT-5]` Mathematical Underspecification of Rung 1, Rung 2, and `delta_diff` in `contrasts.py`
- **Where:** `IMPLEMENTATION_PLAN.md` §2.3 `ContrastResult` (line 97), §3 `contrasts-core` (line 127); Proposal §7.1 (lines 186–194).
- **Technical Problem:**
  1. **Rung 2 ("Differential beyond differential composition")** has no mathematical formula in either the proposal or the plan, inviting incompatible guesses by `contrasts-core`.
  2. **Rung 1 ("Fisher on word-present × label")** works on multi-sequence sets (ChIP/SELEX, $N_{\mathrm{seq}} = 10^4$), but degenerates to a $2\times 2$ table of total sample size $N = 2$ when comparing two single-contig bacterial genomes (`DEV_DATA_CATALOG.md` Items 1–3)!
  3. **`ContrastResult.delta_diff`:** The joint $4^r \times 2$ $\mathcal{M}_1$ interaction $\hat\Delta_{\mathrm{joint}}$ (enforcing $u_S^{\mathrm{fg}} = u_S^{\mathrm{bg}}$ on $x \ne a$) differs slightly from the quick two-table estimator $\hat\delta_{\mathrm{fg}} - \hat\delta_{\mathrm{bg}}$ (enforcing $u_S^{\mathrm{fg}} = 0$ and $u_S^{\mathrm{bg}} = 0$ separately on $x \ne a$).
- **Recommended Fix:**
  1. Generalize `ipf.py` to accept an optional list of margin axis-tuples `margins: Sequence[tuple[int, ...]] | None = None` (defaulting to all $(d-1)$-subsets). Then Rungs 1–3 on the $4^r \times K$ table become three nested hierarchical log-linear models using the exact same IPF + `mask[a, :] = False` engine:
     - **Rung 1 (window mode):** margins `{ (r,), (0,...,r-1) }` (corpus totals + pooled $4^r$ word counts; tests raw word-frequency homogeneity), paired with **per-sequence presence $2\times 2$ Fisher exact** whenever $\min_\ell N_{\mathrm{seq},\ell} \ge 20$.
     - **Rung 2 (composition-adjusted):** margins `{ (0, r), (1, r), ..., (r-1, r), (0,...,r-1) }` (per-label single-base composition at every mask position + pooled $4^r$ word counts).
     - **Rung 3 (full lattice `C1`/`C3`):** all $r$-way margins of the $(r+1)$-way table.
  2. Define `delta_diff` explicitly as the joint $\mathcal{M}_1$ log-odds contrast (matching `g2_contrast`), while keeping `delta_fg` and `delta_bg` from the single-corpus $\mathcal{M}_1$ fits (or storing `quick_delta_diff = delta_fg - delta_bg` alongside `joint_delta_diff`).

#### `[IMPORTANT-6]` Exact 1D Fibre Mode Search, Geometric Tail Truncation, Tie Tolerance, and Tarone–`mid-p` Incompatibility
- **Where:** `IMPLEMENTATION_PLAN.md` §1.3 #5 (line 40), §3 `fibre-exact` (line 116) & `multiplicity` (line 126).
- **Technical Problem:**
  1. In probability-ordered ("minlike") two-sided exact tests $p = \sum_{t : P(t) \le P(t_{\mathrm{obs}})} P(t)$, floating-point rounding in `lgamma` on symmetric fibres can make the opposite tail point `1e-15` larger than `P(t_obs)`, dropping the opposite tail and underestimating the $p$-value by **$2\times$**.
  2. If `p_min_tarone` uses probability-ordering ($\min(P(t_{\min}), P(t_{\max}))$) while `p_value` uses doubled one-sided ($2\min(P_{\le}, P_{\ge})$), `p_min_tarone <= p_value` can be violated or lose $2\times$ pruning power; conversely, pairing `mid-p` with Tarone pruning violates strict FWER control.
- **Recommended Fix:**
  1. Find the exact integer mode $t^* \in [t_{\min}, t_{\max}]$ by $O(r \log(t_{\max}-t_{\min}+1))$ binary search on $\log r(t) = \sum_{s_T=-1}\log n_T(t) - \sum_{s_T=+1}\log(n_T(t)+1) \ge 0$, and expand outward until geometric remainder bounds $w(t_+) r(t_+)/(1 - r(t_+))$ and $w(t_-) q(t_-)/(1 - q(t_-))$ ($q(t_-)=1/r(t_--1)$) are $< 10^{-16} \sum_{\mathrm{kept}} w(t)$.
  2. Include a relative tie tolerance `log_w(t) <= log_w(t_obs) + 1e-12` in minlike two-sided sums, compute `p_min_tarone` with the identical tail rule as `p_value` (asserting `p_min_tarone <= p_value + 1e-15`), and disallow `mid_p=True` when `tarone_mode == "exact"`.

#### `[IMPORTANT-7]` Real-Data Loader Gaps Surfaced by `DEV_DATA_CATALOG.md` (Soft-Masking, `.gz`, FASTQ, CRLF, RNA `U`, Deduplication)
- **Where:** `IMPLEMENTATION_PLAN.md` §3 `io-counter` (line 113); [`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) §4 Items 5, 7, 8, 9.
- **Technical Problem:** Local validation datasets have properties not covered by `io.py`'s current spec ("FASTA/multi-FASTA/plain-text loader"):
  - *P. falciparum* 3D7 (`e5`, Item 5) and `dimont-example.fa` (Item 9) have up to **61% soft-masked lowercase repeats** (`a,c,g,t`).
  - HT-SELEX (`data/selex`, Item 7) has **25%–51% PCR duplicate reads**, and multi-round CTCF/MAX SELEX + RBFOX2 RBNS are **`.fastq.gz`** (with RNA `U`/`u` in RBFOX2).
  - `promos_with_randoms/*.fa` (Item 8) uses **Windows CRLF (`\r\n`)** line endings.
  - Vaishnav MPRA (Item 9) has fixed 5'/3' flanking adapters (`trim_5p`, `trim_3p` needed).
- **Recommended Fix:** Add transparent `.gz` opening, FASTQ (`@`/`+` 4-line record) support, `\r\n` stripping, `U/u -> T (3)` translation, `lowercase_policy: Literal["upper", "mask"] = "upper"`, `dedup_sequences: bool = False`, and optional `(trim_5p, trim_3p)` adapter trimming to `io.py` and `ScanConfig`.

#### `[IMPORTANT-8]` Replace Per-Sequence Python Lists and 567k `WordTestResult` Objects with Contiguous CSR & Struct-of-Arrays Containers
- **Where:** `IMPLEMENTATION_PLAN.md` §2.3 `Corpus`, `WordTestResult`, `ContrastResult` (lines 91, 96–97).
- **Technical Problem:**
  1. Storing 71k–351k short MPRA/SELEX reads as `list[np.ndarray]` in `Corpus` incurs heavy Python object overhead and slow `nanobind` list-marshaling into C++20 kernels.
  2. Instantiating `567,616` `WordTestResult` Python dataclasses + `tuple[int, ...]` objects per $(13, 5)$ scan allocates >1.5M Python heap objects (~300 MB RAM, ~2 s pure object overhead).
- **Recommended Fix:**
  1. Store `Corpus` sequences in a single contiguous `concat_bases: np.ndarray` (`uint8`) with `offsets: np.ndarray` (`int64`, shape `(n_seqs + 1,)`).
  2. Add vectorized struct-of-arrays scan tables `WordScanTable` and `ContrastScanTable` (`mask_idx: int32`, `order: uint8`, `word_code: uint16` encoding $0 \dots 4^r-1$, plus contiguous `float64` metric columns, ~35 MB at $(13,5)$, zero-copy convertible to Arrow/Parquet), keeping `WordTestResult` / `ContrastResult` for single-word helpers and top-hit iteration.

---

### 2.3 `[MINOR]` Findings & Proposal-Fidelity Refinements

1. **`[MINOR-1]` Three Small Proposal Omissions (`Kirkwood` ratio, `lowest_irreducible_order`, and `S2` smaller-span gapped explainers):**
   - Proposal §2 (line 30) states *"keep the Kirkwood ratio only as a descriptive effect size"*, which is missing from `WordTestResult`—add `kirkwood_log_ratio: float` (alternating sub-mask marginal frequency log-ratio, distinct from fitted $\hat\delta_a$).
   - Proposal §4.3 (line 105) asks to *"Report the lowest order at which a signal is irreducible"*—add a post-scan cross-order annotation in `pipeline.py` (strictly descriptive, **never** gating order-$r$ tests on order $r-1$).
   - Proposal §4.5 (line 138) includes a second `[open]` question (*"whether same-order gapped words of smaller span should also be explainers"*) omitted from the `S2` table row in `IMPLEMENTATION_PLAN.md` (line 144)—include a span-ordered gapped explainer check in `S2`. Also enforce `min(orders) >= 2` in `ScanConfig`.
2. **`[MINOR-2]` WSL Toolchain & Local Comparator Inventory Alignment:**
   - Local inspection confirmed `/home/oliver/code/HGSSE/.venv` already has `numpy`, `scipy`, `pytest`, `nanobind`, `scikit-build-core`, and `pyarrow`, with `cmake` and `ninja` inside `.venv/bin` (not `/usr/bin`), while **`matplotlib` is missing** from `HGSSE/.venv`. Include `cmake`, `ninja`, and `matplotlib` in Damask's `pyproject.toml` / `.venv` and ensure `.venv/bin` is on `PATH` during `nanobind` builds.
   - [`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) §3.2 confirmed `STREME`/`DREME`/`MEME 5.5.9`, `HOMER v5.1`, `lsgkm v0.1.1`, `sdust`, and `dustmasker` are installed locally, whereas background comparators `R'MES`, `RSAT dyad-analysis`, and `YMF` are **not installed**. Note in Phase 5 whether `R'MES` (open-source C++) will be built in an isolated scratch dir or substituted with an exact analytical Kleffe–Borodovsky / compound-Poisson contiguous-word baseline.
3. **`[MINOR-3]` Strict Acyclic Module DAG & Exclusive Verifier Test Files:**
   - Lock the import hierarchy `types -> masks -> io -> counting -> {ipf, priors, fibre} -> stats -> {calibration, contrasts, multiplicity} -> pipeline -> cli` (passing pre-counted contiguous `k`-mer tables from `counting` into `priors` rather than importing `counting` inside `priors`, and exposing a `NullSpaceFisher` helper in `stats` for `calibration` and `contrasts`).
   - Assign exclusive test paths `tests/test_p1_verifier_parity.py` to `verifier-p1` and `tests/test_oracle_fail.py` to `verifier-p2` so verifiers never edit author-owned test files concurrently.
4. **`[MINOR-4]` Exploration-Mode Multiplicity Threshold Metadata (Proposal §6 line 172):**
   - Have `multiplicity.py` return a `MultiplicitySummary` (`family_size_raw`, `family_size_tarone`, `bonferroni_p`, `holm_cutoff_p`, `bh_cutoff_p`, `order_budgets`) alongside adjusted $p$-values so exploration-mode raw-$p$ plots can draw exact cutoffs without filtering rows.
5. **`[MINOR-5]` Governance, Later-Phase Adaptivity & Shell Courtesy:**
   - **Governance check:** `AGENTS.md` and `docs/GOVERNANCE.md` cleanly exclude all `Multicollis-maximalis` hillclimbing/split-vault machinery, define sharp fresh-context review triggers (`REVIEW_LOG.md`), and enforce a clear feature-complete external model audit (`AUDIT_LOG.md`) before `M1`. Phases 4–6 are appropriately adaptive rather than over-specified.
   - Add one operational note to worker briefs: Windows PowerShell 5.1 is the outer shell (do not use `&&`/`||` outside `wsl -- bash -c '...'`), and parallel pytest/benchmark workers should set `OMP_NUM_THREADS=4` to respect the 24-core / 15 GB WSL workstation budget (`GOVERNANCE.md` §6.2).

---

## 3. Concise Phase-0 Contract Checklist (Before Launching Phase 1 Workers)

Complete these additions in `src/damask/types.py` and `src/damask/masks.py` during **Phase 0** so all five Phase 1 workers and four Phase 2 workers compile against stable, zero-rework interfaces:

- [ ] **1. Contiguous CSR `Corpus`:** `concat_bases: np.ndarray` (`uint8`, `A=0,C=1,G=2,T=3,N=255`), `offsets: np.ndarray` (`int64`, shape `(n_seqs+1,)`), `seq_ids`, optional `labels`, `covariates`, `strata`, `strand_mode`.
- [ ] **2. Complete `CanonicalMaskMap` Orbit Metadata:** Include both odd- and even-$r$ palindromic detection (`mask.mirror() == mask`), `rc_word_perm: np.ndarray` (`uint16`, shape `(4**r,)`), `canonical_orbits: np.ndarray` / index arrays, and `is_self_conjugate: np.ndarray` (`bool`, shape `(4**r,)`).
- [ ] **3. Strand-Aware `MaskCountTable` & Macro-Blocked `BlockCountTables`:**
  - Add `strand_mode: Literal["single", "both"]` and `n_loci: int` (distinct from `counts.sum()`) to both types.
  - Use `int32`/`uint32` for `block_counts` (`shape (B,) + (4,)*r`), cap `max_blocks: int = 256` (macro-blocking whole sequences when `n_seqs > max_blocks`), and document the invariant `block_counts.sum(axis=0) == counts`.
- [ ] **4. Dual-Potential `IPFResult` & Margin-Subset `ipf()` Signature:**
  - Add `extrapolated_expected: np.ndarray` and optional `log_potentials: tuple[np.ndarray, ...] | None` to `IPFResult` so blanked-cell predictions $\tilde m_1^{(-a)}(a)$ are exact at all peel depths.
  - Include `margins: Sequence[tuple[int, ...]] | None = None` in `ipf()` so `contrasts.py` Rungs 1–3 share one solver.
- [ ] **5. Shared `NullSpaceFisher` Operator (`stats.py` $\to$ `calibration.py`, `contrasts.py`):**
  - Frozen dataclass holding `active_mask: np.ndarray`, `eff_basis: np.ndarray` ($\tilde B_+ = B[S_+] N_0$ with $N_0 = \operatorname{null}(B[S_0])$), `chol_inv_fisher: np.ndarray`, `diag_var: np.ndarray` (already incorporating $\Sigma_{a,a} + \Sigma_{a,\mathrm{rc}(a)}$ on double-strand palindromic tables), and `effective_df: int` ($d_+(r)$-adjusted when palindromic double-strand).
- [ ] **6. Vectorized `WordScanTable` / `ContrastScanTable` + `MaxTAccumulator`:**
  - Columnar struct-of-arrays scan tables (`mask_idx`, `order`, `word_code: uint16`, `obs`, `exp`, `delta_hat`, `delta_is_boundary`, `kirkwood_log_ratio`, `z_score`, `g2_1`, `leverage_1_minus_h`, `p_value`, `p_min_tarone`, `peel_step`) plus scalar `WordTestResult` / `ContrastResult` row views and a streaming `MaxTAccumulator` (`n_perm` max-stat vector).
- [ ] **7. Hardened `ScanConfig` Fields:**
  - Enforce `min(orders) >= 2`; add `lowercase_policy: Literal["upper", "mask"] = "upper"`, `dedup_sequences: bool = False`, `trim_5p: int = 0`, `trim_3p: int = 0`, `prior_pseudocount: float = 0.5`, `t2a_screen_z: float = 2.5`, `max_blocks: int = 256`, `e4_max_span: int = 8`, and freeze `N`-in-gap mask-offset-only validity for `E1`–`E3` (span-wide for `E4`).
- [ ] **8. Defer `E4` Counting/CMH Together to Phase 2 (`calibration.py`):**
  - Remove unconstrained `E4` table construction from Phase 1 `io-counter`, implementing `E4` via contiguous $L_{\mathrm{span}}$-mer reshape (`span <= e4_max_span`) inside Phase 2 `calibration.py`.
