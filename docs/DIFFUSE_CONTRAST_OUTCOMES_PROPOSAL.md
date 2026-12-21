# Diffuse Higher-Order Contrast Outcomes in Damask: Theory, Reporting & Biological Scope

> **Status:** `DRAFT FOR EXTERNAL REVIEW (v0.1)` — 2026-12-21
> **Related documents:** [`source_data/sparse_kmer_lattice_tests_proposal.md`](../source_data/sparse_kmer_lattice_tests_proposal.md) · [`sandbox/VALIDATION_SUMMARY.md`](../sandbox/VALIDATION_SUMMARY.md) · [`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) · [`docs/REVIEW_LOG.md`](REVIEW_LOG.md)
>
> **Scope Note (Explicit Exclusion):** **Nucleosome positioning / phasing is intentionally excluded** from this proposal's target applications, templates, spectra, and benchmark case studies. That problem has already been solved more simply outside Damask and should not be pitched as a Damask showcase.

---

## Executive Summary

A **diffuse higher-order tendency** ("texture" or "distributed grammar")—where mask-level top-order interaction structure is strongly significant across one or more masks/spans yet does *not* collapse into a compact consensus motif or PWM—is a **genuinely distinct, mathematically separable outcome** on the exact same prior-initialised I-projection lattice Damask already fits.

Three core observations anchor this proposal:

1. **Exact `(1/3)^r` single-word dilution theorem (§1.2):** For a pure symmetric diffuse interaction $u(x) = \epsilon \prod_{j=1}^r s_j(x_j)$ ($s_j \in \{\pm 1\}$), single-word non-centrality equals only $1/3^r$ of mask-level non-centrality (`0.111, 0.037, 0.012, 0.004` for $r = 2\dots 5$). A mask with $G^2_{\text{mask}} = 500$ at $r = 4$ ($p < 10^{-60}$) yields $\max_a |z_a| \approx 2.48$, producing **zero Holm-rejected words** while mask-level `T1` / `g2_mask` is overwhelmingly significant.
2. **Exact `(12/7)^r` Hamming-shadow trap (§1.3):** Conversely, a *single* focal word spike creates pre-peel Hamming shadows with effective contributing word count $N_{\text{eff}} = (12/7)^r$ (`2.94, 5.04, 8.64, 14.81` for $r = 2\dots 5$). Raw unpeeled word count or entropy therefore **cannot** separate focal motifs from diffuse textures—post-peeling residuals are mandatory.
3. **Confounder vulnerability demands a hard gate (§2):** Composition mixtures (`S5`, `S10`), strand-asymmetry mixtures (`S2`), tandem repeats/PCR duplicates (`S6`), Markov lag $> r-1$ (`S1`), gapped smaller-span shadows (`S2`), and $2^r$ alphabet-collapse leaks (`S4`) all mimic diffuse texture. Every diffuse call must pass an explicit admissibility checklist (`G0`–`G7`), report **order-specific** attribution (`r = 2` vs irreducible `r ≥ 3`), and preserve exact word-level FWER via a parallel **FWER-safe `MaskDecompositionCard`** (§3.5).

---

## 1. Statistical Foundation: Focal vs. Diffuse Duality on the I-Projection Lattice

### 1.1 Setup

On a canonical sparse mask $S$ of order $r$ (background table on $4^r$, or contrast table $X_S \times L$ on $4^r \times K$ focusing primarily on binary $K = 2$), let $u_S(x) \in \mathbb{R}^{4^r}$ denote the true top-order log-interaction in the orthogonal null-space basis $B_+ = B[S_+, :] N_0$ of dimension
$$d_{\text{eff}} \le 3^r \quad (\text{or } d_+(r) \in \{6, 12, 45, 117\} \text{ on palindromic double-strand masks } S = \bar S,\ r = 2\dots 5).$$
For binary contrast `C1` ($K = 2$), the differential interaction $u_{S,L}(x) = \Delta\delta_S(x)$ occupies the same effective dimension $d_{\text{eff}}$.

### 1.2 Exact `(1/3)^r` Divergence Between `T2a`/`T2b` and Omnibus `T1`/`g2_mask`

In the small-$\lambda$, uniform-prior limit, consider a pure symmetric product interaction
$$u(x) = \epsilon \prod_{j=1}^r s_j(x_j), \qquad s_j \in \{\pm 1\}, \quad \sum_{b \in \{A,C,G,T\}} s_j(b) = 0.$$
Then:
- Mask omnibus non-centrality is $G^2_{\text{init}} \approx \epsilon^2 N$.
- Every cell has expected residual $n_a - \tilde m_a \approx \pm \epsilon (N / 4^r)$ and margin-adjusted variance $(N / 4^r)(3/4)^r$.
- Every single-word statistic therefore has non-centrality
  $$G^2_1(a) \approx \epsilon^2 \frac{N}{4^r}\left(\frac{4}{3}\right)^r = \frac{\epsilon^2 N}{3^r} = \frac{G^2_{\text{init}}}{3^r}$$
  (`0.111, 0.037, 0.012, 0.004` for $r = 2, 3, 4, 5$; on palindromic double-strand masks, the denominator scales like $d_+(r)$).

**Worked illustration (`r = 4`, `(SW)^⊗4`):** With $G^2_{\text{mask}} = 500$ ($\text{df} = 81$, $p < 10^{-60}$), each word sees $|z_a| \approx \sqrt{500 / 81} \approx 2.48$, far below a typical Holm threshold ($\approx 5.28$). Single-word `T2a`/`T2b` detects **0 words**; mask-level `T1` / `g2_mask` detects the signal decisively.

### 1.3 Exact `(12/7)^r` Pre-Peel Hamming-Shadow Trap

Conversely, consider a pure single-word spike $\lambda e_a$ in the same small-$\lambda$, uniform-prior limit. Because $C C^\top = I_4 - \frac{1}{4}\mathbf{1}\mathbf{1}^\top$, projecting $e_a$ onto $\operatorname{col}(C^{\otimes r})$ produces residual amplitude $(3/4)^r (-1/3)^{d_H}$ at Hamming distance $d_H$ from $a$. The normalised cell deviance weights at distance $d$ across $\binom{r}{d} 3^d$ cells are $w_d = (3/4)^r (1/9)^d$, which satisfy:
$$\sum_{d=0}^r \binom{r}{d} 3^d w_d = \left(\frac{3}{4}\right)^r \left(\frac{4}{3}\right)^r = 1, \qquad \sum_{d=0}^r \binom{r}{d} 3^d w_d^2 = \left(\frac{9}{16}\right)^r \left(\frac{28}{27}\right)^r = \left(\frac{7}{12}\right)^r.$$
Therefore, the exact **pre-peel** Hill-$2$ effective word count for a single focal spike is:
$$N_{\text{eff}}^{\text{spike}}(r) = \left(\frac{12}{7}\right)^r \quad \bigl(2.94,\ 5.04,\ 8.64,\ 14.81 \text{ for } r = 2, 3, 4, 5\bigr).$$
Yet blanking cell $a$ in $\mathcal{M}_1$ removes **100%** of $G^2_{\text{init}}$ in peeling step 1. Any tool judging "diffuseness" from unpeeled word counts or entropies without peeling will systematically misclassify focal motifs as distributed.

### 1.4 Word-Space vs. Walsh–Hadamard Basis Duality

Define the orthonormal single-base Walsh–Hadamard interaction basis on `{A=0, C=1, G=2, T=3}` (an exact orthogonal rotation of `stats._helmert_orthonormal(4)`):
$$c_{\text{SW}} = \tfrac{1}{2}(-1, +1, +1, -1), \qquad c_{\text{RY}} = \tfrac{1}{2}(+1, -1, +1, -1), \qquad c_{\text{KM}} = \tfrac{1}{2}(+1, +1, -1, -1).$$

Crucially, under reverse complement $\tau$ (`A↔T`, `C↔G`), **$c_{\text{SW}}$ is $\tau$-even** while **$c_{\text{RY}}$ and $c_{\text{KM}}$ are $\tau$-odd**. Tensor products $c_{b_1} \otimes \dots \otimes c_{b_r}$ therefore **automatically diagonalise the palindromic double-strand involution $\tau$**, reproducing $d_+(r)$ identically.

| Property | **Localized / Consensus Motif** | **Diffuse / Distributed Higher-Order Texture** |
|---|---|---|
| **Support in word space** $\hat\delta_S(x)$ | Sparse: $k \ll 4^r$ outlier orbits | Dense: energy distributed across many/all $4^r$ words |
| **Support in WH basis** `{SW, RY, KM}^⊗r` | **Dense:** spreads across all $3^r$ coordinates | **Often sparse / low-rank:** e.g., `SW^⊗r` or `I_WC` occupies 1–3 df |
| **Best-word / mask non-centrality** $\max_a G^2_1(a) / G^2_{\text{init}}$ | $\approx 1.0$ for a single spike | $\approx 1/3^r$ (or $\approx 1/d_+(r)$ palindromic both-strand) |
| **Sequential peeling curve** $1 - G^2_{\text{res}}(k)/G^2_{\text{init}}$ | Sharp knee: drops to null after $k = 1\text{–}3$ peels | Flat/gradual decay: each peel removes $\sim 1/3^r$ |
| **Pre-peel word deviance** $N_{\text{eff}}^{\text{word}}$ | $(12/7)^r$ (Hamming shadows!) | $O(4^r)$ and stays $\gg k$ **after** peeling |
| **Post-peel residual `T1`** | Non-significant ($\sim \chi^2_{d_{\text{eff}}-k}$) | **Strongly significant** (calibrated) |
| **Mask span profile** $\mathcal{E}(S)$ vs $w$ | Concentrated at compact core/spacer mask(s) | Extended across multiple spans (e.g., 3-bp coding ridge, lag decay) |

---

## 2. Confounders & Mandatory Admissibility Gate (`G0`–`G7`)

### 2.1 Artefacts That Mimic Diffuse Higher-Order Signal

Five documented failure modes produce elevated $G^2_{\text{mask}}$ and high $N_{\text{eff}}^{\text{word}}$ across many masks with no genuine biological top-order coupling:

1. **Composition-mixture Simpson's paradox (GC / isochore / species / batch):** Pooling heterogeneous 1-mer sub-corpora induces apparent interactions at every order across all words (`S5`: bimodal GC `(0.3, 0.7)` drives $\lambda_{\text{GC}} = 33.95$, 801 Holm FPs; `S10`: GC-mismatched contrast drives $\lambda_{\text{GC}} = 26.40$, FWER `1.00`). `(SW)^⊗r` directly absorbs bimodal GC variance.
2. **Strand-asymmetry mixtures (`strand_mode="both"`):** Non-strand-symmetric distributions (e.g., RNA, oriented promoters, transcribed-strand or leading/lagging replication bias) run in `"both"` mode pool $p$ and $\tau p$ (`S2`: **both `E3` and `E4` reject `{0,1,3}` at rate `1.00`** on non-strand-symmetric Markov-2, whereas strand-symmetric Markov-2 stays calibrated).
3. **Repeats, tandem duplications, soft-masking & PCR duplicates:** Local tandem duplications and un-deduplicated SELEX libraries inflate variance globally (`S6`: 4× tandem dup gives $G^2/\text{df} = 4.28$, `median_deff = 4.07`; *P. falciparum* 60.7% lowercase soft-masked repeats drop $G^2/\text{df}$ from `425.0` to `26.7` when masked; BARHL2 has 24.8% PCR dups, Kish factor `4.40`). Cross-sequence duplicates in unsorted order defeat macro-block jackknife (`median_deff = 0.99`), making deduplication mandatory.
4. **Markov lag $> r - 1$ & gapped smaller-span shadows:** `E3` caps contiguous Markov order at $m = \min(r-1, \text{span}-2)$ (`S1`: true Markov-5 rejects at `1.00` for $r = 5$). Worse, **gapped** smaller-span words/chains leak through `E3` onto wider masks (`S2`: planted `{0,1,3}` or gapped Markov-3 chain causes `E3(m=2)` to reject `{0,1,4}` and `{0,2,4}` at **`1.00`**, while `E4` suppresses them to `0.00 / 0.13`).
5. **Finite-sample $2^r$ leak, `C2` 1:1 neglect & misclassification traps:**
   - `E1` ($2^r$) leaks CpG/codon pairwise terms into apparent diffuse higher-order signal (`S4`: *D. rerio* 10 Mbp max leak `0.1064`, 60 `E1`-only hits; synthetic codon corpus max leak `0.1811`, 53 hits).
   - `C2` ignores background sampling variance unless `bg >> fg` (`S10`: 1:1 matched `C2` inflates $\lambda_{\text{GC}} = 1.49$).
   - Calling a **null** mask "diffuse" because noise has $N_{\text{eff}} \approx |\mathcal{O}|/3$, calling a **focal** spike "diffuse" from pre-peel $N_{\text{eff}} = (12/7)^r$, or conflating a **multi-motif mixture** (several unrelated TFs) with a single diffuse texture.

### 2.2 Mandatory Admissibility Checklist (`G0`–`G7`)

A mask outcome may be labelled **`diffuse`** only if it passes **every** gate below:

| Gate | Requirement | Exact Damask Procedure & Current Codebase Status |
|---|---|---|
| **`G0`** | **Data hygiene** | `dedup_sequences=True` (SELEX/amplicon/MPRA); `lowercase_policy="mask"` or `sdust`/RepeatMasker on eukaryotic genomes (`S6`); trim fixed adapters (e.g., Vaishnav MPRA); use `strand_mode="single"` for RNA, oriented promoters, splice windows, or asymmetric bacterial strands. |
| **`G1`** | **Calibrated omnibus mask test** | Background (`E2`/`E3`): Wishart-safe `rao_scott_scale_t1` (`MaskTestResult.rs_scale`, `df_eff`) + Holm/BH over masks (log `loo_ipf_e3_variance` on borderline masks; `S2` Pierce deflation is mildly conservative `0.77–0.84×`). Contrast (`C1`): `permutation_max_t_c1(..., stat="g2_mask", stratified=True)` with GC bin width $\le 6\text{–}8\%$. Reject `C2` unless `n_bg >= 10 * n_fg` (`S10`). **Current gap #1:** `src/damask/pipeline.py` stores **unstratified marginal `T1`** in `mask_results` under `calibration_mode="gc_cmh"` or `explainer="E4"`—a stratified omnibus mask test must be added before gating diffuse calls in those modes. |
| **`G2`** | **Rung-3 conditioning** | Contrasts must survive **Rung 3** (all $r$-way margins of $X_S \times L$ saturated), not merely Rung 1 or Rung 2. Report $G^2_{\text{R3}} / G^2_{\text{R2}}$ at mask level. For `E3` background, contrast against `E2` to show signal is not a contiguous gap shadow. |
| **`G3`** | **Composition & exchangeability** | Background: `gc_cmh` (`n_strata=8`, bin width $\le 6\text{–}8\%$) **and** `block_jackknife` (`block_size=50_000`, `max_blocks=256`); verify persistence against `min_effect_delta0` (`0.05–0.10` on multi-Mbp genomes) and sign consistency across GC bins. Contrast: confirm GC-stratified permutation `max-T` (`S10`: `pf3d7_n100__r0` drops from `3` Holm hits to `0`). |
| **`G4`** | **Stricter explainer & Markov lag control** | On gapped masks (`span <= e4_max_span`, default `8`), verify survival under **`E4`** (`e4_gap_stratified_scan`), ruling out gapped smaller-span shadows (`S2`). On contiguous/high-span masks, optionally test via `C10` against matched synthetic **Markov-4 / Markov-5** surrogates (`S1`). |
| **`G5`** | **Full $4^r$ table** | Verify on full $4^r$ (or $4^r \times K$); never issue `E1`-only ($2^r$) diffuse calls (`S4`). |
| **`G6`** | **Post-peeling residual `T1` + multi-motif guard** | Run bounded sequential orbit peeling (`peel_alpha=1e-3` or `1e-4`, `K_max=8` to avoid `S11` `C*AG`-style step-10 dense-mask aliasing). Require: (a) post-peel $G^2_{\text{res}}(k)$ remains calibrated-significant, (b) $f_{\text{peel}}(K_{\max})$ stays low, and (c) peeled orbits do not collapse onto a single degenerate PWM/core. **Current gap #2:** `stats.scan_mask_with_peeling` does not expose `g2_residual` / `cur_m0`, and `contrasts.test_contrast_c1_mask` does not yet implement bounded label-fibre peeling. |
| **`G7`** | **Order-specific attribution** | Report diffuse status **separately per order $r$** (`r = 2` gapped dinucleotide/pair couplings vs irreducible `r = 3, 4, 5` multi-way structure), never bundling a dominant `r = 2` signal into a claim of "high-order" grammar. |

*(Additional robustness check: verify that dropping the top 1–5% most extreme-GC or repeat-dense blocks/sequences does not collapse $G^2_{\text{mask}}$.)*

---

## 3. Quantitative Descriptors, Exact 1-df Projections & FWER-Safe Report Card

All descriptors operate on Damask's existing `MaskTestResult`, `IPFResult`, `NullSpaceFisher`, `WordScanTable`, `ContrastScanTable`, and `BlockCountTables` (plus the two minimal hooks noted in `G1`/`G6`).

### 3.1 Peeling-Explained Fraction & Residual Omnibus `G^2_res(k)`

After blanking the top $k$ conjugate orbits ($k \le K_{\max}$, default `K_max = 8`, stopping at `peel_alpha = 1e-4`):
$$f_{\text{peel}}(k) = 1 - \frac{G^2_{\text{res}}(k)}{G^2_{\text{init}}}, \qquad G^2_{\text{res}}(k) = \kappa_{\text{pal}} \, G^2(\mathbf{n}, \tilde m^{(k)}; \text{mask}^{(k)}),$$
where $\kappa_{\text{pal}} = \frac{1}{2}$ on palindromic double-strand masks and $1$ otherwise.
- Exact telescoping identity: $G^2_{\text{init}} - G^2_{\text{res}}(k) = \sum_{s=1}^k |g_{2,1}^{(s)}|$ across peel steps, preserving gauge invariance and palindromic halving.
- Report `peel_explained_1` ($f_{\text{peel}}(1)$), `peel_explained_kmax` ($f_{\text{peel}}(K_{\max})$), `k_90` (smallest $k$ with $f_{\text{peel}}(k) \ge 0.90$, or `>K_max`), and calibrated residual p-value `p_res_kmax_cal`.
- **Anti-alias guard:** stop the decay curve and set `alias_flag=True` if `leverage_1_minus_h <= 1e-10`, remaining `effective_df <= d_eff / 2`, or a complementary 2-cell fibre symmetry tie occurs (`S8` 2-vs-2; `S11` `C*AG` step-10 tie).

### 3.2 Effective Contributing Words ($N_{\text{eff}}$), Entropy & WH Compression Ratio

Because IPF matches all margins, $\sum_x (n(x) - \tilde m(x)) = 0$, so cell Poisson deviances $d(x) = 2[n(x)\log(n(x)/\tilde m(x)) - (n(x) - \tilde m(x))] \ge 0$ sum identically to mask $G^2$. Define normalised canonical-orbit shares $p_a = d_a / \sum_{a' \in \mathcal{O}} d_{a'}$ (background: `d_both(a)` as in `stats.py`; contrast: $d_S(a) = \sum_{\ell=0}^{K-1} d(a, \ell)$, halved on palindromic both-strand orbits):
$$N_{\text{eff}}^{\text{word}} = \frac{1}{\sum_{a \in \mathcal{O}} p_a^2}, \qquad N_{\text{ent}} = \exp\!\left(-\sum_{a \in \mathcal{O}} p_a \log p_a\right), \qquad \tilde H = \frac{-\sum_a p_a \log p_a}{\log |\mathcal{O}|} \in [0, 1].$$

- **Noise-floor guard:** interpret $N_{\text{eff}}^{\text{word}}$ **only** when `G^2_adj / (c_S * df_eff) >= 2.0` and calibrated `p_mask_adj < alpha` (null $\chi^2_1$ cells already have $N_{\text{eff}}^{\text{null}} \approx |\mathcal{O}|/3$).
- **Focal-shadow ratio:** $\rho_{\text{spread}} = N_{\text{eff}}^{\text{pre}} / (12/7)^r$ ($\approx 1$ for a single focal spike; $\gg 1$ with significant $G^2_{\text{res}}$ for diffuse texture).
- **WH-basis effective count ($N_{\text{eff}}^{\text{WH}}$):** computed on orthonormal Walsh–Hadamard score coordinates $z_{\text{orth}}^2$. A pure `(SW)^⊗r` diffuse texture exhibits **$N_{\text{eff}}^{\text{word}} \approx 4^r$ and $N_{\text{eff}}^{\text{WH}} \approx 1$**, whereas a single focal word exhibits **$N_{\text{eff}}^{\text{word}} \approx (12/7)^r$ (post-peel $1$) and $N_{\text{eff}}^{\text{WH}} \approx 3^r$**.
- **Self-conjugate weighting caveat (see `[Q4]`):** on palindromic both-strand masks, self-conjugate orbits have 1 cell vs 2 cells in conjugate pairs, giving slightly different null variance weights in `d_both` vs whitened coordinates; report both pre/post-peel $N_{\text{eff}}^{\text{word}}$ and $N_{\text{eff}}^{\text{WH}}$.

### 3.3 Span & Gap-Geometry Calibrated Excess Spectrum

Across canonical masks $S$ of fixed order $r$, compute the df-normalised **excess deviance**:
$$\mathcal{E}(S) = \frac{G^2_{\text{adj}}(S)}{\hat c_S \cdot \mathrm{df}_{\text{eff}}(S)} - 1,$$
where $\hat c_S$ is `rs_scale` (background) or the permutation null mean `mean(G^2_perm(S))` (contrast `C1`).
- **For `r = 2`:** $\mathcal{E}(\{0, d\})$ over $d = 1, \dots, w_{\max}-1$ is the exact margin-adjusted **pairwise interaction correlogram**.
- **Periodogram & geometry summaries:**
  - Exact **3-bp coding frame** band ($f = 1/3$, Nyquist bin; plus on-frame vs off-frame contrast for $r \ge 3$).
  - **Gap-density profile** ($\mathcal{E}(S)$ vs `gaps = span - order`), distinguishing compact motif cores from spaced dyads and long-range couplings.
  - **Lag decay / plateau** across span $w$ (polymer, accessibility, or structural-domain texture).
- Calibrate any spectral-band peak ratio $P_{\text{band}} / \sum_f P_f$ directly against the same permutation draws from `permutation_max_t_c1(..., stat="g2_mask", stratified=True)`—zero extra distributional assumptions.

### 3.4 Exact 1-df Physicochemical Rao Score Projections (`R²_v ∈ [0, 1]`)

For any pre-specified mechanistic log-odds template $v \in \mathbb{R}^{4^r}$ (or $v_{(x, 1)} = \phi(x), v_{(x, 0)} = 0$ for binary `C1`), Damask's existing `NullSpaceFisher` (`eff_basis = B_+`, `chol_inv_fisher = L`) yields an **exact margin-adjusted 1-df Rao score test** in one matrix-vector product (zero extra IPF fits):
$$s_v = v_+^\top (n_+ - \tilde m_+), \qquad w_v = L^{-1}(B_+^\top v_+), \qquad \operatorname{Var}_0(s_v) = \kappa \|w_v\|_2^2,$$
$$z_v = \frac{s_v}{\sqrt{\operatorname{Var}_0(s_v)}}, \qquad R^2_v = \frac{z_v^2}{\chi^2_{\text{score,adj}}(S)} \in [0, 1],$$
where $\kappa = 2$ on palindromic double-strand masks with $\tau$-even $v$ (and $\kappa = 1$ otherwise), with exact block-jackknife variance $\operatorname{Var}_{\text{JK}}(s_v) = c_w \sum_b (v_+^\top r^{(b)})^2$ reusing `r_mat` from `calibration.py`.

**Compact pre-registered template library** ($M_v \le 8\text{–}10$ templates per mask → negligible multiplicity cost):
1. **`SW_all`:** $c_{\text{SW}}^{\otimes r}$ (GC/AT alternation, stacking, bendability; $\tau$-even for all $r$).
2. **`RY_all`:** $c_{\text{RY}}^{\otimes r}$ (purine/pyrimidine alternation, Z-DNA / YR hinge mechanics; $\tau$-even for even $r$).
3. **`KM_all`:** $c_{\text{KM}}^{\otimes r}$ (amino/keto dipole, major-groove H-bond pattern; $\tau$-even for even $r$).
4. **`WC_pair(i, j)`:** exact identity $I_{\text{WC}}(x_i, x_j) - \frac{1}{4} = c_{\text{SW}}\otimes c_{\text{SW}} - c_{\text{RY}}\otimes c_{\text{RY}} - c_{\text{KM}}\otimes c_{\text{KM}}$ ($\tau$-even pure Watson–Crick complementarity).
5. **`WC_GU_pair(i, j)`** (`strand_mode="single"` RNA only, `U→T`): $I(x_i, x_j \in \{\text{AT,TA,CG,GC,GT,TG}\})$ projected onto $\operatorname{col}(B_+)$ (see `[Q5]` for orthogonality handling vs `WC_pair`).
6. **`YR_step_coupling`:** dinucleotide `YR`/`RY` step coupling indicator projected onto $\operatorname{col}(B_+)$ (NAP and TF-flank mechanics, distinct from `SW_all`).
7. **`homopolymer_run` & `CpG_x_CpG`:** diagnostic leakage templates (`I(x_0 = \dots = x_{r-1})`, `(C_0 G_1) \times (C_k G_{k+1})`) to flag residual repeat or CpG-island texture rather than celebrate it.
8. **Unsupervised bipartition SVD check:** top singular value share $\sigma_1^2 / \sum \sigma_i^2$ of $\operatorname{mat}(\hat u_S)$ across bipartitions $S = A \sqcup B$, catching low-rank epistasis outside the pre-registered library without inflating Holm tests.

### 3.5 Five-State Regime Classification & FWER-Safe `MaskDecompositionCard`

Keep Damask's existing word-level report card (`rung1_p`, `rung2_p`, `rung3_p`, `joint_delta_diff`, `se_diff`, `irreducible_rung`, `lowest_irreducible_order`) **100% untouched** for exact word-level FWER. Gate mask-level decomposition via `multiplicity.meinshausen_mask_then_word` (or an explicit split $\alpha = \alpha_{\text{word}} + \alpha_{\text{mask}} + \alpha_{\text{phys}}$; see `[Q7]`).

| Regime | Gate `G1` | $f_{\text{peel}}(1)$ / $f_{\text{peel}}(K_{\max})$ | Residual `T1` & $N_{\text{eff}}$ | Example Signature |
|---|---|---|---|---|
| **`null`** | Not rejected | n/a | Not rejected | Noise (even if raw $N_{\text{eff}} \approx |\mathcal{O}|/3$) |
| **`focal`** | Rejected | $f_{\text{peel}}(1) \ge 0.70$ (or $f_{\text{peel}}(2) \ge 0.85$) | Residual non-significant; $\rho_{\text{spread}} \approx 1\text{–}2$ | `CTAG`, `USS`/`DUS`, `CTCF` core |
| **`multi_motif`** | Rejected | $f_{\text{peel}}(1) < 0.70$, $f_{\text{peel}}(K_{\max}) \ge 0.70$ | Residual collapses; discrete high-$\|\hat\delta\|$ orbits | Degenerate PWM cloud, co-factor pairs |
| **`hybrid`** | Rejected | $0.50 \le f_{\text{peel}}(K_{\max}) < 0.70$ | Residual still significant + discrete peeled focal core | `-10` `TAT` core + AT/UP element; `uAUG` + RNA stem |
| **`diffuse`** | Rejected + passes `G2`–`G7` | $f_{\text{peel}}(K_{\max}) < 0.50$ | Residual strongly significant; $N_{\text{eff}}^{\text{post}} \gg K_{\max}$ | RNA `WC_pair` stems, 3-bp coding grammar, `C10` residual |

Proposed `MaskDecompositionCard` fields (per rejected mask):
- `mask`, `order`, `span`, `gaps`, `g2_init`, `df_eff`, `cal_scale`, `p_mask_cal`, `p_mask_adj`, `g2_rung3_over_rung2`
- `peel_explained_1`, `peel_explained_kmax`, `k_90`, `g2_res_kmax`, `p_res_kmax_cal`, `n_peeled_focal`, `alias_flag`
- `n_eff_word_pre`, `n_eff_word_post`, `rho_spread`, `h_norm_word`, `n_eff_wh`
- `top_phys_axis`, `top_phys_z`, `top_phys_p_adj`, `top_phys_r2`, `svd_top1_share`
- `regime`, `admissibility_flags` (`e4_confirmed`, `gc_cmh_confirmed`, `block_jk_confirmed`, `dedup_applied`, `strand_mode`, `markov_c10_checked`)

*FWER advantage:* There are only $\binom{w-1}{r-1}$ masks (e.g., `561` masks for `(12, 5)` vs `383,856` words—a **~700× smaller family**), so mask-level `T1` and pre-registered 1-df physicochemical projections incur dramatically less Bonferroni penalty than single-word scanning.

---

## 4. Biological Mechanisms & Implications (Non-Nucleosome Scope)

Six biological classes generate genuine diffuse higher-order tendencies without collapsing to a single consensus motif. Each separates **gapped `r = 2`** pairwise couplings from **irreducible `r ≥ 3`** multi-way structure:

1. **RNA secondary structure, accessibility & RBP structural context (`strand_mode="single"`):**
   Stem-loop helices enforce Watson–Crick + `G:U` wobble complementarity across variable spans `(0, d)` (`A-U`, `U-A`, `G-C`, `C-G`, `G-U`, `U-G`) with almost zero fixed sequence identity—spanning 5' UTR translational repression, pre-mRNA splicing ESE/ESS neighborhoods, bacterial rho-independent terminators, and riboswitch stems. Gapped `r = 2` masks `{0, d}` collapse cleanly onto **`WC_pair` / `WC_GU_pair`** ($R^2_v$ high, $N_{\text{eff}}^{\text{word}} \approx 6\text{–}16$), while **`r = 4` stacked-pair masks** `{0, 1, d, d+1}` capture true co-varying dinucleotide stem-stacking couplings beyond isolated pairwise base pairing.
2. **Splicing non-additive higher-order epistasis (`strand_mode="single"`):**
   Canonical 5'/3' splice sites carry a strong focal core (`GT`/`AG`) plus distributed, compensating non-adjacent base couplings across exon/intron neighborhoods (the phenomenon motivating aligned MaxEnt models, here detected *unanchored* with formal Rung-3 conditioning and peeling separation of focal core vs epistasis).
3. **Bacterial NAPs & structural / shape-reading TFs:**
   Bacterial **H-NS** (curved AT-rich DNA, narrow minor groove), **IHF** (weak core + A-tract bending module), **Fis** (degenerate central spacing + flanking mechanics), and **HU** (supercoiled/deformed DNA), plus eukaryotic **HMGB**, **linker histones**, and shape-reading/pioneer TFs exhibit diffuse `SW_all` / `RY_all` / `YR_step_coupling` signatures across $w = 6\text{–}12$ that persist at Rung 3 beyond mere AT/GC composition (Rung 2).
4. **"Billboard" & fuzzy enhancers, IDR condensates & low-affinity motif clouds:**
   Unlike tightly phased enhanceosomes, billboard enhancers combine flexible arrangements of weak, sub-optimal TF sites, flanking DNA-shape preferences, and soft spacing grammar (`multi_motif` / `hybrid` → `diffuse` continuum, low `peel_explained_1`, modest $|\hat\delta| \approx 0.05\text{–}0.25$). Strict `gc_cmh`, `E4`, and repeat masking are mandatory because enhancers are heavily confounded by isochores, CpG islands, and transposable elements.
5. **Coding & translational grammar:**
   Codon-pair (bicodon) bias, wobble-base correlation, tRNA-chaperoning/co-translational folding ramps, mRNA structure tuning inside CDS, and out-of-frame stop avoidance produce textbook **3-bp periodic** diffuse texture at `r = 3, 4` that survives `E3` and `gc_cmh`. Scientifically, this is both a **real diffuse biological signal** and a **critical nuisance factor** requiring CDS-vs-intergenic stratification in genomic regulatory scans.
6. **Genome defense, repair/mutational footprint textures & `C10` generative-model fidelity:**
   - *Defense & evolutionary footprints:* While classic restriction sites (`CCWGG`, `GATC`) are focal palindromes, degenerate Type I/III/IV methyltransferases, distributed Chi-like clouds, and context-dependent mutational/repair processes (APOBEC, AID, UV, MMR, transcription-coupled repair) leave broad depletion/enrichment textures across sequence corpora. *(Caveat: Damask observes the evolutionary sequence footprint, not raw mutation counts from VCFs.)*
   - *`C10` generative-model auditing:* Arguably Damask's cleanest diffuse-outcome showcase—comparing a real genome/regulatory corpus against exact samples from a Markov-$m$ model or neural DNA language model isolates the exact `(order, span, gap geometry, physical axis)` where synthetic samples fail to match real biology even when low-order margins and top consensus motifs match identically.

---

## 5. Positioning vs. Incumbent Tools

| Incumbent | What It Optimises / Reports | Concrete Blind Spots vs. Damask |
|---|---|---|
| **MEME / STREME / DREME / HOMER** | Discriminative / unsupervised **compact PWM or IUPAC consensus** motifs (Rung-1 enrichment + iterative erasing). | Collapses diffuse `(SW)^⊗r` / `WC_pair` signals to noise ($\max_a G^2_1 = G^2_{\text{mask}}/3^r$); no Rung-3 cancellation (`S9` Rung-1 Fisher power `0.011` vs Damask `≥ 1.00`); no calibrated post-erasing residual `T1`; no arbitrary gapped-mask spectrum or `E3`/`E4` shadow removal. |
| **gkm-SVM / `lsgkm`** | Binary/SVR classifier (`C1`/`C5`) combining all `(l, k)` gapped k-mers in a kernel. | **Strong raw predictive detector** of diffuse k-mers (be honest about this!), *but* conflates Rungs 1–3, offers no exact p-values/FWER, and cannot separate `focal` vs `multi_motif` vs `diffuse` physicochemical axes or falsify `E4`/Markov lag-$m$ shadows. |
| **R'MES / RSAT `dyad-analysis` / Markov** | Single-corpus word exceptionality vs contiguous Markov-$m$ (or simple equal-spacer dyads). | No arbitrary order-$r$ mask lattice; no extra-coordinate contrast ladder (`C1`–`C10`); no Rung 1–3 cancellation; no `T1` + WH/peeling decomposition; Karlin ratios are not MLEs for $r \ge 3$. |
| **Deep Sequence Models** | High-capacity prediction / generation; post-hoc attribution (ISM, DeepSHAP, TF-MoDISco). | Predictive ≠ calibrated hypothesis test; attribution explains the *model*, not exact data likelihood ratios; TF-MoDISco favours high-IC focal motifs. Damask **`C10`** serves as their exact statistical auditor for diffuse misspecification. |

---

## 6. Five Empirical Case Studies on Local Disk (`docs/DEV_DATA_CATALOG.md`)

All five run read-only on datasets already verified on disk and pit Damask (`MaskDecompositionCard`) directly against `STREME 5.5.9`, `HOMER v5.1`, `lsgkm v0.1.1`, and Rung-1 Fisher:

| # | Dataset & Local WSL Path | Design & Controls | Predicted Outcome |
|---|---|---|---|
| **1** | **Sample human 5' UTR polysome MPRA (`GSM3130436`)**<br>`/home/oliver/data/hgsse_pub_data/random_library_mpra/` (31 MB, 351,575 seqs w/ polysome bins `00`–`011` & mean ribosome load `rl`) | `strand_mode="single"` (`U→T`), top vs bottom `rl` deciles (`C1`; also `C5`/`C9`), GC-stratified perm `max-T` (`g2_mask` & `t2b`), `max_span=12`, `r=2..4`. | **Textbook `hybrid` RNA-structure win:** focal `uAUG`/Kozak peel cleanly at `r=3,4`, while residual gapped `r=2` `{0, d}` (and `r=4` `{0,1,d,d+1}` stacks) collapse onto **`WC_pair` / `WC_GU_pair`** (negative sign in high-`rl` = stem repression). STREME/HOMER catch `uAUG`/Kozak and miss base-pair complementarity. |
| **2** | **Human 5' / 3' splice sites (`chr7_chr9_{5ss,3ss}_L40.tsv.gz`)**<br>`/home/oliver/code/WEFT/data/spliceai_bench/` (62,968 × 40 bp; *data files only—never open WEFT `maxent.py`*) | `strand_mode="single"`, `C1` true vs decoy (`y=1` vs `y=0`), `max_span=10`, `r=2..5`, `E4` check on `span<=8`, plus `C5` on MaxEnt score. | **`hybrid` → `diffuse` higher-order epistasis:** focal `GT`/`AG` core peels first, exposing compensating non-additive couplings across exon/intron positions (unanchored, Rung-3-conditioned). Compare STREME/HOMER (core only) and `lsgkm` (no rung breakdown). |
| **3** | **Focal / Hybrid / Diffuse Calibration Triad**<br>- Focal: *H. influenzae* USS & *N. meningitidis* DUS (`/home/oliver/data/tmap/controls/.../genome.fna`), CTCF ChIP (`/home/oliver/data/chip/CTCF/{fg.fa,bg1x.fa}`)<br>- Hybrid: *E. coli* promoters (`/home/oliver/code/promos_with_randoms/Escherichia_coli_...fa`, CRLF strip, `single`)<br>- Diffuse: *E. coli* CDS vs intergenic (`/home/oliver/code/geno_data/Escherichia_coli_...{.fna,.gff}`), plus ENCODE `{CEBPB,CREB1,ELK1}` & `e1` NAP/regulon units | Identical `MaskDecompositionCard` pipeline across all three (`sdust`-masked ChIP, GC-stratified perm `max-T`, `E4` on `span<=8`). | Verifies the 2D regime map separates real biology cleanly: `USS`/`DUS`/`CTCF` → **`focal`/`multi_motif`**; *E. coli* promoters → **`hybrid`** (`-10` `TAT` core + diffuse AT/UP-element bendability); CDS vs intergenic → **`diffuse`** (exact 3-bp coding ridge surviving `E3` at `r=3,4`, low `f_peel(8)`). |
| **4** | **Vaishnav yeast random promoters MPRA**<br>`/home/oliver/data/hgsse_pub_data/random_library_mpra/dream2022_vaishnav_filtered_test_data_with_MAUDE_expression.txt` (71,103 × 110 bp; **trim fixed ~17 bp 5' / ~13 bp 3' adapters!**) | Top vs bottom expression quantiles (`C1`, comparing `both` vs `single`), GC-stratified perm `max-T` (`g2_mask` & `t2b`), `max_span=12`. | **Billboard / low-affinity motif cloud + `SW_all` accessibility grammar:** tests whether diffuse residual structure survives GC stratification with low `f_peel(1)` and high $N_{\text{eff}}^{\text{post}}$—bridging `lsgkm`'s predictive accuracy with calibrated statistical interpretability. |
| **5** | **`C10` Real vs. Markov-$m$ (`m=1..5`) Generative-Model Audit + Null Controls**<br>*E. coli* K-12 (`geno_data/`) & *S. cerevisiae* nuclear (`dl_data/`, filter chrMT & mask repeats) vs synthetic Markov-$m$; negative controls `e5` `pf3d7_n100__r0` & `e6` null units | `C1` (`L = real / synthetic`), block/GC-stratified perm `max-T` (`g2_mask`, `t2b`), `max_span=12`, `r=2..5`, across $m = 1 \to 5$. | At Markov-$m$, contiguous masks $r \le m+1$ vanish while gapped & higher-order masks expose exact diffuse residual texture (codon-pair 3-periodicity in *E. coli*, higher-order compositional/homopolymer/regulatory structure in *S. cerevisiae*). **`e5`/`e6` must yield `0` false `diffuse` calls** under `G0`–`G7` (while naive unstratified `T1` falsely flags them). |

---

## 7. Proposed Phase-4 Scope, Non-Goals & Mandatory Oracle-Fail Tests

### 7.1 Minimal Engineering Footprint
- **New disjoint module `src/damask/decomposition.py` (~250–350 lines):**
  1. Peel-decay curve $f_{\text{peel}}(k)$, `k_90`, residual `T1`, and `alias_flag` guard.
  2. Deviance-share Hill numbers $N_{\text{eff}}^{\text{word}}$ (pre/post peel), $\rho_{\text{spread}}$, $\tilde H$, and WH-basis $N_{\text{eff}}^{\text{WH}}$.
  3. Span / 3-bp-periodicity / gap-density excess spectrum $\mathcal{E}(S)$ (with permutation-calibrated spectral band test).
  4. Exact 1-df `NullSpaceFisher` Rao score projections (`SW_all`, `RY_all`, `KM_all`, `WC_pair`, `WC_GU_pair`, `YR_step_coupling`, `homopolymer_run`, `CpG_x_CpG`) with exact $R^2_v \in [0, 1]$, block-jackknife variance, and bipartition SVD check.
  5. `MaskDecompositionCard` + 5-state regime classifier + `admissibility_flags`.
- **Three surgical hooks in existing modules:**
  1. Optional `return_post_peel_fit=False` / `g2_residual` output in `stats.scan_mask_with_peeling` (~15 lines).
  2. Optional standalone bounded label-fibre peeling helper `peel_contrast_mask_curve(table, max_peel=8)` in `contrasts.py` (~60 lines; leaves `ContrastScanTable` untouched).
  3. Stratified omnibus mask test for `gc_cmh` / `E4` in `calibration.py` / `pipeline.py` (closing `G1` gap #1).
- **Explicit non-goals:** Do **not** build ad-hoc motif clustering, PWM merging, or heuristic IUPAC extraction in Phase 4—that dilutes Damask's exact FWER identity and duplicates STREME/MEME.
- **Governance:** Per `AGENTS.md` §2.1, this leg requires a fresh-context review pass logged in `docs/REVIEW_LOG.md` before merging into the Phase-4 design lock.

### 7.2 Mandatory Adversarial Oracle-Fail Tests
1. **Single-word spike (`r = 4, 5`):** must be classified **`focal`** despite pre-peel $N_{\text{eff}}^{\text{word}} = (12/7)^r \approx 8.6\text{–}14.8$.
2. **Pure `(SW)^⊗4` planted interaction (`G²_mask = 500`):** must be classified **`diffuse`** with $R^2(\text{SW\_all}) \approx 1.0$, while verifying `0` Holm rejections under single-word `T2a`.
3. **Pure `WC_pair` RNA stem-loop (`{0, d}`, `strand_mode="single"`):** must recover $R^2(\text{WC\_pair}) \approx 1.0$ and outperform single-word testing.
4. **Mixed `focal + (SW)^⊗3` planted signal:** must be classified **`hybrid`**, recovering the planted word at `peel_step=1` AND high $R^2(\text{SW\_all})$ in the post-peel residual.
5. **Adversarial confounders (`S5` bimodal GC, `S10` `e5` AT-rich null, `S2` non-strand-symmetric Markov-2, `S2` gapped Markov-3 `{0,1,3}→{0,1,4}`):** admissibility gates `G1`/`G3`/`G4` must produce **`0` false `diffuse` calls** (while proving naive unstratified `T1` wrongly fires).
6. **Palindromic double-strand invariance:** verify exact `0.5 * G^2`, `d_+(r)`, and `κ = 2` parity for $\tau$-even templates vs independent reference calculation.

---

## 8. Open Questions for External Review (`[Q1]`–`[Q7]`)

- **`[Q1]` Post-selection bias on residual `G^2_res(k)`:** Sequential peeling greedily selects the max-$|g_{2,1}|$ orbit at each step before testing $G^2_{\text{res}}(k)$ on the remaining $d_{\text{eff}} - k$ df. On a strong diffuse signal where the top $k$ orbits are moderate fluctuations rather than true outliers, how conservative/anti-conservative is naive $\chi^2_{d_{\text{eff}}-k}$ (or `rs_scale`) vs computing the **permutation null distribution of $G^2_{\text{res}}(k)$** directly inside `permutation_max_t_c1`?
- **`[Q2]` Stratified omnibus mask test under `gc_cmh` / `E4`:** What is the cleanest exact/calibrated omnibus statistic per mask when strata are combined (sum of stratum-level $G^2$ minus stratum-specific `df` vs Cochran–Mantel–Haenszel quadratic form $u^\top \Sigma_{\text{CMH}}^+ u$ vs stratified permutation `g2_mask`)? Does `E4` require a parametric bootstrap or can Wishart/Rao–Scott scaling suffice?
- **`[Q3]` `C1`/`C3` fibre-blanking peeling semantics:** On binary `C1` ($4^r \times 2$), blanking a full word fibre `mask[x, :] = False` (per proposal §7.1) removes 1 contrast df cleanly; on multi-class `C3` ($K > 2$), blanking `mask[x, :] = False` removes $K - 1$ df simultaneously. Should `peel_contrast_mask_curve` be restricted to binary `C1` initially or generalize to `K > 2` with explicit `df_step` accounting?
- **`[Q4]` Self-conjugate orbit weighting in $N_{\text{eff}}^{\text{word}}$:** On palindromic both-strand tables, self-conjugate orbits carry weight $1/2$ in `d_both` and slightly different null variance than size-2 conjugate pairs. Is it cleaner to compute $N_{\text{eff}}$ on **whitened / variance-normalised** per-orbit statistics (`max(0, z_a^2 - 1)`), on exact `d_both` shares, or always pair `d_both` $N_{\text{eff}}$ with WH-basis $N_{\text{eff}}^{\text{WH}}$?
- **`[Q5]` Non-orthogonality of `WC_GU_pair` and `r ≥ 3` stem-stack templates:** `WC_pair(i, j)` is exact and $\tau$-even in `{SW, RY, KM}^⊗2`, whereas `WC_GU_pair(i, j)` overlaps `WC_pair(i, j)` and is not pure top-order before projection onto $\operatorname{col}(B_+)$. Should `WC_GU_pair` be evaluated as a **nested 1-df increment conditional on `WC_pair`** (i.e., `GU` wobble test strictly orthogonal to `WC`) to separate true wobble pairing from Watson–Crick stems?
- **`[Q6]` Regime thresholds & `multi_motif` vs `diffuse` ambiguity:** The proposed cutoffs (`f_peel(1) >= 0.70`, `f_peel(K_max) >= 0.70` vs `< 0.50`, `K_max = 8`) are provisional heuristics. How should we calibrate them systematically in Phase 4 (e.g., synthetic ROC across mixtures of $m = 1, 2, 4, 8, 16$ planted words vs pure `(SW)^⊗r` / `WC_pair` textures)? Is there an irreducible identifiability boundary when $m \gtrsim d_{\text{eff}} / 4$ weak words coexist?
- **`[Q7]` Exact FWER allocation across words, masks, and physical templates:** Should `MaskDecompositionCard` sit strictly **downstream of `meinshausen_mask_then_word`** (consuming $\alpha_{\text{mask}} = \alpha$ at level 1 and splitting only among rejected masks at level 2), or use a fixed global Bonferroni split (e.g., `0.50 * alpha` words, `0.35 * alpha` masks, `0.15 * alpha` physical templates)?
