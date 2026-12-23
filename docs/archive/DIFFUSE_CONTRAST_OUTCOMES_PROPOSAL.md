# Diffuse Higher-Order Contrast Outcomes in Damask: Theory, Reporting & Biological Scope

> **Status:** `REMEDIATED & SIMPLIFIED (v0.3, Opus 5.6 Audit)` — 2026-12-22
> **Revision history:** `v0.1` (`f9e5e0a`) → reviewed independently by **Gemini Carbon** ([`DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md`](DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md), `c6aa42e`) and **Claude Fable 5.2** ([`audit/DIFFUSE_OUTCOMES_REVIEW_FABLE.md`](audit/DIFFUSE_OUTCOMES_REVIEW_FABLE.md), `fed5149`) → `v0.2` → audited by **Claude Opus 5.6** ([`audit/PHASE4A_OPUS56_AUDIT.md`](audit/PHASE4A_OPUS56_AUDIT.md), `0f7f5bf`) → **`v0.3` (`dd1f805`–`47694db`)**, integrating all `P4-B1..B23`, `P4-W1..W9`, and `P4-X1..X10` fixes:
> - **Corrected `G1` RMS effect size (`P4-B14`):** $\hat\epsilon_{\text{rms}}(S) = \sqrt{\max(0, (G^2 - c \cdot \mathrm{df}_{\text{eff}}) / N_{\text{phys}})}$ where $N_{\text{phys}}$ is halved (`n_loci`) on palindromic both-strand masks and `ncx2` uses $n_{\text{eff}} = N_{\text{phys}} / c$.
> - **Minimum-effect test & fail-closed admissibility (`P4-B15`, `P4-B16`):** `below_min_effect` gates strictly on `p_min_effect <= alpha_m` (never a point comparison); `calibrated` must be explicitly `True` (else `"uncalibrated"`); `behrens_fisher_flag` populates from `perm_res.mask_bf_flag`.
> - **Flag-only diffuse indicator (`P4-B17`):** `suppressed_diffuse_mask` annotates diffuse masks without ever mutating `rejected`.
> - **Minimal four-label regime tree (`P4-X1`, `P4-B18`):** `null` → `uncalibrated` → `below_min_effect` → `compositional_domain` → residual n.s.: `focal` ($k \le 1$) / `multi_motif` ($k \ge 2$) → residual sig.: `diffuse` ($f^*_{\text{peel}}(1) < 0.50$) / `hybrid` (else), with pre-peel subtype (largest debiased share among WH axes & physical templates, cut `0.50`) for both background and contrast.
> - **SW-majority `G8` rule (`P4-B13`):** replaces the CV rule with: $\ge 3$ rejected masks of order $r$, strict majority with debiased pre-peel `SW_all` share $\ge 0.50$, and one common sign (`0` false flags on motifs, `4/4` on GC domains).
> - **Omnibus calibration (`P4-B22`):** studentized Rademacher wild bootstrap ($T = Q / \operatorname{tr}(K)$, `nu >= 16.0`, `n_boot = 1999`, falling back to 2nd-order Rao–Scott $F(\mathrm{df}_{\text{eff}}, \mathrm{df}_{\text{eff}}\nu)$ for `nu < 16.0`) holds level at both `alpha = 0.05` (`0.042–0.051`) and `alpha = 0.0025` (`0.0025–0.0030`) under rank-1 dominant-direction nulls.
> **Related documents:** [`source_data/sparse_kmer_lattice_tests_proposal.md`](../source_data/sparse_kmer_lattice_tests_proposal.md) · [`IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md) (`v1.4`) · [`sandbox/VALIDATION_SUMMARY.md`](../sandbox/VALIDATION_SUMMARY.md) · [`DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) · [`REVIEW_LOG.md`](REVIEW_LOG.md) · [`SPECIALIST_QUESTIONS.md`](SPECIALIST_QUESTIONS.md)
>
> **Scope Note (Explicit Exclusion — `Corduroy` Boundary):** Only work that directly conflicts with O.J.R.'s sibling tool paper **`Corduroy`** (`../weft-phase`, HEAD `4429f20`) is excluded: **~10.3-bp rotational minor-groove / translational nucleosome phasing & occupancy**, **physical dyad-map `C6` overlays (`S2_nucleosome_map.bed`)**, and **multi-turn helical-period (~10.5-bp) A-tract curvature** (which sits on `Corduroy`'s 10.3-bp band and exceeds `max_span = 12`). Linker histones (`H1`/`H5`) have zero overlap with `Corduroy` and are omitted simply for lack of local data / Rung-1–2 dominance. Short-range (`<= 12 bp`) local A-tract / DNA-shape stiffness and yeast `poly(dA:dT)` composition/accessibility biology in `CS2` do **not** conflict with `Corduroy`.

---

## Executive Summary

A **diffuse higher-order tendency** ("texture" or "distributed grammar")—where mask-level top-order interaction structure is **both calibrated-significant and above a mask-level minimum effect size**, yet does *not* collapse into a compact consensus motif—is a **genuinely distinct, separable outcome** on the exact same prior-initialised I-projection lattice Damask already fits.

Four core design principles anchor `v0.2`:

1. **One unified rank-1 peakedness theorem (§1.1–§1.3):** Focal words (`1-vs-3` per base), partial constraints (`1-vs-1`), and symmetric diffuse textures such as `(SW)^⊗r` / two-fold degenerate IUPAC motifs (`2-vs-2`) are all **rank-1 product tensors** $u(x) = \epsilon \prod_{j=1}^r c_j(x_j)$. What separates them is per-position peakedness $\pi_j = \frac{4}{3}\max_b c_j(b)^2 \in [\frac{1}{3}, 1]$, which sets the best-word non-centrality share to $\prod_j \pi_j$ (`1` for a focal word, `(2/3)^r` for `1-vs-1`, `(1/3)^r` for `2-vs-2` on single-strand/asymmetric masks). Because a single spike creates pre-peel Hamming shadows with effective word count $(12/7)^r$, **post-peel, noise-debiased** statistics are mandatory.
2. **Effect size before regime labels (§2.2 `G1`, §3.5):** At multi-Mbp genome scale, every mask rejects $p < 0.05$. Every diffuse call must clear a mask-level RMS top-order log-interaction minimum-effect test ($\hat\epsilon_{\text{rms}}(S) > \delta_0^{\text{mask}}$) and remain stable under 4×/16× down-sampling—otherwise it is classified `below_min_effect`, never `diffuse`.
3. **Hard admissibility gate against confounders & latent composition (`G0`–`G8`):** Composition mixtures (`S5`, `S10`), **local sub-block GC domains** (which share the exact `SW_all` cumulant direction, `G8`), strand-asymmetry mixtures (`S2`), repeats/PCR duplicates (`S6`), Markov lag $> r - 1$ (`S1`), gapped smaller-span shadows (`S2`), and $2^r$ alphabet-collapse leaks (`S4`) all mimic diffuse texture. Every call passes an explicit `G0`–`G8` checklist and an **8-leaf mutually exclusive decision tree** with **diffuse-mask word suppression** so mask cards and word tables never contradict each other.
4. **Causal random-library MPRAs & `C10` auditing lead the empirical story (§4–§6):** Synthetic random-library MPRAs (`GSM3130436`, Vaishnav yeast promoters) and local-block `C10` generative-model audits carry no phylogeny, repeats, or isochores—leading the empirical validation alongside honest diffuse incumbents (`lsgkm` classifier two-sample test, mutual-information baselines, dinucleotide- and synonymous-codon-shuffle controls).

---

## 1. Statistical Foundation: One Unified Rank-1 Peakedness Theorem

### 1.1 Setup

On a canonical sparse mask $S$ of order $r$ (background table on $4^r$, or contrast table $X_S \times L$ on $4^r \times K$, focusing primarily on binary $K = 2$), let $u_S(x) \in \mathbb{R}^{4^r}$ denote the true top-order log-interaction in the orthogonal null-space basis $B_+ = B[S_+, :] N_0$ of dimension
$$d_{\text{eff}} \le 3^r \quad \bigl(\text{or } d_+(r) \in \{6, 12, 45, 117\} \text{ on palindromic double-strand masks } S = \bar S,\ r = 2\dots 5\bigr).$$
For binary contrast `C1` ($K = 2$), the differential interaction $u_{S,L}(x) = \Delta\delta_S(x)$ occupies the same effective dimension $d_{\text{eff}}$ with effective sample size $N_S = \frac{N_{\text{fg}} N_{\text{bg}}}{N_{\text{fg}} + N_{\text{bg}}}$ (vs. $N_S = N_{\text{windows}}$ for background).

### 1.2 Unified Rank-1 Product-Tensor Peakedness Theorem (`DC-F5`)

In the small-$\epsilon$, uniform-prior limit on a single-strand or asymmetric mask ($S \ne \bar S$), consider **any** rank-1 product interaction
$$u(x) = \epsilon \prod_{j=1}^r c_j(x_j), \qquad \|c_j\|_2 = 1, \quad \sum_{b \in \{A,C,G,T\}} c_j(b) = 0.$$
*(Note: for two-valued symmetric vectors $c_j(b) = \pm \frac{1}{2}$, all $(r-1)$-order margins remain identically uniform for **any** finite $\epsilon$, not merely $\epsilon \to 0$.)*

Define the **per-position peakedness** $\pi_j = \frac{4}{3} \max_{b} c_j(b)^2 \in [\frac{1}{3}, 1]$. Then:
- Mask omnibus non-centrality is $G^2_{\text{init}} \approx \epsilon^2 N_S$.
- Because each single-word indicator projects onto $\operatorname{col}(C^{\otimes r})$ as $\bigotimes_{j=1}^r (e_{a_j} - \frac{1}{4}\mathbf{1})$—**itself a rank-1 product tensor**—the exact share of mask non-centrality seen by the best single word is:
  $$\frac{\max_a G^2_1(a)}{G^2_{\text{init}}} = \prod_{j=1}^r \pi_j = \prod_{j=1}^r \frac{4}{3}\max_b c_j(b)^2.$$

| Per-position contrast $c_j$ | Example | Peakedness $\pi_j$ | Single-word share $\prod_j \pi_j$ (`r = 2, 3, 4, 5`) |
|---|---|---|---|
| **1-vs-3** (`e_a - 1/4`) | Focal word (`CTAG`) | `1` | `1.000, 1.000, 1.000, 1.000` |
| **1-vs-1** (`+1, -1, 0, 0`) | `A` vs `C` (indifferent to `G/T`) | `2/3` | `0.444, 0.296, 0.198, 0.132` |
| **2-vs-2** (`+1, +1, -1, -1`) | `SW`/`RY`/`KM` parity; 2-fold IUPAC `W`/`S`/`R`/`Y`/`K`/`M` | `1/3` | `0.111, 0.037, 0.012, 0.004` |

**Three immediate consequences (`DC-F5`, `DC-F4`):**
1. **Focal, IUPAC-degenerate, and `SW`-diffuse form a single continuum:** $\mathbb{1}[x_j \in W] - \frac{1}{2} \propto c_{\text{SW}}(x_j)$, so the top-order component of `WWWW` enrichment **is** `SW_all` (coefficient $2^{-r}$). Incumbents with IUPAC alphabets (`DREME`, `YMF`, `RSAT`) can in principle detect `WWWW` at Rung 1; Damask's contribution is **margin-adjusted, calibrated recovery** across arbitrary sparse masks and rungs.
2. **Bipartition SVD cannot separate focal from diffuse:** The top singular-value share of $\operatorname{mat}(u_S)$ is **identically `1.0`** for both a projected single word and `(SW)^⊗4`. `svd_top1_share` is therefore **dropped** and replaced by rank-1 factor peakedness $(\pi_1, \dots, \pi_r)$ (§3.2).
3. **Non-centrality $\ne$ observed maximum (`DC-F4`):** On a single-strand or asymmetric $r = 4$ `(SW)^⊗4` mask (`df = 81`; palindromic `both`-strand has **`df = 45`**), an observed expected $G^2_{\text{mask}} = 500$ (`ncp = 419`) gives per-word non-centrality $|z_a| \approx 2.48$—yet each of 256 noisy cells adds unit-variance fluctuations, so $\max_a |z_a|$ averages `5.05` and **crosses a typical scan-wide Holm threshold (`5.28`) in 27% of draws** (44% at `ncp = 500`). Worse, under `meinshausen_mask_then_word`, the within-mask threshold drops to `~3.9`, which a diffuse mask crosses with probability **`0.9995`**. Therefore:
   - Never claim "0 Holm-rejected words" unconditionally; and
   - **Suppress or relabel word discoveries on masks classified `diffuse`** (§3.5) so the word table never emits noise-selected members of a dense field as "significant motifs."

**Palindromic double-strand correction (Carbon §2.1):** For a pure symmetric `(SW)^⊗r` interaction on a palindromic double-strand mask ($S = \bar S$, `strand_mode="both"`), the single-word share is **not** $1/d_+(r)$ but
$$\frac{z_a^2}{G^2_{\text{adj}}} = \frac{2}{3^r \bigl[1 + (-1/3)^{d_H(a, \mathrm{rc}(a))}\bigr]},$$
yielding `{1/9, 1/5}` at $r=2$ (`1/d_+ = 1/6`), `{1/13, 1/9}` at $r=3$ (`1/12`), `{1/81, 1/45, 1/41}` at $r=4$ (`1/45`), and `{1/121, 1/117, 1/81}` at $r=5$ (`1/117` — up to 44% higher).

### 1.3 Pre-Peel Hamming-Shadow Trap (`(12/7)^r`)

For a pure single-word spike $\lambda e_a$ in the small-$\lambda$, uniform-prior, single-strand/asymmetric limit, projecting $e_a$ onto $\operatorname{col}(C^{\otimes r})$ produces residual amplitude $(3/4)^r (-1/3)^{d_H}$ at Hamming distance $d_H$ from $a$. The normalised cell deviance weights $w_d = (3/4)^r (1/9)^d$ across $\binom{r}{d} 3^d$ cells satisfy $\sum w_d = 1$ and $\sum w_d^2 = (7/12)^r$, giving pre-peel Hill-2 effective word count:
$$N_{\text{eff}}^{\text{spike}}(r) = \left(\frac{12}{7}\right)^r \quad \bigl(2.94,\ 5.04,\ 8.64,\ 14.81 \text{ for } r = 2, 3, 4, 5\bigr).$$
*(On palindromic `both`-strand tables, orbit folding shifts this by self-conjugacy—e.g. `2.40` pair vs `2.79` self-conjugate at $r=2$; `7.88` vs `8.55` at $r=4$—and GC skew or finite $\lambda$ shifts it further. Never hard-gate classification on `rho_spread`.)* Blanking cell $a$ in $\mathcal{M}_1$ removes **100%** of $G^2_{\text{init}}$ in peel step 1.

### 1.4 Exact Closed-Form $\tau$-Adapted Walsh–Hadamard Basis (Carbon §2.2 #1)

Define the orthonormal single-base Walsh–Hadamard interaction basis on `{A=0, C=1, G=2, T=3}` (an orthogonal rotation of `stats._helmert_orthonormal(4)`):
$$c_{\text{SW}} = \tfrac{1}{2}(-1, +1, +1, -1), \qquad c_{\text{RY}} = \tfrac{1}{2}(+1, -1, +1, -1), \qquad c_{\text{KM}} = \tfrac{1}{2}(+1, +1, -1, -1).$$
Let $\sigma_{\text{SW}} = +1$ and $\sigma_{\text{RY}} = \sigma_{\text{KM}} = -1$. Under reverse complement $\tau$, base complementation **also reverses position order**:
$$(P_\tau e_{\mathbf{b}})(x) = \left(\prod_{j=0}^{r-1} \sigma_{b_j}\right) e_{\mathrm{rev}(\mathbf{b})}(x).$$
Thus raw tensor products `{SW, RY, KM}^⊗r` do **NOT** diagonalize $\tau$ (`88.9%` of vectors at $r=4,5$ swap in 2D pairs mixing $V_+$ and $V_-$; only `3/9`, `9/27`, `9/81`, `27/243` are eigenvectors).

Instead, `decomposition.py` constructs the **exact closed-form orthonormal $\tau$-adapted WH basis $B_{\text{WH},\tau}$ of $V_+$** (dimension $d_+(r)$):
- $e_{\mathbf{b}}$ for palindromic tuples $\mathbf{b} = \mathrm{rev}(\mathbf{b})$ with $\prod_j \sigma_{b_j} = +1$ (all $3^{r/2}$ for even $r$; the $3^{(r-1)/2}$ tuples with central label `SW` for odd $r$); and
- $\frac{1}{\sqrt{2}}\bigl(e_{\mathbf{b}} + (\prod_j \sigma_{b_j}) e_{\mathrm{rev}(\mathbf{b})}\bigr)$ for each unordered reversal pair $\{\mathbf{b}, \mathrm{rev}(\mathbf{b})\}$ with $\mathbf{b} < \mathrm{rev}(\mathbf{b})$.

On active support $S_+$ with zero/blanked set $S_0$, restrict via $N_0 = \ker(B_{\text{WH},\tau}[S_0, :])$ and compute **symmetric Löwdin/Mahalanobis-whitened coordinates**
$$z_{\text{sym}} = \kappa^{-1/2} F_{\text{WH}}^{-1/2} B_{\text{WH},+}^\top (n_+ - \tilde m_+), \qquad F_{\text{WH}} = B_{\text{WH},+}^\top W_+^{-1} B_{\text{WH},+},$$
guaranteeing $\|z_{\text{sym}}\|_2^2 \equiv \chi^2_{\text{score,adj}}(S)$ and order invariance under GC skew. *(Caveat per `DC-F5`: the WH basis is canonical only for 2-vs-2 contrasts; a texture built from 1-vs-3 or 1-vs-1 contrasts is dense in WH.)*

---

## 2. Confounders & Mandatory Admissibility Gate (`G0`–`G8`)

### 2.1 Artefacts That Mimic Diffuse Higher-Order Signal

Six documented failure modes produce elevated $G^2_{\text{mask}}$ across many masks without genuine biological top-order grammar:

1. **Macro- and micro-scale composition mixtures (`DC-F6`, `S5`, `S10`):** For a mixture of i.i.d. compositions $p_g(b) = \frac{1}{4}(1 + \theta_g s_{\text{SW}}(b))$, the top-order log-interaction on *every* mask is the $r$-th cumulant of $\theta$ along $c_{\text{SW}}^{\otimes r}$ (symmetric two-component $\theta = \pm t$: **`+t^2` at $r=2$, `0` at odd $r$, `-2t^4` at $r=4$**). Sequence- or 50-kb-level `gc_cmh` **cannot** remove GC heterogeneity at 10–500 bp (CpG islands, AT tracts, gene/intergene boundaries inside a block), and mean-GC-stratified contrast permutations **cannot** remove differences in *within-sequence GC variance*. Smooth span decay across geometries is the **signature of a latent composition state**, not proof of diffuse grammar.
2. **Strand-asymmetry mixtures (`S2`, `P3-M2`):** Running strand-asymmetric DNA/RNA (oriented promoters, coding strands, splice windows, RNA) in `strand_mode="both"` pools $p$ and $\tau p$ (legacy pooled `E3` rejected `{0,1,3}` at `1.00`, `λ_GC = 909`).
3. **Repeats, tandem duplications, soft-masking & PCR duplicates (`S6`):** 4× tandem duplication inflates $G^2/\text{df} = 4.28$; *P. falciparum* has 60.7% lowercase soft-masked repeats; BARHL2 has 24.8% PCR dups (Kish `4.40`). Dispersed cross-seq duplicates defeat macro-block jackknife (`deff = 0.99`).
4. **Markov lag $> r - 1$ & gapped smaller-span shadows (`S1`, `S2`):** `E3` caps contiguous order at $m = \min(r-1, \text{span}-2)$ (`S1`: Markov-5 rejects at `1.00` on $r=5$; `S2`: `{0,2}` rejects at `1.00` on Markov-2). Gapped `{0,1,3}` leaks onto `{0,1,4}`/`{0,2,4}` under `E3(m=2)` (`1.00`) and casts an unremovable contiguous shadow onto `{0,1,2}` (`E2/E3/E4 = 1.00`).
5. **Finite-sample $2^r$ leak, sparse asymptotics & `C2` neglect (`S4`, `S7`, `S10`, `P3-C3`):** `E1` ($2^r$) leaks dinucleotide/codon structure generically at Mbp scale (including non-CpG *S. cerevisiae* 12 Mbp: 6 strict `E1`-only hits; *E. coli* CDS: 34; *D. rerio* 10 Mbp: 29). Sparse `E2` and asymptotic `C1` blow up on real/sparse nulls (`e5`: `39/80 = 0.487`). `C2` at 10× still carries `1 + n_fg/n_bg = 1.10` variance inflation (`13/100`).
6. **Behrens–Fisher permutation mismatch (`DC-F7`) & outcome-thresholding asymmetry (`DC-F11`):** Label permutation tests the *global* null rather than the Rung-3 null; under unequal overdispersion and unequal class sizes (e.g., 4×-duplicated fg vs i.i.d. bg at 1:5), pooled permutation variance can be anti-conservative. Asymmetric quantile splits (`top 10% vs rest`) on short sequences manufacture global-epistasis interaction along $a^{\otimes r}$ (`R^2 = 0.44`); symmetric quantiles (`top 10% vs bottom 10%`) eliminate this artefact.

### 2.2 Status of Phase-3 Blockers & Prerequisites

| Status | Item | Location / Action |
|---|---|---|
| **DONE (`bd141ee`, `419404d`, `9a76140`)** | `P3-C1` ($t_{df_t}$ BJ + `B_eff >= 20` + leverage guard), `P3-C2` (word-level alias `NaN`/`alias_group` + `d_H==1` tie guard + `peel_alpha=1e-4, max_peel=8`), `P3-C3` (binary `C1` auto-GC-strat `max_t` `n_perm=500` + `min_expected_cell=5.0` `mask_nan` in `E2/E3/C2`), `P3-M1` (`gc_window_bp=5_000` chunked `gc_cmh`, `n_strata=8`), `P3-M2` (`markov_mixture_prior_for_mask`), `P3-M6` (`E4 + gc_cmh`), `P3-W14` (auto-GC warning in `contrasts.py`) | Already merged & verified (`349/349` bare pytest at `OMP=4` & `OMP=1`). |
| **Phase 4A Wave 4A-0 prereqs** | (a) Enable 2nd-order unbiased Wishart Satterthwaite in `rao_scott_scale_t1` whenever `nu >= 10` (replacing `nu < 2*d` 1st-order fallback, `Carbon [CRITICAL-3]`); (b) add stratified omnibus **$Q_{\text{CMH}}$** composable with `block_jackknife`/RS (`[Q2]`); (c) add df-pivotalized **`stat="g2_mask_z"`** + optional `(n_masks, n_perm)` return to `permutation_max_t_c1` (`Carbon [CRITICAL-1]`) + raise `ValueError` when `stratified=True, strata=None` unless `auto_gc_strata=True`; (d) expose `post_peel_fit`/`post_peel_fisher` + 1-df alias-class peeling in `scan_mask_with_peeling`, `fisher_m0` on `test_contrast_c1_mask`, and `v_mat` on `BlockVarianceResult` (`Carbon [IMPORTANT-6]`); (e) add binary `C1` gap-stratified `E4` (`span <= 8`) + `within-seq GC variance` stratification option (`DC-F6`). | Implemented sequentially in Wave 4A-0 before `decomposition.py` fan-out (see [`IMPLEMENTATION_PLAN.md`](IMPLEMENTATION_PLAN.md) §4.1). |

### 2.3 Mandatory Admissibility Checklist (`G0`–`G8`)

A mask outcome may be labelled **`diffuse`** only if it passes **every** gate below:

| Gate | Requirement | Exact Procedure |
|---|---|---|
| **`G0`** | **Data hygiene & sparsity floor** | `dedup_sequences=True` (SELEX/MPRA/amplicon); `lowercase_policy="mask"` or `sdust`/RepeatMasker on eukaryotic genomes; trim fixed adapters (`GSM3130436` `trim_3p=9`; Vaishnav `trim_5p=17, trim_3p=13`); `strand_mode="single"` for RNA, oriented promoters, coding strands, splice windows; **symmetric quantiles** for continuous traits (`DC-F11`). Sparse-table gate (`P3-C3`): `min_expected_cell=5.0` (median active $\tilde m_x \ge 5$, `<20%` zero cells; cap sparse `e1` NAP regulons at `r <= 3`). |
| **`G1`** | **Calibrated omnibus test + mask-level minimum effect (`DC-F1`/`DC-A1`, `P4-B14`, `P4-B22`)** | Background: stratified **`Q_CMH`** (under `gc_cmh`/`E4`/`gc_block_jackknife`) + 2nd-order unbiased Wishart Satterthwaite `rao_scott_scale_t1` with **studentized Rademacher wild bootstrap** (`nu >= 16`, two-stage Besag–Clifford adaptive `max_boot`; `F(df_eff, df_eff * nu)` fallback for `nu < 16`) + order-balanced closed-testing mask budget $\alpha_m$ (§3.5). Contrast `C1`: **one-pass `K >= 2` `permutation_max_t_c1`** (`stratified=True`, `n_perm >= 500`, `sqrt(c_BF)` Behrens–Fisher scaling). (`C2` removed per `P4-X4`.) **Minimum-effect null (`DC-A1`, `P4-B14`):** $\hat\epsilon_{\text{rms}}(S) = \sqrt{\max(0, (G^2 - \hat c_S \cdot \mathrm{df}_{\text{eff}})/N_{\text{phys}})}$ (halved `N_phys` on palindromic both-strand masks) tested via non-central $\chi^2_{\mathrm{df}_{\text{eff}}}(N_{\text{eff}} (\delta_0^{\text{mask}})^2)$ with $N_{\text{eff}} = N_{\text{phys}} / \hat c_S$ (e.g. default $\delta_0^{\text{mask}} = 0.03$ on genomes, `0.0` exploratory/causal MPRAs). |
| **`G2`** | **Rung-3 conditioning + Amari order hierarchy (`DC-A2`)** | Contrasts must survive **Rung 3** (all $r$-way margins of $X_S \times L$ saturated). Report the full hierarchical Pythagorean order-decomposition profile $1 \to 2 \to \dots \to r$ (`DC-A2`), not just `g2_rung3_over_rung2`. |
| **`G3`** | **Composition, dispersion & exchangeability** | Background: chunked `gc_cmh` (`gc_window_bp=5_000`, `n_strata=8`) **and** `block_jackknife` (`block_size=50_000`, `max_blocks=256`, $t_{df_t}$, `B_eff >= 20`); verify sign consistency across GC bins and dropping top 1–5% extreme-GC/repeat blocks. Contrast: GC-mean **and within-seq GC-variance** stratified `max_t` (`DC-F6`). Monitor unequal-dispersion Behrens–Fisher flag (`DC-F7`: studentise per-class block covariance if class dispersion ratio $> 2\times$). |
| **`G4`** | **Stricter explainer & surrogate lag control** | For gapped masks with `span <= e4_max_span` (`8`), confirm under **`E4`** (`Q_CMH` background or gap-stratified `C1` CMH). For `span > 8` or contiguous masks, check against **local `5–10 kb` block Markov-$m$ (`m=1..5`) `C10` surrogates** (`P3-M6`, `Carbon [CRITICAL-3]`). |
| **`G5`** | **Full $4^r$ table** | Never issue `E1`-only ($2^r$) diffuse calls (`S4`). |
| **`G6`** | **Noise-debiased post-peeling residual `T1` + multi-motif guard** | Run **calibrated-gated**, order-adaptive peeling (`p_peel < min(1e-4, 0.05/|O|)`, `K_max(S) = min(8, max(2, d_base // 3))`) with **1-df alias-class peeling** (`Carbon [CRITICAL-4]`). Require calibrated post-peel residual significance `p_res_cal <= alpha_m` and low debiased `f*_peel(K_max)` (§3.1, §3.5). |
| **`G7`** | **Order-specific attribution** | Report diffuse status **separately per order $r$** (`r = 2` pair couplings vs irreducible `r = 3, 4, 5` multi-way grammar). |
| **`G8`** | **Geometry-exchangeability / latent-composition gate (`DC-F6`/`DC-A5`)** | Test homogeneity of template coefficient / whitened interaction vector across **masks of equal order $r$**. If flat across geometries—or decaying smoothly with span while matching the symmetric-mixture `SW_all` cumulant sign pattern (`+t^2` at $r=2$, `0` at odd $r$, `-2t^4` at $r=4$)—label **`compositional_domain`**, not `diffuse`. Only geometry-specific remainder counts as grammar. |

---

## 3. Quantitative Descriptors, Exact 1-df Projections & FWER-Safe Report Card

### 3.1 Noise-Debiased Peeling (`f*_peel`), Order-Adaptive `K_max` & 1-df Alias-Class Peeling

After calibrated-gated sequential orbit peeling (stopping whenever calibrated `p_peel >= min(1e-4, 0.05 / |O|)`, `cur_fisher.effective_df <= df_init // 2`, or `k == K_max(S)` where **`K_max(S) = min(8, max(2, d_base // 3))`**, $d_{\text{base}} = \mathrm{df}_{\text{init}} / (K-1)$):
$$G^2_{\text{res}}(k) = \kappa_{\text{pal}} \, G^2(\mathbf{n}, \tilde m^{(k)}; \text{mask}^{(k)}), \qquad f^*_{\text{peel}}(k) = \operatorname{clip}\!\left(\frac{\sum_{s=1}^k \max(0, |g_{2,1}^{(s)}| - \hat c_S)}{\max\!\bigl(\epsilon,\ G^2_{\text{init}} - \hat c_S \cdot \mathrm{df}_{\text{eff}}\bigr)},\ 0,\ 1\right).$$
- **Why debiased (`DC-F2`):** Raw $f_{\text{peel}}(k)$ leaves $\hat c_S\,\mathrm{df}_{\text{eff}}$ of unremovable noise in the denominator; at $G^2/\mathrm{df} = 2.0$ a clean single-word spike has raw $f_{\text{peel}}(1) = 0.51$ (failing `0.70`), whereas $f^*_{\text{peel}}(1) \approx 0.99$.
- **Why gated (`Carbon [IMPORTANT-2]`):** Unconditional 8-step greedy peeling eats `46.5%` of $G^2_{\text{init}}$ on a pure `(SW)^⊗4` signal ($E[G^2]=181$); calibrated gating `min(1e-4, 0.05/|O|)` reduces that spurious loss to `6.7%`.
- **1-df Fisher-collinear alias-class peeling (`Carbon [CRITICAL-4]`):** Detect true log-linear aliasing via Fisher-whitened indicator collinearity $|\cos\angle_{\Sigma_+}(O(a), O(b))| \ge 1 - 10^{-8}$ (e.g. `AAT` vs `ACT` on odd-$r$ palindromic masks, 25% of $r=3$ words; *E. coli* `C*AG` step 10). At the **word level**, emit `NaN` / `alias_group` (`P3-C2`). In the **mask decay curve**, **peel the 1-df equivalence class** (blanking one representative drops $G^2_{\text{res}}$ from `112.59 → 0.00` in $\Delta\mathrm{df} = 1$), set `alias_flag=True`, and increment `n_aliased_peels`—never stop at `f*_peel = 0`!
- **`C1`/`C3` generalization (`Carbon [Q3]`):** Generalize `peel_contrast_mask_curve` to all $K \ge 2$ via full-fibre orbit blanking `m_2d[x, :] = False`, ranking candidates by exact LR p-value `chi2.sf(g2_c, d_a)` and reading remaining `effective_df` from `cur_fisher`.
- **Calibrating `p_res_cal` (`[Q1]`):** Background uses 2nd-order `rao_scott_scale_t1` on post-peel `(t1_res_k, tbl, block_tbl, cur_fisher)`. `C1` runs stratified label permutations on the fixed post-peel `blank_mask` (conservative for claiming residual significance, exact if re-peeling inside each permutation for borderline masks).

### 3.2 Unbiased Moment Participation Ratio ($\hat N_{\text{eff}}$) & Rank-1 Factor Peakedness (`DC-F3`, `DC-A3`)

Drop raw entropy $\tilde H$, `rho_spread`, and `svd_top1_share`. Report three complementary, noise-debiased descriptors:

1. **Unbiased moment participation ratio $\hat N_{\text{eff}}^{\text{WH}}$ (`DC-F3`):** On Löwdin Fisher-whitened $\tau$-adapted WH coordinates $z_i \sim N(\mu_i, 1)$ (post-peel for residual structure):
   $$\widehat{S_2} = \sum_i (z_i^2 - 1), \qquad \widehat{S_4} = \sum_i (z_i^4 - 6 z_i^2 + 3), \qquad \hat N_{\text{eff}}^{\text{WH}} = \frac{\widehat{S_2}^2}{\widehat{S_4}}.$$
   Always report with a block-jackknife or permutation interval, and **suppress (`NaN`) whenever the CI for $\widehat{S_4}$ covers zero**.
2. **Full-$4^r$ active-cell deviance share $N_{\text{eff}}^{\text{cell}}$ (Carbon `[IMPORTANT-1]`):** Computed on $p_x = d(x) / \sum_{x' \in S_+} d(x')$ with $d(x) = \sum_{\ell=0}^{K-1} d(x, \ell)$ (fixes the `v0.1` factor-of-2 contrast bug on palindromic `both`-strand orbits and equals exact $4^r$ on uniform `(SW)^⊗r` regardless of strand mode). Retained as a descriptive companion—never a hard gate—because extreme GC skew weights abundant corners by $\tilde m_x$.
3. **Rank-1 (and rank-$R$) product-tensor factor fit (`DC-A3`):** Fit a rank-1 product tensor $\hat u^{(1)} = \epsilon \bigotimes_{j=1}^r \hat c_j$ to the whitened interaction tensor (via alternating least squares / HOSVD), reporting:
   - **`rank1_var_frac`**: fraction of non-centrality explained by the rank-1 fit (compare vs rank-$R$);
   - **`pos_peakedness`**: vector $(\pi_1, \dots, \pi_r)$ where $\pi_j = \frac{4}{3}\max_b \hat c_j(b)^2 \in [\frac{1}{3}, 1]$;
   - **`pred_best_word_share`**: $\prod_j \pi_j$, directly locating every mask on the **specific base (`≈1`) → 2-fold degenerate IUPAC (`≈1/3`) → multi-factor texture** continuum without requiring a pre-registered library.

### 3.3 Excess Spectrum & Direct Phase-Class Contrast (Carbon `[CRITICAL-1]`, `DC-F8`)

Across canonical masks $S$ of fixed order $r$:
$$\mathcal{E}(S) = \begin{cases} \dfrac{G^2_{\text{adj}}(S)}{\hat c_S \cdot \mathrm{df}_{\text{eff}}(S)} - 1 & \text{(background, } \hat c_S = \texttt{rs\_scale}\text{)}, \\[10pt] \dfrac{G^2_{\text{adj}}(S)}{\operatorname{mean}_b G^2_{\text{perm},b}(S)} - 1 & \text{(contrast \texttt{C1}, where } \hat c_S = \operatorname{mean}_b G^2_{\text{perm},b}(S) / \mathrm{df}_{\text{eff}}(S)\text{)}. \end{cases}$$
*(Fixes Carbon `[CRITICAL-1]` double-`df` division in `v0.1`.)*

- **3-bp coding frame contrast (`DC-F8`):** Replace the DFT/Nyquist periodogram ($f = 1/3$ is **not** the Nyquist bin, and $d = 1\dots 11$ is not divisible by 3) with a direct **1–2 df phase-class contrast**: mean $\mathcal{E}(\{0, d\})$ (and on-frame vs off-frame masks for $r \ge 3$) for $d \equiv 0 \pmod 3$ versus $d \not\equiv 0 \pmod 3$.
- **Calibration:** Background mode uses block-jackknife **$t_{B_{\text{eff}}-1}$** over the band contrast (accounting for overlapping-mask dependence); contrast `C1` calibrates directly against the stored **`(n_masks, n_perm)`** permutation matrix.
- **Gap-density profile:** $\mathcal{E}(S)$ vs `gaps = span - order`. *(Literature note: the $r=2$ correlogram under an independence prior is the 1990s DNA mutual-information function, Herzel/Grosse et al.; Damask claims novelty only for margin-adjusted $r \ge 3$ and contrast versions.)*

### 3.4 Post-Peel Exact 1-df Rao Score Projections, Intermediate-df Tests & Amari Order Profile

All template projections are evaluated on the **post-peel** `NullSpaceFisher` (`Carbon [CRITICAL-2]`) so strong focal cores (`CTAG`) cannot leak into diffuse axes:
$$s_v = v_+^\top (n_+ - \tilde m_+), \qquad w_v = L^{-1}(B_+^\top v_+), \qquad \operatorname{Var}_0(s_v) = \kappa \|w_v\|_2^2,$$
$$z_v = \frac{s_v}{\sqrt{\operatorname{Var}_0(s_v)}}, \qquad \chi^2_{\text{score,adj}}(S) = \frac{1}{\kappa}\|u_{\text{dual}}\|_2^2, \qquad R^2_v = \frac{z_v^2}{\chi^2_{\text{score,adj}}(S)} = \cos^2\angle(w_v, u_{\text{dual}}) \in [0, 1],$$
where $u_{\text{dual}} = L^{-1}(B_+^\top W_+^{-1}(n_+ - \tilde m_+))$ (guaranteeing $R^2_v \in [0, 1]$ to machine precision even under finite `ipf_tol` or blanked cells), and **$\kappa = 2$ unconditionally whenever `fisher.is_palindromic_both_strand=True`** (`κ = 1` otherwise). Guard every template with $\|w_v\|_2 > 10^{-10}\|v_+\|_2$ (else `NaN`, excluded from template Holm). Jackknife variance reuses `BlockVarianceResult.v_mat` in $O(d_{\text{eff}} B)$ and tests with **$t_{B_{\text{eff}}-1}$**. *(Under skewed GC, `z_v` tests marginal Fisher correlation with $v$, not partial regression across templates.)*

**Revised Pre-Registered Template Library (`M_v <= 8` per mask):**
- **All orders $r \ge 2$:**
  - `SW_all` ($c_{\text{SW}}^{\otimes r}$), `RY_all` ($c_{\text{RY}}^{\otimes r}$), `KM_all` ($c_{\text{KM}}^{\otimes r}$) — described accurately as **$r$-way parity interactions** (reserving "alternation" for $r = 2$ `-RY_all` / `-SW_all`; Carbon `[MINOR-2]`). Odd-$r$ `RY_all`/`KM_all` are $\tau$-odd and auto-masked (`NaN`) on palindromic `both`-strand masks.
  - `global_epistasis_diag` ($a^{\otimes r}$ built from Rung-1 log-odds profile $a$; cheap diagnostic for asymmetric-threshold artefacts, `DC-F11`).
- **Order $r = 2$ only (restricted so `0/0` never occurs at $r \ge 3$; Carbon `[CRITICAL-2]`):**
  - `WC_pair` $= c_{\text{SW}}\otimes c_{\text{SW}} - c_{\text{RY}}\otimes c_{\text{RY}} - c_{\text{KM}}\otimes c_{\text{KM}}$ (inverted-repeat / stem pairing).
  - `GU_wobble_orth` (`strand_mode="single"` RNA only): Fisher-orthogonalized increment of $I(x_0 x_1 \in \{\text{GT, TG}\})$ against `WC_pair` (eliminating the `R^2 = 0.641` overlap of raw `WC_GU_pair`; Carbon `[IMPORTANT-3]`, `[Q5]`).
  - `ID_pair` $= c_{\text{SW}}\otimes c_{\text{SW}} + c_{\text{RY}}\otimes c_{\text{RY}} + c_{\text{KM}}\otimes c_{\text{KM}} = I(x_0 = x_1) - \frac{1}{4}$ (Klein-four direct-repeat / slippage leak diagnostic, `DC-A4` — cleaner than `homopolymer_run`).
- **Order $r = 4$ symmetric dinucleotide-pair masks only (`s_1 - s_0 = s_3 - s_2`, e.g. `{0,1,d,d+1}`):**
  - `WC_stack` $= (I_{\text{WC}}(x_0,x_3)-\frac{1}{4})(I_{\text{WC}}(x_1,x_2)-\frac{1}{4})$ and Fisher-orthogonalized `GU_stack_orth` (`strand_mode="single"`).
  - `CpG_coupling` $= (C_0 G_1)(C_k G_{k+1})$ residual CpG-island diagnostic.

**Intermediate-df tests (`DC-A4`):**
- **WH-coordinate max scan:** max over the $d_{\text{eff}}$ whitened $\tau$-adapted WH coordinates (Holm / `max-T`) — exact dual of the word scan, catching mixed-label rank-1 textures like `SW⊗RY⊗SW` without pre-registration.
- **Relational-sector subspace test:** subspace invariant under simultaneous base relabellings (dimension $(3^r + 3(-1)^r)/4 \in \{3, 6, 21, 60\}$ for $r = 2\dots 5$), isolating pairing/repeat textures at `21 df` vs `81 df` at $r=4$. *(Still complements `G8`, as GC mixtures project onto even-$r$ relational vectors.)*

**Amari hierarchical order-decomposition profile (`DC-A2`):** For each window/mask, compute the Pythagorean chain of nested I-projections $1 \to 2 \to \dots \to r$ decomposing total KL divergence into additive order-1, order-2, …, order-$r$ components (answering *"how much of what `lsgkm` learns is merely Rung-1/2 composition?"*).

### 3.5 Explicit 8-Leaf Partition Decision Tree, 2D Regime Axes & FWER-Safe Report Card

The `v0.1` 5-row table was not a partition (`DC-F2`). Every mask enters the following **mutually exclusive decision tree**:

```text
1. Fails G1 omnibus test (p_mask_adj > alpha_m)?           -> "null"
2. Fails G1 min-effect (epsilon_rms <= delta0_mask)        -> "below_min_effect"
   OR fails 4x/16x down-sampling stability (genomes)?
3. Fails G8 exchangeability (flat across geometries        -> "compositional_domain"
   OR matches SW_all symmetric-mixture cumulant signs)?
4. Post-peel residual NOT significant (p_res_cal > alpha_m):
     - k_peeled == 1 (or f*_peel(1) >= 0.75)               -> "focal"
     - k_peeled >= 2 (or f*_peel(K_max) >= 0.75)           -> "multi_motif"
     - else                                                -> "unresolved"
5. Post-peel residual IS significant (p_res_cal <= alpha_m):
     - f*_peel(K_max) < 0.50 AND passes G0..G8             -> "diffuse"
         (annotated with rank-1 pos_peakedness:
          "degenerate_iupac" if rank1_var_frac >= 0.70
          & max(pi_j) <= 0.45;
          "structured_low_rank" if N_eff_wh/df_eff <= 0.25
          or rejected post-peel template R^2_v >= 0.25;
          else "isotropic_cloud")
     - 0.50 <= f*_peel(K_max) < 0.70 AND k_peeled >= 1     -> "hybrid"
     - else                                                -> "unresolved"
```

- **Second regime axis — geometry concentration (`DC-A6`):** Report every discovery on **two axes**: *word concentration* (above tree) × *geometry concentration* across pre-declared geometry families (`3-bp frame`, `pair at lag d`, `antiparallel stack`, `variable-spacer dyad`), never inflating one coding ridge into 200 independent findings.
- **FWER allocation & diffuse-mask word suppression (`Carbon [Q7]`, `DC-F4`):**
  - Default **per-family control**: `WordScanTable` / `ContrastScanTable` stays untouched at $\alpha = 0.05$; `MaskDecompositionCard` runs an **order-balanced** closed-testing tree at $\alpha_{\text{decomp}} = \alpha$ (weight $w_m = 1 / (|\text{orders}| \cdot M_{r(m)})$, or pivotalized `g2_mask_z` `max-T` at Level 1 for `C1`).
    - Level 1: `p_mask_cal[m] <= alpha_m` (and `G1` min-effect).
    - Level 2a: post-peel residual `p_res_cal[m] <= alpha_m` (no extra split needed — closed testing).
    - Level 2b: Holm at `alpha_m` across identifiable post-peel physical templates ($M_v \le 8$).
  - Optional combined **`joint_fwer_split=(0.75, 0.25)`** mode guarantees single combined FWER $\le \alpha$ across both tables (`Δ|z| ≈ 0.05` word cost).
  - **Diffuse-mask word suppression (`DC-F4`):** On any mask classified **`diffuse`**, suppress (flag `suppressed_diffuse_mask=True`, exclude from unflagged motif listings) within-mask word discoveries emitted by `meinshausen_mask_then_word`.

**Updated `MaskDecompositionCard` fields:**
- Identity & `G1`: `mask`, `order`, `span`, `gaps`, `geometry_family`, `g2_init`, `df_eff`, `cal_scale`, `p_mask_cal`, `p_mask_adj`, `epsilon_rms`, `epsilon_rms_ci`, `p_min_effect`, `downsampling_stable`
- Order hierarchy (`DC-A2`): `amari_order_kl` (tuple `1..r`), `g2_rung3_over_rung2`
- Peeling (`DC-F2`, `[CRITICAL-4]`): `f_peel_star_1`, `f_peel_star_kmax`, `k_peeled`, `n_aliased_peels`, `alias_flag`, `g2_res_kmax`, `p_res_cal`, `k_max_used`
- Spread & continuum (`DC-F3`, `DC-A3`): `n_eff_wh`, `n_eff_wh_ci`, `n_eff_cell`, `rank1_var_frac`, `pos_peakedness`, `pred_best_word_share`
- Post-peel projections (`[CRITICAL-2]`, `DC-A4`): `top_phys_axis`, `top_phys_z`, `top_phys_p_adj`, `top_phys_r2`, `wh_max_z`, `wh_max_p_adj`, `relational_sector_p`, `global_epistasis_r2`
- Classification & gates: `regime`, `diffuse_subtype`, `geometry_concentration`, `admissibility_flags` (`g0_hygiene`, `g1_min_effect`, `g2_rung3`, `g3_strat_jk`, `g4_e4_or_c10`, `g5_full_4r`, `g6_post_peel`, `g7_order_specific`, `g8_exchangeable`, `behrens_fisher_flag`, `split_sample_confirmed`).

---

## 4. Biological Scope & Honest Rung Conditioning (`DC-F10`, `DC-A8`, Carbon `[MINOR-1]`)

Low-order everyday "diffuse" signals—**polypyrimidine tracts, AT-rich UP elements, H-NS AT preference, poly(dA:dT), GU-rich downstream elements, and CpG islands**—live at **Rungs 1–2** and vanish at Rung 3 by construction (`DC-F10`). Only irreducible **Rung-3 / post-peel** tendencies belong below:

1. **Causal random-library MPRAs (lead showcase, `DC-A8`):** Synthetic random libraries carry no phylogeny, repeats, or isochores, so `G0`–`G4` confounders are absent by construction and contrasts are causal. Human 5' UTR polysome MPRAs (`WC_pair`, `GU_wobble_orth`, `WC_stack`, `GU_stack_orth` repressing translation beyond `uAUG`/Kozak) and yeast random-promoter MPRAs (Rung-1/2 composition vs Rung-3 billboard TF-cloud attribution) lead Damask's evidence base.
2. **RNA secondary structure in native corpora (`strand_mode="single"`):** Requires **dinucleotide-preserving shuffle surrogates** (`DC-A7`, `DC-F10`) before any native-UTR/pre-mRNA `WC_pair`/`WC_stack` call is believable.
3. **Codon-pair bias vs. junction dinucleotides (`DC-A7`, `DC-A8`):** CDS-vs-intergenic texture is dominated by the genetic code and amino-acid/dipeptide usage (`DC-F10`). The sharp, testable question Damask resolves is whether **irreducible $r \ge 3$ codon-pair structure survives synonymous-codon shuffling with protein sequence, codon usage, and junction dinucleotides held fixed** (see [`SPECIALIST_QUESTIONS.md`](SPECIALIST_QUESTIONS.md) `Q4`).
4. **Variable-spacer dimeric sites (`DC-A6`, `DC-A8`):** Nuclear-receptor half-site pairs and bacterial response regulators appear focal in word space yet diffuse across spacing masks—the motivating case for the 2D word × geometry report.
5. **Inverted- and direct-repeat bacterial textures (`DC-A8`, `DC-A4`):** Rho-independent terminators, REP elements, and CRISPR arrays register as `WC_pair` / `ID_pair` across lags in both-strand mode (part signal, part nuisance — repeat-masking status reported explicitly).
6. **G-quadruplex G-run spacing (`strand_mode="single"`), self-overlapping AU-rich elements & mutational-context decay:** Strand-asymmetric variable-loop G-run spacing and AU-rich self-overlap (doubling as a calibration stress test). Vertebrate CpG-depletion / TpG-CpA trinucleotide context decay is named explicitly as a dominant **`r = 2–3` nuisance**, not a regulatory discovery.
7. **`C10` generative-model auditing:** Damask's cleanest undisputed win—comparing real loci against **local `5–10 kb` Markov-$m$** or neural DNA language-model samples isolates the exact `(order, span, gap geometry, physical axis)` of diffuse misspecification even when low-order margins and consensus motifs match.

*(Excluded to avoid direct conflict with `Corduroy`: ~10.3-bp rotational/translational nucleosome phasing, dyad-map overlays such as `S2_nucleosome_map.bed`, and multi-turn helical-period A-tract curvature `> max_span=12`. Linker histones `H1`/`H5` are omitted pragmatically for lack of local data / Rung-1–2 dominance rather than `Corduroy` overlap; short-range `<= 12 bp` A-tract / DNA-shape stiffness is fine.)*

---

## 5. Positioning vs. Real Diffuse Incumbents (`DC-F9`, Carbon `[MINOR-4]`)

PWM finders (`STREME`/`HOMER`) are weak strawmen for diffuse texture. Damask is positioned honestly against **the actual incumbents** for each diffuse class:

| Diffuse Class | Incumbent Reviewers Expect | Honest Standing of Damask |
|---|---|---|
| **Any two-sample difference** | **Classifier two-sample test:** `lsgkm` or CNN held-out AUC + label-permutation p-value | **Not a detection monopoly** — wrapped `lsgkm` is a calibrated, strong detector. Damask's edge is **localisation (order, geometry, axis)** and **lower-order margin conditioning**. |
| **Compact/IUPAC motifs** | `STREME`/`DREME`/`MEME 5.5.9`, `HOMER v5.1` (installed locally) | Blind to diffuse `(SW)^⊗r` / `WC_pair` without IUPAC degeneracy; no Rung-3 cancellation, post-peel residual `T1`, or `E3`/`E4` shadow removal. |
| **Pair couplings across lags** | Mutual-information / AMI profiles (Herzel, Grosse et al., 1990s) | `r = 2` independence correlogram ≈ MI; Damask adds **margin-adjusted `r >= 3`** and **contrast** versions. |
| **RNA stems** | Dinucleotide-shuffle folding-energy z-scores (`RNAfold`); alignment covariation (`R-scape`) | Model-free unanchored sequence contrast jointly peeling focal motifs + orthogonal `WC_pair`/`GU_wobble_orth`/`WC_stack` under FWER. |
| **Shape / NAP textures** | DNAshape-augmented regressions | Complementary physical-axis Rao projections (`SW`/`RY`/`KM`/`YR`), conditioned on Rung 3 and `G8`. |
| **Coding texture** | Codon-pair bias scores & junction-dinucleotide baselines | Exact test of irreducible `r >= 3` codon-pair structure beyond synonymous-codon + junction-dinucleotide controls. |
| **Pairwise / WH epistasis** | Potts/DCA pairwise max-entropy; background-averaged WH epistasis | Unifies exact sparse-mask I-projection + $\tau$-adapted WH coordinates across unanchored corpora. |
| **`C10` model auditing** | $k$-mer spectrum divergence metrics | Pinpoints exact `(order, span, gap geometry, physical axis)` failure beyond contiguous $(m+1)$-mers. |

*(Local tool note per [`DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) §3.2: `R'MES`, `RSAT dyad-analysis`, and `YMF` are **NOT installed locally**; use analytical Markov-$m$ z-scores or isolated scratch builds if ever compared.)*

---

## 6. Five Repaired Empirical Case Studies (`Carbon [CRITICAL-5]`, `DC-A7`, `DC-A8`)

Every case study runs read-only on verified paths from [`DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md), uses **split-sample confirmation** (select on half the corpus by chromosome/block, estimate $R^2_v$, $f^*_{\text{peel}}$, $\hat N_{\text{eff}}$ on the held-out half; `DC-A7`), and benchmarks against `STREME 5.5.9`, `HOMER v5.1`, and **`lsgkm v0.1.1` classifier two-sample test** (held-out AUC + label-perm p-value):

| # | Dataset & Local WSL Path | Repaired Design, QC & Controls | Role & Predicted Outcome |
|---|---|---|---|
| **CS1** *(Lead causal)* | **Human 5' UTR polysome MPRA (`GSM3130436_egfp_unmod_2.csv.gz`)**<br>`/home/oliver/data/hgsse_pub_data/random_library_mpra/` (351,575 × 59 nt) | **`trim_3p=9`** (strip 100%-invariant `ATGGGCGAA` eGFP start-codon adapter; also sensitivity-check untrimmed), **`total >= 100`** read-depth filter (`245,504` seqs), `strand_mode="single"` (`U→T`), **symmetric** top vs bottom `rl` deciles (`C1`; also `C5`/`C9`), `a^{\otimes r}` diagnostic, split-sample confirmation. | **Flagship `hybrid` RNA-structure win:** focal `uAUG`/Kozak peel first, exposing `WC_pair` / `GU_wobble_orth` (`r=2`) and `WC_stack` / `GU_stack_orth` (`r=4`) hairpins (negative sign in high `rl`). |
| **CS2** *(Lead causal)* | **Vaishnav yeast random promoters MPRA**<br>`/home/oliver/data/hgsse_pub_data/random_library_mpra/dream2022_vaishnav_filtered_test_data_with_MAUDE_expression.txt` (71,103 × 110 bp) | **`trim_5p=17, trim_3p=13`** (80 bp), `strand_mode="single"`, **symmetric** top vs bottom expression quantiles, **Amari order-decomposition (`DC-A2`)** vs `lsgkm` classifier two-sample test (`DC-F9`), split-sample confirmation. *(Frame `CS2` honestly as separating **Rung-1/2 composition & `poly(dA:dT)` accessibility effects** from **irreducible Rung-3 cis-regulatory / billboard TF grammar**—never mislabeling Rung-3 `SW_all` as `poly(dA:dT)` unless `r >= 3` survives.)* | Honest Rung-1/2 vs Rung-3 attribution of what `lsgkm` learns; report whichever regime (`multi_motif`, `hybrid`, or `diffuse`) survives `G0`–`G8`. |
| **CS3** | **`C10` Local-Block Generative-Model & Surrogate Audits + Full `e5`/`e6` Null Screens**<br>*E. coli* K-12 (`geno_data/`), *S. cerevisiae* nuclear (`dl_data/`, drop chrMT & repeat-mask), all **80 deduped `e5`** & **≥200 module-diverse `e6`** units | Generate Markov-$m$ (`m=1..5`) surrogates **per `5–10 kb` local block** (not whole-chr!). Add *E. coli* 5'→3' CDS vs **synonymous-codon shuffle** (with & without junction dinucleotides fixed; `DC-A7`) and dinucleotide-shuffle control (`fasta-dinucleotide-shuffle` via `meme` python). Run `e5` (80/80) & `e6` (≥200, 94/94 modules) at `n_perm >= 500` with CP95 gates. | **#1 undisputed `C10` win:** isolates exact `(order, span, geometry, axis)` where Markov-$m$ misses biology; tests whether codon-pair bias survives junction dinucleotides. `e5`/`e6` target `0` false `diffuse` calls under `G0`–`G8`. |
| **CS4** | **Repaired Focal / Hybrid / Diffuse Triad + Semi-Synthetic Spike-In Recovery (`DC-A7`)**<br>- Focal: `USS`, `DUS`, `CTAG`, deduped 20-bp HT-SELEX `CTCF`/`MAX` (`selex_ctcf_max_jolma2013/`)<br>- Hybrid: oriented RegulonDB promoters (`/home/oliver/data/regulondb/raw/`) vs real intergenic non-promoters *(NOT `promos_with_randoms`!)*<br>- Diffuse: 5'→3' *E. coli* CDS (`strand_mode="single"`) vs intergenic / synonymous-codon shuffle<br>- Diagnostic: 201-bp `chip/CTCF` (CpG-flank check); sparse `e1` NAP units capped at `r <= 3` | Identical `MaskDecompositionCard` pipeline + **importance-resampling spike-in** (`w ∝ exp(ε v(x))`) on real background at graded `ε` to measure empirical detection limits under true confounder structure. | Verifies clean 2D regime separation (`USS`/`DUS`/`CTAG`/HT-SELEX `CTCF`/`MAX` → `focal`; RegulonDB → `hybrid`; CDS → `diffuse` 3-bp phase-class contrast) and shows CpG-flank confounding on 201-bp ChIP. |
| **CS5** | **Junction-Cropped Human 5'/3' Splice Sites**<br>`/home/oliver/code/WEFT/data/spliceai_bench/chr7_chr9_{5ss,3ss}_L40.tsv.gz` *(data files only — never open `maxent.py`!)* | Deduplicate (`540` dups removed), **crop tightly to junction** (`[-3..+6]`/`[-12..+3]`) or match exonic/intronic decoys to eliminate 40-bp exonic 3-bp coding leakage; stratify permutations by **`gene` + GC**. *(Drop false `v0.1` "`GT` peels first" claim — `GT` sits at `pos 20` in 100% of `y=1` and `y=0`!)* | Unanchored recovery of aligned MaxEnt splice-junction epistasis (`maxent5`/`maxent3` columns retained only for evaluation). |

---

## 7. Phase-4 Order of Work (Fable §3) & Complete 18-Test Oracle-Fail Suite

### 7.1 Execution Order (Fable §3)

1. **Effect size, noise-debiased peeling, $\hat N_{\text{eff}}$ & word suppression** (`DC-F1`/`DC-A1`, `DC-F2`–`DC-F4`, Carbon `[CRITICAL-1,2,4]`):Wave 4A-0 hooks + `decomposition.py` core.
2. **Exchangeability gate `G8` (`DC-F6`/`DC-A5`):** without `G8`, `SW_all` is uninterpretable on genomes.
3. **Unified rank-1 peakedness theorem & factor descriptor (`DC-F5`/`DC-A3`):** drop `svd_top1_share`, `rho_spread`, $\tilde H$; implement rank-1 ALS/HOSVD factor fit + `pos_peakedness`.
4. **Controls & real diffuse incumbents (`DC-A7`, `DC-F9`):** build `surrogates.py` (local-block Markov-$m$, dinucleotide shuffle, synonymous-codon shuffle ± junction dinucleotides, spike-in resampler, split-sample helper) and `lsgkm` classifier two-sample test **before** running any empirical case study.
5. **Intermediate-df tests, 2D geometry axis & extended biological studies (`DC-A4`, `DC-A6`, `DC-A8`):** WH max scan, `ID_pair`, relational-sector test, geometry-family aggregation, and Phase 4B `C3`–`C10` + `CS1`–`CS5`.

### 7.2 Mandatory Adversarial Oracle-Fail Tests (`#1`–`#18`)

**Original Core (`#1`–`#6`, updated per `DC-F4` & Carbon):**
1. **Single-word spike (`r = 4, 5`):** classified **`focal`** despite pre-peel $N_{\text{eff}}^{\text{cell}} = (12/7)^r \approx 8.6\text{–}14.8$.
2. **Pure `(SW)^⊗4` planted interaction (`G²_mask = 500`, `single`):** classified **`diffuse`** with post-peel $R^2(\text{SW\_all}) \approx 1.0$; **do NOT assert `0` Holm hits** (`DC-F4` — assert instead that `diffuse` triggers word-discovery suppression `#18` and that power of `T1` vastly exceeds `T2a` at moderate `ncp ≈ 120–200`).
3. **Pure `WC_pair` RNA stem (`{0, d}`, `strand_mode="single"`):** recovers $R^2(\text{WC\_pair}) \approx 1.0$, outperforming single-word `T2a`/`T2b`.
4. **Mixed `focal + (SW)^⊗3` planted signal:** classified **`hybrid`**, peeling the planted word at step 1 AND recovering high post-peel $R^2(\text{SW\_all})$.
5. **Adversarial confounders (`S5` bimodal GC, `S10` `e5` AT-rich null, `S2` non-strand-symmetric Markov-2, `S2` gapped Markov-3 `{0,1,3}→{0,1,4}`):** `G1`/`G3`/`G4` produce **`0` false `diffuse` calls** (while naive unstratified `T1` wrongly fires).
6. **Palindromic double-strand invariance:** exact `0.5 * G^2`, $d_+(r)$, $\kappa = 2$ unconditionally, and `R^2_v in [0, 1]` vs independent reference.

**Carbon Additions (`#7`–`#12`):**
7. **Multi-order `g2_mask` pivotality (`[CRITICAL-1]`):** moderate $r=2$ `WC_pair` ($G^2=45, \mathrm{df}=9$) inside joint `r=2..5` scan — pivotalized `g2_mask_z` detects it; raw unstandardized `g2_mask` fails (`p_maxT > 0.50`).
8. **Odd-$r$ palindromic 2-orbit alias focal spike (`[CRITICAL-4]`):** planted `+AAT` on `{0,1,2}` `both` — decay curve peels 1-df `{O(AAT), O(ACT)}` class (`f*_peel(1) > 0.95`, `regime="focal"`, `alias_flag=True`) while word table emits `NaN`/`alias_group`; naive stop-on-tie falsely calls `diffuse`.
9. **Pre-peel focal-to-template leakage (`[CRITICAL-2]`):** `CTAG`-strength spike ($G^2_1 = 2400$) at $r=4$ — post-peel `SW_all`/`RY_all`/`KM_all` have $|z_v| < 2$; naive pre-peel projection falsely rejects all three at $p < 10^{-7}$.
10. **`WC_stack` vs degenerate pairwise `WC_pair` & `GU_wobble_orth` orthogonality (`[CRITICAL-2]`, `[IMPORTANT-3]`):** pure WC stem yields $|z(\text{GU\_wobble\_orth})| \approx 0$ (raw `WC_GU_pair` fires $R^2 \approx 0.64$); `r=4` `{0,1,6,7}` cooperative stack gives $R^2(\text{WC\_stack}) \approx 1.0$ while pairwise `WC_pair(0,3)` is cleanly skipped (`||w_v||_2 == 0`, zero `NaN`s).
11. **Anisotropic 1-direction block overdispersion & multi-contig `gc_cmh` (`[CRITICAL-3]`):** 16 Mbp-scale chromosomes ($B=64$) with 25-kb bimodal GC mosaicism at $r=4,5$ — chunked $Q_{\text{CMH}}$ + 2nd-order unbiased Wishart Satterthwaite (`nu >= 10`) + $t_{B-1}$ holds FWER $\le 0.05$ (`0` false `diffuse`); unchunked `gc_cmh` and `nu < 2d` 1st-order RS fail at `1.00`.
12. **Real-vs-1-mer-shuffle & untrimmed-adapter hygiene (`[CRITICAL-5]`):** *E. coli* DNA vs own 1-mer shuffles and null 50-mers with invariant 9-nt `ATGGGCGAA` suffix + 3-read noisy labels — `G0`/`G4` block false `diffuse` calls; naive `C1` wrongly flags both.

**Fable Additions (`#13`–`#18`, `DC-A9`):**
13. **Minimum-effect (`DC-F1`/`DC-A1`):** $G^2 = 500$ planted at $N = 5 \times 10^6$ ($\epsilon \approx 0.01$) must be **`below_min_effect`**; naive `G1` calls it `diffuse`.
14. **Low-SNR spike (`DC-F2`):** single word with $G^2_{\text{init}}/\mathrm{df} = 2$ must be **`focal`** under debiased $f^*_{\text{peel}}$; raw $f_{\text{peel}}(1) \ge 0.70$ fails it.
15. **Local sub-block GC domains (`DC-F6`/`DC-A5`):** two-state composition HMM with 200-bp domains inside GC-homogeneous 50-kb blocks — `G8` must return **`compositional_domain`**; `gc_cmh` + block jackknife alone wrongly passes it.
16. **Unequal dispersion Behrens–Fisher (`DC-F7`):** foreground with 4×-duplicated families, i.i.d. background, sizes `1:5`, identical generating law — calibrated `g2_mask_z` permutation must hold level (triggering studentised block-covariance correction if naive perm fails).
17. **Degenerate IUPAC (`DC-F5`/`DC-A3`):** planted `WWWW` enrichment returns rank-1 `pos_peakedness` $\pi_j \approx \frac{1}{3}$ and flags **`degenerate_iupac`**, not unexplained texture.
18. **Diffuse-mask word suppression (`DC-F4`, `P4-B17`):** on pure `(SW)^⊗4`, the word table flags `suppressed_diffuse_mask=True` without mutating `rejected` (flag-only suppression).

---

## 8. Resolution of `v0.1` Open Questions (`[Q1]`–`[Q7]`)

| ID | Settled Resolution (`v0.2`) |
|---|---|
| **`[Q1]`** | Calibrated-gated peeling (`min(1e-4, 0.05/|O|)`) eliminates the `46.5% → 6.7%` unconditional noise bias; background calibrates `p_res_cal` via 2nd-order RS, `C1` via stratified permutation on fixed post-peel `blank_mask` (conservative for residual significance; optional re-peel per perm for borderline masks). |
| **`[Q2]`** | Stratified omnibus **Mantel–Haenszel null-space quadratic form** $Q_{\text{CMH}} = u_{\text{CMH}}^\top \Sigma_{\text{CMH}}^+ u_{\text{CMH}}$ on global canonical $B_0$, composable with block jackknife & 2nd-order RS (`P3-M6`). Never sum stratum $G^2_g$. |
| **`[Q3]`** | Generalize `peel_contrast_mask_curve` directly to all $K \ge 2$ using full-fibre orbit blanking, ranking by `chi2.sf(g2_c, d_a)` with `effective_df` from `cur_fisher`. |
| **`[Q4]`** | Primary spread descriptor is **unbiased moment-based $\hat N_{\text{eff}}^{\text{WH}}$** (`DC-F3`, zero-denom CI suppression) in Löwdin-whitened $\tau$-adapted WH space; companion `n_eff_cell` uses full-$4^r$ active-cell deviance shares (fixing the factor-of-2 contrast bug). Drop $\tilde H$ and `rho_spread`. |
| **`[Q5]`** | Mandatory Fisher-orthogonalized **`GU_wobble_orth`** at $r = 2$ (eliminating `R^2 = 0.641` overlap) and 4-way **`WC_stack` / `GU_stack_orth`** at $r = 4$ symmetric dinucleotide-pair masks; pairwise templates strictly restricted to $r = 2$. |
| **`[Q6]`** | Explicit **four-label decision tree** (`v0.3`, `P4-X1`: `null -> uncalibrated -> below_min_effect -> compositional_domain -> focal/multi_motif -> diffuse (f_peel_star_1 < 0.50) / hybrid`) with noise-debiased $f^*_{\text{peel}}$, order-adaptive `K_max(S)`, and pre-peel `diffuse_subtype` (`degenerate_iupac` / `structured_low_rank` / `isotropic_cloud`). |
| **`[Q7]`** | Default **per-family** FWER (`WordScanTable` untouched at `0.05`; order-balanced closed-testing `MaskDecompositionCard` tree at `0.05`) + optional `joint_fwer_split=(0.75, 0.25)` + flag-only **diffuse-mask word suppression** (`DC-F4`, `P4-B17`). |

**Remaining human-domain open questions (non-blocking, tracked in [`SPECIALIST_QUESTIONS.md`](SPECIALIST_QUESTIONS.md)):**
- **`Q3`:** Biologically meaningful mask-level $\delta_0^{\text{mask}}$ floor (genomes vs causal random-library MPRAs).
- **`Q4`:** Field-accepted surrogates for coding grammar (synonymous-codon shuffle ± junction dinucleotides) and native RNA folding (dinucleotide-preserving shuffle).
