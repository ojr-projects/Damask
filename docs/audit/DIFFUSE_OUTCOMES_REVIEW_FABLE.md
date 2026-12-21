# Diffuse contrast outcomes proposal v0.1 — second external review (Fable)

- **Reviewer:** Claude Fable 5.2 (read-only, advisory; not a §2.2 feature-complete audit)
- **Date:** 2026-12-21
- **Target:** [`docs/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`](../DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md) v0.1 (`f9e5e0a`), repo at `2aee1a1`
- **Prior review:** [`docs/DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md`](../DIFFUSE_CONTRAST_OUTCOMES_REVIEW_CARBON.md) (`c6aa42e`)
- **ID convention:** `DC-F#` (critique) and `DC-A#` (additions). Advisory only; promotion to `[DMK-S#]` / `[DMK-D#]` is O.J.R.'s decision.

## 0. Verdict, scope and method

**Verdict: revise before Phase-4 lock.** The core idea survives: mask-level top-order structure that does not reduce to a few words is a separable outcome, and the `C10` and random-library MPRA settings are good homes for it. Carbon's five `[CRITICAL]` findings stand and I do not repeat them. This review adds what Carbon did not cover. The three items that most change the design are:

1. **There is no mask-level effect size** (`DC-F1`). On genomes every mask is "significant", so the `diffuse` label as specified is a statement about sample size.
2. **The regime table and its descriptors are biased by noise at the stated guard level** (`DC-F2`, `DC-F3`), and the headline "0 Holm-rejected words" example is false about a third of the time (`DC-F4`).
3. **The focal/diffuse duality is one theorem, not two** (`DC-F5`). A single word and `(SW)^⊗r` are both rank-1 product tensors. That removes one proposed descriptor and supplies a better one.

**Read:** the proposal in full; Carbon's review in full; `docs/SPECIALIST_QUESTIONS.md`; the head of `docs/audit/AUDIT_LOG.md`; function signatures of `src/damask/stats.py` and the `permutation_max_t_c1` signature in `src/damask/contrasts.py`.

**Not read:** every other file in `src/damask/`, all tests, `sandbox/VALIDATION_SUMMARY.md`, `docs/DEV_DATA_CATALOG.md`, `docs/audit/PHASE3_INTERIM_AUDIT.md`, the source specification beyond a keyword search, and every dataset on disk. Statements about current code behaviour below are therefore Carbon's or the proposal's, not mine, unless marked.

**Numerical checks:** self-contained numpy in the uniform-table, first-order (Pearson) limit, the same regime as proposal §1. They do not exercise Damask kernels. Literature attributions in §3 are **recalled from memory and are inference** until checked at `M6`.

---

## 1. Critique

### `DC-F1` — No mask-level effect size or minimum-effect null (most important)

`G1` asks only for a calibrated significant omnibus test. On a multi-Mbp genome that is nearly vacuous: the proposal itself cites $G^2/\mathrm{df} = 26.7$ after repeat masking in *P. falciparum*. Every mask will pass `G1` and have a significant post-peel residual, so every mask is `hybrid` or `diffuse`, and the label tracks $N$.

The worked example makes this concrete. $G^2_{\text{mask}} = 500$ means $\epsilon = \sqrt{G^2/N}$. At *E. coli* scale ($N \approx 4.6 \times 10^6$) that is $\epsilon \approx 0.010$, a 1% log-odds effect. `G3` demands persistence against `min_effect_delta0 = 0.05–0.10`, which is a per-word threshold. A pure diffuse texture has $|\delta_a| = \epsilon$ at every word, so the headline example fails the proposal's own gate by a factor of five to ten. The two sections were written with different $N$ in mind.

**Fix.** Define the mask-level effect size as RMS top-order log-interaction and test it against a minimum-effect null (see `DC-A1`). Classify regimes on effect-size shares, not on p-values.

### `DC-F2` — The regime table is not a partition, and `f_peel` is noise-biased

$G^2_{\text{init}}$ contains about $c_S \cdot \mathrm{df}$ of pure noise that peeling cannot remove. For a **single planted spike** at $r = 4$ (df 81), simulated:

| Spike $G^2_1$ | $G^2_{\text{init}}/\mathrm{df}$ | mean $f_{\text{peel}}(1)$ | mean pre-peel $N_{\text{eff}}$ (theory 8.64) |
|---|---|---|---|
| 81 | 2.0 | 0.51 | 28.3 |
| 162 | 3.0 | 0.67 | 17.9 |
| 400 | 5.9 | 0.83 | 12.1 |
| 2400 | 30.6 | 0.97 | 9.2 |

A clean one-word motif on a mask significant at $p \sim 10^{-7}$ has $f_{\text{peel}}(1) \approx 0.5$. It fails the `focal` row ($\ge 0.70$) while its residual is non-significant, so it matches no row of §3.5. Rows are defined by conjunctions that do not cover the space.

**Fix.** Use the debiased fraction $f^*_{\text{peel}}(k) = \sum_{s \le k} (|g_{2,1}^{(s)}| - c_S) / (G^2_{\text{init}} - c_S\,\mathrm{df})$, and write the classifier as an explicit decision tree with a defined `unresolved` leaf.

### `DC-F3` — `N_eff` is biased toward the null value at the stated guard

Same table: at the proposal's noise-floor guard ($G^2/(c\,\mathrm{df}) \ge 2$) a single spike has pre-peel $N_{\text{eff}} \approx 28$, three times the $(12/7)^4$ it is compared against, so $\rho_{\text{spread}} \approx 3.3$ reads as "spread". The pure-noise value simulated at 88.5 (proposal: $|\mathcal{O}|/3 \approx 85$) pulls every estimate upward. The same bias affects $N_{\text{eff}}^{\text{WH}}$ and $\tilde H$.

**Fix.** Compute participation ratios from unbiased moment estimates on whitened coordinates $z_i \sim N(\mu_i, 1)$: $\widehat{\sum \mu_i^2} = \sum (z_i^2 - 1)$ and $\widehat{\sum \mu_i^4} = \sum (z_i^4 - 6 z_i^2 + 3)$, with $\hat N_{\text{eff}} = (\widehat{\sum\mu^2})^2 / \widehat{\sum\mu^4}$, reported with a jackknife or permutation interval and suppressed when the denominator interval covers zero. Drop entropy $\tilde H$; it has no simple debiasing.

### `DC-F4` — "Zero Holm-rejected words" is wrong as stated

$|z_a| \approx 2.48$ is a non-centrality, not the observed statistic. Each of 256 cells adds unit-variance noise, and the maximum of 256 such draws adds about 2.8. Simulated at $r = 4$:

| Setting | mean $\max_a |z_a|$ | P(at least one word $> 5.28$) |
|---|---|---|
| observed $E[G^2] = 500$ (ncp 419) | 5.05 | 0.27 |
| ncp 500 | 5.25 | 0.44 |

So the scan-wide Holm threshold is crossed in 27–44% of realisations. Oracle-fail test #2 ("verify `0` Holm rejections") will be flaky by construction.

Worse for the reporting design: under `meinshausen_mask_then_word`, once the mask is rejected the within-mask word threshold drops to about 3.9, and a word crosses it with probability 0.9995. A truly diffuse mask will emit a scatter of arbitrary "significant" words, each a noise-selected member of a dense field. The card must suppress or relabel word calls on masks classed `diffuse`, otherwise the word table and the mask card contradict each other.

### `DC-F5` — §1.2 and §1.3 are the same theorem; a focal word is also rank-1

The projection of a word indicator onto the interaction space is $\bigotimes_j (e_{a_j} - \tfrac14 \mathbf{1})$. That is a rank-1 product tensor, exactly like $\bigotimes_j c_{\text{SW}}$. The two cases differ only in the per-position contrast vector: one-versus-three for a word, two-versus-two for SW. For any unit-norm zero-sum $c_j$ the best-word share is

$$\frac{\max_a G^2_1(a)}{G^2_{\text{init}}} = \prod_{j=1}^r \tfrac43 \max_b c_j(b)^2 ,$$

verified numerically: $1$ for one-versus-three, $(2/3)^r$ for one-versus-one (for example A versus C, indifferent to G and T), $(1/3)^r$ for two-versus-two.

Consequences:

- **`svd_top1_share` cannot separate focal from diffuse.** Verified: the bipartition top singular-value share is exactly 1.0 for a projected single word and for `(SW)^⊗4`. Carbon's "structured low-rank ⇒ 100% identifiable from motif clouds" is overstated for the same reason.
- **`SW_all` is the top-order part of a degenerate IUPAC motif.** $\mathbb{1}[x_j \in W] - \tfrac12 \propto c_{\text{SW}}(x_j)$, so the top-order component of `WWWW` enrichment is `SW_all` with coefficient $2^{-r}$. "Diffuse texture" and "motif that is two-fold degenerate at every position" are the same object after margins are removed. Incumbents with IUPAC alphabets (DREME, YMF, RSAT) can in principle see it at Rung 1; the honest claim is that Damask sees it margin-adjusted and calibrated.
- **Focal to diffuse is a continuum in per-position peakedness**, with IUPAC degeneracy as the intermediate rung. A hard five-state label hides this. `DC-A3` gives the descriptor.
- The WH basis is canonical only for two-versus-two contrasts. A texture built from one-versus-three or one-versus-one contrasts is dense in WH, so $N_{\text{eff}}^{\text{WH}}$ is basis-dependent in a way the proposal's table row does not admit.

### `DC-F6` — `SW_all` is exactly the composition-mixture direction, and the proposed "diffuse" span signature is the artefact's signature

For a mixture of i.i.d. compositions $p_g(b) = \tfrac14(1 + \theta_g s_{\text{SW}}(b))$, the top-order log-interaction on any mask is the $r$-th cumulant of $\theta$ along $c_{\text{SW}}^{\otimes r}$. For a symmetric two-component mixture ($\theta = \pm t$) that is $+t^2$ at $r = 2$, zero at odd $r$, and $-2t^4$ at $r = 4$ (derived by expanding the log; not simulated).

`gc_cmh` stratifies at sequence or 50-kb block level. It cannot remove GC heterogeneity at 10–500 bp (CpG islands, AT tracts, gene/intergene boundaries inside a block). That residual heterogeneity produces `SW_all` on every mask, of every geometry, with slow decay in span. The proposal's table lists "extended across multiple spans, lag decay" as a positive signature of diffuse texture. It is the signature of a latent composition state.

The same applies to contrasts: GC-stratified permutation matches mean GC per sequence, not within-sequence GC variance. A foreground with more internal heterogeneity (peak summits inside CpG islands) will show differential `SW_all` everywhere.

**Fix.** The exchangeability gate in `DC-A5`.

### `DC-F7` — Label permutation tests the global null, not the Rung-3 null

`G1`/`G2` use label permutation to calibrate a Rung-3 statistic. Permutation makes foreground and background exchangeable at every order. The Rung-3 null allows them to differ in all lower-order margins. Under i.i.d. sampling the statistic is asymptotically pivotal and this is harmless. Under clustered sampling it is a Behrens–Fisher problem: if the two classes have different overdispersion (ChIP peaks in repeat families versus flat background; SELEX-bound with PCR duplicates versus input) and different sizes, the pooled permutation variance is wrong and the test can be anti-conservative when the smaller class is the more dispersed one.

I have not read the permutation kernel, so this is a design-level concern, not a verified defect. **Fix:** add an oracle-fail test (`DC-A9` #16) and, if it fails, studentise the permuted statistic with per-class block covariance.

A related note on Carbon's `[Q1]` answer: permuting on a *fixed* post-peel blank mask ignores selection. It is conservative for claiming a significant residual, which is the direction that matters for `diffuse`, so it is acceptable; re-peeling inside each permutation is the exact version.

### `DC-F8` — Spectrum section errors

- $f = 1/3$ is **not** the Nyquist bin (Nyquist is $f = 1/2$). With lags $d = 1 \dots 11$ it is not a DFT bin at all (11 is not divisible by 3).
- **Fix:** replace the periodogram with a direct phase-class contrast, mean $\mathcal{E}$ over $d \equiv 0 \pmod 3$ against the rest (1–2 df, no leakage, trivially permutable).
- Calibration "against the same permutation draws" exists only for contrasts. Background-mode band statistics have no stated null. Masks sharing positions are dependent, so a block jackknife of the band contrast (with $t_{B-1}$) is the minimum.
- The $r = 2$ correlogram under an independence prior is the mutual-information function of DNA, known since the 1990s including its 3-bp coding periodicity (Herzel, Grosse and colleagues; *from memory*). Claim novelty only for the margin-adjusted $r \ge 3$ and contrast versions.

### `DC-F9` — Positioning names the wrong incumbents for the diffuse claim

§5 benchmarks against PWM finders, which are blind to diffuse signal by design. That is a fair comparison for motifs and a weak one here. The real incumbents for each diffuse class (*all recalled from memory*):

| Diffuse class | Incumbent a reviewer will expect |
|---|---|
| Pair couplings across lags | Mutual-information / average-mutual-information profiles |
| RNA stems | Dinucleotide-shuffle folding-energy z-scores; covariation tests on alignments (R-scape) |
| Shape-reading and NAP textures | DNA-shape feature models (DNAshape and shape-augmented regressions) |
| Coding texture | Codon-pair bias scores, and the literature arguing they reduce to junction dinucleotides |
| Pairwise grammar generally | Pairwise maximum-entropy / Potts (DCA-style) models |
| WH-basis epistasis | Background-averaged (Walsh–Hadamard) epistasis and its multi-allelic extensions; sparse-epistasis recovery |
| "Any difference" detection | Classifier two-sample test: `lsgkm` or CNN held-out AUC with a label-permutation p-value |
| `C10` model auditing | $k$-mer spectrum divergence metrics used to evaluate generative DNA models |

The classifier two-sample test matters most. It is a calibrated detector of diffuse differences, so "no exact p-values" is not a fair criticism of `lsgkm` once it is wrapped that way. Damask's defensible edge is localisation (order, geometry, axis) and conditioning on lower-order margins, not detection.

### `DC-F10` — Several §4 examples are low-order signals that the method removes by design

Polypyrimidine tracts, AT-rich UP elements, H-NS AT preference, poly(dA:dT), GU-rich downstream elements and CpG islands are diffuse in the everyday sense, but they are composition and dinucleotide signals. They live at Rungs 1–2 and vanish at Rung 3 by construction. §4 reads as if Damask will report them as diffuse top-order texture. It will either report nothing or report the mixture artefact of `DC-F6`.

Two specific cases:

- **Coding grammar.** CDS versus intergenic texture is dominated by the genetic code plus amino-acid and dipeptide composition. It says nothing about codon-pair bias, tRNA effects or folding ramps unless protein sequence is held fixed. The standard control is missing (`DC-A7`).
- **RNA structure in genomic or UTR corpora.** The field's convention is comparison against dinucleotide-preserving shuffles. Without it, a `WC_pair` signal in native sequence will not be believed. The random-library MPRA is exempt, which is one reason to lead with it.

### `DC-F11` — Outcome-thresholding artefact: tested, mostly negative

I expected top-versus-bottom quantile contrasts on an additive trait to manufacture top-order interactions through link curvature (the "global epistasis" artefact), landing on the template $a^{\otimes r}$ built from the Rung-1 log-odds profile $a$. Simulation ($4 \times 10^6$ random sequences, additive per-base trait plus Gaussian noise, $r = 3$, 27 df):

| Design | Sequence length | Result |
|---|---|---|
| Top 10% vs bottom 10% | 20 or 8 | Null-like $\chi^2$ (22–29) even with per-position log-odds range 1.9 |
| Top 10% vs rest | 8, strong effects | $\chi^2 = 49$, of which 21.5 on the 1-df template ($R^2 = 0.44$) |
| Top 10% vs bottom 50% | 8 | $\chi^2 \approx 42$–46, template $R^2 \approx 0.12$ |

So the symmetric-quantile design in Case Studies 1 and 4 is robust, and rank-based labels are invariant to monotone output nonlinearity. The artefact appears only in asymmetric designs when the mask covers a large share of a short sequence. **Action:** keep symmetric quantiles, avoid top-versus-rest, and add $a^{\otimes r}$ as a cheap diagnostic template rather than a gate.

---

## 2. Additions (drop-in material for v0.2)

### `DC-A1` — Mask-level effect size and minimum-effect test

$$\hat\epsilon^2_{\text{rms}}(S) = \frac{G^2_{\text{adj}}(S)/\hat c_S - \mathrm{df}_{\text{eff}}(S)}{N_S}$$

is the mean squared top-order log-interaction, on the same scale as word-level $\delta$. Test $H_0: \epsilon_{\text{rms}} \le \delta_0^{\text{mask}}$ with a non-central $\chi^2_{\mathrm{df}}(N_S\,\delta_0^2)$ reference applied to $G^2_{\text{adj}}/\hat c_S$. Make this the `G1` criterion on genomes. Report $\hat\epsilon_{\text{rms}}$ with an interval on every card; require regime labels to be stable under down-sampling $N$ by 4× and 16×.

### `DC-A2` — Order-decomposition profile ("where does the difference live")

For each window, report the hierarchical decomposition of total divergence into order-1, order-2, … order-$r$ components (the Pythagorean chain of nested I-projections; Amari's hierarchy, *from memory*). `g2_rung3_over_rung2` gestures at this but covers only the last step. This is the figure that answers "how much of what `lsgkm` learns is composition" for Case Study 4, and it stops §4-style over-reading of low-order signals.

### `DC-A3` — Rank-1 factor descriptor (replaces `svd_top1_share` and `rho_spread`)

Fit a rank-1 (then rank-$R$) product tensor to the whitened interaction tensor. Report the fraction of non-centrality explained and, per position, the fitted contrast vector's peakedness $\pi_j = \tfrac43 \max_b c_j(b)^2 \in [\tfrac13, 1]$. Then $\prod_j \pi_j$ is the predicted best-word share, and the vector $(\pi_1, \dots, \pi_r)$ reads directly as "specific base / two-fold degenerate / class-level" at each position. It is rotation-free, needs no pre-registered library, and places word, IUPAC and texture outcomes on one axis.

### `DC-A4` — Intermediate-df tests between 1-df templates and the $3^r$-df omnibus

- **WH-coordinate scan.** Max over the $3^r$ whitened WH coordinates with Holm or max-T. This is the exact dual of the word scan and finds any single-axis texture, including mixed labels such as `SW⊗RY⊗SW`, without pre-registration.
- **Klein-four pair templates at $r = 2$.** The diagonal WH terms are the character table of the group of base relabellings. Four relational templates span them: identity, transition, complement, other transversion. Verified: $I(x_i = x_j) - \tfrac14 = c_{\text{SW}}^{\otimes 2} + c_{\text{RY}}^{\otimes 2} + c_{\text{KM}}^{\otimes 2}$. The proposal has complement (`WC_pair`, inverted repeats) but not **`ID_pair`** (direct repeats, slippage, tandem duplication), which is the natural repeat-leak diagnostic and a better one than `homopolymer_run`.
- **Relational-sector test.** The subspace invariant under simultaneous base relabelling has dimension $(3^r + 3(-1)^r)/4 = 3, 6, 21, 60$ for $r = 2 \dots 5$ (enumerated for $r \le 4$). Pairing and repeat textures live entirely inside it; testing it costs 21 df instead of 81 at $r = 4$. It does not exclude GC mixtures at even $r$, so it complements `DC-A5` and does not replace it.

### `DC-A5` — Gate `G8`: exchangeability (latent-composition) check

A sequence-level mixture of i.i.d. compositions is exchangeable across positions, so every mask of order $r$ has the same table regardless of geometry. Test homogeneity of the template coefficient (or the whole interaction vector) across masks of equal order. A texture that is flat across geometries, or that decays smoothly with span and follows the cumulant sign pattern of `DC-F6`, is labelled `compositional_domain`, not `diffuse`. Only the geometry-specific remainder can be called grammar. For contrasts, also stratify permutations on within-sequence GC variance.

### `DC-A6` — Second regime axis: concentration across geometries

Regimes are per mask. A dimeric factor with variable half-site spacing, or a stem with variable loop length, is focal in word space and diffuse across masks. Classify on two axes, word concentration and geometry concentration, and report discoveries per pre-declared geometry family (for example "3-bp frame", "pair at lag $d$", "antiparallel stack"), not per mask. Otherwise one coding ridge is counted as two hundred findings.

### `DC-A7` — Missing controls

- **Synonymous-codon shuffle surrogate** (protein sequence and codon usage fixed; optionally junction dinucleotides fixed) as a `C10` contrast for any coding-grammar claim.
- **Dinucleotide-preserving shuffle surrogate** for any RNA-structure claim on native sequence.
- **Semi-synthetic spike-in recovery.** Implant a known texture into real background by importance-resampling real sequences with weight $\exp(\epsilon\, v(x))$ at graded $\epsilon$. This gives detection limits under real confounder structure and is the only positive control with ground truth besides the synthetic oracle tests.
- **Split-sample confirmation.** Select masks, templates and regime on half the corpus (by chromosome or block), estimate $R^2_v$, $f^*_{\text{peel}}$ and $\hat N_{\text{eff}}$ on the other half. This removes winner's curse from every descriptor and is cheap exactly where diffuse masks are plentiful.

### `DC-A8` — Missing biology and applications (nucleosome topics excluded)

- **Codon-pair bias versus junction dinucleotides.** A live dispute (*from memory*: whether codon-pair deoptimisation effects are explained by CpG/UpA at codon junctions). Rung conditioning answers it directly: is there irreducible $r \ge 3$ structure across the junction once dinucleotides are saturated? Probably the sharpest biological question the method can settle.
- **Inverted- and direct-repeat textures in bacterial genomes:** intrinsic terminators, REP elements, CRISPR arrays. `WC_pair` / `ID_pair` across lags, in both-strand mode. Part signal, part nuisance; needs repeat masking stated explicitly.
- **Variable-spacer dimeric sites** (nuclear-receptor-style half-site pairs, bacterial response regulators): the motivating case for `DC-A6`.
- **G-quadruplex-like G-run spacing:** strand-asymmetric, variable loops, `strand_mode="single"`.
- **Mutational-context decay** (CpG depletion with TpG/CpA excess, trinucleotide context): expect it as a dominant $r = 2$–$3$ nuisance in vertebrate corpora and name it as such.
- **Self-overlapping AU-rich elements:** a texture produced by word self-overlap, which doubles as a calibration stress test.
- **Random-library MPRAs as the lead showcase.** Synthetic random sequence has no phylogeny, repeats or isochores, so `G0`–`G4` confounders are absent by construction and the contrast is causal. Case Studies 1 and 4 should lead; genome-based studies are observational and should be framed that way.

Helical-period A-tract curvature is deliberately left out: it sits beyond `max_span = 12` and is too close to the excluded nucleosome topic.

### `DC-A9` — Additional oracle-fail tests (continuing Carbon's #7–#12)

13. **Minimum-effect:** $G^2 = 500$ planted at $N = 5 \times 10^6$ ($\epsilon \approx 0.01$) must be `below_min_effect`; naive `G1` must call it `diffuse`.
14. **Low-SNR spike:** single word with $G^2_{\text{init}}/\mathrm{df} = 2$ must be `focal` under $f^*_{\text{peel}}$; raw $f_{\text{peel}}(1) \ge 0.70$ must fail it.
15. **Local GC domains:** two-state composition HMM with 200-bp domains inside GC-homogeneous 50-kb blocks. `G8` must return `compositional_domain`; `gc_cmh` plus block jackknife alone must wrongly pass it.
16. **Unequal dispersion:** foreground with 4× duplicated families, background i.i.d., sizes 1:5, identical generating law. Permutation `g2_mask` must hold level.
17. **Degenerate IUPAC:** planted `WWWW` enrichment must return rank-1 with $\pi_j \approx \tfrac13$ and be reported as a degenerate motif, not as unexplained texture.
18. **Diffuse-mask word suppression:** on pure `(SW)^⊗4`, the word table under mask-then-word must emit no unflagged word discoveries.

---

## 3. Suggested order of work

1. `DC-F1`/`DC-A1` and `DC-F2`–`DC-F4`: these change what the card means and are a few lines each.
2. `DC-F6`/`DC-A5`: without it the lead template (`SW_all`) is uninterpretable on genomes.
3. `DC-F5`/`DC-A3`: rewrite §1 as one theorem; drop `svd_top1_share`, `rho_spread`, $\tilde H$.
4. `DC-A7` controls and `DC-F9` incumbents before any case study is run.
5. `DC-A4`, `DC-A6`, `DC-A8` as scope allows.
