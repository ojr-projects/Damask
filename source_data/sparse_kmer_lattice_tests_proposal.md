# Lattice-residual tests for sparse k-mers

**Proposal: statistical and theoretical components, background-only tests first, then contrasts**

Draft of 21 December 2026. Intended as the formal testing layer for the sparse k-mer / Möbius method, and as a specification for the sandbox exploration.

**How to read the evidence labels**

- **[derived]** follows from standard log-linear / information-geometry theory.
- **[checked]** also confirmed numerically in the accompanying script `sparse_kmer_claim_checks.py` (results in Appendix A).
- **[open]** a design choice or conjecture the sandbox should settle.
- Literature statements are graded separately in Section 10.

---

## 1. Summary

1. The Möbius-filtered quantity is the top-order log-linear interaction of the table of counts on a position mask. "Not explained by lower-order sparse k-mers" is the hypothesis that this interaction is zero, tested against the maximum-entropy model that matches every lower-order sub-mask margin.
2. Every test in this document is one object with a different **prior** $q$: project $q$ onto the set of distributions with the observed lower-order margins, then compare with the data. Uniform $q$ gives the plain background test, a Markov-derived $q$ removes gap shadows, and a second corpus as $q$ gives a contrast.
3. A contrast at order $r$ is the background test at order $r+1$ with the corpus label as an extra lattice coordinate. All machinery carries over unchanged.
4. A single enriched word keeps only about $(3/4)^r$ of its $z^2$ once lower orders are cancelled. This is intrinsic to the hierarchy, not a defect of any estimator.
5. The main risks are calibration (overlapping windows, repeats, compositional mixtures) and the definition of "lower order" for gapped masks. Both have concrete candidate fixes listed below.

---

## 2. What changed after comparing two independent derivations

A second model's answer to the same question was compared point by point with the first.

| Point | Verdict | Consequence for the design |
|---|---|---|
| Kirkwood-style Möbius on marginal frequencies is not the MLE for $r \ge 3$ | Both agree | Use fitted expectations; keep the Kirkwood ratio only as a descriptive effect size |
| "Do not collapse to a $2^r$ match/mismatch table" | Correct in principle, overstated in size | The full $4^r$ table becomes the primary null. The $2^r$ table tests a different, narrower null (Section 4.4). In one CpG-depletion example the leak was a log-odds of 0.01 to 0.03, needing about $10^7$ windows to reach FWER significance **[checked]** |
| Cell-indicator 1-df test inside the $4^r$ table | Adopted | Primary per-word statistic (Section 4.2) |
| Single-cell deviance as a lower bound for screening | Valid, but loose | The bound loses a factor of about $(4/3)^r$, so screen on the leverage-adjusted residual instead **[checked]** |
| Sequential peeling of rejected cells within a mask | Adopted | Removes the alternating Hamming-neighbour shadow, which has ratio about $-1/3$ per mismatch **[checked]** |
| Prior-initialised IPF to remove gap shadows | Adopted, with a correction | The Markov order must be $m = \min(r-1,\ \mathrm{span}-2)$. With $m = r-1$ on a contiguous mask the prior is the data and the test is vacuous **[derived]** |
| Rao–Scott / block-jackknife variance scaling | Adopted | Practical alternative to subsampling one window per block |
| Stratify by composition and sum scores | Adopted | Complements the minimum-effect null |
| Avoid gating order $r$ on rejections at order $r-1$ | Both agree | Each order is tested unconditionally |
| Tarone pruning | Both agree | Strictly valid only for tests conditional on the margins (Section 6) |

Items the second derivation did not have: the $(3/4)^r$ attenuation law, the exact one-dimensional fibre test, the minimum-effect null, the unification through the prior $q$, and the contrast-as-extra-coordinate construction.

---

## 3. Setup and notation

- **Corpus.** A set of sequences over alphabet $\Sigma$, $|\Sigma| = 4$. No positional anchoring: a pattern is defined only by its frequency across the corpus.
- **Mask.** $S = \{s_1 = 0 < s_2 < \dots < s_r\}$ with $\mathrm{span}(S) = s_r + 1 \le w$. Anchoring the first position at 0 removes translation duplicates, leaving $\binom{w-1}{r-1}$ masks of order $r$.
- **Word (sparse k-mer).** A pair $(S, a)$ with $a \in \Sigma^r$, for example `A..C.GT`.
- **Counts.** $n_S(a)$ is the number of window starts $t$ with $x_{t+s_j} = a_j$ for all $j$. $N_S = \sum_a n_S(a)$.
- **Margins.** Summing the table over position $i$ gives the count table of the sub-mask $S \setminus \{i\}$. Use the table's own margins; they differ from standalone sub-mask counts only by edge effects.
- **Strands.** If both strands are counted, $(S, a)$ and its reverse complement on the mirrored mask are one hypothesis. Canonicalise to halve the family. Self-conjugate words need a doubled-count variance correction **[open]**.

---

## 4. Background-only tests

### 4.1 The null model as a projection

For a mask $S$ of order $r$, any positive distribution on $\Sigma^r$ has the expansion

$$\log p_S(x) = \sum_{A \subseteq S} u_A(x_A),$$

and the top term $u_S$ is the Möbius alternating sum over the subset lattice applied to $\log p_S$ (equivalently, the tensor product of centring operators) **[derived]**.

Define, for a prior $q$ on $\Sigma^r$,

$$\tilde m^{\,q} = \arg\min_m \mathrm{KL}(m \,\|\, q) \quad \text{subject to} \quad m_{S\setminus\{i\}} = n_{S\setminus\{i\}} \ \ \forall i \in S .$$

- The solution has the form $\tilde m^{\,q}(x) = q(x)\prod_{i} \psi_i(x_{S\setminus\{i\}})$ and is computed by iterative proportional fitting (IPF) started at $q$.
- Its top-order interaction equals that of the prior: $u_S(\tilde m^{\,q}) = u_S(q)$ **[checked]**.
- With uniform $q$ this is the classical no-$r$-way-interaction model, the maximum-entropy distribution given all $(r-1)$-margins.

**Mask-level statistic (T1).**

$$G^2(S; q) = 2\sum_x n(x) \log\frac{n(x)}{\tilde m^{\,q}(x)}, \qquad \mathrm{df} = (|\Sigma|-1)^r .$$

It tests whether the mask carries any $r$-way structure beyond that of $q$. Lower orders are left saturated, so the test is valid whatever is true at lower orders.

### 4.2 Per-word statistic in the full table (primary)

Augment the null with one free cell:

$$\mathcal M_1:\ \log m(x) = \log q(x) + \sum_{i \in S} \lambda_i(x_{S\setminus\{i\}}) + \delta_a \,\mathbb I(x = a).$$

- **T2a, likelihood ratio.** $G^2_1(S,a) = G^2(\mathcal M_0) - G^2(\mathcal M_1) \sim \chi^2_1$, signed by $n(a) - \tilde m(a)$. $\mathcal M_1$ is fitted by IPF with cell $a$ blanked.
- **T2b, score form.** Haberman's adjusted residual $z_a = (n_a - \tilde m_a)/\sqrt{\tilde m_a (1 - h_a)}$, from the single $\mathcal M_0$ fit. For near-uniform tables $1 - h_a \approx (3/4)^r$. Dropping the leverage term costs that factor in $z^2$.
- **T2c, deviance screen.** $d(a) = 2[n_a \log(n_a/\tilde m_a) - (n_a - \tilde m_a)] \le G^2_1(S,a)$. Valid as a bound, but $d/G^2_1 \approx (3/4)^r$ **[checked]**, so it under-screens at high order.
- **Effect size.** $\hat\delta_a$ from the $\mathcal M_1$ fit: the log ratio of $n_a$ to what the lower-order terms fitted on the other cells predict for cell $a$. Report it alongside every p-value.

**Peeling.** A strong word inflates the fitted values of its Hamming neighbours with alternating sign. After rejecting a cell, blank it and refit before testing the rest of the mask.

### 4.3 What attenuation to expect

For a single word with log-fold excess $\lambda$ over an otherwise lower-order background, at expected count $E$:

$$z^2 \approx \lambda^2\, E\, \left(\tfrac{|\Sigma|-1}{|\Sigma|}\right)^{r} \quad \text{[checked]}$$

| $r$ | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| retained fraction of $z^2$ | 0.56 | 0.42 | 0.32 | 0.24 | 0.18 | 0.13 |

The remainder is carried by the word's sub-words and is credited to them by construction. Report the lowest order at which a signal is irreducible.

### 4.4 The own-sub-word test (secondary)

Collapse each position to match / mismatch against the word, giving a $2^r$ table with cells $n_T$ (match exactly on $T \subseteq S$). The cells follow from the word's own sub-word counts by inclusion–exclusion.

- **Estimator.** $\hat u = \sum_T (-1)^{r-|T|}\log n_T$, with $\widehat{\mathrm{Var}} = \sum_T 1/n_T$.
- **Exact test.** With all $(r-1)$-margins of the $2^r$ table fixed, the only free move is $n_T \to n_T + (-1)^{r-|T|}t$. The conditional null is $P(t) \propto \prod_T 1/n_T(t)!$, enumerable in one dimension. This generalises Fisher's exact test.
- **Its null is different.** It asks whether the word is explained by *its own* sub-words, treating "not $a_i$" as one state. For $r \ge 3$ the full-table null does not imply it, because lower-order structure among the other letters leaks through the merge.
- **Role.** Sparse cells where asymptotics fail, fast closed-form screening, and Tarone-valid discreteness. For a pure single-word spike its power matched the full-table test to within about 1% **[checked]**.
- **[open]** Size of the leak on real genomes, and whether a minimum-effect threshold absorbs it.

### 4.5 Which patterns count as explanations

This is the central definitional choice for gapped masks. Four candidate explainer sets, in increasing strictness:

| Label | Explainers of $(S, a)$ | Implementation | Weakness |
|---|---|---|---|
| E1 | The word's own sub-words | $2^r$ table (4.4) | Alphabet leak |
| E2 | All words on proper sub-masks of $S$ | $4^r$ table, uniform prior | Gap shadows |
| E3 | E2 plus denser words inside the span | $4^r$ table, Markov prior $q$ | Only contiguous structure bridged |
| E4 | Everything in the span except terms containing all of $S$ | Stratify on gap letters, sum scores | Data thinning by $4^{\text{gaps}}$ |

**Gap shadows.** Positions between mask positions are marginalised, and marginalising creates interactions:

- An order-1 chain makes `A.G` dependent at order 2 **[checked]**.
- An order-2 chain induces a 3-way interaction on $\{1,2,4\}$ **[checked]**.
- An order-1 chain induces no 3-way interaction on $\{1,3,5\}$ **[checked]**.

**E3 construction.** Fit a contiguous Markov chain of order $m = \min(r-1,\ \mathrm{span}(S)-2)$, marginalise it analytically onto $S$ to get $q_S$, and start IPF there. The test then asks for $r$-way structure beyond what contiguous words of order up to $m+1$ induce through the gaps.

- Contiguous masks get $m = r-2$ (strictly lower order).
- Gapped masks get $m = r-1$: denser same-order words are allowed to explain sparser ones.
- **[open]** Whether the estimated prior needs a variance correction, and whether same-order gapped words of smaller span should also be explainers.

---

## 5. Calibration

Nominal $\chi^2$ p-values assume independent multinomial windows. Five known violations:

| Problem | Effect | Candidate fix |
|---|---|---|
| Overlapping windows, self-overlapping words | Variance above nominal | Block jackknife or Rao–Scott design effect on the score; analytical overlap variance; or one window per block |
| Repeat families, duplicated sequences | Every high-order word in the repeat is "significant" | De-duplicate, mask repeats, or count presence per sequence |
| Compositional mixtures (GC heterogeneity) | Non-zero interactions at every order | Stratify by composition and sum scores; minimum-effect null |
| Very large $N$ | Everything non-zero is significant | Test $H_0: |\delta| \le \delta_0$ with $z = (|\hat\delta| - \delta_0)/\mathrm{SE}$ |
| Sparse cells | Normal tails wrong at $10^{-7}$ | Exact fibre test (4.4); parametric bootstrap from $\tilde m$ |

Empirical check for all of them: run the pipeline on surrogate corpora (Markov-order-$m$ shuffles) and inspect the p-value QQ plot per order.

---

## 6. Multiplicity

**Family size.** With masks anchored at 0, $\sum_{r=2}^{k}\binom{w-1}{r-1}4^r$ words:

| $(w, k)$ | Words | Bonferroni threshold at 0.05 | $\lvert z\rvert$ |
|---|---|---|---|
| (12, 5) | 383,856 | $1.3\times10^{-7}$ | 5.28 |
| (13, 5) | 567,616 | $8.8\times10^{-8}$ | 5.35 |

- **Baseline.** Holm over the whole family. Valid under arbitrary dependence because each test conditions on its own lower margins.
- **Tarone pruning.** Given the margins, $0 \le n(a) \le \min_i n_{S\setminus\{i\}}(a_{-i})$. Words whose best attainable p-value cannot reach the threshold are dropped from the denominator. Strictly valid for conditional exact tests; with asymptotic statistics it is an approximation **[open]**.
- **Order budgets.** Optionally split $\alpha = \sum_r \alpha_r$ so the top order does not dominate.
- **Mask then word.** A mask-level $G^2$ gate followed by words within rejected masks (Meinshausen-style) is acceptable. Gating order $r$ on order $r-1$ is not: pure higher-order signals have flat lower margins.
- **Westfall–Young max-T.** Uses the correlation between neighbouring words. Needs a null generator: parametric bootstrap from the fits, or block bootstrap.
- **Exploration mode.** Plot raw p-values with the thresholds drawn on; apply BH or FWER on a later pass.

---

## 7. Contrasts

### 7.1 Principle: the label is one more coordinate

Stack the corpora into a table over $X_S \times L$, with $L$ the corpus label. The hypothesis "the $r$-way interaction on $S$ is the same in every corpus, each corpus keeping its own lower-order structure" is the hierarchical model generated by all $r$-subsets of the $r+1$ variables. That is the no-top-interaction model of Section 4 on a table of order $r+1$ **[derived]**.

Consequences:

- IPF, the cell-indicator test (indicator on cell $(a, L{=}\text{fg})$), peeling, Tarone and the attenuation law all carry over.
- The match/mismatch version becomes a $2^r \times 2$ table whose top interaction again has a one-dimensional fibre, so an exact test of *differential* interaction exists.
- Quick estimator: $\hat\Delta = \hat\delta_{\text{fg}} - \hat\delta_{\text{bg}}$, variance the sum of the two.

**A ladder of contrast nulls** for a word, from weakest to strongest cancellation:

1. Differential frequency of the word (Fisher on word-present × label; what discriminative motif finders test).
2. Differential beyond differential composition.
3. Differential beyond differential sub-words of order up to $r-1$ (the test above).

Report the rung at which the differential signal becomes irreducible.

**Calibration is easier than for background tests.** If sequences are exchangeable units, permuting labels across sequences preserves overlap, repeats and within-sequence dependence, and gives Westfall–Young max-T directly **[derived]**. Compositional mismatch between corpora remains the main hazard, so match or stratify.

### 7.2 Contrast contexts to explore

| Code | Context | Label / design | Statistic |
|---|---|---|---|
| C1 | Foreground vs background set | Binary $L$ | Section 7.1; exact $2^r\times2$ fibre |
| C2 | Background as prior | Large reference corpus as $q$ | One-sample $G^2(S; q_{\text{bg}})$; the limit of C1 when background is much larger |
| C3 | $K$ classes (taxa, clusters, conditions) | $K$-level $L$ | Homogeneity of $u_S$, df $(K-1)$ per word; pairwise follow-up |
| C4 | Matched or stratified pairs | Strata = genome, GC bin, locus | Sum of stratum scores (Cochran–Mantel–Haenszel form); exact by convolving fibres |
| C5 | Quantitative covariate per sequence | $y_j$ (expression, fitness, binding, depth) | Score for slope $\beta$ in $\delta_a + \beta y_j$; label-permutation variance |
| C6 | Position bins relative to a landmark | $L$ = distance bin | C3 with ordered levels; trend test |
| C7 | Strand or orientation | Word vs reverse complement, paired by locus | Paired C1 |
| C8 | Many genomes | One $\hat\delta$ per genome | Random-effects meta-analysis; phylogenetic correlation **[open]** |
| C9 | Selection rounds or sorted bins | Ordered $L$ | Change in interaction per round |
| C10 | Corpus vs generative-model samples | $L$ = real / synthetic | C1; reveals structure the model misses |

---

## 8. Sandbox plan

| ID | Experiment | Passes if |
|---|---|---|
| S1 | i.i.d. and Markov-order 1 to 5 nulls, all statistics | QQ plots on the diagonal per order; empirical FWER at or below nominal |
| S2 | Gapped masks on Markov nulls, E2 vs E3 vs E4 | E2 rejects (gap shadows), E3 and E4 do not |
| S3 | Planted contiguous and gapped words, varying $\lambda$, $E$, $r$ | Power follows $\lambda^2 E (3/4)^r$; lowest irreducible order recovered |
| S4 | CpG-depleted and codon-structured backgrounds, $2^r$ vs $4^r$ | Quantifies the alphabet leak as a function of $N$; decides the role of 4.4 |
| S5 | GC mixtures | Stratification or $\delta_0$ restores calibration |
| S6 | Self-overlapping words, tandem repeats, planted repeat families | Design-effect scaling restores calibration |
| S7 | Tarone on vs off across $r$ | Reports the effective family size and power gain |
| S8 | Peeling on vs off around a strong planted word | Neighbour false positives removed |
| S9 | Contrast with a planted differential interaction at equal word frequency | Detected here, missed by rung-1 Fisher tests |
| S10 | Contrast under label permutation, with composition mismatch | Calibrated after matching or stratification |
| S11 | Real genome sanity check | Recovers well-known over- and under-represented words for that organism |

---

## 9. Tool-by-feature comparison

Evidence: **A** = read in an abstract, manual or results snippet in the search of 21 Dec 2026. **R** = recalled, not re-verified. **?** = not established. Nothing here was checked against full texts.

| Tool / line of work | Unanchored corpus words | Gapped patterns | Null or expectation | Lower-order cancellation | Per-pattern test | Overlap-aware | Multiplicity | Contrast | Ev. |
|---|---|---|---|---|---|---|---|---|---|
| Karlin relative abundances (1992–94) | Yes | Only as sub-terms of contiguous words, $k \le 4$ | Alternating ratio of sub-pattern frequencies | Yes, Kirkwood form | No, fixed cut-offs | No | No | Between-genome distances only | A |
| Exceptional words, R'MES | Yes | No (contiguous; word families R) | Markov order $m$ fitted to the sequence | Contiguous sub-words only | Yes, Gaussian or compound Poisson | Yes | ? | Two-sequence exceptionality test (2007) | A |
| RSAT dyad-analysis | Yes | Two equal blocks, fixed spacer | Product of monad frequencies, or background file | One level only | Yes, binomial and significance index | Optional no-overlap counting | Significance index scaled to pattern count | Background file | A |
| YMF | Yes | Central spacers | Markov background | Via background only | z-score | R | Top-scoring list | No | A/R |
| AIMIE | Yes (prokaryote genomes) | Pentamer pairs at a distance | Preference for one spacing | Partial | Yes | ? | ? | No | A |
| gkm-SVM | Sequence sets | Yes, all $(l, k)$ gapped k-mers | None (classifier weights) | No | No | n/a | n/a | Contrast only | A |
| DREME / STREME | Sequence sets | Wildcards, not masks | Control set | No (iterative erasing R) | Fisher exact | Per-sequence counts R | E-value R | Yes | A/R |
| HOMER | Sequence sets | Degenerate R | Control set | No | Hypergeometric | R | R | Yes | A/R |
| LAMP | Item sets (motif presence) | n/a | Fisher exact | No | Yes | n/a | Tarone FWER | Contrast only | A |
| MotiMul | Sequence sets | ? | Hypothesis test vs control | No | Yes | ? | Tarone-style, claimed first for motifs | Contrast only | A |
| Model-free interactions, Stator | Binarised expression, not sequence | n/a | Conditioning on Markov boundary | Yes, Möbius top term | Yes | n/a | ? | No | A |
| MaxEntScan (Yeo–Burge) | No, aligned sites | Non-adjacent positions | Max-entropy given low-order margins | Model fit, not a test | No | n/a | n/a | Signal vs decoy | A |
| Pairwise interaction model (Santolini) | No, aligned sites | Position pairs | Max-entropy given pair margins | Model fit | No | n/a | n/a | No | A |
| kpLogo | No, position-specific | Degenerate letters | Positional background | No | Yes | n/a | Bonferroni R | Ranked or weighted input | A/R |
| BaMMmotif | No, motif model | No | Higher-order Markov with priors | Shrinkage to lower order | No | n/a | n/a | Optional negatives | A |
| SHAP zero | No, explains a trained model | n/a | n/a | Möbius transform of model output | No | n/a | n/a | n/a | A |
| **Proposed** | Yes | All masks on $(w, k)$ | Projection of prior $q$ onto lower-order margins | Full sub-mask lattice, E1 to E4 | LR, score, exact | Design effect or blocks | Holm, Tarone, max-T | Label as extra coordinate, C1 to C10 | n/a |

---

## 10. What looks open (claims for a fuller literature search to test)

Each claim is phrased so that one counter-example falsifies it.

| # | Claim | Where a counter-example would most likely be |
|---|---|---|
| O1 | No published method tests arbitrary masks at all orders on $(w,k)$ against the full sub-mask lattice | 1990s–2000s word-statistics literature; *DNA, Words and Models* (Robin, Rodolphe, Schbath); "structured motif" and "gapped factor" papers |
| O2 | The fitted-expectation or exact-fibre estimator has not replaced Karlin-style ratios for gapped words | Follow-ups citing Burge, Campbell and Karlin 1992; composition-vector phylogeny methods |
| O3 | Tarone-style FWER has not been applied in the unlabelled single-corpus setting | Significant pattern mining after 2013; sequential pattern mining |
| O4 | Gap-position conditioning (E3 / E4) for sparse words is new | Sparse and mixture-transition Markov models; pattern statistics in sparse Markov models; direct-coupling analysis |
| O5 | No contrast method cancels lower-order differential signal before testing a word | Discriminative motif discovery; k-mer association studies; reporter-assay epistasis models |
| O6 | The $(3/4)^r$ attenuation law for hierarchical word tests is not stated in the motif literature | ANOVA / Walsh–Hadamard epistasis decompositions; log-linear power analysis |
| O7 | The contrast-as-extra-coordinate construction is not used for k-mers | Log-linear modelling texts treat it generally; the k-mer application is the claim |

Expected reviewer requests: cite Karlin as the origin of the statistic; benchmark against R'MES, RSAT dyad-analysis and YMF for background tests, and against DREME/STREME, HOMER and gkm-SVM for contrasts.

---

## 11. References

**Found in the search of 21 Dec 2026**

- Burge, Campbell, Karlin (1992) PNAS. Over- and under-representation of short oligonucleotides. https://pmc.ncbi.nlm.nih.gov/articles/PMC48449/
- Karlin and colleagues (1994) PNAS, relative abundance formulas including gapped sub-terms. https://www.pnas.org/doi/pdf/10.1073/pnas.91.26.12842 and https://www.pnas.org/doi/pdf/10.1073/pnas.91.26.12837
- Reinert, Schbath, Waterman. Probabilistic and statistical properties of words: an overview. https://dornsife.usc.edu/msw/wp-content/uploads/sites/236/2023/09/msw-141.pdf
- R'MES method page. https://rmes.maiage.inrae.fr/method.html
- Robin, Schbath, Vandewalle (2007) BMC Bioinformatics. Comparing motif count exceptionalities. https://pmc.ncbi.nlm.nih.gov/articles/PMC1838430
- van Helden, Rios, Collado-Vides (2000) NAR. Spaced dyads. https://academic.oup.com/nar/article/28/8/1808/1009220
- RSAT dyad-analysis manual. https://rsat.eead.csic.es/plants/help.dyad-analysis.html
- Sinha, Tompa (2003) NAR. YMF. https://pmc.ncbi.nlm.nih.gov/articles/PMC169024
- AIMIE (2017) BMC Genomics. Unsupervised statistical discovery of spaced motifs in prokaryotic genomes. https://link.springer.com/article/10.1186/s12864-016-3400-0
- Algorithms Mol Biol 6:5 (2011), subword statistics and spaced dyads (authors to confirm). https://link.springer.com/article/10.1186/1748-7188-6-5
- Ghandi, Lee, Mohammad-Noori, Beer (2014) PLoS Comput Biol. gkm-SVM. https://pmc.ncbi.nlm.nih.gov/articles/PMC4102394
- Ghandi et al. (2014) J Math Biol. Robust k-mer frequency estimation from gapped k-mers. https://link.springer.com/doi/10.1007/s00285-013-0705-3
- Terada et al. (2013) PNAS. LAMP. https://pmc.ncbi.nlm.nih.gov/articles/PMC3740841
- Llinares-López et al. (2015). Westfall–Young light. https://arxiv.org/pdf/1502.04315
- MotiMul (2020 preprint). https://www.biorxiv.org/content/10.1101/2020.08.21.261024
- Discrover (2014). https://pmc.ncbi.nlm.nih.gov/articles/PMC4245949
- Jansma et al. (2023) Entropy. Higher-order interactions as Möbius inversions. https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10137660/
- Beentjes, Khamseh (2020). Model-independent higher-order interactions. https://arxiv.org/abs/2006.06010
- Jansma, Yao et al. (2025) Mol Syst Biol. Stator. https://doi.org/10.1038/s44320-024-00074-1
- Liu, Peach, Mediano, Barahona (2023) NeurIPS. Partition lattices and kernel interaction tests. https://arxiv.org/abs/2306.00904
- Yeo, Burge (2004) J Comput Biol. Maximum entropy modelling of short sequence motifs. https://pubmed.ncbi.nlm.nih.gov/15285897/
- Santolini, Mora, Hakim (2014) PLoS One. Pairwise interaction model. https://pmc.ncbi.nlm.nih.gov/articles/PMC4057186
- Wu, Bartel (2017) NAR. kpLogo. https://pmc.ncbi.nlm.nih.gov/articles/PMC5570168
- Siebert, Söding (2016) NAR. BaMMmotif. https://pmc.ncbi.nlm.nih.gov/articles/PMC5291271
- Tsui et al. (2025) NeurIPS. SHAP zero. https://arxiv.org/abs/2410.19236
- Pattern statistics in sparse Markov models (Ann Inst Stat Math). https://www.ism.ac.jp/editsec/aism/pdf/s10463-019-00714-6.pdf

**Statistical background, cited from memory; confirm details before use**

Bartlett 1935 (three-way interaction); Kirkwood 1935; McGill 1954; Birch 1963; Zelen 1971; Darroch and Ratcliff 1972; Haberman 1973 (residuals); Bishop, Fienberg and Holland 1975; Csiszár 1975 (I-projection); Holm 1979; Rao and Scott 1981/1984; Tarone 1990; Kleffe and Borodovsky 1992; Westfall and Young 1993; Prum, Rodolphe and de Turckheim 1995; Diaconis and Sturmfels 1998; Amari 2001; Meinshausen 2008.

---

## Appendix A. Numerical checks

From `sparse_kmer_claim_checks.py`, exact probabilities or noise-free expected counts, no sampling.

**A1. Alphabet-collapse leak.** A $4^3$ table with pairwise terms only (4-fold CpG-type depletion at two position pairs, a weaker third pair); full-table top interaction exactly zero.

| Word tested | Collapsed $2^3$ top log-odds | Windows needed for $\lvert z\rvert = 5.3$ |
|---|---|---|
| A, T, A | $-0.010$ | $3.8\times10^{7}$ |
| C, G, A | $+0.028$ | $1.4\times10^{7}$ |
| A, C, G | $+0.028$ | $1.4\times10^{7}$ |
| C, C, G | $0.000$ | never |

**A2. Gap shadows.** Random Markov chains.

| Chain order | Mask | Result |
|---|---|---|
| 2 | {1,2,4} | $G^2$ per window 0.033 against the no-3-way fit (contiguous {1,2,3}: 0.40) |
| 1 | {1,3} | $G^2$ per window 0.14 against independence |
| 1 | {1,3,5} | Top interaction zero to machine precision |

**A3. Prior-initialised IPF.** Top interaction of the fit equals that of the prior to $10^{-13}$, with all margins matched.

**A4. Single-word spike**, $\lambda = 0.2$, $E = 2000$; fixed-null value $\lambda^2E = 80$.

| $r$ | $G^2_1$ in $4^r$ | Wald $z^2$ in $2^r$ | $\lambda^2E(3/4)^r$ | Deviance bound $d$ | $d / G^2_1$ |
|---|---|---|---|---|---|
| 2 | 48.8 | 49.4 | 45.0 | 26.1 | 0.54 |
| 3 | 36.2 | 36.4 | 33.8 | 14.1 | 0.39 |
| 4 | 26.8 | 26.8 | 25.3 | 7.6 | 0.28 |
| 5 | 19.8 | 19.8 | 19.0 | 4.1 | 0.21 |

Mean relative residual by Hamming distance from the spiked word at $r=5$: $+0.042, -0.016, +0.006, -0.002, +0.001, -0.000$, a ratio of about $-1/3$ per mismatch.

**Scope of these checks.** They confirm the algebra on small exact tables. They say nothing about calibration under sampling, overlap or real genome structure, which is what Section 8 is for.
