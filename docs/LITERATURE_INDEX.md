# Damask — Literature Novelty Audit & Verified Core Reference Index

> *Phase 5C audit completed 2026-12-22 against `source_data/sparse_kmer_lattice_tests_proposal.md` §§10–11. Raw search notes are archived in `scratch/literature/notes.md` (gitignored). All verdicts are conservative: one verified counter-example falsifies or narrows a claim, and classical estimators/theorems are distinguished strictly from domain-specific applications. No DOIs, volumes, issues, or page numbers were guessed; items not confirmed in search output are tagged `[unverified]`.*

---

## 1. Novelty Claims Audit (`O1`–`O7`)

| Claim | Proposal Statement (§10) | Verdict | Closest Prior Work | Exact Distinction / Required Wording Caveat |
|---|---|---|---|---|
| **O1** | No published method tests arbitrary masks at all orders on $(w, k)$ against the full sub-mask lattice | **PARTIALLY PRIOR — NARROW** *(DMK-D7)* | Tatti (2008) [50]; Webb (2010) [51]; Burge et al. (1992) [1]; Beentjes & Khamseh (2020) [38]; Jansma (2023) [39]; Jansma et al. (2025) [41]; Apostolico et al. (2011) [14]; van Helden et al. (2000) [11] | Burge et al. (1992) [1] already computed discontiguous sub-word expectations, and MaxEnt testing against sub-patterns is established (Tatti 2008 [50], Webb 2010 [51]). Narrow `O1` strictly to enumerating arbitrary unanchored DNA masks over $(w, k)$ with full $4^r$ sub-mask-lattice projection, strand canonicalisation, and overlap calibration. |
| **O2** | The fitted-expectation or exact-fibre estimator has not replaced Karlin-style ratios for gapped words | **PARTIALLY PRIOR — NARROW** *(DMK-D7)* | Tatti (2008) [50]; Birch (1963) [27]; Darroch & Ratcliff (1972) [29]; Haberman (1973) [30]; Bishop, Fienberg & Holland (1975) [31]; Yeo & Burge (2004) [35]; Santolini et al. (2014) [36] | Direct domain application of Tatti (2008) [50] and classical IPF/Haberman residuals to biological sparse $k$-mer lattices. Claim the **application**, not the estimator. |
| **O3** | Tarone-style FWER has not been applied in the unlabelled single-corpus setting | **DROPPED** *(DMK-D7, DMK-S4)* | Tarone (1990) [46]; Pellegrina et al. (2019) [55]; SPASS (2022) | **Dropped** following external audit `[DMK-D7]`/`[DMK-S4]`: `E1` exact 1D fibre tests are uncalibrated under Markov overlap dependence and palindromic double-strand masks and have been removed from calibrated `scan_background()` (retained only as a diagnostic under `explore()` / `damask.fibre`). |
| **O4** | Gap-position conditioning (`E3` / `E4`) for sparse words is new | **PARTIALLY PRIOR — NARROW** *(DMK-D7)* | Kleffe & Borodovsky (1992) [5]; Prum et al. (1995) [6]; van Helden et al. (2000) [11]; Sinha & Tompa (2003) [12]; Ghandi et al. (2014) [17]; Tong et al. (2017) [20]; Martin (2020) [10] | Contiguous Markov nulls [5, 6, 11, 12] and conditioning on gap letters (`E4`) are standard. Narrow strictly to the `E3` prior-initialised I-projection combining $m = \min(r-1, \mathrm{span}-2)$ transfer-matrix marginals with $(r-1)$-order sub-mask fitting. |
| **O5** | No contrast method cancels lower-order differential signal before testing a word *(includes merged `O7`)* | **PARTIALLY PRIOR — NARROW** *(DMK-D7; O7 merged here)* | **Robin, Schbath & Vandewalle (2007) [9]**; Heinz et al. (2010) [13] (HOMER balances 1–3-mers); Bailey (2011) [15]; Bailey (2021) [23]; Bartlett (1935) [24]; Birch (1963) [27]; Bishop et al. (1975) [31] | **Narrowed (`O7` merged into `O5`):** Robin et al. (2007) [9] compare Markov-exceptionality across two sequences, HOMER [13] explicitly balances 1–3-mer background frequencies, and the extra-coordinate log-linear construction is textbook [24, 27, 31]. Claim only the unified full $(r-1)$-sub-mask-lattice differential cancellation across arbitrary unanchored sparse masks. |
| **O6** | The $(3/4)^r$ attenuation law for hierarchical word tests is not stated in the motif literature | **DROPPED** *(DMK-D7)* | Haberman (1973) [30]; Poelwijk, Krishna & Ranganathan (2016) [37] | **Dropped as a novelty claim** (`[DMK-D7]`): $((|\Sigma|-1)/|\Sigma|)^r$ is a direct corollary of Haberman's residual variance $1 - h_a$ [30]. Retain only as an explanatory rule of thumb in Methods. |
| **O7** | The contrast-as-extra-coordinate construction is not used for $k$-mers | **MERGED INTO `O5`** *(DMK-D7)* | Bartlett (1935) [24]; Birch (1963) [27]; Zelen (1971) [28]; Bishop, Fienberg & Holland (1975) [31]; Robin et al. (2007) [9] | Textbook categorical-data construction; merged into `O5` above rather than claimed separately. |

### Summary of Recommended Framing Corrections
- **Never claim:** "first MaxEnt sub-pattern test" (Tatti 2008 [50], Webb 2010 [51]), "first discontiguous sub-word expectation" (Burge et al. 1992 [1]), "Tarone single-corpus exact FWER" (`O3` dropped), "first differential word test beyond composition" (Robin et al. 2007 [9], HOMER 1–3-mer balancing [13]), "novel theorem $(3/4)^r$" (`O6` dropped), or "novel extra-coordinate log-linear contrast" (`O7` merged into `O5`).
- **Defensible core novelty:** Practical application and calibration of classical MaxEnt/IPF sub-mask-lattice testing (`O1`/`O2` narrowed), `E3` prior-initialised I-projection with $m = \min(r-1, \mathrm{span}-2)$ (`O4` narrowed), and full $(r-1)$-sub-mask-lattice differential cancellation via the textbook extra-coordinate construction (`O5`/`O7` narrowed & merged) with overlap/repeat-aware variance calibration and permutation max-T.
- **Additional benchmark/citation expectation:** Beyond the proposal's reviewer list (Karlin, R'MES, RSAT dyad-analysis, YMF, DREME/STREME, HOMER, gkm-SVM), reviewers in statistical pattern mining and word statistics will expect citations to **Robin, Schbath & Vandewalle (2007) [9]**, **Tatti (2008) [50]**, **Webb (2010) [51]**, **Pellegrina et al. (2019) [55]**, and **Hämäläinen & Webb (2019) [54]**.

---

## 2. Verified Core Reference Table (`GOVERNANCE.md` §4.4 Format)

Format: `[N] Last, F. M. et al. (Year). Title in sentence case. *Journal Name* **vol**(issue), pages. https://doi.org/...`  
*(Access tags in the right-hand notes reflect status for Stage `M6` paywall triage: `OA` = open access / PubMed Central / Project Euclid / arXiv; `PW` = likely paywalled, check importance during `M6` — only core methods/numbers relied upon need O.J.R. PDF gathering.)*

### 2.1 Word Statistics & Markov Models

- [1] Burge, C., Campbell, A. M. & Karlin, S. (1992). Over- and under-representation of short oligonucleotides in DNA sequences. *Proceedings of the National Academy of Sciences* **89**(4), 1358–1362. https://doi.org/10.1073/pnas.89.4.1358 *(OA, PMC48449)*
- [2] Karlin, S., Ladunga, I. & Blaisdell, B. E. (1994). Heterogeneity of genomes: measures and values. *Proceedings of the National Academy of Sciences* **91**(26), 12837–12841. https://doi.org/10.1073/pnas.91.26.12837 *(OA)*
- [3] Karlin, S. & Campbell, A. M. (1994). Which bacterium is the ancestor of the animal mitochondrial genome? *Proceedings of the National Academy of Sciences* **91**(26), 12842–12846. https://doi.org/10.1073/pnas.91.26.12842 *(OA)*
- [4] Karlin, S. & Burge, C. (1995). Dinucleotide relative abundance extremes: a genomic signature. *Trends in Genetics* **11**(7), 283–290. https://doi.org/10.1016/s0168-9525(00)89076-9 *(PW — canonical background citation)*
- [5] Kleffe, J. & Borodovsky, M. (1992). First and second moment of counts of words in random texts generated by Markov chains. *Bioinformatics* **8**(5), 433–441. https://doi.org/10.1093/bioinformatics/8.5.433 *(PW — check if exact variance formulas are relied upon in `M6`)*
- [6] Prum, B., Rodolphe, F. & de Turckheim, É. (1995). Finding words with unexpected frequencies in deoxyribonucleic acid sequences. *Journal of the Royal Statistical Society: Series B (Methodological)* **57**(1), 205–220. https://doi.org/10.1111/j.2517-6161.1995.tb02025.x *(PW — check if asymptotic formulas are relied upon in `M6`)*
- [7] Reinert, G., Schbath, S. & Waterman, M. S. (2000). Probabilistic and statistical properties of words: an overview. *Journal of Computational Biology* **7**(1–2), 1–46. https://doi.org/10.1089/10665270050081360 *(Author PDF linked in proposal §11)*
- [8] Robin, S., Rodolphe, F. & Schbath, S. (2005). *DNA, words and models: statistics of exceptional words.* Cambridge University Press. ISBN 978-0-521-84729-2. *(Book; no DOI verified; PW — background reference)*
- [9] Robin, S., Schbath, S. & Vandewalle, V. (2007). Statistical tests to compare motif count exceptionalities. *BMC Bioinformatics* **8**, 84. https://doi.org/10.1186/1471-2105-8-84 *(OA, PMC1838430 — **critical comparator for `O5`/`O7`**)*
- [10] Martin, D. E. K. (2020). Distributions of pattern statistics in sparse Markov models. *Annals of the Institute of Statistical Mathematics* **72**(4), 895–913. https://doi.org/10.1007/s10463-019-00714-6 *(DMK-D12: issue 4 confirmed; PW)*

### 2.2 Discriminative, Gapped *k*-mer & Motif Discovery Tools

- [11] van Helden, J., Rios, A. F. & Collado-Vides, J. (2000). Discovering regulatory elements in non-coding sequences by analysis of spaced dyads. *Nucleic Acids Research* **28**(8), 1808–1818. https://doi.org/10.1093/nar/28.8.1808 *(OA)*
- [12] Sinha, S. & Tompa, M. (2003). YMF: a program for discovery of novel transcription factor binding sites by statistical overrepresentation. *Nucleic Acids Research* **31**(13), 3586–3588. https://doi.org/10.1093/nar/gkg618 *(OA, PMC169024)*
- [13] Heinz, S. et al. (2010). Simple combinations of lineage-determining transcription factors prime *cis*-regulatory elements required for macrophage and B cell identities. *Molecular Cell* **38**(4), 576–589. https://doi.org/10.1016/j.molcel.2010.05.004 *(OA/Elsevier; HOMER benchmark)*
- [14] Apostolico, A., Pizzi, C. & Ukkonen, E. (2011). Efficient algorithms for the discovery of gapped factors. *Algorithms for Molecular Biology* **6**, 5. https://doi.org/10.1186/1748-7188-6-5 *(OA)*
- [15] Bailey, T. L. (2011). DREME: motif discovery in transcription factor ChIP-seq data. *Bioinformatics* **27**(12), 1653–1659. https://doi.org/10.1093/bioinformatics/btr261 *(OA)*
- [16] Ghandi, M., Lee, D., Mohammad-Noori, M. & Beer, M. A. (2014). Enhanced regulatory sequence prediction using gapped *k*-mer features. *PLoS Computational Biology* **10**(7), e1003711. https://doi.org/10.1371/journal.pcbi.1003711 *(OA, PMC4102394)*
- [17] Ghandi, M., Mohammad-Noori, M. & Beer, M. A. (2014). Robust *k*-mer frequency estimation using gapped *k*-mers. *Journal of Mathematical Biology* **69**(2), 469–500. https://doi.org/10.1007/s00285-013-0705-3 *(PW — arXiv preprint exists; check `M6` if cited heavily)*
- [18] Maaskola, J. & Rajewsky, N. (2014). Binding site discovery from nucleic acid sequences by discriminative learning of hidden Markov models. *Nucleic Acids Research* **42**(21), 12995–13011. https://doi.org/10.1093/nar/gku1083 *(OA, PMC4245949)*
- [19] Siebert, M. & Söding, J. (2016). Bayesian Markov models consistently outperform PWMs at predicting motifs in nucleotide sequences. *Nucleic Acids Research* **44**(13), 6055–6069. https://doi.org/10.1093/nar/gkw521 *(OA, PMC5291271)*
- [20] Tong, H., Schliekelman, P. & Mrázek, J. (2017). Unsupervised statistical discovery of spaced motifs in prokaryotic genomes. *BMC Genomics* **18**(1), 27. https://doi.org/10.1186/s12864-016-3400-0 *(OA, PMC5217627)*
- [21] Wu, X. & Bartel, D. P. (2017). kpLogo: positional *k*-mer analysis reveals hidden specificity in biological sequences. *Nucleic Acids Research* **45**(W1), W534–W538. https://doi.org/10.1093/nar/gkx323 *(OA, PMC5570168)*
- [22] Mori, K., Ozaki, H. & Fukunaga, T. (2020). MotiMul: a significant discriminative sequence motif discovery algorithm with multiple testing correction. *Proceedings of the 2020 IEEE International Conference on Bioinformatics and Biomedicine (BIBM)*, 186–193. https://doi.org/10.1109/BIBM49941.2020.9313598 *(PW IEEE; OA bioRxiv preprint `https://doi.org/10.1101/2020.08.21.261024`)*
- [23] Bailey, T. L. (2021). STREME: accurate and versatile sequence motif discovery. *Bioinformatics* **37**(18), 2834–2840. https://doi.org/10.1093/bioinformatics/btab203 *(OA)*

### 2.3 Log-Linear Models, Information Geometry & Higher-Order Interactions

- [24] Bartlett, M. S. (1935). Contingency table interactions. *Supplement to the Journal of the Royal Statistical Society* **2**(2), 248–252. https://doi.org/10.2307/2983639 *(PW — canonical background)*
- [25] Kirkwood, J. G. (1935). Statistical mechanics of fluid mixtures. *The Journal of Chemical Physics* **3**(5), 300–313. https://doi.org/10.1063/1.1749657 *(PW — canonical background)*
- [26] McGill, W. J. (1954). Multivariate information transmission. *Psychometrika* **19**(2), 97–116. https://doi.org/10.1007/BF02289159 *(PW — canonical background)*
- [27] Birch, M. W. (1963). Maximum likelihood in three-way contingency tables. *Journal of the Royal Statistical Society: Series B (Methodological)* **25**(1), 220–233. https://doi.org/10.1111/j.2517-6161.1963.tb00504.x *(PW — canonical background)*
- [28] Zelen, M. (1971). The analysis of several 2 × 2 contingency tables. *Biometrika* **58**(1), 129–137. https://doi.org/10.1093/biomet/58.1.129 *(PW — check if exact formula is cited directly in `M6`)*
- [29] Darroch, J. N. & Ratcliff, D. (1972). Generalized iterative scaling for log-linear models. *The Annals of Mathematical Statistics* **43**(5), 1470–1480. https://doi.org/10.1214/aoms/1177692379 *(OA, Project Euclid)*
- [30] Haberman, S. J. (1973). The analysis of residuals in cross-classified tables. *Biometrics* **29**(1), 205–220. https://doi.org/10.2307/2529686 *(DMK-D12: issue 1 confirmed; PW — **important for `M6` check**: verify exact adjusted-residual equation)*
- [31] Bishop, Y. M. M., Fienberg, S. E. & Holland, P. W. (1975). *Discrete multivariate analysis: theory and practice.* MIT Press. ISBN 978-0-262-02113-5. *(Book; no DOI verified; canonical textbook)*
- [32] Csiszár, I. (1975). *I*-divergence geometry of probability distributions and minimization problems. *The Annals of Probability* **3**(1), 146–158. https://doi.org/10.1214/aop/1176996454 *(OA, Project Euclid)*
- [33] Diaconis, P. & Sturmfels, B. (1998). Algebraic algorithms for sampling from conditional distributions. *The Annals of Statistics* **26**(1), 363–397. https://doi.org/10.1214/aos/1030563990 *(OA, Project Euclid)*
- [34] Amari, S. (2001). Information geometry on hierarchy of probability distributions. *IEEE Transactions on Information Theory* **47**(5), 1701–1711. https://doi.org/10.1109/18.930911 *(PW — canonical background)*
- [35] Yeo, G. & Burge, C. B. (2004). Maximum entropy modeling of short sequence motifs with applications to RNA splicing signals. *Journal of Computational Biology* **11**(2–3), 377–394. https://doi.org/10.1089/1066527041410418 *(Author PDF publicly posted; PW journal)*
- [36] Santolini, M., Mora, T. & Hakim, V. (2014). A general pairwise interaction model provides an accurate description of *in vivo* transcription factor binding sites. *PLoS ONE* **9**(6), e99015. https://doi.org/10.1371/journal.pone.0099015 *(OA, PMC4057186)*
- [37] Poelwijk, F. J., Krishna, V. & Ranganathan, R. (2016). The context-dependence of mutations: a linkage of formalisms. *PLoS Computational Biology* **12**(6), e1004771. https://doi.org/10.1371/journal.pcbi.1004771 *(OA)*
- [38] Beentjes, S. V. & Khamseh, A. (2020). Higher-order interactions in statistical physics and machine learning: a model-independent solution to the inverse problem at equilibrium. *Physical Review E* **102**(5), 053314. https://doi.org/10.1103/PhysRevE.102.053314 *(PW journal; OA arXiv:2006.06010)*
- [39] Jansma, A. (2023). Higher-order interactions and their duals reveal synergy and logical dependence beyond Shannon-information. *Entropy* **25**(4), 648. https://doi.org/10.3390/e25040648 *(OA, PMC10137660)*
- [40] Liu, Z., Peach, R. L., Mediano, P. A. M. & Barahona, M. (2023). Interaction measures, partition lattices and kernel tests for high-order interactions. *Advances in Neural Information Processing Systems* **36**, 36991–37012. https://arxiv.org/abs/2306.00904 *(DMK-D12: pages 36991–37012; OA arXiv/NeurIPS)*
- [41] Jansma, A. et al. (2025). High order expression dependencies finely resolve cryptic states and subtypes in single cell data. *Molecular Systems Biology* **21**(2), 173–207. https://doi.org/10.1038/s44320-024-00074-1 *(OA)*
- [42] Tsui, D. et al. (2025). SHAP zero explains biological sequence models with near-zero marginal cost for future queries. *Advances in Neural Information Processing Systems* **38**, 93436–93487. https://arxiv.org/abs/2410.19236 *(DMK-D12: pages 93436–93487; OA arXiv/NeurIPS)*

### 2.4 Calibration, Multiplicity & Significant Pattern Mining

- [43] Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics* **6**(2), 65–70. *(DMK-D12: JSTOR stable URL https://www.jstor.org/stable/4615733 — prior `doi.org/10.2307/4615733` flagged as unregistered DOI; PW — canonical background)*
- [44] Rao, J. N. K. & Scott, A. J. (1981). The analysis of categorical data from complex sample surveys: chi-squared tests for goodness of fit and independence in two-way tables. *Journal of the American Statistical Association* **76**(374), 221–230. https://doi.org/10.1080/01621459.1981.10477633 *(PW — **important for `M6` check** if design-effect formulas are quoted)*
- [45] Rao, J. N. K. & Scott, A. J. (1984). On chi-squared tests for multiway contingency tables with cell proportions estimated from survey data. *The Annals of Statistics* **12**(1), 46–60. https://doi.org/10.1214/aos/1176346391 *(OA, Project Euclid)*
- [46] Tarone, R. E. (1990). A modified Bonferroni method for discrete data. *Biometrics* **46**(2), 515–522. https://doi.org/10.2307/2531456 *(PW — **important for `M6` check**: verify exact testability condition)*
- [47] Westfall, P. H. & Young, S. S. (1993). *Resampling-based multiple testing: examples and methods for p-value adjustment.* Wiley. ISBN 978-0-471-55761-6. *(Book; no DOI verified; canonical textbook)*
- [48] Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B (Methodological)* **57**(1), 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x *(PW — canonical background)*
- [49] Meinshausen, N. (2008). Hierarchical testing of variable importance. *Biometrika* **95**(2), 265–278. https://doi.org/10.1093/biomet/asn007 *(PW — check `M6` if mask-then-word FWER proof is cited directly)*
- [50] Tatti, N. (2008). Maximum entropy based significance of itemsets. *Knowledge and Information Systems* **17**(1), 57–77. https://doi.org/10.1007/s10115-008-0128-4 *(PW journal; OA arXiv/author copy — **critical prior work for `O1`**)*
- [51] Webb, G. I. (2010). Self-sufficient itemsets: an approach to screening potentially interesting associations between items. *ACM Transactions on Knowledge Discovery from Data* **4**(1), Article 3, 1–20. https://doi.org/10.1145/1644873.1644876 *(PW ACM — **critical prior work for `O1`**)*
- [52] Terada, A., Okada-Hatakeyama, M., Tsuda, K. & Sese, J. (2013). Statistical significance of combinatorial regulations. *Proceedings of the National Academy of Sciences* **110**(32), 12996–13001. https://doi.org/10.1073/pnas.1302233110 *(OA, PMC3740841)*
- [53] Llinares-López, F., Sugiyama, M., Papaxanthos, L. & Borgwardt, K. M. (2015). Fast and memory-efficient significant pattern mining via permutation testing. *Proceedings of the 21st ACM SIGKDD International Conference on Knowledge Discovery and Data Mining (KDD '15)*, 725–734. https://doi.org/10.1145/2783258.2783363 *(PW ACM; OA arXiv:1502.04315)*
- [54] Hämäläinen, W. & Webb, G. I. (2019). A tutorial on statistically sound pattern discovery. *Data Mining and Knowledge Discovery* **33**(2), 325–377. https://doi.org/10.1007/s10618-018-0590-x *(PW Springer; OA arXiv preprint)*
- [55] Pellegrina, L., Riondato, M. & Vandin, F. (2019). SPuManTE: significant pattern mining with unconditional testing. *Proceedings of the 25th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining (KDD '19)*, 1528–1538. https://doi.org/10.1145/3292500.3330978 *(PW ACM; OA arXiv preprint — **contrasting unconditional FWER method for `O3`**)*

### 2.5 Real-Data Validation Corpora

- [56] Jolma, A. et al. (2013). DNA-binding specificities of human transcription factors. *Cell* **152**(1–2), 327–339. https://doi.org/10.1016/j.cell.2012.12.009 *(Cell open archive / HT-SELEX)*
- [57] Sample, P. J. et al. (2019). Human 5′ UTR design and variant effect prediction from a massively parallel translation assay. *Nature Biotechnology* **37**(7), 803–809. https://doi.org/10.1038/s41587-019-0164-5 *(PW — **important for `M6`**: verify assay/library details relied upon in validation)*
- [58] Vaishnav, E. D. et al. (2022). The evolution, evolvability and engineering of gene regulatory DNA. *Nature* **603**(7901), 455–463. https://doi.org/10.1038/s41586-022-04506-6 *(OA/Nature — verify exact subset/split details during `M6`)*

### 2.6 Signature Comparison, Signature Transfer & Genomic Language Models *(added 23 December 2026 from a literature scout for [`SIGNATURE_TRANSFER_PLAN.md`](SIGNATURE_TRANSFER_PLAN.md) §8.1)*

Most of these were checked at abstract or record level only. Titles and missing metadata are to be confirmed at `M6`. Karlin-style relative-abundance signatures are already listed as [2] and [4].

- [59] Qi, J., Wang, B. & Hao, B.-L. (2004). *Journal of Molecular Evolution* **58**, 1–11. https://doi.org/10.1007/s00239-003-2493-7 *(CVTree: Markov-subtracted k-string composition vectors compared by cosine; **closest prior art to state signatures**; abstract only)*
- [60] Reinert, G., Chew, D., Sun, F. & Waterman, M. S. (2009). *Journal of Computational Biology* **16**, 1615. https://pmc.ncbi.nlm.nih.gov/articles/PMC2818754 *(D2\*/D2S alignment-free statistics on Markov-centred counts; abstract only)*
- [61] Wan, L. et al. (2010). Part II companion to [60]. https://pmc.ncbi.nlm.nih.gov/articles/PMC3146591 *(journal and pages to confirm; abstract only)*
- [62] Teeling, H. et al. (2004). *BMC Bioinformatics* **5**, 163. https://doi.org/10.1186/1471-2105-5-163 *(TETRA: correlation of Markov-corrected tetranucleotide z-scores)*
- [63] Ahlgren, N. A. et al. (2017). *Nucleic Acids Research* **45**, 39. https://doi.org/10.1093/nar/gkw1002 *(VirHostMatcher: d2\* signature matching across two corpora)*
- [64] Ren, J. et al. (2018). *Annual Review of Biomedical Data Science* **1**, 93. https://arxiv.org/abs/1803.09727 *(review of alignment-free successors; abstract only)*
- [65] Lamb, J. et al. (2006). *Science* **313**, 1929. https://doi.org/10.1126/science.1132939 *(Connectivity Map: frozen signature scored on independent profiles; abstract only)*
- [66] Subramanian, A. et al. (2017). *Cell* **171**, 1437. https://doi.org/10.1016/j.cell.2017.10.049 *(Connectivity Map at scale; abstract only)*
- [67] Rosenthal, R. et al. (2016). *Genome Biology* **17**, 31. https://doi.org/10.1186/s13059-016-0893-4 *(refitting fixed 96-context mutational signatures to new samples; abstract only)*
- [68] de Boer, C. G. et al. (2020). *Nature Biotechnology* **38**, 56. https://doi.org/10.1038/s41587-019-0315-8 *(random-promoter models transferred to native promoters; abstract only)*
- [69] Brixi, G. et al. (2026). Evo 2. *Nature*. https://doi.org/10.1038/s41586-026-10176-5 *(sparse autoencoder features mapped to biological concepts; abstract only)*
- [70] Nair et al. (2026). *Proceedings of Machine Learning Research* **306**, 91683 (ICML 2026). https://proceedings.mlr.press/v306/nair26a.html *(sparse autoencoders on Evo 2; no k-mer or Markov baseline reported)*
- [71] Civale, Bagdanov & Magi (2026). NeurIPS 2026 poster. https://neurips.cc/virtual/2026/poster/139816 *(splits language-model embeddings into a k-mer-predictable part and a residual; **closest prior art for the language-model baseline idea**; abstract only; no DOI or arXiv found)*
- [72] Tsui & Aghazadeh (2024). https://arxiv.org/abs/2405.06645 *(Walsh/Fourier recovery of higher-order interactions from a protein language model; abstract only)*
- [73] Dalla-Torre, H. et al. (2025). Nucleotide Transformer. *Nature Methods* **22**, 287. https://doi.org/10.1038/s41592-024-02523-z *(background only)*
- [74] Zhu et al. (2017). *Genetics*. https://doi.org/10.1534/genetics.116.195677 *(MutationMotif: log-linear tests of high-order interactions among bases at fixed positions around point mutations, between groups and strands, with local matched controls; **closest published software, but anchored on an event, unlike Damask**; main text read in full by a survey agent; PDF in `scratch/literature/`)*
- [75] Posfai, Zhou, McCandlish & Kinney (2025). *PLOS Comput Biol* 21(3):e1012818. https://doi.org/10.1371/journal.pcbi.1012818 *(gauge fixing; its zero-sum gauge applied to log counts is our top-order vector; main text read in full by a survey agent)*

---

## 3. Summary of Items Flagged for `M6` Check

### 3.1 Metadata Updates & Flagged Items (`DMK-D12`)
- `[10]` Martin (2020) — issue `4` updated.
- `[30]` Haberman (1973) — issue `1` updated.
- `[40]` Liu et al. (2023) — NeurIPS 2023 pages updated to `36991–37012`.
- `[42]` Tsui et al. (2025) — NeurIPS 2025 pages updated to `93436–93487`.
- `[43]` Holm (1979) — unregistered DOI `10.2307/4615733` replaced with JSTOR stable URL `https://www.jstor.org/stable/4615733`.
- `[8]`, `[31]`, `[47]` — books verified by ISBN (no DOI).

### 3.2 Important Paywalled Papers Worth O.J.R. Checking in `M6` *(if specific formulas/numbers are relied upon)*
- `[30]` Haberman (1973) *Biometrics* (adjusted-residual / leverage derivation).
- `[44]` Rao & Scott (1981) *JASA* (first-order design-effect adjustment; `[45]` 1984 is OA on Project Euclid).
- `[46]` Tarone (1990) *Biometrics* (exact testability condition).
- `[49]` Meinshausen (2008) *Biometrika* (hierarchical FWER theorem, if cited formally).
- `[5]` Kleffe & Borodovsky (1992) & `[6]` Prum et al. (1995) (exact Markov variance formulas, if used directly).
- `[57]` Sample et al. (2019) *Nat Biotechnol* (if exact experimental protocol numbers are quoted in Methods/Results).
- `[59]` Qi et al. (2004), `[60]`/`[61]` Reinert et al. (2009) & Wan et al. (2010), and `[71]` Civale et al. (2026): read in full before any signature novelty claim (`SIGNATURE_TRANSFER_PLAN.md` §8.1).
- *(Standard canonical background citations such as `[4]`, `[24]`–`[28]`, `[34]`, `[43]`, `[48]` do not require O.J.R. PDF gathering under `GOVERNANCE.md` §4.)*
