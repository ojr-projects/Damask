# Damask signature and transfer plan

**Planning document · 23 December 2026 · Builds on [Astra insights](Astra_insights.md) (`32cd0d0`), with corrections from exploratory checks by Opus 5.6**

**Status.** O.J.R. accepted all four decisions in §9 on 23 December 2026. The gate changes in §5.3 are now in the [safari plan](DATASET_SAFARI_PLAN.md). The [hold-out rules](DATASET_SAFARI_PLAN.md#6-strict-hold-out-chromosome-hygiene-hard-governance-ban) and [governance](GOVERNANCE.md) are unchanged. Every number below is exploratory. It comes from chromosomes that had already been inspected (17, 20, 21, 22), pilot APARENT files, contiguous triplets only, and ad hoc counting code rather than the packaged scan. None of it is confirmatory evidence. The scripts are in the gitignored folder `scratch/astra_check/`.

## 1. The change in one paragraph

At present a Damask contrast answers two questions: is there top-order structure, and in which words? Along the way it estimates a signed vector over all words, and then throws that vector away. This plan keeps that vector as a **signature** with its uncertainty, so that it can be frozen, compared and tested in other data. A signature learned in one experiment and projected onto another makes a prediction that can fail. A matrix of signatures across contrasts shows which processes share structure. Per-word scans stay as the exploratory step.

## 2. Definitions

For a fixed mask with $r$ positions, write $P_r=(I_4-\mathbf{1}\mathbf{1}^\top/4)^{\otimes r}$.

| Object | Definition | What it measures |
|---|---|---|
| **State signature** $s(X)$ | $P_r\log p_X$ for one corpus $X$ | Top-order structure of that corpus, **including everything it shares with the genome as a whole** |
| **Contrast signature** $v(X,Y)$ | $P_r(\log p_X-\log p_Y)$ for two corpora or classes | The top-order structure that **differs** between them; shared background cancels |
| **Strand signature** $u(X)$ | $v(X,RX)$, sense against reverse complement; satisfies $Ru=-u$ | Strand-specific top-order structure |
| **Projection** $\theta$ | $w^\top\hat u_{\text{target}}$ with frozen unit vector $w$ | How far a target moves along a frozen signature |
| **Alignment** | $\cos(w,\hat u)$ | How much of the target's structure the frozen signature explains |

Under reverse complementation only the antisymmetric part $v_-=(v-Rv)/2$ of a source signature can match a strand signature. For triplets the interaction space has 27 dimensions, of which 15 are antisymmetric.

## 3. State signatures against contrast signatures

Both kinds were computed on the same inputs (repeat-free sense-strand triplets, one capped set per gene).

| Comparison | Cosine |
|---|---:|
| State: introns against lncRNA introns, 3′ UTRs and downstream intergenic sequence | 0.93–0.99 |
| State: introns against their own reverse complement | 0.96 |
| State: human regions against the APARENT libraries | −0.31 to −0.15 |
| State signature repeated across chromosome groups (introns) | 0.99 |
| Contrast (region minus downstream intergenic): introns against lncRNA introns / 3′ UTRs | 0.76 / 0.72 |
| Contrast repeated across chromosome groups (introns, lncRNA, 3′ UTR) | 0.76, 0.59, 0.90 |

**Conclusion.** A state signature is dominated by genome-wide top-order structure, so every human region looks alike. It is precise and almost useless for comparing functions within one genome. It is the right object only across genomes, as a species fingerprint, or as the background a contrast removes. A contrast signature carries the functional difference. It is far noisier, so every contrast signature must be reported with a split-half or jackknife reproducibility figure, and not used if that figure is poor.

## 4. Signatures as features, against signatures as objects

The obvious alternative is to use a signature as a per-sequence feature: score each sequence by $w^\top n_i$, where $n_i$ is its word count vector, and predict a label. On APARENT this was tested by learning on half of each library and scoring the other half (10 random splits; standard deviation of AUC ≤ 0.002).

| Score used per construct | Downstream library AUC | Upstream library AUC |
|---|---:|---:|
| Top-order contrast signature only | 0.535 | 0.635 |
| State signature of the high class | 0.525 | 0.620 |
| Lower orders only (counts minus top order) | 0.861 | 0.851 |
| Fitted logistic, lower orders only | 0.869 | 0.868 |
| Fitted logistic, all 64 counts | 0.873 | 0.887 |
| Top-order signature from the *other* library | 0.489 | 0.440 |

**Conclusion.** Per sequence, top-order structure adds little prediction: 0.004 AUC downstream and 0.019 upstream over a lower-order model. A 20-mer contains too few triplets for a per-sequence top-order score to be stable, and per-sequence prediction is what large sequence models already do well. Damask's signature is a statement about **corpora**, estimated by pooling many sequences, with a sampling distribution over genes or constructs. Treat it as an object to compare, not as a feature set. The cross-library rows show the upstream and downstream directions oppose each other (contrast cosine −0.35). Side of the cleavage site matters, as Astra warned.

Features remain useful in one place: a frozen signature can score **candidate sites** in a functional test (§7, step 4), where many sites are pooled per stratum before inference.

## 5. What was checked, and the corrections that follow

### 5.1 What held up

- **The source direction is stable.** APARENT downstream library: split-half cosine 0.95 (full), 0.94 (antisymmetric part). The antisymmetric part carries 45% of the squared length. Upstream: 0.99, and 0.91 against a second upstream library. Only one downstream scaffold has been examined.
- **Astra's retrospective clue extends to the whole direction.** Intron strand signatures run against the frozen downstream direction: cosine −0.48 overall, −0.50 (chr20+22) and −0.46 (chr17+21); deep introns −0.49; 3′ UTRs −0.65; lncRNA introns −0.34; 1–6 kb downstream −0.08.
- **Astra's arithmetic and gate criticisms** reproduce: mixture four-way contrast −0.1014; $0.95^{20}=35.8\%$; Holm with six hypotheses at 0.01 needs at least 599 permutations.

### 5.2 Corrections

1. **A significant projection is not evidence of transfer (decoy rule).** On the same introns, a column-permuted reporter direction gives z = +8.5 (cosine +0.35). KHSRP, which had no recognisable motif, gives z = +8.4. When the target has a large asymmetry, nearly every direction has θ ≠ 0. Of 4,000 random antisymmetric directions, 6% align with introns as well as the reporter does, and 1% with 3′ UTRs. **Rule:** a transfer claim requires the frozen signature to beat a prespecified decoy panel: column-permuted source libraries, unrelated assays, and random directions in the same subspace. Report alignment and the decoy rank alongside θ, its interval and z. Random isotropic directions are a weak null on their own, because real signatures share structure. Permuted and unrelated-assay decoys are mandatory.
2. **Sell it on interpretability, not power.** With 80% power at 5%, a one-direction test beats the 27-df omnibus only when |cosine| > 0.51 (0.57 in the 15-df antisymmetric space). The observed 0.48 is about break-even. Keep the omnibus as a separately budgeted test.
3. **Treat mutation as a co-primary explanation, not a second step.** The intron asymmetry has the same shape across chromosome groups (cosine 0.97), in deep introns (0.96) and in lncRNA introns (0.91), and 0.65 against 3′ UTRs. That fits a general transcription-linked cause such as transcription-coupled repair or mutation. Fit a mutation-spectrum signature from strand-polarised rare variants and compare it head to head with the reporter signature on the same introns, before any spending on GSE250342.
4. **3′ UTRs align best (−0.65).** That is awkward for an "avoid premature cleavage" story, because UTRs end at cleavage. Explain this before the functional study, for example by fitting UTR proximal and distal halves separately.
5. **Beat a lower-order model.** Every transfer or prediction must be compared with an equally trained lower-order-only model (§4 shows lower orders do most of the work per sequence).
6. **Count exploratory looks.** The checks in §5 are themselves attempted analyses. Log them in `safari_ledger.tsv` when it exists, and treat the triplet reporter direction as already seen on chromosomes 17, 20, 21 and 22.

### 5.3 Gate changes adopted from Astra (accepted by O.J.R., 23 December 2026)

| Gate | Current rule | Change |
|---|---|---|
| CG1 (a) | Markov-3 surrogate must give 0 `E4` hits for contiguous four-letter `CTAG` | Order 3 preserves contiguous four-letter content, so it cannot be the negative control. Use a homogeneous **order-2** surrogate as the negative control, and keep order 3 as a preservation check that *should* still show `CTAG` |
| CG5 (b) | 0 rejections in 20/20 shuffle nulls | A calibrated test passes this only 35.8% of the time. Replace it with a pre-declared binomial rule: tolerable excess, replicate count powered to detect it, and an "inconclusive" outcome |
| Holm confirmation | Default `n_perm = 500` | Require $B \ge \lceil m/\alpha \rceil - 1$ (≥ 599 for six hypotheses at 0.01). Budget more for tail precision |
| CAP-SELEX and RNA structure claims | Lower-margin cancellation read as cooperativity or pairing | A mixture of independent motifs creates a genuine top-order interaction (−0.1014 in the worked case). Mechanistic claims need a model including independent monomers, occupancy and placement, fitted on separate data |

## 6. What to build

Three small additions, which reuse existing [centring](../src/damask/ipf.py), [contrast bases](../src/damask/stats.py) and [strand conventions](../src/damask/contrasts.py):

1. **`signature` export.** Every background and contrast scan can write, per mask, the centred vector on a fixed coordinate system (alphabet, axis order, mask, strand, sign, normalisation), its covariance from a resampling unit the user names (gene, construct, block; deleting shared units from both classes simultaneously, [`DMK-S31`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md)), a descriptive split-half reproducibility figure alongside a calibrated two-independent-signature one-sided 95% lower confidence bound ([`DMK-S33`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md)), a support mask for unestimable cells, and a hash of the input manifest. Frozen signatures are versioned files.
2. **`project` command.** It takes a frozen signature and a target corpus, and returns `theta_raw`, `theta_composition` (averaged over 100-nt windowed dinucleotide shuffles on the same windows), and **`theta_excess = theta_raw - theta_composition`** as the primary projection result with its interval and adjusted p-value ([`DMK-S29`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md)), alignment, direction (`aligned` or `reversed`), the effective number of units, and the unadjusted rank with fixed `N` against each decoy family (permuted, unrelated and random signatures; refusing duplicate hashes or insufficient surviving decoys, [`DMK-S30`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md), [`DMK-S32`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md)). It resamples whole genes (together with their shuffles) and keeps both strands of a gene together. It refuses to rotate or whiten source and target separately, and returns an explicit "untested" state when support is too sparse.
3. **Signature matrix.** For a set of contrasts it gives pairwise alignment with intervals from joint resampling where units are shared. This turns the safari from a list of words into a map of which contrasts share structure.

Out of scope for now: per-sequence feature models (§4), and learned regularised source models on a usage link scale. Add those only if the transparent contrast signature fails to generalise.

## 7. Work sequence and stop rules

| Step | Work | Stop if |
|---|---|---|
| 0 | Blocking items closed and rc4 cleared by external re-verification ([handoff](audit/HANDOFF_NEON_RC4_AND_SIGNATURES.md)); gate fixes §5.3 agreed. Step 1 may be built in parallel on synthetic data | — |
| 1 | Build and validate `signature`/`project` against the adversarial panel in Astra §4: lower-order shifts with zero projection, strong orthogonal interaction, weak aligned and reversed effects, reverse-complement and duplicate handling, choosing among several directions on a null target, sparse support and a dominant gene. Each deliberately flawed comparison must fail its challenge | Size is not controlled under the broad null (lower-order differences and orthogonal interactions allowed) |
| 2 | Source replication: a second APARENT downstream scaffold or held-out constructs; four-position masks as well as triplets | Split-half or cross-scaffold antisymmetric cosine < 0.7, or the antisymmetric share is negligible |
| 3 | Head-to-head on discovery introns: reporter signature against mutation-spectrum signature against decoys, plus the UTR-half check | The reporter signature fails to beat the decoy panel; or the mutation signature explains the asymmetry equally well (then the mutation result becomes the lead) |
| 4 | Functional test, GSE250342: verify sample identities, orientation, build, resolution and internal-priming filters first. Predict cleavage at eligible sites from the frozen score, against a lower-order model and incumbents (APARENT2, PolyaID/PolyaStrength where feasible) | Too few eligible sites for the precision set from discovery data |
| 5 | One-shot confirmation on the locked vault | — |

**Before opening any hold-out**, freeze and record the source splits, the signature file hash, the decoy panel, candidate universe, coordinate rules, matched controls, effect floor, sample-size rationale, exclusions, estimator, uncertainty procedure, hypotheses, multiplicity budget and the interpretation of each possible outcome.

**Hold-outs.** The intron strand work uses the intron vault in [§6](DATASET_SAFARI_PLAN.md#6-strict-hold-out-chromosome-hygiene-hard-governance-ban). Linked human analyses reserve the subset untouched by both vaults' discovery splits (6, 8, 10, 12, 14, 16, 18, 19), subject to the ledger. Keep homologous families and previously inspected reporter constructs on one side of each split.

## 8. Where this sits against large sequence models

A large genomic language model can produce a distance between two sets of sequences, and it will usually predict single sequences better (§4 is a warning here). What it does not give, and what a Damask signature does:

- **An order decomposition (with windowed mixture control).** Within a homogeneous table, $P_r\log p$ removes lower-order margins by construction; across heterogeneous mixtures of genes or regions, pooling different first-order compositions induces top-order residuals ([`DMK-S29`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md), [`DMK-S35`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md)), which `project` separates into a 100-nt windowed dinucleotide-shuffle component (`theta_composition`) and the excess top-order projection (`theta_excess`). §3 shows composition and genome-wide structure dominate any undifferenced comparison. An embedding distance mixes all orders, so it cannot separate top-order excess from local composition.
- **Calibrated uncertainty under dependence.** Intervals come from named resampling units (genes, constructs), with an explicit null and decoys. An embedding distance has no sampling distribution.
- **Fixed, shared, signed coordinates.** Every coordinate is a word with a sign. A frozen file means the same thing in any corpus, and the transfer test makes a prediction that can fail.
- **Clean hold-outs.** A model trained on reference genomes has already seen any "held-out" chromosome. Damask's vaults are genuinely unseen.

The two approaches combine naturally. Damask signatures could test whether sequences *generated* by a large model reproduce the top-order structure of real sequence, word by word and with intervals. Model interpretability features are found after the fact and are not calibrated statistics.

### 8.1 Prior art (literature scout, 23 December 2026)

Most items were checked at abstract level only. Add them to the [literature index](LITERATURE_INDEX.md) and read them in full before any claim of novelty.

| Work | Closeness | Point |
|---|---|---|
| CVTree: Qi, Wang & Hao (2004) *J Mol Evol* 58:1, [doi](https://doi.org/10.1007/s00239-003-2493-7) | Closest | Markov-subtracted k-string vectors compared by cosine. Essentially a state signature with a Markov residual, without uncertainty or a decoy null |
| D2\*/D2S: Reinert et al. (2009) [PMC2818754](https://pmc.ncbi.nlm.nih.gov/articles/PMC2818754); Wan et al. (2010) [PMC3146591](https://pmc.ncbi.nlm.nih.gov/articles/PMC3146591); VirHostMatcher, Ahlgren et al. (2017) [doi](https://doi.org/10.1093/nar/gkw1002) | Partial | Inner products of Markov-centred counts, with power theory, used to match two corpora |
| Karlin relative abundance (index [2], [4]); TETRA, Teeling et al. (2004) [doi](https://doi.org/10.1186/1471-2105-5-163) | Partial | Low-order versions of a centred genomic signature |
| Connectivity Map: Lamb et al. (2006) [doi](https://doi.org/10.1126/science.1132939); Subramanian et al. (2017) [doi](https://doi.org/10.1016/j.cell.2017.10.049) | Same idea, other domain | A frozen signature is scored on independent profiles against a permutation null |
| Mutational-signature refitting: Rosenthal et al. (2016) [doi](https://doi.org/10.1186/s13059-016-0893-4) | Partial | Fixed 96-context signatures are refitted to new samples |
| Random-promoter models transferred to native promoters: de Boer et al. (2020) [doi](https://doi.org/10.1038/s41587-019-0315-8); index [58] | Related | Transfer from an assay to the genome, per sequence |
| k-mer residual of genomic language model embeddings: Civale, Bagdanov & Magi (2026), [NeurIPS poster](https://neurips.cc/virtual/2026/poster/139816) | Partial | Embeddings are split into a linearly k-mer-predictable part and a residual. No interaction-order decomposition |
| Evo 2 sparse autoencoder features: Brixi et al. (2026) [doi](https://doi.org/10.1038/s41586-026-10176-5); Nair et al. (2026) [PMLR](https://proceedings.mlr.press/v306/nair26a.html) | Related | Features map to biological concepts. No k-mer or Markov baseline was reported |
| Higher-order interactions recovered from a protein language model: Tsui & Aghazadeh (2024) [arXiv](https://arxiv.org/abs/2405.06645) | Related | Walsh/Fourier interaction recovery, mathematically close to $C^{\otimes r}$, but for proteins |

**Defensible novelty.** "Signature distances" and "projecting a frozen signature" both exist. What may be new is calibrated inference on a **pure top-order** log-interaction signature, $P_r\log p$ (which removes proper sub-mask margins within a homogeneous table, paired with windowed dinucleotide-shuffle excess projection `theta_excess` to guard against compositional-mixture artefacts; [`DMK-S29`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md), [`DMK-S35`](audit/SIGNATURE_MODE_AUDIT_OPUS56.md)), with gene-level uncertainty and a fixed-count decoy null for transfer. A second possible contribution is to use such signatures as an interaction-order baseline for DNA language models. The scout found nothing beyond linear k-mer composition for DNA models, but that gap rests on an absence of search hits and is not verified.

## 9. Decisions (all accepted by O.J.R., 23 December 2026)

1. Accept the signature mode (§6) as the primary output of discovery contrasts, with per-word scans kept as exploration.
2. Accept the decoy rule (§5.2.1) as mandatory for any transfer claim.
3. Accept the three gate changes (§5.3) before Gate 0 is run.
4. Make the mutation comparison co-primary with the reporter hypothesis (§5.2.3).

## 10. Reduced programme (approved by O.J.R., 23–24 December 2026)

> **Amended by [§11](#11-amendment-after-astras-version-10-review-approved-by-ojr-24-december-2026), which takes priority.** Condition 1's 0.01 decoy level and all of condition 5 are withdrawn.

O.J.R. approved replacing the three-wave safari with the reduced programme in [`SAFARI_SIGNATURE_REVIEW.md`](SAFARI_SIGNATURE_REVIEW.md). [`DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md) has been rewritten around it (archiving the previous version at [`archive/DATASET_SAFARI_PLAN_WAVES1_3.md`](archive/DATASET_SAFARI_PLAN_WAVES1_3.md)), keeping the hold-out rules, ledger and multiplicity rules. Conditions and 24 December 2026 resolutions:

1. **Decoy count fixed in advance:** at least 19 (best possible p = 0.05), and at least 99 for any claim at 0.01. *(24 Dec 2026: Family 1 permuted source fixed at $N \ge 99$; Family 2 unrelated assays expanded across the ~78-RBP ENCODE Phase 3 RBNS catalogue, fixed at $N \ge 19$ after reliability vetting per `DMK-S32`.)*
2. **Reproducibility of at least 0.7**, judged by its one-sided 95% lower confidence limit (`DMK-S33`), on data not used in the pilot. *(24 Dec 2026: single-scaffold continuation on unseen non-pilot `D1.4` library-11 splits authorised if no second downstream scaffold qualifies.)*
3. **The competing explanation's transformation is fixed before the target is opened.** "Both contribute" and "unresolved" are allowed outcomes. *(24 Dec 2026: public external germline variants [`Choice 3A`, leaving `WEFT` caches untouched] trained on pilot-seen discovery autosomes `chr1, 3, 17, 20, 21, 22` using `M-1st` local perturbation around matched background $p_0$ as primary plus `M-eq` stationary equilibrium and `±CpG` sensitivity checks, with $c_{\max} = 0.85$ and $\Delta_{\text{eq}} = 0.10$ locked before opening the 4 uninspected Stage 2 discovery autosomes `chr5, 7, 9, 11` or the 8-chr vault `chr6, 8, 10, 12, 14, 16, 18, 19`.)*
4. **A small control gate** replaces the six-way veto: false-positive control (`e5` 80-unit AT-rich FWER + false-transfer challenge) plus one known-answer real test (`Option B2`: `D1.4` APARENT upstream `TGTA` recovery with `0` column-permuted hits). Either can stop the programme.
5. **Pre-registered backup and companion transfer pairs:** both `D5.1` (`dt4dds` `Twist_GCfix` $\to$ `Genscript_GCfix` 70 °C ageing survival) and `M6` (Human discovery $\to$ *Arabidopsis* `TAIR10` same-transcript cropped `[+30..-45]` `U12 vs U2` interior introns) are authorised in separate Holm families with `theta_excess` (`DMK-S29`), paired transcript deletion on `M6` (`DMK-S31`), and mandatory full reporting while the primary human strand contest remains the headline.

The decoy comparison runs before any functional validation. `v0.1.0-rc5` scan/contrast statistics are cleared (`92d0c9c`); no real data is opened until `signature-mode` closes `DMK-S29`–`DMK-S38` and clears external re-verification.

## 11. Amendment after Astra's version 1.0 review (approved by O.J.R., 24 December 2026)

**This section overrides §10 and [`DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md) wherever they differ.** Source: [`ASTRA_V1_REVIEW.md`](ASTRA_V1_REVIEW.md). It was written before any data named here was opened for this purpose.

### 11.1 The programme

| Step | What | If it fails |
|---|---|---|
| 1 | Version 1.0 exam, external check, control gate, freeze | Narrow the scope or stop |
| 2 | **Known-answer transfer test**, 22 proteins (§11.2) | Stop. O.J.R. decides whether transfer can still be the headline. No held-out chromosome is opened |
| 3 | **On hold** (O.J.R., 26 December 2026): one contest between the reporter and mutation signatures (§11.3) | "Unresolved" is a valid result |
| 4 | **Done** (26 December 2026): signature map. The resemblance map works; the chromosome tracks do not show binding ([`HANDOFF_NEON_MAP.md`](audit/HANDOFF_NEON_MAP.md) §7) | Exploratory only |

**Cut:** the backup and companion pairs (`D5.1`, `M6`), the functional cleavage study, and optional `M7`. §10 condition 5 is withdrawn. The control gate must also wait for `DMK-S39`.

### 11.2 Known-answer transfer test

**Question.** Does a protein's signature, frozen from test-tube binding (SELEX), pick out the same protein's in-cell binding (ChIP) from all the candidates?

**Proteins (22, matched by folder name; identities to be verified before use):** E2F1, E2F4, ELF1, ELK1, ELK4, ESRRA, GABPA, HNF4A, HSF1, IRF4, MNT, NFE2, NFIL3, NR2F1, NRF1, PAX5, SP1, TEAD1, THRB, USF1, YY1, ZNF143.

**Fixed choices**

- **Source.** One SELEX set per protein: most reads, then longest insert, then alphabetical. Bound reads against that set's own unbound input. Each source must meet the 0.7 reproducibility rule on two disjoint halves.
- **Target.** The existing ChIP files cannot be used: they are genome-wide, carry no coordinates, and would include the held-out chromosomes. Rebuild from the peak files using **chromosomes 1, 3, 17, 20, 21 and 22 only** (already seen; hg38, 201-base regions). Background: regions from the same six chromosomes, matched on GC and repeat content, five per peak, overlapping no peak of any listed protein. Coordinates are kept.
- **Pattern.** Contiguous 4-letter words, both strands pooled, is primary. The 3-letter version is secondary and cannot rescue a failure.
- **Control (settled: built-in).** It kept 83% to 101% of the planted signal at 14 to 200 bases. The rule was: the built-in control if Neon's synthetic short-sequence test keeps at least half the planted signal at every source length used (14, 20, 30 and 40 bases). Otherwise the uncorrected contrast against each set's own background, labelled as such. The same choice applies to every source and target, and is made before any of these files is opened.
- **Dropping proteins.** Sources that fail reproducibility or count support are dropped from both sides before targets are opened. A target with fewer than 300 usable peak regions, or an untested status, also drops its protein, judged from counts before any score. **Fewer than 12 left means "inconclusive"** (O.J.R., 25 December 2026; lowered from 15 before any of these files was opened for this test, because 43 of 60 other proteins met the reproducibility rule in the control gate, which suggests about 16 of 22 here).
- **Score.** Cosine between every frozen signature and every target, with row and column means removed so that a target resembling everything has no advantage. For each protein, rank its own target among all targets.
- **Test.** Mean rank of the correct target, against 99,999 random reassignments of protein labels.
- **Pass.** p at most .01 **and** the correct target in the top three for at least half of the proteins. By chance that is 3 correct in the top three, however many proteins remain. One run. Full method: [`HANDOFF_NEON_TRANSFER22.md`](audit/HANDOFF_NEON_TRANSFER22.md).

**Always reported:** the full table; uncentred results; how often the right target ranks first (about 1 of 22 by chance); and confusions within related families (for example ELF1, ELK1, ELK4 and GABPA; E2F1 and E2F4). A second shuffle within families asks whether the match is to the protein or only to its family.

**Compared on identical inputs:** a signature made only from single-letter and two-letter frequencies, the short script of spec §7, and a Markov-corrected profile. The paper may claim that top-order structure is what transfers only if Damask's mean rank beats the lower-order signature's with paired p ≤ .05.

**Limits.** This shows the method works, and is not new biology. The two-group signature is outside the calibrated detectors, so the claim rests on the label shuffle and not on per-pair p-values. The regions are centred on peaks; Damask is not given that centre. Some of these public files were used in O.J.R.'s other projects, which the paper should disclose.

**Result, 26 December 2026: passed** (`1e4f744` on `transfer-22`, `sandbox/results/transfer22_result.json`). One run, 14 proteins.

- **Dropped before scoring (8):** E2F4, ELF1, GABPA, HSF1, MNT, TEAD1 and ZNF143 (reproducibility limit below 0.7); ESRRA (244 peak regions, minimum 300).
- **Verdict:** mean rank of the right target 1.57 of 14 (7.5 by chance), p = .00001, the smallest possible with 99,999 shuffles. First for 9 of 14, top three for 13. The 3-letter version agrees (mean rank 1.43).

| Method | Mean rank | First | Top three | Damask against it, paired p |
|---|---|---|---|---|
| Damask, 4 letters | 1.57 | 9 | 13 | |
| Lower-order only | 5.50 | 2 | 5 | .0006, Damask better |
| Plain counts | 2.07 | 9 | 11 | .25 |
| Markov-corrected | 1.21 | 11 | 14 | .12, Damask nominally worse |
| Short script | 1.14 | 12 | 14 | .12, Damask nominally worse |

- **Allowed:** "top-order structure is what transfers", by the rule fixed beforehand.
- **Not allowed:** "Damask does better than" the short script, Markov correction or plain counts. No protein ranked better with Damask than with the short script, and four ranked worse, so the built-in control gave no gain in matching here.
- **Limits.** The background was matched on G+C, which removes some of what a lower-order signature could use; say so beside that comparison. The within-family shuffle (exact p = .17, only 4 arrangements) cannot separate protein from family: ELK1 matched ELK4 best, and THRB matched NR2F1 best. The result covers the 14 proteins that qualified, not all 22.
- **After the fact, descriptive only:** in four subsets with some or all ETS and nuclear-receptor proteins removed, Damask's mean rank stayed between 1.5 and 1.8.

### 11.3 The contest

> **On hold (O.J.R., 26 December 2026).** There is no unseen reporter data (§11.4, last paragraph), and the likeliest result was "unresolved". The rules below stay fixed. The held-out chromosomes stay closed: no other work may open them, so the contest can still be run later. Only O.J.R. restarts it.

1. **Decoys are a hurdle, not a p-value.** The earlier demand for 0.01 on every panel could not be met: about 77 unrelated assays exist, and 1/78 = 0.013. This came from the coordinator's condition 1 in §10. Now: the count and list are fixed in advance; the reporter must rank in the top 5% of **each** of two panels (99 permuted, and at least 19 vetted unrelated assays), ties counting against it. The mutation signature has only one credible panel (99 refits with orientation randomised), so it is held to that one, and the paper says so. The 0.01 level applies only to the target tests.
2. **One endpoint:** contiguous 3-letter words, strand signature of deep introns, built-in control.
3. **Like-for-like sources.** Both signatures pass through the same control subtraction before being scaled to unit length. The mutation prediction must pass through the same observation and control step as the target, and must recover a known planted change, and a zero change, in simulation. If it cannot, the contest is not run. Reliability of the two is matched or reported side by side.
4. **One ordered verdict table.** `q` is a signature's alignment with the target after removing its overlap with the rival. Work down, and stop at the first row that fits. Bounds are adjusted for multiple testing.

| Order | Verdict | Needs |
|---|---|---|
| 1 | **Not judged** | A source, support or stability check fails, or the two signatures' absolute cosine is .85 or more |
| 2 | **Both** | Both qualify; both `q` lower bounds exceed .10; the joint model beats each single model on held-out genes |
| 3 | **Reporter** or **Mutation** | The winner qualifies with a `q` lower bound above .10; the rival's whole `q` interval lies within ±.10; the winner beats the rival on held-out genes |
| 4 | **Unresolved** | Anything else. This is the default |

   "Qualifies" means the predicted sign with a lower bound above zero, its decoy hurdles passed, and a held-out gain over the lower-order model with a lower bound above zero. An effect in the wrong direction fails, however large.
5. **Order of use.** Held-out scoring for the choice of verdict uses gene-family folds **inside** the discovery chromosomes. Holm at .05 in discovery and .01 in confirmation. The vault is opened once, only to confirm the verdict already chosen. If it does not repeat, it is "unconfirmed", with no switch to another row.
6. **Rehearse the whole decision first,** on synthetic data at the real sizes: no transfer, shared nuisance, reporter only, mutation only, both, and nearly identical signatures. Required: a wrong winner in at most 5% of runs in every no-transfer and shared-nuisance case, and the right confirmed verdict in at least 80% at an effect fixed beforehand. **If this cannot be met, the contest is not run and the vault stays closed.**
7. **Wording.** A win means "predicts better", never "is the cause". A shared cause could produce either.

### 11.4 The control gate, fixed before it runs (25 December 2026)

Written by the coordinator at O.J.R.'s request, before any result. Script: [`run_v1_control_gate.py`](../sandbox/run_v1_control_gate.py), tried only on made-up data. The coordinator also runs it, so it is not an independent check.

**One run. All three arms must pass.** A crash before the results file is written may be fixed and rerun, and is recorded. A failure stops the programme for diagnosis, not a new draw. Limits come from the safari plan §1.2 unless marked *new*.

| Arm | What runs | Pass |
|---|---|---|
| **A1. False positives** | 80 *P. falciparum* null sets; word scan, 3 and 4 letters, span up to 6, both strands, 999 permutations in GC strata. Exact duplicates removed, background capped at 500 | At most 6 of 80 sets with any hit, and plain 3-letter counting fooled in at least 32 |
| **A2. False transfer** | MAX (test-tube binding, cycle 4 against cycle 0) projected on *P. falciparum* coding against intergenic sequence, up to 1,000 regions each, contiguous 4 letters, both strands | Runs properly, and does **not** claim transfer. A claim needs p ≤ .05 **and** the top 5% of both panels: 99 column-shuffled copies, and at least 19 unrelated proteins. Either sign counts |
| **A2. Gene splits** *(limit new)* | The coding genes split in half at random, 200 times: MAX projection, and activity detector (omnibus) | At most 17 of 200 at p ≤ .05 for each. A sound tool exceeds this about 1% of the time |
| **B. Known answer** | APARENT upstream random insert, top against bottom third of proximal use, single strand, two random halves, 999 permutations | `TGTA` (contiguous) first of 1,024 by absolute z in both halves, adjusted p ≤ .01, more common in the high group. Column-shuffled control: no hits. Ties count against |

- **The 1,024 words** are the 256 four-letter words on each of four patterns: 0,1,2,3; 0,1,2,4; 0,1,3,4; 0,2,3,4.
- **Unrelated proteins:** the first 60 by name in the local SELEX collection, one set each, leaving out the 22 proteins of §11.2 (never opened here) and E-box binders like MAX. Every source, MAX included, needs a reproducibility lower limit of at least 0.7 on two disjoint halves. If MAX or the panel falls short, the arm fails.
- **Recorded crash (25 December 2026).** The first attempt (`0d2b581`) passed A1 and B, then stopped in A2 before any A2 result existed: one candidate set (FOXL1) links to a missing background file. Sets with a missing file are now skipped, and the next name takes the place. Nothing else changed. The whole gate is rerun with the same seed, which repeats A1 and B exactly.
- **Seed:** 20261225. Reads are grouped into 200 random blocks per class for their error bars.

**What this gate can and cannot show**

- **Arm B is not blind.** The plan asked for unseen constructs. There are none: the pilot used 157,620 of the 157,622 eligible rows and already found `TGTA` first. It is a check that the merged code still gives the known answer.
- Arm A1 is not blind either. An earlier, smaller screen of the same 80 sets gave 2 hits (two patterns, 199 permutations).
- A sound tool fails A1 about 10% of the time, the false-transfer check at most about 5%, and Arm B's shuffled control about 5%. A pass is a safety check, not proof of a 5% error rate.
- A1 and B test the word scan. Only A2 tests the signature tool on real sequence.

**Result, 25 December 2026: passed** (`1624c00`, [`v1_control_gate.json`](../sandbox/results/v1_control_gate.json)).

| Arm | Result |
|---|---|
| A1 | **6 of 80 sets, exactly at the limit** (7.5%; 95% interval 2.8% to 15.6%). Four of the six are among the 20 sets with 50 sequences. Plain counting was fooled in 54 |
| A2, false transfer | No transfer claimed. MAX gave p = .0017 against zero, reversed, but ranked only .09 against its shuffled copies and .16 against 43 unrelated proteins |
| A2, gene splits | 7 of 200 (projection) and 5 of 200 (activity detector) |
| B | `TGTA` first in both halves (z = 16.4 and 16.8, adjusted p = .001). Shuffled control: 0 hits |

A1 agrees with a 5% rate but does not rule out a somewhat higher one. A2 shows why decoys are compulsory: an unrelated protein looked significant against zero.

**Warning for §11.2.** Only 43 of the 60 unrelated proteins reached the 0.7 reproducibility limit, which the exam showed to be strict. At that rate about 16 of the 22 test proteins would qualify, close to the minimum of 15 then in force. O.J.R. lowered it to 12 on 25 December 2026, before any of those files was opened for this test.

**Software.** Run every planned test in one Python environment. Between the two on this machine, test results agree to the last digits, but the random-direction reference panel is drawn differently. That panel decides nothing.

**Open problem for the contest (§11.3), found on 25 December 2026.** Its reporter source was to be built from "unseen" constructs in APARENT library 11. The pilot used 106,392 of the 107,454 rows with at least 20 reads. The 58,188 rows with 10 to 19 reads are unseen but noisier. O.J.R. decides the source before the contest is planned further. The gate, version 1.0 and the 22-protein test do not depend on it.
