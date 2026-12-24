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

O.J.R. approved replacing the three-wave safari with the reduced programme in [`SAFARI_SIGNATURE_REVIEW.md`](SAFARI_SIGNATURE_REVIEW.md). [`DATASET_SAFARI_PLAN.md`](DATASET_SAFARI_PLAN.md) has been rewritten around it (archiving the previous version at [`archive/DATASET_SAFARI_PLAN_WAVES1_3.md`](archive/DATASET_SAFARI_PLAN_WAVES1_3.md)), keeping the hold-out rules, ledger and multiplicity rules. Conditions and 24 December 2026 resolutions:

1. **Decoy count fixed in advance:** at least 19 (best possible p = 0.05), and at least 99 for any claim at 0.01. *(24 Dec 2026: Family 1 permuted source fixed at $N \ge 99$; Family 2 unrelated assays expanded across the ~78-RBP ENCODE Phase 3 RBNS catalogue, fixed at $N \ge 19$ after reliability vetting per `DMK-S32`.)*
2. **Reproducibility of at least 0.7**, judged by its one-sided 95% lower confidence limit (`DMK-S33`), on data not used in the pilot. *(24 Dec 2026: single-scaffold continuation on unseen non-pilot `D1.4` library-11 splits authorised if no second downstream scaffold qualifies.)*
3. **The competing explanation's transformation is fixed before the target is opened.** "Both contribute" and "unresolved" are allowed outcomes. *(24 Dec 2026: public external germline variants [`Choice 3A`, leaving `WEFT` caches untouched] trained on pilot-seen discovery autosomes `chr1, 3, 17, 20, 21, 22` using `M-1st` local perturbation around matched background $p_0$ as primary plus `M-eq` stationary equilibrium and `±CpG` sensitivity checks, with $c_{\max} = 0.85$ and $\Delta_{\text{eq}} = 0.10$ locked before opening the 4 uninspected Stage 2 discovery autosomes `chr5, 7, 9, 11` or the 8-chr vault `chr6, 8, 10, 12, 14, 16, 18, 19`.)*
4. **A small control gate** replaces the six-way veto: false-positive control (`e5` 80-unit AT-rich FWER + false-transfer challenge) plus one known-answer real test (`Option B2`: `D1.4` APARENT upstream `TGTA` recovery with `0` column-permuted hits). Either can stop the programme.
5. **Pre-registered backup and companion transfer pairs:** both `D5.1` (`dt4dds` `Twist_GCfix` $\to$ `Genscript_GCfix` 70 °C ageing survival) and `M6` (Human discovery $\to$ *Arabidopsis* `TAIR10` same-transcript cropped `[+30..-45]` `U12 vs U2` interior introns) are authorised in separate Holm families with `theta_excess` (`DMK-S29`), paired transcript deletion on `M6` (`DMK-S31`), and mandatory full reporting while the primary human strand contest remains the headline.

The decoy comparison runs before any functional validation. `v0.1.0-rc5` scan/contrast statistics are cleared (`92d0c9c`); no real data is opened until `signature-mode` closes `DMK-S29`–`DMK-S38` and clears external re-verification.
