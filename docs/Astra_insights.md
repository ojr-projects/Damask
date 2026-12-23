# Astra insights — learn in one corpus, test in another

**Strategy proposal · 23 December 2026 · Reviewed through `99059ca`**

**Recommendation.** Make a prediction about a second biological system the primary output of each discovery study. Learn a signed pattern of higher-order sequence interactions from a functional experiment. Freeze it. Test whether it recurs or reverses in independently sampled natural sequence. Then ask whether it predicts a measured biological outcome.

The first study I would fund is **premature RNA cleavage in human introns**. Two exploratory Damask pilots point in complementary directions, and public data supply an independent functional test. The most interesting result would be a sequence preference that helps predict both where transcripts end and which potential endings are disfavoured inside genes.

This document proposes changes for discussion. The [current plan](DATASET_SAFARI_PLAN.md), its hold-outs and [audit requirements](GOVERNANCE.md) remain in force. The pilots used earlier software. The recent fixes in `a5932eb` and `d451354` include changes to masking, calibration and signed strand statistics. They do not retrospectively validate the observations below. No new biological scan or confirmation run was performed for this note.

## 1. What would change

Damask tests whether the joint pattern on a set of positions remains surprising after accounting for every proper sub-mask. That makes it possible to compare two experiments even when their background composition, marginal motifs and raw word frequencies differ. It also means that the most interesting result might be distributed across many small, correlated residuals.

| Stage | Question | Deliverable before progressing |
|---|---|---|
| Explore | Where is there structure worth explaining? | Complete scan ledger, candidate explanations, effect estimates and negative results |
| Learn | What higher-order pattern predicts a measured phenotype? | Signed coefficients, orientation, units and uncertainty from source data |
| Replicate the source | Does it survive another library or biological background? | Out-of-sample effect, direction and comparison with simpler models |
| Transfer | Does the frozen pattern recur or reverse in an independent target? | One prespecified directional effect and interval per target hypothesis |
| Challenge | Could an established mechanism or artefact generate the same result? | Explicit competing model, matched negative controls and a falsifiable prediction |
| Validate function | Does the pattern predict an independently measured consequence? | Held-out outcome comparison and a statement of what the evidence supports |

Retain the genome-wide scans, the order atlas, the [gap scan](archive/DATASET_DISCOVERY_OPUS56_PROPOSAL.md#34-gap-scan-does-dependence-reach-further-than-the-pilots-looked) and the incumbent comparisons. Use them to nominate questions, establish detection limits and describe where structure occurs. Rank candidates for follow-up by the availability of an independent test that can distinguish rival explanations. A striking ranking of words alone earns exploratory status.

## 2. A connection between two existing pilots

### The sign check

In APARENT library 11, the pilot compared high and low proximal polyadenylation usage in a random downstream 20-mer. Among 35,464 constructs per class it reported approximate signed scores of **+16.2 for TGG** and **-13.7 for TGT**. The upstream library showed a positive TGT signal. Any hypothesis must therefore specify the side of the cleavage site and the sequence context.

The human intron pilot reported sense-minus-reverse-complement interaction differences, written here as $d(a)$. For a contiguous triplet, reversing the word and complementing its bases reverses the sign of this strand contrast. CCA corresponds to TGG and ACA to TGT. A simple descriptive summary in the reporter direction is

$$
D = d(\mathrm{TGG}) - d(\mathrm{TGT})
  = d(\mathrm{ACA}) - d(\mathrm{CCA}).
$$

A negative value points away from the downstream reporter preference. The following values were calculated from the rounded signed effects in the archived human pilot. Both chromosome groups have already been inspected.

| Context | chr20 + chr22 | chr17 + chr21 |
|---|---:|---:|
| Introns of protein-coding genes | -0.184 | -0.190 |
| Introns, >5 kb from the selected intron ends | -0.165 | -0.155 |
| Introns, first kilobase | -0.245 | -0.227 |
| Introns after dinucleotide shuffling | -0.041 | -0.030 |
| Introns of long non-coding RNAs | 0.033 | -0.028 |
| Intergenic, 1–6 kb downstream | -0.033 | -0.006 |
| 3′ UTRs | -0.341 | -0.267 |

Across the six archived testis-expression bins, in increasing order of transcripts per million (boundaries 0.3, 1, 3, 10 and 30), $D$ was approximately **-0.04, -0.08, -0.09, -0.19, -0.29, -0.32**. The ordering is worth revisiting with equal gene contributions, verified tissue labels and somatic expression accounted for. These bins share data with the exploratory analysis.

**What makes this interesting.** The direction repeats in both chromosome groups, persists deep inside introns and is weaker in shuffled introns and nearby downstream intergenic sequence. **What makes it uncertain.** The largest effect is in 3′ UTRs. A process shared by transcribed sequences could explain much of the observation. A 3′ UTR ends at cleavage, so whole UTRs also cannot serve as a direct positive control for a downstream element.

TGG and TGT differ at one position. Fitting fixed lower margins couples neighbouring residuals, so a single perturbation can produce both signs. The reporter scores and genomic effects use different estimators and scales. The pair was chosen after inspecting both pilots. Treat it as one retrospective clue. There is no valid discovery p-value for this comparison.

### Provenance and reproduction

The [archived synthesis](archive/DATASET_DISCOVERY_OPUS56_PROPOSAL.md) describes the pilots. The detailed inputs below are local, gitignored files under `scratch/dataset_triage_opus56/`. Preserve the original inputs or regenerate their equivalents before using these numbers outside this note.

- `c1/REPORT.md` under “Pilot measurements”, `c1/code/prep2.py` and `c1/code/show.py` identify the corrected downstream columns, high-usage foreground, thirds split and `quick_delta_diff / se_diff` ranking. The pilot sampled the beginning of a file. Its column-permuted control had no hits after correcting the insert boundaries.
- `safari_euk/REPORT.md` lines 68–124 and `safari_euk/scripts/{c7follow,c7dose,safari,menu}.py` identify the orientation, chromosome groups and descriptive `joint_delta_diff` values. The pilot trimmed the chosen transcript’s intron ends. Confirmation should measure distance from the union of annotated exons.
- To reproduce the arithmetic locally, run this from the repository root. It only reads existing summaries. The final analysis should use full-precision data.

```python
from decimal import Decimal
from pathlib import Path
import re

root = Path("scratch/dataset_triage_opus56")
for line in (root / "c1/REPORT.md").read_text(encoding="utf-8").splitlines():
    if line.startswith("| APARENT, downstream random 20-mer"):
        print(line)
for line in (root / "safari_euk/REPORT.md").read_text(encoding="utf-8").splitlines():
    if line.startswith(("introns_", "utr3 ", "downstream_1-6kb ", "testis TPM ")):
        pair = re.search(r"CCA:([+-]\d+\.\d+).*ACA:([+-]\d+\.\d+)", line)
        if pair:
            cca, aca = map(Decimal, pair.groups())
            print(line.split(" win ")[0].strip(), aca - cca)
```

## 3. The primary biological question

**Does a downstream sequence preference learned in a reporter predict premature cleavage at natural intronic sites, and is that preference selectively depleted where cleavage would interrupt transcription?**

Selection against the canonical intronic AATAAA signal [has been reported across eukaryotes](https://pmc.ncbi.nlm.nih.gov/articles/PMC5499120/). [U1-mediated protection of nascent transcripts](https://pmc.ncbi.nlm.nih.gov/articles/PMC5685549/) and [sequence-based prediction of intronic polyadenylation](https://www.nature.com/articles/s41467-023-43266-3) are established. The candidate contribution is narrower. Can a distributed higher-order component learned independently predict functional usage and explain a specific part of strand asymmetry beyond canonical signals, composition, splicing and mutation? A focused literature review remains necessary before claiming novelty.

### Three sources of evidence

1. **Learn from [APARENT, GSE113849](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113849).** Check the actual randomised positions and transcript orientation in every library. Estimate the downstream signature using the available proximal and total counts, accounting for read depth and overdispersion. Compare it with the original high-versus-low contrast. Keep upstream and downstream effects separate. Reserve previously unseen constructs and preferably a different scaffold with a comparable downstream insert. If the signature fails to generalise, report the scaffold dependence and stop promoting it as a general preference.
2. **Test the natural sequence prediction.** On discovery genes, define candidate cores independently of the downstream score. Match the exact core sequence, local composition, intron position, gene properties and annotation quality. Compare the downstream interval with displaced intervals in the same transcriptional orientation. Use the reporter geometry and independent literature to fix distances before confirmation. Predict a more negative strand projection at plausible downstream positions than at displaced controls. Estimate the paired difference directly. Report the bulk deep-intron projection separately.
3. **Test the functional prediction with [GSE250342 / PRJNA1053390](https://www.ncbi.nlm.nih.gov/bioproject/1053390).** This study includes 3′ sequencing in control, U1- and U6-perturbed samples across human and mouse cell lines. [Feng et al.](https://pubmed.ncbi.nlm.nih.gov/40019833/) describe the underlying biology. Verify sample identities, read orientation, reference build, site resolution, replicates, detectable site counts and internal-priming filters before committing. The data have not been processed here. Predict greater cleavage at eligible sites with a higher frozen reporter score. Include covered, unused candidates in the denominator and account for expression and depth. Use a separate interaction test for any claim of differential response to perturbation. U6 is a biologically active comparison.

Use the first two studies to specify a prediction for the third. Keep its outcome labels out of model selection. An independent assay at the same loci supplies a distinct measurement but shares the underlying DNA. Reserve disjoint genes or chromosomes for a claim of independent genomic replication.

### What would change our interpretation?

| Observation | Interpretation and next decision |
|---|---|
| Local depletion and positive functional prediction both replicate | Pursue evidence for avoidance of premature cleavage. Quantify how much bulk asymmetry the local effect can explain. |
| The signature predicts cleavage but shows no local depletion | Report a functional sequence association. Retire the avoidance claim for this effect size and population if power was adequate. |
| Bulk asymmetry persists equally far from candidate cores | Prioritise transcription-associated mutation, repair or broader RNA selection. |
| The signal disappears after accounting for canonical motifs or splice potential | Attribute the original association to the simpler explanation. |
| Neither result replicates, or the source direction is unstable | Record the negative result or insufficient precision. Keep any revised hypothesis for fresh data. |

**Check explanatory scale.** Recompute the bulk contrast after excluding all prespecified site neighbourhoods, with matched exclusions elsewhere. Estimate the fraction of eligible windows affected and the change in the bulk statistic. A large local effect in rare windows might explain very little of the genome-wide signal. Refit the pooled statistic after exclusion because log interactions are nonlinear.

**Discriminate mutation from selection.** Compare polarised substitutions and rare variants with matched opportunities for the same changes in the same sequence contexts and gene strata. Control for expression breadth, gene length, replication timing and local composition where feasible. Ask whether the inferred mutation spectrum predicts the signed pattern away from plausible cleavage sites. An expression gradient alone cannot distinguish these explanations. [Recent germline evidence](https://academic.oup.com/genetics/article/233/4/iyag144/8701355) illustrates why strand asymmetry and overall mutation rate need separate treatment.

## 4. A directional test that fits Damask

### Start with one identifiable contrast

For the first validation, use contiguous triplets on oriented, single-strand sequences. Write $P_r=(I_4-\mathbf{1}\mathbf{1}^\top/4)^{\otimes r}$ for centring along every nucleotide axis. In a positive table, $P_r\log p$ is the top-order log-linear interaction. It lives in a $3^r$-dimensional space, with 27 dimensions for triplets and 81 for four positions. Damask already supplies [axis centring](../src/damask/ipf.py), [contrast bases](../src/damask/stats.py) and [template machinery](../src/damask/decomposition.py).

For high and low reporter usage, a transparent starting direction is

$$
v=P_r(\log p_{\mathrm{high}}-\log p_{\mathrm{low}}).
$$

For a count-based reporter model, use the corresponding centred coefficient tensor on the prespecified link scale. Estimate lower-order terms simultaneously. Check agreement with the transparent contrast on held-out source data. A coefficient on a usage scale and a genomic log-frequency contrast have different units, so compare their alignment and predictive performance.

Let $R$ act by reverse complementation. The genomic strand difference $u=P_r(\log p_{\mathrm{sense}}-\log p_{\mathrm{RC}})$ satisfies $Ru=-u$. Only the corresponding antisymmetric component of the reporter can contribute. For a symmetric mask use

$$
v_-=(v-Rv)/2,\qquad w=v_-/\|v_-\|_2.
$$

If this component is negligible or unstable, the strand question lacks a useful direction. Report it as untestable. For asymmetric masks, reverse the positions as well as the word and work on the paired mirror masks. Count each pair once. For a functional prediction on oriented sites, the full reporter direction can be useful. Freeze that choice separately and report whether the antisymmetric component itself predicts function.

On an independent target estimate

$$
\hat\theta=w^\top\hat u,\qquad
\widehat{\mathrm{SE}}(\hat\theta)=\sqrt{w^\top\widehat\Sigma_{\mathrm{target}}w}.
$$

A negative $\hat\theta$ indicates reversal of the signed reporter preference. Report the effect, interval, effective number of independent units and prespecified tail. The ratio to its standard error is a candidate statistic. Its reference distribution needs empirical calibration.

### Estimation and uncertainty

- **Coordinates.** Freeze alphabet, axis order, mask set, strand, centring, sign convention and normalisation. Use one common coordinate system. Independently whitening source and target can rotate their directions relative to each other. For zero cells or rank loss, verify estimability on the supported space. Never silently fill missing cells or renormalise a different direction on each target.
- **Independence.** Choose regularisation, masks, distances and weights using source training data or designated discovery data. Freeze a versioned coefficient file and input manifest before confirmation. Conditional inference treats that direction as fixed. Separately resample source libraries or constructs to quantify instability in what was learned.
- **Sampling unit.** Begin with one capped, oriented window per gene for the bulk analysis. For paired downstream and displaced regions, preserve the pair and resample the gene. Keep the two strands together. A gene jackknife that refits the scalar contrast is a useful reference for a faster influence-score implementation. Predefine whether each gene or each eligible window receives equal weight.
- **Calibration.** Test the null of zero projection while allowing lower-order differences and interactions orthogonal to the chosen direction. Unrestricted label permutation may erase both. Validate cluster-aware inference under this broader null before relying on it. Reuse the existing [C7 implementation](../src/damask/contrasts.py) as a reference for strand conventions. Its individual word statistics cannot be summed as independent observations.
- **Power.** One stable direction can pool many weak contributions. A direction poorly aligned with the target can miss a strong effect. Retain a separately budgeted omnibus test for unexpected structure. For several masks, freeze a combined score and estimate its variance jointly across the same resampled genes, or adjust across the separate tests.

### Validation before biological confirmation

| Adversarial case | Required behaviour | Deliberately flawed comparison |
|---|---|---|
| Strong lower-order shifts and zero projected effect | Control rejection rates across unequal compositions and cluster sizes | Raw word-frequency score |
| Strong orthogonal top-order interaction | Omnibus detects structure while the directional test retains nominal size | Claim transfer from any omnibus rejection |
| Weak distributed alignment, reversal and unrelated direction | Correct sign and measured power across effect sizes | Largest individual word alone |
| Reverse complements, asymmetric gaps and duplicated regions | Strand swap reverses the signed effect, mirroring is exact, duplicates do not create precision | Treat strands or windows as independent |
| Null target used to select among several source directions | Frozen or fully adjusted procedure controls false positives | Choose the best direction on the test set |
| Sparse support or a dominant gene | Return an explicit untested state when unsupported and expose influence | Report a zero effect or nominal normal tail |

Run repeated panels with uncertainty intervals and independently chosen seeds. Require each flawed comparison to fail its intended challenge. Benchmark against an equally trained raw word model, lower-order-only model, conventional motif scores and the existing Damask omnibus and word scans. For cleavage prediction include [APARENT2](https://link.springer.com/article/10.1186/s13059-022-02799-4) and [PolyaID/PolyaStrength](https://www.nature.com/articles/s41467-023-43266-3) where feasible. Check training overlap. Evaluate incremental held-out predictive performance and calibration on identical eligible sites. A successful biological prediction and a performance advantage over incumbents are separate claims.

## 5. Statistical interaction order and biochemical mechanism

Consider an equal mixture of uniform DNA and a four-position motif with independent letters. At each motif position the preferred base has probability $1/2$ and each other base $1/6$. With $k$ matches the log ratio of the mixture to uniform is

$$
f(k)=\log\!\left[\tfrac12+\tfrac12\,2^k(2/3)^{4-k}\right].
$$

The alternating contrast $f(4)-4f(3)+6f(2)-4f(1)+f(0)$ is approximately $-0.1014$. This is a genuine four-way interaction in the pooled table. Both component distributions have independent positions. The example uses one specified alternative base per position and requires no sampling noise.

This matters for the [CAP-SELEX comparison](DATASET_SAFARI_PLAN.md). Lower-margin cancellation alone cannot identify biochemical cooperativity. Ask whether the observed interaction exceeds a model that includes independent monomer preferences, variable occupancy, site placement and nonlinear selection. Fit nuisance parameters on separate data and test the full measurement process on held-out observations. Include spacing and orientation controls.

The same standard applies to RNA structure, where a mixture of ordinary sequence motifs can mimic a pairing signal, and to the atlas, where annotation mixtures can mimic sustained high-order structure. Use matched surrogates or a validated prior where appropriate. In the [current contrast path](../src/damask/pipeline.py), choosing E3 does not supply a mechanistic prior to the ordinary C1 word test. A new null would require explicit implementation, calibration and review.

## 6. Three changes to discuss before freezing the gates

These recommendations refer to [CG1, CG5 and the confirmation protocol](DATASET_SAFARI_PLAN.md). They have not been applied.

1. **CG1, contiguous four-letter null.** An order-three Markov fit estimates $P(x_4\mid x_1,x_2,x_3)$ from four-letter counts. It can retain CTAG depletion. For the contiguous mask there are no gap letters to condition on. Use a homogeneous order-two surrogate with appropriate strand and composition checks as the negative control. Keep order three as a preservation check. Verify both with the [actual surrogate generator](../src/damask/surrogates.py).
2. **CG5, zero false positives in twenty runs.** With independent scans at exactly 5% family-wise error, the chance of passing is $0.95^{20}\approx35.8\%$. Predeclare a tolerable excess above nominal, a replicate count powered to detect it, and a binomial decision rule with an inconclusive outcome. For dependent replicates, quantify uncertainty at the independent sampling level. Avoid repeatedly tuning defaults until every null happens to be empty.
3. **Holm confirmation, attainable tails.** With $B$ random permutations and the plus-one rule, the minimum p-value is $1/(B+1)$. For $m$ hypotheses at family level $\alpha$, the first Holm rejection requires $B\ge\lceil m/\alpha\rceil-1$. At 0.01 with six hypotheses this requires at least 599 permutations. The [default 500](../src/damask/pipeline.py) cannot pass. Budget substantially more for tail precision or use a validated sequential procedure. Count all nominated directions, contexts and endpoints in their declared families.

## 7. Priorities and decision points

| Priority | Investigation | Reason to spend the next unit of effort |
|---|---|---|
| 1 | Reporter preference, intronic strand asymmetry and premature cleavage | Opposing predictions tied to a measured outcome |
| 2 | Germline mutation spectra and intronic asymmetry | Strong rival explanation with a worthwhile result of its own |
| 3 | Human G4 measurements across conditions | Test whether a distributed signature predicts an independent condition beyond simple run counts |
| 4 | Same-gene minor and major intron interiors | Test a frozen direction across species with matched gene context |
| 5 | Cross-species order atlas and gap profiles | Establish where dependence persists after matching depth, annotation and repeat content |
| 6 | Broader annotation safari | Generate candidates with a named route to independent validation |

**First decision.** After Gate 0, establish whether the downstream reporter direction is reproducible, whether the antisymmetric component is large enough to measure and whether the independent cleavage study has enough eligible sites. Estimate precision from discovery data. Stop early if any of these prerequisites fails. Keep a record of which limitation caused the stop.

**Before opening a hold-out**, record the source splits, coefficient file hash, candidate universe, coordinate rules, matched controls, effect floor, sample-size rationale, exclusions, estimator, uncertainty procedure, hypotheses, multiplicity budget and interpretation of each possible outcome. Extend the existing ledger to retain these alongside all failed attempts.

Respect [the chromosome exclusions in §6](DATASET_SAFARI_PLAN.md#6-strict-hold-out-chromosome-hygiene-hard-governance-ban). The general and intron vaults differ. For linked human analyses, reserve their shared untouched subset (6, 8, 10, 12, 14, 16, 18 and 19) from all tuning, subject to checking the latest ledger. Keep chromosomes assigned to a vault in either plan out of joint discovery. Separate homologous families and previously inspected reporter constructs across splits. Freeze the joint analysis before inspecting any confirmation outcome.

**Success criterion.** A useful Damask discovery should say which sequence interaction generalises, in which direction, where it matters, and which existing explanation it survives. A precise failure to transfer is also informative. It sets a boundary on the biological interpretation of the original scan.
