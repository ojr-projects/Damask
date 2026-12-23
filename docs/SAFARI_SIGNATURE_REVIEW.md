# Safari review for a signatures-first Damask

**23 December 2026 · Advisory review of `afa2448` · For O.J.R.**

**Verdict — retire the three waves as the paper’s work plan.** Keep the safari as an inventory, a record of prior looks and a source of controls. Put one question in charge of the paper. **Does a frozen reporter signature explain human intron strand asymmetry better than an independently estimated mutation signature, and does either explain more than simpler alternatives?** A credible win for mutation is a successful outcome.

From the 40 entries, fund **D1.4 APARENT** as the source and a small, predefined subset of **D1.1 RNA Bind-n-Seq** for specificity checks. The main target, the strongest rival and the conditional functional study all sit **outside the 40**. Change the role of those two entries, demote ten and drop 28. Keep none in its original role.

This is a documents-only comparison of the [safari](DATASET_SAFARI_PLAN.md), [signature plan](SIGNATURE_TRANSFER_PLAN.md), [rc4 handoff](audit/HANDOFF_NEON_RC4_AND_SIGNATURES.md) and supporting repository notes. No external search, sequence access or new analysis. Availability, sample counts and pilot results have not been independently rechecked. All proposed cuts require approval where they change an existing gate.

## 1. Why the standard of evidence changes

The [exploratory checks in §§3–5](SIGNATURE_TRANSFER_PLAN.md) make three choices unusually clear.

- **Compare contrasts.** Human regional state signatures align at 0.93–0.99. A striking state heat map could mostly rediscover the shared genome. Use signed contrast or strand vectors with split reliability. Retain states as background references.
- **Demand specificity.** The downstream reporter aligns at −0.48 with introns and −0.65 with 3′ UTRs. Even a column-permuted direction gave an intron z of +8.5. That example exposes the weakness of a two-sided projection alone. It does not establish that the decoy beats a prespecified negative prediction. Fix the tail before ranking.
- **Sell interpretation.** The reported downstream increment over lower-order logistic prediction was 0.004 AUC, and the pilot alignment offers no clear directional power advantage. Keep a separately budgeted omnibus test. Per-word results explain a pattern and nominate hypotheses. Per-site scores belong in the pooled functional check.

Those results came from pilot constructs and already inspected chromosomes, using contiguous triplets. They justify the design. They cannot confirm it.

## 2. The 40 dataset decisions

**Keep** retains a current role. **Change role** gives a dataset a specific new job. **Demote** removes it from the required programme and leaves a defined future use. **Drop** means spend no more effort on it for this paper. Cuts apply to proposed work, never to the historical record or prior negative results.

| ID | Dataset | Verdict | One-line reason |
|---|---|---|---|
| D1.1 | ENCODE RNA Bind-n-Seq | Change role | Use KHSRP as an already-seen challenge and vet FUS, TAF15 and RBFOX2 for a frozen RNA comparator panel, without assuming that all RNA binding is unrelated to cleavage. |
| D1.2 | GLORI m⁶A | Demote | A future within-called-site stoichiometry contrast needs an independent matched assay before it can test transfer. |
| D1.3 | Rfam riboswitches | Drop | Related sequences and conserved loop words make pairing specificity hard to identify. |
| D1.4 | APARENT | Change role | Promote the downstream usage contrast to primary source, with upstream as a side-specific comparison and a second downstream scaffold as the replication target. |
| GSE106677 | Zebrafish 3′ UTR stability | Drop | Stability and cleavage are different endpoints, so recovering a known triplet would add little. |
| D1.5 | ADAR editing | Drop | Scaffold dependence and long-range pairing leave no comparable local source and target. |
| D1.6 | Fast-UTR | Drop | Engineered AU-rich-element changes and a decay endpoint make a poor independent cleavage test. |
| D1.7 | Frameshifting MPRA | Drop | Too few independent parent scaffolds support a credible split. |
| D1.8 | IRES MPRA | Drop | Reporter artefacts and overlapping tiles defeat clean interpretation of a transferred direction. |
| D2.1 | DeepSTARR | Drop | Tile overlap and reverse-complement duplication demand substantial reconstruction for an unrelated question. |
| D2.2 | CAP-SELEX | Demote | A future spacing study needs independent occupancy and placement controls before it can claim cooperation. |
| D2.3 | Human lentiMPRA | Demote | Revisit only with a prespecified independent enhancer assay and locus-disjoint splits. |
| D2.4 | PLANT-STARR | Drop | Fixed promoter positions and large composition differences dominate the proposed comparison. |
| D2.5 | Sahu random-DNA STARR | Demote | Retain the replicate split as optional batch diagnostics and cut the full activity survey. |
| D2.6 | GM12878 ATAC-STARR | Demote | A defensible silencer-transfer paper needs an independent target beyond the same peak collection. |
| D2.7 | EPDnew and SuRE | Drop | Short aligned windows and incompatible source material buy little for the primary claim. |
| D3.1 | Staphylophages and Sau1 | Drop | A gapped depletion benchmark cannot adjudicate the competing human signatures. |
| D3.2 | Multi-host viral RNA | Drop | Shared ancestry undermines independent class replication. |
| D3.3 | Plasmids versus hosts | Drop | Host and plasmid lineage controls would consume a separate study. |
| D3.4 | Phage lifestyle and host range | Drop | Mosaic families leave too few independent units for the proposed comparison. |
| D3.5 | USS and DUS dialects | Drop | Known contiguous motifs and sparse independent taxa offer little evidence of generalisation. |
| D3.6 | Influenza host and time series | Drop | Phylogenetic dependence invalidates the proposed exchangeability assumptions. |
| D3.7 | Leading versus lagging bacterial genes | Drop | Replication orientation and coding bias do not isolate the human transcriptional mechanism. |
| D3.8 | Cross-kingdom synonymous-codon survey | Demote | Preserve a single existing coding regression test and defer cross-species interpretation. |
| D4.1 | CODA and Malinois | Drop | Optimisation enriches familiar motifs and the proposed independent oligos are unresolved. |
| D4.2 | DNA-Diffusion | Demote | Real-versus-generated contrasts could test model fidelity in a separate methods study. |
| D4.3 | Evo 2 and regLM | Drop | Compute and sample provenance obstruct a fair comparison without advancing this paper. |
| D4.4 | FORECasT repair outcomes | Drop | A fixed cut position makes an unanchored transfer study poorly matched to the signal. |
| D4.5 | BE-Hive | Drop | Related targets and narrow editing windows undermine the proposed sampling unit. |
| D4.6 | G4-seq2 | Demote | Revisit with an independent condition contrast and a run-length baseline as a separate structural study. |
| D4.7 | R-ChIP R-loops | Drop | Promoter and splice-site localisation offer simpler explanations for the proposed contrast. |
| D4.8 | i-motif DIP-seq | Drop | Different assay contexts and strand conventions confound the planned comparison with G4. |
| D5.1 | dt4dds DNA storage | Demote | The cleanest reserve transfer test is a fixed endpoint across vendors, subject to an audit of shared oligo designs. |
| D5.2 | PCAWG somatic hairpins | Drop | Somatic recurrence cannot supply the germline mutation comparator and WEFT clearance remains outstanding. |
| D5.3 | Nanopore basecalling errors | Drop | Platform, reference and modification effects would make this an assay-error study. |
| D5.4 | B-cell hypermutation | Drop | Shared germline templates and platform differences preclude the intended independent replication. |
| D5.5 | Aptamer selection rounds | Drop | Clone dependence, primers and platform effects undermine transfer across rounds. |
| D5.6 | Ancient DNA | Drop | Mapping filters can manufacture the interaction under study. |
| D5.7 | Mouse meiotic breaks | Drop | Motif mixtures already explain the central ambiguity and the phase question belongs elsewhere. |
| D5.8 | Fungal repeat-induced point mutation | Demote | Cross-species replication is attractive only after addressing selection of regions by sequence-derived indices. |

## 3. Datasets outside the 40

The [archived shortlist](archive/DATASET_TRIAGE_CARBON_SWARM_REPORT.md) supplies the names behind the reserve M numbers. Here M1–M10 denote datasets, distinct from manuscript stages.

| Candidate | Verdict | One-line reason |
|---|---|---|
| Lead 1 · Human coding-gene introns | Keep | Primary strand target, with capped gene contributions, a fixed deep-interior definition and the same genes for both explanations. |
| Human 3′ UTRs | Change role | Make the stronger pilot alignment a mandatory challenge using paired proximal and distal halves before functional work. |
| lncRNA introns | Change role | Test the prediction of a general transcription-linked signature with reliability and expression matching. |
| Downstream intergenic flanks | Keep | Gene-oriented flanks provide a local reference for strand asymmetry outside transcribed regions. |
| Intron versus intergenic | Change role | Use the regional contrast to check shared background separately from the primary sense-versus-reverse contrast. |
| Strand-polarised rare germline variants and callable sequence | Keep | The co-primary explanation in the signature plan is missing from the safari inventory. |
| GSE250342 · Perturbed cleavage | Keep | Conditional functional adjudication only after the reporter clears specificity, mutation and UTR checks. |
| Idea 1 · 27-species order atlas | Demote | Genome fingerprints answer a descriptive question that can wait for a separate paper. |
| Idea 5 · Markov residual atlas | Demote | Keep the matched Markov comparator and cut the multi-genome survey. |
| Lead 3 · Prokaryotic coding depletion | Drop | The pilot has unresolved composition and coding explanations and no role in this transfer test. |
| M1 · Processed pseudogenes and parents | Drop | Coding history and divergence make these a poor neutral mutation reference. |
| M2 · Bivalent versus active CpG islands | Drop | No independent chromatin target or directional prediction is specified. |
| M3 · Conserved versus fast-evolving sequence | Drop | Selection on conservation complicates a test of sequence constraints and adds no functional endpoint. |
| M4 · Replication origins | Drop | A separate origin-efficiency study would expand the question again. |
| M5 · Insertion-site flanks | Drop | Target-site and platform differences require their own controls. |
| M6 · Same-gene U12 versus U2 introns | Demote | A good later cross-species contrast if independent minor-intron counts support stable vectors in both species. |
| M7 · PolyASite endogenous cleavage flanks | Change role | The best optional bridge to natural sites is a downstream positional check in discovery genes, with no claim of perturbation replication. |
| M8 · Pedigree recombination | Drop | Crossover maps do not estimate context-specific mutation opportunities. |
| M9 · Plastids versus mitochondria | Drop | Species composition would dominate the state comparison. |
| M10 · ENCODE and GIAB blacklists | Change role | Use relevant callability exclusions in the variant analysis, with no standalone discovery contrast. |
| CDS versus 3′ UTR | Demote | Keep as an annotation orientation regression check only. |
| Distal enhancer versus neighbouring DNA | Drop | Retesting selected pilot triplets spends protected loci without an independent source. |
| X versus autosomes | Drop | Sex chromosomes bring a different sampling design and are outside the autosomal vault. |
| Enhancer versus promoter | Drop | Broad annotation differences do not identify the process generating a projection. |
| First versus later introns | Change role | Use intron order as a prespecified sensitivity check for positional confounding. |
| Young versus old repeats | Drop | Preserve the existing ban because related copies mimic replication. |
| Gap scan A · Coding versus intergenic | Demote | Keep as a geometry check only and omit the endpoint comparison at gap 28, whose right neighbour requires gap 29 and span 33. |
| Gap scan B · Human regions | Drop | Searching 29 correlated gaps would spend the linked hold-out without a source-defined spacing prediction. |
| Gap scan C · Genome curves | Drop | A second descriptive atlas adds no independent test of mechanism. |
| PRIDICT 2.0 | Drop | The cited deposit is misidentified and the application is site-anchored. |
| VastDB microexons | Drop | Extremely short interiors leave little independent information for these masks. |
| circRNA IRES proteomics | Drop | The listed deposit lacks the required sequence corpus. |
| Z-DNA footprinting | Drop | Repeat-driven low-order structure dominates this proposed case. |
| Kinetoplast minicircles | Drop | Paralogous sequence and limited support weaken estimation of a reproducible direction. |

## 4. Gate-by-gate ruling

**Current constraint.** The [audit log](audit/AUDIT_LOG.md) records rc3 as uncleared. The [rc4 handoff](audit/HANDOFF_NEON_RC4_AND_SIGNATURES.md) authorises synthetic signature development only and explicitly withholds the real-data gate. The six simultaneous passes still bind until O.J.R. approves a replacement. Nothing here waives a steer, changes a threshold after a run or authorises a vault look.

| Gate | Verdict | One-line reason |
|---|---|---|
| Gate 0 · Release | Keep | Require full external re-verification of the cleared candidate, including the rc4 follow-ups, and retire the stale rc2 instruction in safari §1. |
| Gate 0 · Windows and provenance | Keep | Require verified orientation, annotation, unit grouping, disjoint splits and logging before any relevant real comparison. |
| CG1 · Background avoidance | Demote | Keep (a) *E. coli* order-two negative and order-three preservation as regression checks, drop (b) Phage K and (c) the archaeal screen from the signature gate. |
| CG2 · Uptake enrichment | Drop | Ranking two known *H. influenzae* words first cannot establish calibration or transfer. |
| CG3 · DNA and reporter | Change role | Demote (a) MAX versus explicit cycle zero to regression, retain upstream TGTA as a sanity check and replace (b)’s rank test with downstream vector reproducibility. |
| CG4 · NFIX spacer | Demote | Useful for mirrored offsets and gap indexing, with no reason to block reporter science on exact motif ranks. |
| CG5 · Trend and coding | Change role | Demote (a) RBFOX2 and the MAX trend substitute to trend diagnostics and (b) the coding null to a separately calibrated regression test. |
| CG6 · Empirical nulls | Change role | Retain (a) e5 (*P. falciparum*) as an optional composition stress test, demote (b) GP5d and require a target-matched false-transfer challenge. |
| Front 1 · Staphylophages | Drop | A win over contiguous motif tools on genomic avoidance would establish a different claim. |
| Front 2 · CAP-SELEX | Demote | Remove the direct-cooperativity language that still contradicts signature §5.3 on mixtures. |
| Front 3 · APARENT | Change role | Compare the complete frozen contrast against simpler transfers and decoys on identical units. |
| CTCF boundary | Demote | Retain any fair existing comparison in the supplement and never prescribe which method must win. |
| CS1 RNA pairing and CS5 splice claims | Drop | Keep the documented retractions and positional controls in the evidence record. |

### Rules to replace or retain

| Old rule | Verdict | Proposed action |
|---|---|---|
| Simultaneous CG1–CG6 pass freezes all defaults | Drop | Separate release regression failures, invalid signature inference and an honest negative biological answer. |
| G1 · Zero shuffled or random-split word hits | Change role | Assess null rates and uncertainty across independent replicates and include targets with genuine orthogonal structure. |
| G2 · Repeat and low-complexity masking | Keep | Apply to natural genomic comparisons and record how much eligible sequence and support remain. |
| G3 · Coding exclusion or codon shuffle | Change role | Exclude coding overlap for introns and confine codon shuffles to coding controls. |
| G4 · One window and duplicate control | Change role | Retain one capped contribution per gene by default, resampling an entire gene with both strands, paired intervals and nested sites when needed. |
| G5 · Landmark column permutation | Change role | Preserve positional marginals within class, freeze the resulting decoy directions and compare them with the real source on the same target. |
| All five incumbents on every front | Drop | Match baselines to the estimate being claimed and retain the fair settings and existing audit obligations for every comparison reported. |
| Promote significant words with matching sign | Drop | Freeze the contrast and biological prediction before the target test, allowing a prespecified reversal even without individual hits. |
| One omnibus p-value per attempted contrast | Change role | Count all candidate directions, masks, targets and endpoints, with separate budgets for omnibus and directional claims. |
| 50% split everywhere and one look per contrast | Change role | Retain source hashes and family separation, then freeze all linked tests together before one joint vault opening. |
| Append-only ledger and disclosure of nulls | Keep | Backfill the prior triplet, decoy and chromosome looks as exploratory and include stopped, failed and untested attempts. |
| Fixed 25/75 allocation and completing all waves before manuscript work | Drop | Replace the workload quota with claim-specific evidence requirements, subject to approval of the manuscript prerequisites. |

Preserve the adopted CG1(a) change, CG5(b) binomial design and Holm resolution floor. If CG5(b) remains mandatory, its tolerable excess, replicate count and inconclusive region still require approval **before** the one-time run. Any retained C5/C9 trend needs its covariate-preserving dinucleotide control under DMK-S20. The DMK-S1 waiver concerns weak degenerate-word naming only. False-positive control remains mandatory.

If the gap control survives, predeclare a revised denominator and criterion before running it. Retain the fifth-order Markov check, exclude the failed short-block shuffle from that application and respect the Corduroy boundary. The fixed-gap curve measures the strength of dependence. It discards the signed direction that transfer needs.

## 5. What is missing before the study can discriminate explanations

### A. A mutation prediction in the right coordinates

The largest scientific gap is the missing conversion from **substitution rates** to **expected standing sequence asymmetry**. A strand-polarised mutation catalogue and a centred word-frequency vector have different units and coordinates. A cosine between the two raw objects would be uninterpretable.

Name a germline resource, callable opportunities, ancestral-state rules, expression covariates and independent training genes. Estimate strand-specific changes relative to matched opportunities. Specify an externally justified mapping to expected changes in the same word tables, accounting for overlapping contexts and the background distribution. Project the resulting predicted change into the same centred, antisymmetric space as the reporter. A short-term change predicts a direction of change. Connecting it to present-day composition needs an explicit evolutionary assumption and sensitivity analysis. If that bridge fails, label the rival unresolved.

Freeze both directions before target evaluation. Compare their **paired** alignments on the same genes, with signs fixed in advance. Report the angle between the two predictors and the reporter component orthogonal to mutation. If they are nearly collinear, or source uncertainty overwhelms the unique component, the data cannot separate them. Predeclare an equivalence margin and require adequate precision before calling a tie. A nonsignificant difference alone proves nothing.

### B. A decoy panel capable of losing and winning

Use the [handoff’s B3 rule](audit/HANDOFF_NEON_RC4_AND_SIGNATURES.md). Freeze within-class permuted sources and unrelated assays separately, matched for mask, orientation, support and comparable reliability. Include same-subspace random directions as a weak reference. For triplet strand tests that space has 15 dimensions. KHSRP has already been seen. Upstream APARENT is a biological comparator. Neither supplies an unseen panel by itself.

Choose the ranking statistic, tail, eligibility, family sizes and pass rule before inspecting target results. Show each family’s rank separately as (1 + number at least as extreme)/(1 + N). Even beating all four comparators gives 1/5. A 0.05 rank threshold needs at least 19 comparators and 0.01 needs 99. Repeated seeds from one assay do not create independent assays. Curated ranks are descriptive unless exchangeability is justified. If adequate unrelated comparators cannot be assembled, cap the claim at projection and report why. Random directions cannot rescue a missing family.

This is the first feasibility decision. D1.1 alone cannot deliver a 0.05 unrelated-assay rank. Either specify a defensible descriptive challenge and validate its false-transfer rate under simulation, or budget for a larger independent panel. Do not choose the rule after seeing which option passes.

### C. A fair test of incremental information

A lower-order-only model has zero pure top-order component by construction. Comparing its projection after centring against a fitted top-order vector would hand Damask a trivial victory. Compare **on an observable both can predict**. For example, train on discovery units and compare held-out aggregate word-table log scores for the same lower-order model with and without a frozen direction and a discovery-fitted coefficient. Use the same nuisance information, unit weights and splits. Do not estimate the coefficient on the vault. Include a simple raw-frequency or Markov-residual direction as a geometric comparator.

For functional analysis compare pooled cleavage usage on the same eligible sites with and without the frozen score, alongside APARENT2 and PolyaID/PolyaStrength where feasible. Check overlap with model training data. Keep a baseline for mutation alone and one for mutation plus reporter. A well-estimated projection, evidence of specificity and improvement over a baseline are distinct results.

### D. A shared analysis contract

- **Source.** Predeclare usage cut-offs, downstream boundaries, count filters, scaffold or construct splits, primary triplets and the four-position replication panel. Freeze the raw vector, norm, support, unit covariance, reliability, coordinates, source decoys, code version and content hashes. A same-scaffold split supports a narrower claim than cross-scaffold replication.
- **Target.** Use one common coordinate system. For strand comparisons normalise the reproducible antisymmetric source component. Mirror asymmetric masks correctly. Reject coordinate mismatches and mark the whole mask untested when a cell falls below the validated floor. Report effective units, largest share, alignment and target-only uncertainty conditional on the source. Assess source variability separately.
- **Localisation.** Test the difference between plausible downstream and displaced intervals around matched candidate cores on the same genes. Compare proximal and distal UTR halves directly. Equal effects everywhere favour a general transcription-linked process. Estimate how much of the bulk asymmetry survives excluding those neighbourhoods.
- **Joint sampling.** A reused intergenic reference can induce apparent agreement between two contrast signatures. Resample the shared reference and targets jointly and repeat with disjoint references. Defer a large signature matrix until this works. A small predeclared comparison suffices.
- **Hold-outs.** Standalone intron work follows its own §6 split. Linked human work reserves chromosomes **6, 8, 10, 12, 14, 16, 18 and 19**, subject to the ledger. Keep 2, 4, 13 and 15 out of joint tuning because their assignments conflict. Never confirm prior pilot looks on 1–4, 17 or 20–22. Respect these boundaries across builds, variant studies and cleavage labels. Hold related families together. A second assay on the same genes adds a measurement while sharing the underlying loci.

## 6. Smallest programme that could carry a strong paper

**One calibrated method, one source replication, one contest between explanations, one locked confirmation.** Add the functional study only if the reporter survives. No second kingdom, model-generation survey or atlas is required.

1. **Validate the inference.** Complete the external release check and the authorised control gate before real work. In parallel, validate on synthetic data under [handoff B4](audit/HANDOFF_NEON_RC4_AND_SIGNATURES.md). Include exact zero projection with lower-order shifts or large orthogonal structure, aligned and reversed effects, duplicate and dominant units, sparse masks, multiple selection and unrelated sources on structured targets. Require the specified size and coverage bounds and failure of each deliberately flawed comparison. Stop on miscalibration. Simple label permutation destroys the broad null.
2. **Replicate the source.** Apply signature §7’s 0.7 antisymmetric reproducibility threshold and a prespecified minimum antisymmetric share. Report full and antisymmetric reliability for triplets and four-position masks. Stop the reporter branch on failure. A successful upstream result cannot repair a failed downstream source.
3. **Run the contest on discovery genes.** Test the negative reporter prediction against the mutation prediction, both mandatory decoy families and equally trained lower-order alternatives. Require the UTR-half and displaced-window checks before spending on GSE250342. A reliable mutation explanation that matches or beats the reporter becomes the lead. Indistinguishable predictors or inadequate precision warrant an unresolved result.
4. **Only for a surviving reporter, test function.** Verify GSE250342 sample identity, orientation, build, site resolution, replicate structure, internal priming and effective site count. Include covered unused candidates. Fix a meaningful effect and precision target, pool sites within prespecified strata and account for genes and experimental replicates. Stop if underpowered. A site-use association alone cannot establish a perturbation-specific response or evolutionary selection.
5. **Confirm once.** Before opening the vault, freeze the selected branch, all eligible tests and signs, effect floors, uncertainty, decoys, comparator fits, exclusions and outcome interpretations. Preserve Holm family level 0.01 for confirmation. For resampling p-values using the plus-one rule, require $B\geq\lceil m/\alpha\rceil-1$ and budget more for precision. Keep omnibus inference separately funded. Publish all attempted branches.

If mutation wins, the paper can show a replicated mutation-linked signature and why an attractive reporter interpretation failed. If neither explanation is specific, publish a narrower methods result only if the new inference and its failure modes are independently convincing. No replacement safari after seeing the vault.

## 7. Decisions reserved for O.J.R.

The four decisions in [signature §9](SIGNATURE_TRANSFER_PLAN.md) already stand. Signatures lead, decoys are mandatory, the gate amendments are accepted and mutation is co-primary. The following choices remain.

| Decision | Recommendation |
|---|---|
| Which requirements still block the paper? | Approve replacing the simultaneous six-gate veto, three-front benchmark and wave-completion rule in the safari, [implementation plan](IMPLEMENTATION_PLAN.md) and [M0 record](../manuscript/M0_RESCOPE.md). Keep release clearance and audit obligations. |
| What counts as source replication? | Require a second downstream scaffold for generality, allow a clearly labelled single-scaffold paper otherwise, and freeze the minimum usable antisymmetric share and order hierarchy. |
| What evidence earns “transfer”? | Approve panel membership, effective family sizes, signed ranking and thresholds, minimum effect, precision and multiplicity budgets before target work. Reject an underpowered decoy claim. |
| Which mutation comparison is defensible? | Select a documented germline resource and opportunity model, approve the mapping and equivalence margin, and accept an unresolved outcome if mechanisms are inseparable. |
| What gets priority access to the human hold-out? | Reserve the shared eight chromosomes for this study and prohibit other projects in the safari from using them to tune linked analyses. |
| How much additional work is justified? | Fund the functional study only on the surviving reporter branch, leave M7 optional and keep dt4dds as a separate future project. Preserve WEFT and Corduroy boundaries. |

**Bottom line.** Fund the two things the old safari barely budgets for — a defensible mutation prediction and credible unrelated-assay controls. Without them, more datasets would make the original ambiguity more precise.
