# Damask data-set proposal: Opus 5.6 edition

Companion to [`DATASET_DISCOVERY_ARCHIVE.md`](DATASET_DISCOVERY_ARCHIVE.md). Written 23 December 2026.

## 1. Summary

1. **Run APARENT first as the main positive control.** Its inserts are random sequence, which avoids the homology and coding problems that sink many other sets, and a pilot recovered the known signal.
2. **Make the annotation safari a named part of the plan.** It is cheap: about 25-40 minutes on one core for 30 human contrasts with controls.
3. **Best lead: strand asymmetry in human introns beyond two-letter words.** Two agents found it independently. It is a lead, not a finding, and strand asymmetry itself is already known.
4. **Most humble contrasts were dull**, and that is useful: they set the baseline and are logged.
5. **Still missing:** nothing here shows Damask finding a true signal that another tool misses. No incumbent was run on any pilot.

### What this review does and does not cover

| Part of the request | Status |
|---|---|
| Category 1, RNA (`D1.1`-`D1.8`) | Reviewed |
| First-principles ideas | Done |
| Annotation safaris, human and non-human | Done, with pilots |
| Category 2 (`D2.1`-`D2.7`) and `D4.1` | `STATUS: SAFETY_FILTER_SKIPPED` |
| Category 3 (`D3.1`-`D3.8`) | `STATUS: SAFETY_FILTER_SKIPPED` |
| Category 4 (`D4.2`-`D4.8`) | `STATUS: SAFETY_FILTER_SKIPPED` |
| Category 5 (`D5.1`-`D5.8`) and runner-ups | `STATUS: SAFETY_FILTER_SKIPPED` |
| Balance of controls and novelty; missing data types | `STATUS: SAFETY_FILTER_SKIPPED` |

The skipped parts are **not reviewed**: 31 of 39 entries are neither kept nor knocked out here. They were handed to a different model ([prompt](DATASET_TRIAGE_CARBON_SWARM_PROMPT.md)), whose verdicts are in [`DATASET_TRIAGE_CARBON_SWARM_REPORT.md`](DATASET_TRIAGE_CARBON_SWARM_REPORT.md). That report was not read or checked for this proposal.

**Evidence level:** results below come from one agent each unless stated, and the coordinator has not re-run them. Pilots used the release `v0.1.0-rc1`, whose known faults are in the [external audit](audit/FEATURE_COMPLETE_EXTERNAL_AUDIT.md).

## 2. Category 1 verdicts

| Entry | Verdict | Role | Reason |
|---|---|---|---|
| `D1.4` APARENT | **Keep, run first** | Positive control, then novelty | Random inserts; known answer recovered |
| `GSE106677`, zebrafish 3' UTR stability | **Keep** (promoted; mentioned only in passing in the archive) | Positive control | Published stabilising word UUAG |
| `D1.1` RBNS | Keep, simplified | Sanity check | Answers are plain motifs that other tools find |
| `D1.2` GLORI m6A | Keep, simplified | Novelty | Compare high with low within called sites only |
| `D1.6` Fast-UTR | Park | - | Matched pairs would rediscover the designed mutations |
| `D1.3` Rfam | Knock out | - | Conserved cores swamp everything (710 of 1,344 tests reject) |
| `D1.5` ADAR editing | Knock out | - | Published rules are long-range and independent of sequence |
| `D1.7` Frameshifting | Knock out | - | Only about 15 independent parent sequences |
| `D1.8` IRES | Knock out | - | Cryptic promoter and splicing artefacts |

**APARENT pilot.** `TGTA`, the known UGUA element, ranked first of 1,024 four-letter tests (z = 23.5) and first in both random halves. The column-permuted control gave no hits. A smaller second library repeated only the three-letter version. Plain four-letter counting also ranks `TGTA` first, so this shows accuracy, not advantage. The downstream window has unexplained hits (`TGG` up, `TGT` down) that have not been replicated.

**Zebrafish pilot.** `TAG` was the top three-letter hit, depleted in unstable inserts. The full `TTAG` was not significant.

**Archive facts to correct**

| Entry | Correction |
|---|---|
| APARENT | Variants are 186 nt, not 205. In the TOMM5 libraries only one or two 20-nt windows are random, so spans of 15-45 cannot be tested there |
| GLORI | The files opened list called sites only, so the "unmethylated" class is absent; siMETTL3 is a weak control |
| RBNS | Inputs have separate accessions; FUS, TAF15 and KHSRP reads are 20 nt, so spans to 24 are impossible |
| REDIportal | Direct link is dead; `/download/TABLE1_hg38_v3.txt.gz` works |
| Frameshifting | `fsdf.csv` and `fsvarsdf.csv` are not in the repository |
| IRES | GEO holds no processed table |
| Fast-UTR | 13,321 of the 41,288 rows are reference sequences; 9,620 have a decay value |

## 3. The safari

**House rules**
- Log every contrast, including the dull ones.
- Check every hit on another chromosome or species.
- Run shuffled bases and a random split alongside.
- Take one window per gene. Both pilots took several, so their counts are likely optimistic. The [input plan](ANNOTATION_INPUT_PLAN.md) has the measurements.

### 3.1 Human genome: 26 contrasts

Discovery on chr20 and chr22, held out on chr17 and chr21. "Replicated" means significant in both with the same sign.

| Contrast | Calls | Replicated | Reading |
|---|---|---|---|
| Coding sequence v 3' UTR | 49 | 39 | Positive control: stop codon `TAG` depleted |
| Distal enhancer v its neighbour | 183 | 120 | Expected `GTCA` and `GGA`; `ACA`, `ACC`, `GCA` unexplained |
| Conserved v neighbouring non-coding | 61 | 41 | Known patterns |
| GC-rich v GC-poor regions | 10 | 5 | Shrinks without functional DNA |
| Intron v intergenic | 12 | 5 | Tiny effects |
| X v autosome | 6 | 4 | Tiny |
| Enhancer v promoter | 6 | 2 | CpG context |
| Early v late replicating | 2 | 1 | Gone after matching |
| Repeat families, young v old | 331-4,783 | 142-4,669 | **Artefact:** copies are related |

**Nothing replicated for:** first v later introns, long v short genes, either end of introns, 3' UTR v intron, near v far intergenic, deep v near-exon intron, upstream v downstream, Alu flanks. Several others were too small to judge. With 30,000 windows per class the smallest effect detected was 0.064, so "dull" means "nothing large".

### 3.2 Other genomes: 27 species

| Contrast | Reading |
|---|---|
| Genes v their own synonymous-codon shuffle | **Follow.** Strong and replicated |
| Introns v intergenic in fly, worm and Arabidopsis | Mild, partly replicated |
| Worm chromosome arms v centres | Weak |
| Plasmid v chromosome, leading v lagging, essential v dispensable | Mostly codon usage |
| X v autosome, mobile genes, gene thirds, 5' flanks, origin v terminus | Dull |

Controls behaved: 6 of 116 shuffled scans and 2 of 106 random splits gave any hit.

### 3.3 Leads worth following

**1. Introns differ between strands beyond two-letter words.**
- *Seen by:* two agents using different chromosomes and code. One used hg19 chr1-4, the other hg38 chr17 and chr20-22. The word lists have not been compared.
- *For:* 44 calls shared between discovery and held-out sets; all 37 words that could be signed agree in direction. Nothing in intergenic DNA, in gene flanks, or after dinucleotide shuffling. It persists more than 5 kb from exons and grows with testis expression.
- *Against:* effects are small. Strand asymmetry in introns is published, including for longer words (Zhang 2008). Testis and general expression are entangled. The strand test is unreliable when a few sequences dominate (`[DMK-S6]`), and intron lengths are very uneven, so it must be re-run with capped lengths.
- *Next:* a fresh chromosome with capped lengths, then variants to separate mutation from selection on splicing.

**2. Avoided restriction-type sites, as a positive control.**
- *Sulfolobus acidocaldarius* avoids `GGCC`, the site of its own enzyme SuaI. `GATC` in genes is at 0.24 and 0.17 of expected in two haloarchaea.
- *Next:* test every avoided word against the REBASE database, with the rule fixed first. Read groups of words: avoiding `GATC` makes `CATC` and `GATT` look enriched.

**3. `TA...T` is rare inside genes in about 8 of 19 prokaryotes.**
- A direct count agrees, in three species and all three codon frames. None of the six eukaryotes shows it.
- GC content is the main confounder. **Literature check: `STATUS: SAFETY_FILTER_SKIPPED`**, so it must not be called new.

### 3.4 Gap scan: does dependence reach further than the pilots looked?

**Why.** The human pilots tested patterns up to 7 letters wide and the non-human contrasts up to 8. Damask allows 32, but testing every four-letter shape at that width means 4,495 shapes. A gap scan keeps two pairs of adjacent letters fixed and changes only the gap between them (`NN`, 0 to 28 letters, `NN`): 29 shapes.

**It runs today** by passing the shapes as `masks=` with `max_span=32`. *E. coli* took 3.3 seconds on four threads with `v0.1.0-rc1`.

**First look.** Dependence between the two pairs beyond what their smaller parts explain, in thousandths of a nat:

| Gap | *E. coli* | Human chr20, repeats removed | Human chr20, repeats only |
|---|---|---|---|
| 0 | 2.17 | 0.35 | 1.85 |
| 10 | 0.16 | 0.08 | 1.64 |
| 30 | 0.04 | 0.05 | 1.98 |
| 99 | 0.04 | 0.04 | 0.72 |
| 1,000 | 0.02 | 0.01 | 0.16 |

- *E. coli* falls close to its shuffled background (about 0.02) by a gap of 30. Damask's own scan shows more hits at gaps 10, 16, 19, 22, 25 and 28, which fits the three-letter codon rhythm.
- Human sequence without repeats fades smoothly, with no obvious peak. The shuffled control failed there (it read higher than the real sequence), so the size of the weak tail is unknown.
- Human repeats stay strong for hundreds of letters, most likely because they are copies of each other.

**Proposed runs**
1. *E. coli* genes against intergenic sequence. The codon rhythm should appear only in genes, which makes this a positive control.
2. Human introns, intergenic sequence and enhancers, repeats removed, one window per gene.
3. A few genomes from the atlas (idea 1), drawn as one curve per genome.

**Controls.** Mask repeats first, including short tandem repeats. Use a fifth-order Markov surrogate: it should lose long-gap structure while keeping short words. Compare each gap with its neighbours, so that a peak has to stand out from a smooth decline. Fix the gaps of interest before running.

**What it cannot see.** Damask needs a fixed distance. Hairpins with varying loops, or paired sites at varying distances, are blurred out at any width. A flat gap scan therefore does not mean that long-range dependence is absent. It also covers one shape, and an average can hide a few rare words.

**Scope note.** A peak near 10-11 letters could reflect the DNA helix turn. Nucleosome-phase tests are excluded from this project because of the sibling tool `Corduroy`, so such a peak should be reported but not pursued here without O.J.R.'s decision.

## 4. Ideas from first principles

| # | Question | Role | Effort |
|---|---|---|---|
| 1 | At what word length does each genome stop surprising us? | Novelty, atlas figure | M |
| 2 | Which annotation class has the most structure beyond its parts? | Novelty | M |
| 3 | Do introns remember which strand is transcribed? | Novelty (lead 1 above) | S-M |
| 4 | Codon-pair structure as a six-letter benchmark | Positive control | S |
| 5 | Which gapped words do shuffled and Markov backgrounds miss? | Method use | S |
| 6 | Do ageing transposons lose their longest structure first? | Novelty | M |
| 7 | Do machine-learning benchmark negatives give themselves away? | Method use | S |
| 8 | Which word lengths and gaps do DNA language models fail to write? | Method use | M-L |
| 9 | Which words are missing although all their parts are common? | Novelty | M |
| 10 | How far does an exon's influence reach into the intron? | Novelty | S-M |
| 11 | What changed between genome assemblies hg38 and T2T? | Method use | S-M |
| 12 | Same intron, two species, as matched pairs | Novelty | M |
| 13 | Are short introns built differently from long ones? | Novelty | S |
| 14 | Does DNA read backwards look different? | Novelty, whimsical | S |

- **Idea 4** already works as a toy. *E. coli* codon pairs carry 1.84 millibits at six letters, against 0.01 after a synonymous shuffle. Codon-pair bias is long known, which is why it is a good control.
- **Idea 5** already works as a toy too: a fifth-order Markov background misses nearly all the long-gap structure. It is the most directly useful to other people.
- **Idea 1** was reached separately by the non-human safari, which ran a version on 27 genomes. It could be the paper's memorable figure. It still needs error bars, and coding sequence separated out.
- **Idea 6** needs care: the human safari found that comparing repeat copies by age is an artefact unless relatedness is handled.

## 5. Suggested order

1. **Prove it works:** APARENT, codon pairs (idea 4), and avoided restriction sites. Fix the expected words and pass rules before each run.
2. **Show the others fairly:** run STREME, HOMER and plain counting on the same three. This is where an honest advantage would appear, or not.
3. **Build the genome-plus-annotation input** ([plan](ANNOTATION_INPUT_PLAN.md)).
4. **Chase lead 1** on a fresh chromosome, and draw the atlas figure (idea 1).
5. **Run the full safari menu and the gap scan** (section 3.4) with one window per gene, on a set of chromosomes kept back until then. chr17 and chr20-22 have now been looked at and cannot serve as confirmation.
6. **Merge the [Carbon swarm's report](DATASET_TRIAGE_CARBON_SWARM_REPORT.md)** for the 31 unreviewed entries and the balance question before fixing the final list.

Items 1, 2 and 4 depend on audit fixes: tied words (`[DMK-S1]`), calibrated tables (`[DMK-S2]`) and within-sequence tests (`[DMK-S6]`).

## 6. Limits

- Pilot targets and follow-ups were chosen after seeing data. Nothing was fixed in advance.
- There is no correction across the whole set of contrasts tried.
- Literature checks were shallow, and some papers could not be opened.
- Full agent reports, logs and scripts are in `scratch/dataset_triage_opus56/` on the audit machine (gitignored).
