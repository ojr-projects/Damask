# Plan: give Damask a genome and an annotation file

> **Status:** proposed, not implemented. For the builder, as part of the next release candidate.
> **Why:** two independent safari agents each had to write this helper before they could run anything. It took most of their effort, and both named it as the main missing feature.

## 1. What the user should be able to do

```bash
damask windows genome.fa.gz genes.gff3.gz --a intron --b intergenic \
    --hold-out chr17,chr21 --out-dir introns_vs_intergenic/

damask contrast --fasta introns_vs_intergenic/discovery.fa \
    --labels introns_vs_intergenic/discovery.labels.tsv \
    --strata introns_vs_intergenic/discovery.strata.tsv --out-dir results/
```

One new command turns a genome plus annotation into clean, matched, labelled windows. The existing scans then run unchanged. The same step is available in Python as `windows_from_annotation(...)`, returning a `Corpus`.

**Principle: no new statistics in the first version.** The new code only prepares sequences. That keeps the audited scan code untouched.

## 2. The decision that matters: one window per gene

Windows cut from the same gene are not independent, and `scan_contrast` permutes them as if they were. Measured on a true null (400 genes in random classes, 10 windows of 200 nt each, r=3, default contrast with 199 permutations):

| Genes carrying their own repeated tract | All windows | One window per gene |
|---|---|---|
| none | 9/150 | 6/150 |
| 10% | **91/150** | 3/150 |
| 30% | **148/150** | 8/150 |

The design is deliberately harsh, because each affected gene has the tract in every window. The direction is clear all the same.

**Default: one window per gene (or per intergenic gap) in each class.** It needs no new code in the scan. The cost is power:

- The human safari could detect an effect of 0.064 with 30,000 windows per class, but missed 0.043.
- A human gene set gives roughly 20,000 windows, which is workable. A bacterium gives a few thousand, so only larger effects will show.

`--per-gene N` may raise the limit, with a printed warning. Permuting whole genes together would recover the lost power, but it changes the statistics, so it belongs in a later version with its own null tests.

## 3. First version

**Inputs**
- Genome: FASTA, plain or `.gz`, read one chromosome at a time.
- Annotation: GFF3, GTF or BED, plain or `.gz`.

**Classes**
- Any feature type or BED name present in the file.
- Six derived classes: `intron`, `first_intron`, `utr5`, `utr3`, `intergenic`, `upstream:N`.
- One transcript per gene: the longest coding one, otherwise the longest.

**Cleaning, in this order**
1. Drop any window where the two classes overlap.
2. Cut non-overlapping windows of equal length (default 200 nt) that lie wholly inside the feature.
3. Drop windows containing `N`, or soft-masked repeats (`--keep-repeats` turns the second rule off).
4. Orient to the gene's strand when both classes have one; otherwise treat the scan as two-stranded.
5. Keep one window per gene per class, chosen with the seed.
6. Drop near-copies: windows sharing any 20-mer on either strand.
7. Match the classes on GC and CpG count, and write the matching bins as strata.

**Outputs**
- FASTA, labels and strata, split into discovery and held-out sets by chromosome.
- `windows.tsv` with the source coordinates and gene of every window.
- `report.json` with the number of windows lost at each step. This is what tells a user that a contrast is too small.

**It must stop with a clear error when**
- chromosome names do not match between files (`chr1`, `1`, `NC_000001.11`);
- a requested class is absent, listing the classes that exist;
- a class ends with too few windows for the chosen word length.

## 4. Second version: make a safari honest by default

1. **`--controls`:** runs the same contrast with shuffled bases and with a random split of one class.
2. **`damask compare discovery/ held-out/`:** lists words called in both sets with the same sign.
3. **A run log:** every contrast is appended to one file, including those with no hits.
4. **Direction for strand asymmetry:** `contrasts.py:2293` stores only the absolute statistic, so `C7` cannot say which strand is enriched. Return the signed value.

Item 4 is a small fix and need not wait for the rest.

## 5. Later, if wanted
- Permuting whole genes together.
- Counting by codon position. Both safari agents were blocked on this.
- The interaction spectrum as a reported output.

## 6. Tests

| Test | Passes when |
|---|---|
| Coordinates | A hand-made genome returns exact expected windows from GFF3 (counted from 1) and BED (counted from 0), on both strands |
| Derived classes | Introns and UTRs match a hand-worked gene with two transcripts, on each strand |
| Oracle failure | The simulation in section 2 fails with all windows and stays near .05 with one per gene |
| Random split | One class split at random by gene gives family-wise error near .05 over at least 400 runs |
| Planted word | A word planted in one class is recovered with the right sign |
| Real data | CDS against 3' UTR on held-out human chromosomes shows `TAG` depleted in CDS |
| Memory | Peak memory is set by the largest chromosome, not the whole genome |

## 7. Order and ownership

1. Fix the results tables first (`[DMK-S1]`, `[DMK-S2]`, `[DMK-S8]` in the external audit). Otherwise a safari produces misnamed words quickly.
2. The window builder can be written in parallel. It touches one new module (`src/damask/regions.py`), one command in `cli.py`, and its tests.
3. Re-run a few safari contrasts through the new command before building section 4.

**Known limits to print in the help text**
- Prefer words of three letters or more. Two-letter contrasts are confounded by composition (`[DMK-S5]`).
- GC and CpG matching does not match everything. A shuffled-base control is still needed.
- Transposon copies are relatives of each other. Do not contrast repeat families this way.

Reference code: `safari_mic/safari.py` and `safari_euk/scripts/safari.py` in `scratch/dataset_triage_opus56/` (gitignored). Treat them as prototypes: both keep several windows per gene.
