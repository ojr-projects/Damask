# Damask

**Damask** is a statistical testing framework for **sparse (gapped) $k$-mers** on unanchored biological sequence corpora. Every test is formulated as a maximum-entropy / I-projection problem: project a prior $q$ onto the set of distributions matching all $(r-1)$-order sub-mask margins of a mask $S$, then test top-order residual structure (background tests `E1`–`E4`, calibration and multiplicity control, contrast contexts `C1`–`C10` where a corpus label is an extra lattice coordinate, and mask-level focal/hybrid/diffuse decomposition).

- **Specification:** [`source_data/sparse_kmer_lattice_tests_proposal.md`](source_data/sparse_kmer_lattice_tests_proposal.md)
- **Implementation Plan:** [`docs/IMPLEMENTATION_PLAN.md`](docs/IMPLEMENTATION_PLAN.md)
- **Validation Summary:** [`sandbox/VALIDATION_SUMMARY.md`](sandbox/VALIDATION_SUMMARY.md)
- **Case Studies (`CS1`–`CS5`):** [`sandbox/DIFFUSE_CASE_STUDIES_SUMMARY.md`](sandbox/DIFFUSE_CASE_STUDIES_SUMMARY.md)
- **Governance & Audit Logs:** [`docs/GOVERNANCE.md`](docs/GOVERNANCE.md), [`docs/REVIEW_LOG.md`](docs/REVIEW_LOG.md), [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md)

## Installation

Requires Python ≥ 3.10, `numpy`, and `scipy` (plus `cmake`, `ninja`, and `nanobind` to build the C++20/OpenMP `_core` acceleration extension, and `pyarrow` for Parquet export).

```bash
pip install -e ".[dev]"
```

Verify the compiled kernel:

```bash
damask info
# or: python -m damask info --json
```

## CLI Quick Start

All scan commands write `masks.<ext>`, `words.<ext>` (or `contrasts.<ext>` for `contrast`), optional `decomposition.<ext>`, and `summary.json` into `--out-dir` (`--format tsv|parquet|json`).

```bash
# Background scan (GC-stratified block jackknife + Holm FWER, E3 null)
damask background genome.fna --orders 2,3,4 --max-span 6 --explainer E3 --decompose --out-dir out_bg

# Binary contrast (C1, Westfall-Young max-T, auto GC-stratified)
damask contrast --fg fg.fa --bg bg.fa --orders 2,3,4 --max-span 6 --compute-rungs --decompose --out-dir out_c1

# Multi-class (C3) or matched-pair (C4) contrast
damask contrast --fasta seqs.fa --labels labels.tsv --strata pairs.tsv --out-dir out_c4

# Continuous covariate / ordered selection-round trend (C5 / C9)
damask trend seqs.fa --covariates scores.tsv --orders 2,3,4 --out-dir out_c5

# Within-sequence strand asymmetry (C7) or position-bin trend (C6)
damask within promoters.fa --mode C7_strand --orders 2,3 --out-dir out_c7
damask within promoters.fa --mode C6_bins --n-bins 4 --orders 2,3 --out-dir out_c6

# Matched surrogate sequences (local-block Markov, dinucleotide, or synonymous codon)
damask surrogate cds.fa --method markov --order 3 --block-bp 5000 --out cds_mk3.fa
damask surrogate cds.fa --method dinuc --out cds_dinuc.fa
damask surrogate cds.fa --method codon --preserve-junctions --out cds_codon_junc.fa
```

## Python API

```python
from damask import io, pipeline, surrogates
from damask.types import DecompositionConfig, ScanConfig

# Background scan (calibrated by default; use pipeline.explore for uncalibrated nominal output)
corp = io.load_corpus("genome.fna", strand_mode="both")
bg_res = pipeline.scan_background(
    corp,
    ScanConfig(max_span=6, orders=(2, 3, 4), explainer="E3", strand_mode="both"),
    decomposition=DecompositionConfig(min_effect_mask_delta0=0.0),
)

# Binary / K>=3 / matched-pair contrast (C1, C3, C4, C10)
ct_res = pipeline.scan_contrast(labeled_corp, n_perm=500, compute_rungs=True)

# Continuous covariate / ordered round trend (C5 / C9)
tr_res = pipeline.scan_trend(cov_corp, n_perm=500)

# Within-sequence position bins (C6) or strand contrast (C7)
wi_res = pipeline.scan_within_sequence(single_strand_corp, mode="C7_strand", n_boot=500)
```

## Statistical Defaults & Known Caveats

- **GC stratification at `r = 2` (`P4-B4`):** Under GC-stratified background scans with `min_effect_delta0 = 0`, `r = 2` masks are reported as descriptive (`p_value = NaN`, excluded from the FWER family) because unaligned isochore edges bias 5 kb windows. Pass `min_effect_delta0 > 0` to test `r = 2` against a minimum effect.
- **Short sequences with unequal class dispersion (`P4R-3`):** When a contrast triggers `behrens_fisher_flag`, `classify_mask_regime` fails closed to `("uncalibrated", "none")`.
- **Within-sequence `C6_bins`:** Requires oriented `strand_mode="single"` sequences and assumes pooled-bin exchangeability; heterogeneous *between-sequence* GC variance across position bins can cause pooled Simpson's-paradox inflation, especially at `r = 2`.
- **`lsgkm` two-sample baseline (`P4R-4`):** Uses canonical exact deduplication plus $k$-mer Jaccard similarity clustering (`>= 0.20`, representative-anchored for large families) for sequences `>= 15 bp`. Ultra-short windows (`< 15 bp`) fall back to exact canonical deduplication only (emitting a `UserWarning` and recording `clustering_mode="exact_short_seq"`) because similarity chaining percolates on short motif spaces.
- **`C8` (multi-genome meta-analysis):** Deferred post-Phase 4B.
- **External data:** Never modify raw datasets in place; all validation and benchmark scripts read external corpora read-only.

## Running Tests

```bash
OMP_NUM_THREADS=4 pytest -q tests
OMP_NUM_THREADS=1 pytest -q tests
```
