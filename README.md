# Damask

**Damask** is a statistical testing framework for **sparse (gapped) $k$-mers** on unanchored biological sequence corpora. Every test is formulated as a maximum-entropy / I-projection problem: project a prior $q$ onto the set of distributions matching all $(r-1)$-order sub-mask margins of a mask $S$, then test top-order residual structure (background tests `E2`–`E4` with exact Markov order $m = \min(r-1, \mathrm{span}-2)$ under `E3`, calibration and multiplicity control, contrast contexts `C1`–`C10` where a corpus label is an extra lattice coordinate, and mask-level quantitative decomposition with simplified `concentrated` / `diffuse` / `untested` labels). `E1` exact 1D fibre testing is retained only as an uncalibrated diagnostic under `explore()` / `damask.fibre`.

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

- **Exact `E3` Markov order (`DMK-D8`):** Under `explainer="E3"`, the prior $q_S$ uses a contiguous Markov chain of order $m = \min(r - 1, \mathrm{span}(S) - 2)$ (mixture-aware in `strand_mode="both"`).
- **Dispersed repeats & duplicated regions (`DMK-D8`):** Unmasked dispersed repeats and duplicated sequence copies are treated as real sequence signal. Use `--dedup` (exact deduplication), RepeatMasker / `--lowercase mask`, or `damask windows` (`--per-gene 1`, repeat drop) when repeat-family signal is undesired.
- **Short corpora (`DMK-S3`):** Default `block_size=50_000` auto-scales down on short corpora (targeting ~30 blocks, floor `>= max(500, 8*span)` bp). When fewer than 4 blocks remain, `scan_background` fails closed (`NaN` p-values, `UserWarning`, `calibration_applied="insufficient_blocks"`).
- **`E1` excluded from calibrated `scan_background` (`DMK-S4`):** `E1` exact 1D fibre tests are uncalibrated on overlapping/correlated or palindromic sequences and raise `ValueError` in `scan_background()` and calibrated `damask background`. Use `E2`/`E3`/`E4`, or pass `--explore` / call `damask.fibre` for diagnostic inspection.
- **GC stratification at `r = 2` and `r = 3` (`P4-B4`, `DMK-S5`):** Under GC-stratified background scans (`gc_window_bp=1_000` default) with `min_effect_delta0 = 0`, `r = 2` masks are reported as descriptive (`p_value = NaN`, regime `"untested"`). On genomes with sub-window GC islands at `r = 3`, set `min_effect_delta0 > 0` (e.g. `0.02`) or reduce `gc_window_bp`.
- **`r = 2` contrasts descriptive by default (`DMK-S5`):** `scan_contrast` / `permutation_max_t_c1` and `scan_trend` / `permutation_trend_c5` exclude `r = 2` masks (`NaN` + warning) because between-sequence base-composition variance causes Simpson's-paradox inflation even after GC stratification. Opt in with `allow_r2_inference=True` / `--allow-r2` only alongside a `generate_within_seq_base_shuffle_surrogate` control.
- **Small skewed corpora (`DMK-S11`) & `E3` per-stratum pseudocount (`DMK-S12`):** Small, heavily skewed corpora (`n ~ 40`) can show slightly elevated false-positive rates (~7% vs nominal 5%). Under `E3` with GC stratification, the per-stratum `0.5` pseudocount introduces a small smoothing bias on very sparse strata.
- **Short sequences with unequal class dispersion (`P4R-3`):** When a contrast triggers `behrens_fisher_flag`, `classify_mask_regime` fails closed to `("uncalibrated", "none")`.
- **Within-sequence `C6_bins` / `C7_strand` (`DMK-S6`):** Requires oriented `strand_mode="single"` sequences. Rademacher wild bootstrap flips uncentered raw sequence/block influence scores. In `C7_strand`, `word_obs_t` is signed: `+t` indicates forward-strand enrichment and `-t` indicates reverse-complement enrichment.
- **`lsgkm` two-sample baseline (`P4R-4`, `DMK-S9`, `DMK-S13`):** In `dedup_mode="auto"`, sequences with `min_seq_len <= 25 bp` (including 20-nt SELEX libraries) use canonical exact deduplication only; longer sequences use k-mer Jaccard clustering (`>= 0.20`), which does not catch families with `>= ~5%` divergence—pass `cluster_ids=...` directly when family/gene/chrom IDs are known. Drops `> 50%` raise `ValueError` unless `allow_high_drop=True`.
- **2-fold degenerate tie-peeling (`DMK-S1`):** Collinear and symmetric 2-vs-2 lines are grouped under one `alias_group` with finite pre-peel estimates and a single shared p-value; `unpeeled_delta_hat` and `unpeeled_z_score` are exported for every word.
- **`C8` (multi-genome meta-analysis):** Deferred post-Phase 4B.
- **External data:** Never modify raw datasets in place; all validation and benchmark scripts read external corpora read-only.

## Running Tests

```bash
OMP_NUM_THREADS=4 pytest -q tests
OMP_NUM_THREADS=1 pytest -q tests
```
