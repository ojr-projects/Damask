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
damask within promoters.fa --mode C7_strand --orders 3,4 --out-dir out_c7
damask within promoters.fa --mode C6_bins --n-bins 4 --orders 3,4 --out-dir out_c6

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
- **Dispersed repeats & duplicated regions (`DMK-D9`):** Unmasked dispersed repeats and duplicated sequence copies are treated as real sequence signal. Use `--dedup` (exact deduplication), RepeatMasker / `--lowercase mask`, or `damask windows` (`--per-gene 1`, repeat drop) when repeat-family signal is undesired.
- **Short corpora (`DMK-S3`):** Default `block_size=50_000` auto-scales down using the Kish effective block count $B_{\text{eff}} = 1/\sum w_b^2$ (targeting ~30 blocks, floor `>= max(500, 8*span)` bp) so uneven contig mixes retain power. When $B_{\text{eff}} < 4$, `scan_background` fails closed (`NaN` p-values, `UserWarning`, `calibration_applied="insufficient_blocks"`).
- **`E1` excluded from calibrated `scan_background` (`DMK-S4`):** `E1` exact 1D fibre tests are uncalibrated on overlapping/correlated or palindromic sequences and raise `ValueError` in `scan_background()` and calibrated `damask background`. Use `E2`/`E3`/`E4`, or pass `--explore` / call `damask.fibre` for diagnostic inspection.
- **GC stratification at `r = 2` and `r = 3` (`P4-B4`, `DMK-S5`, `DMK-S26`):** Under GC-stratified background scans (`gc_window_bp=1_000` default; raises `E. coli` `max_span=12` runtime from ~15.3 s to ~29.2 s relative to 5 kb windows, `DMK-D14`) with `min_effect_delta0 = 0`, `r = 2` masks are reported as descriptive (`p_value = NaN`, regime `"untested"`). On genomes with sub-window GC islands at `r = 3`, set `min_effect_delta0 > 0` (e.g. `0.02`) or reduce `gc_window_bp`. When sparse GC strata are dropped, Damask emits a warning reporting the dropped count and retained sequence share; below ~4 kb (`r = 4`), mask p-values can reach up to ~16%.
- **`r = 2` contrasts descriptive by default; `C5` base-shuffle centering & dinucleotide limit (`DMK-S5`, `DMK-S20`, `DMK-S24`):** `scan_contrast` / `permutation_max_t_c1` and `scan_trend` / `permutation_trend_c5` exclude `r = 2` masks (`NaN` + warning) because between-sequence base-composition variance causes Simpson's-paradox inflation even after GC stratification. Opt in with `allow_r2_inference=True` / `--allow-r2` only alongside a `generate_within_seq_base_shuffle_surrogate` control. At `r >= 3`, `permutation_trend_c5` subtracts each sequence's exact analytic within-sequence base-shuffle expectation before projecting through the stratum Fisher operator. Neighbouring-base (dinucleotide) shifts still leak at `r = 3` (`DMK-S20`, `DMK-S24`): the `8.5%` rate (`134/1600` masks, `140/1600` words vs `76/1600` and `78/1600` random) was measured on a small corpus and grows with size to **`729/1000` masks and `914/1000` words** at `1,000 × 500 nt` under full CpG depletion (`8/100` under a moderate shift at that size; `r = 4` did not leak). Absence from *one* dinucleotide-shuffled control does not clear a hit; compare against **many** shuffles generated by `damask.surrogates.generate_dinucleotide_shuffle(corpus, seed=...)` keeping each sequence's covariate. Mask p-values also run at ~10% when the covariate is strongly skewed and composition follows it.
- **Small skewed corpora (`DMK-S11`), `E3` pseudocount (`DMK-S12`), & additional known limits (`DMK-S27`, `DMK-S29`):** Small, heavily skewed corpora (`n ~ 40`) can show slightly elevated false-positive rates (~7% vs nominal 5%). Under `E3` with GC stratification, the per-stratum `0.5` pseudocount can produce substantial bias on short, near-deterministic chains (measured **`82/200` false positives** in the external audit). Both-strand `E2` requires strand-symmetric sequence. At `r = 4`, false word calls reach `8–10%` when a quarter to half of the sequence is tandem repeat (`83`, `89`, and `103` of `1,000`). `C1` at `r = 4` inflates when one class has strongly skewed purine content (`236/600` masks). Pooling corpora that are **mixtures** of differing neighbour-base composition regimes creates genuine top-order structure even when every individual sequence is first-order Markov; this is a property of the data (affecting ordinary group contrasts `C1` as well as signature projections), not a flaw in the test.
- **Short sequences with unequal class dispersion (`P4R-3`):** When a contrast triggers `behrens_fisher_flag` (or when a post-peel residual test cannot be run on a mask with `f_peel_star_1 < 0.50`, `DMK-D14`), `classify_mask_regime` fails closed to `("uncalibrated", "none")`.
- **Within-sequence `C6_bins` / `C7_strand` (`DMK-S6`, `DMK-S22`, `DMK-S25`):** Requires oriented `strand_mode="single"` sequences. `r = 2` masks are excluded by default (`NaN` + warning) because between-sequence base-composition variation inflates the `r = 2` null; opt in with `allow_r2_inference=True` / `--allow-r2` only alongside a within-sequence base-shuffled control. Rademacher wild bootstrap flips uncentered raw sequence/block influence scores with relative tie tolerance (`1e-9`) and fails closed (`NaN` + warning) when $2^{-(n-1)} > \alpha$ (fewer than 6 sequence/block units at $\alpha = 0.05$). When 1–2 sequences dominate (effective unit count `< 4` or max share `> 0.50`), Damask emits a warning because power is reduced and a long repeat in a dominant sequence can inflate mask calls (`124/1000`–`222/1000`). In `C7_strand`, `word_obs_t` is signed: `+t` indicates forward-strand enrichment and `-t` indicates reverse-complement enrichment.
- **`lsgkm` two-sample baseline (`P4R-4`, `DMK-S9`, `DMK-S13`):** In `dedup_mode="auto"`, sequences with `min_seq_len <= 25 bp` (including 20-nt SELEX libraries) use canonical exact deduplication only; longer sequences use k-mer Jaccard clustering (`>= 0.20`), which does not catch families with `>= ~5%` divergence—pass `cluster_ids=...` directly when family/gene/chrom IDs are known. Drops `> 50%` raise `ValueError` unless `allow_high_drop=True`.
- **2-fold degenerate tie-peeling, group annotations & lower-order equivalence (`DMK-S1` [waived for weak pairs], `DMK-S17`, `DMK-S18`, `DMK-S23`):** Collinear and balanced 2-vs-2 lines are grouped under one `alias_group` when all four members individually depart from expectation (`|z_mod| >= 1.50`, and under jackknife `|z_jk| >= 1.50` with matching signs) and the 2-vs-2 contrast beats both the strongest single word and the strongest 1-vs-1 pair contrast by `1.05x`. Exact collinear pairs (`T2a_aliased` / `T2b_aliased`) share one conservative p-value (the **larger** of the pair's two p-values; `DMK-S23`). For balanced 2-vs-2 groups (`T2a_alias_group` / `T2b_alias_group`), per-word `z_score`, `p_value`, `p_adj`, and `rejected` are never overwritten or propagated: `rejected` strictly follows each word's own `p_adj <= alpha_word`, and `alias_group_rejected` is `True` for every member of a group in which at least one member is rejected on its own `p_adj` (`False` outside 2-vs-2 groups); `alias_group_z` and `alias_group_p` are descriptive only (no family-wise adjustment), exported alongside `unpeeled_delta_hat` and `unpeeled_z_score`. **Interpretation:** at least one rejected word means this mask departs from its lower-order expectation. Rejected words, and members of a rejected group, are leads, not identified motifs. Multi-degenerate motifs (`TWW`: `119/200` runs) or 3-of-4-letter sets (`TAG`/`TCG`/`TGG`: `98/100` runs) remain statistically indistinguishable from their complement words. Measured naming limits under the own-`p_adj` rule (`sandbox/eval_dmk_s1_naming_table.py`, 400 runs/row, 100 × 2 kb, default `scan_background`, `E2`, seed base `84000`; "wrong words only" = run rejects something, none planted):

  | Planted (per word, per seq) | Any rejection | Wrong words only (95% CP CI) |
  |---|---:|---:|
  | `TAG`+`TCG` (3) | 183/400 | 104/400 `[0.218, 0.306]` |
  | `TAG`+`TCG` (4) | 293/400 | 82/400 `[0.166, 0.248]` |
  | `CACG`+`CATG` (3) | 275/400 | 159/400 `[0.349, 0.447]` |
  | `CACG`+`CATG` (4) | 381/400 | 112/400 `[0.237, 0.327]` |
  | `TAG`+`TCG` (6) | 397/400 | 24/400 `[0.039, 0.088]` |
  | `CACG`+`CATG` (6) | 400/400 | 7/400 `[0.007, 0.036]` |
  | `TAG`+`TCG` (8) | 400/400 | 2/400 `[0.001, 0.018]` |
  | `CACG`+`CATG` (8) | 400/400 | 1/400 `[0.000, 0.014]` |
  | `TAG` alone (4) | 346/400 | 10/400 `[0.012, 0.045]` |
  | `CACG` alone (4) | 388/400 | 4/400 `[0.003, 0.025]` |
- **CLI contrast diagnostic column (`DMK-S19`):** `contrasts.{tsv,parquet,json}` exports the uncalibrated asymptotic Rung-3 p-value as `rung3_p_nominal`; use `p_adj` for calibrated FWER inference.
- **`C8` (multi-genome meta-analysis):** Deferred post-Phase 4B.
- **External data:** Never modify raw datasets in place; all validation and benchmark scripts read external corpora read-only.

## Signature Mode (`signature` & `project`, branch `signature-mode`)

Freeze pure top-order interaction signatures ($v = P_r(\log p_X - \log p_Y)$ for contrasts, $P_r(\log p_{\mathrm{fwd}} - \log p_{\mathrm{rc}})$ for strand, or $P_r\log p_X$ for single-corpus state) with schema `damask.signature.v2`, delete-one jackknife covariance, effective unit df, descriptive split-half reproducibility, independent-replicate `reproducibility_cosine` (one-sided 95% lower confidence limit), strict no-pseudocount support flags (`min_cell_count=15`), SHA-256 content hashes, and source-derived decoy panels (`n_decoys=99` default):

```bash
# Freeze a contrast signature (grouping sequences by unit ID such as gene or construct)
damask signature src.fa --name my_sig --kind contrast --labels labels.tsv \
  --units units.tsv --masks '0,1,2;0,1,3' --strand single --aligned \
  --n-decoys 99 --out my_sig.sig.json

# Project frozen signature(s) onto a target corpus (short-window dinucleotide-shuffle corrected)
damask project target.fa --signature my_sig.sig.json --unrelated other1.sig.json \
  --unrelated other2.sig.json --target-kind strand --units target_units.tsv \
  --strand single --composition-window-bp 100 --n-composition-shuffles 5 \
  --n-random-decoys 1000 --out proj.json
```

Key guardrails and known limits (`DMK-S29`–`DMK-S38`):
- **Primary output (`theta_excess`, `DMK-S29`):** `project` reports `theta_raw`, `theta_composition` (averaged over `n_composition_shuffles` dinucleotide shuffles inside `composition_window_bp`-nt windows), and **`theta_excess = theta_raw - theta_composition`** (primary, with paired unit delete-one jackknife CI and Holm-adjusted `p_adj`). Lower-order cancellation holds for one **homogeneous** corpus, not for mixtures of differing neighbour-base composition (`DMK-S35`). Composition shifts *inside* a single window are not removed, and the correction costs power. Strand designs are substantially safer than two-group contrasts.
- **No `transfer_claim_supported` Boolean (`DMK-S30`):** `project` reports evidence only (`theta_excess`, CI, `p_adj`, `alignment_cos`, `direction` in `{"aligned", "reversed", "zero", "untested"}`, and unpooled decoy ranks with `N`). Decoy ranks are **not** adjusted across signatures or masks, and separate `project` calls are **not** adjusted together (`DMK-S37`). Whether a transfer is supported is decided by a pre-specified rule in the frozen analysis plan for one primary source, target, and mask.
- **Decoy checks (`DMK-S32`):** Duplicate `unrelated_decoys` (by content hash, input hash, or vector) and decoys sharing a source `input_hash`/`content_hash` are refused. Optional `required_n_permuted_decoys` / `required_n_unrelated_decoys` (e.g., `19` or `99`) refuse ranking if fewer decoys survive. Warnings fire when decoys are less reproducible than the source.
- **Shared units & independent reproducibility (`DMK-S31`, `DMK-S33`):** Units shared across both contrast classes are deleted together (partial overlap is refused). Use `damask.signature.reproducibility_cosine(sig_a, sig_b)` on two **independent** signatures for a one-sided 95% lower confidence limit on cosine similarity (overall and antisymmetric).
- **Additional limits (`DMK-S36`, `DMK-S37`):** Confidence intervals reflect target sampling uncertainty only (`w` is fixed). `cos(w, u_excess)` is shrunk towards zero by target noise. Any cell below `min_cell_count` (or zero in a delete-one replicate) in raw or any shuffle marks the entire mask `untested` with no pseudocounts. Identical units return `untested: zero_unit_variance`. Rare long repeats with unbalanced classes can inflate false calls (`149/1000` at 30 vs 200 units); power is low near `max_unit_share`.

## Running Tests

```bash
OMP_NUM_THREADS=4 pytest -q tests
OMP_NUM_THREADS=1 pytest -q tests
```
