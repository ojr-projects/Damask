# Damask Phase 5B Incumbent Benchmark Summary

*Generated programmatically from `sandbox/results/bench_incumbents.json` on 2026-12-22T17:07:52Z (`OMP_NUM_THREADS=4`, total runtime 295.23 s).*

**Overall status:** `PASS`

## Environment & Tool Availability

| Tool | Status | Version / Note |
|---|---|---|
| `STREME` | available | 5.5.9 (`/home/oliver/micromamba/envs/meme/bin/streme`) |
| `HOMER homer2` | available | v5.1 (micromamba env) (`/home/oliver/micromamba/envs/homer/bin/homer2`) |
| `lsgkm` | available | v0.1.1 (micromamba env) (`/home/oliver/micromamba/envs/gkm/bin`) |
| `R'MES` | not installed | Not installed locally; replaced by analytical Markov-2 Prum-Rodolphe-de Turckheim (1995) R'MES-style Gauss-Markov baseline. |
| `RSAT dyad-analysis` | not installed | Not installed locally. |
| `YMF` | not installed | Not installed locally. |

> **Exclusion note:** Corduroy nucleosome phase tests are excluded by design.

## B1 — Equal-frequency differential interaction (S9 synthetic contrast) (`PASS`, 19.73 s)

Matched `n=10` null + `n=10` planted (`delta=0.85` on mask `[0, 1, 3]`, word `ACG`, `40` seqs/group × `300` bp).

| Tool | Status | Null FWER | Planted Detection | Target `ACNG`/`ANCG` Rate | Mean Runtime (s) |
|---|---|---:|---:|---:|---:|
| `damask_c1` | `PASS` | 0.000 | 1.000 | 1.000 | 0.026 |
| `rung1_fisher_oracle` | `PASS` | 0.000 | 0.100 | 0.100 | 0.001 |
| `streme` | `PASS` | 1.000 | 1.000 | 0.700 | 0.505 |
| `homer2` | `PASS` | 1.000 | 1.000 | 0.300 | 0.032 |
| `lsgkm` | `PASS` | 0.000 | 1.000 | — | 0.420 |

- **STREME hold-out caveat:** hold-out fraction = 0.000; `test_pvalue <= 0.05` null FWER = 0.000, alt detection = 0.000. n=40 seqs/group disables STREME hold-out (test_pvalue=1.0); train_pvalue fires on global T-base composition difference in S9.
- Sample STREME alt top motifs: `['ATWAT', 'AGTGTAA', 'ATTACTA']`.
- Sample HOMER2 alt top motifs: `['TTTGTT', 'TATTTT', 'ATTTTT']`.
- `lsgkm` mean AUC: null = 0.528, alt = 1.000. Discriminates global T-base composition difference; cannot localize the gapped interaction.

## B2 — Composition-confounded pure nulls (Beta GC mismatch + real e5 P. falciparum) (`PASS`, 189.48 s)

### B2a: Synthetic GC mismatch (Beta(5,3) fg vs Beta(30,50) bg, `n=10` reps)

| Tool | Status | Null FPR (primary) | Secondary FPR | Mean Runtime (s) |
|---|---|---:|---:|---:|
| `damask_gc_stratified_c1` | `PASS` | 0.000 (0/10) | — | 0.011 |
| `kmer_chi2_oracle` | `PASS` | 1.000 (10/10) | — | 3.70e-04 |
| `streme` | `PASS` | train `p<=0.05`: 1.000 (10/10) | test `p<=0.05`: 0.000 (0/10) | 0.884 |
| `homer2` | `PASS` | `p<=0.05`: 1.000 (10/10) | `p<=1e-10`: 1.000 (10/10) | 0.041 |
| `lsgkm` | `PASS` | 1.000 (10/10) | mean AUC=0.886 | 0.713 |

### B2b: Real `e5` *P. falciparum* AT-rich null (`PASS`, `n=10` units, bg capped at `500` seqs)

| Tool | Status | Null FPR (primary) | Secondary Metric | Mean Runtime (s) |
|---|---|---:|---:|---:|
| `damask_gc_stratified_c1` | `PASS` | 0.100 (1/10) | — | 0.049 |
| `kmer_chi2_oracle` | `PASS` | 0.600 (6/10) | — | 9.40e-04 |
| `streme` | `PASS` | test `p<=0.05`: 0.100 (1/10) | test `E<=0.05`: 0.000 (0/10) | 2.343 |
| `homer2` | `PASS` | `p<=0.05`: 1.000 (10/10) | `p<=1e-10`: 0.000 (0/10) | 0.171 |
| `lsgkm` | `PASS` | 0.100 (1/10) | mean AUC=0.496 | 14.714 |

## B3 — Real focal motif contrasts (MAX HT-SELEX CACGTG + CTCF ChIP-seq) (`PASS`, 65.28 s)

### MAX_HT_SELEX_CACGTG (`PASS`, `4000/4000` seqs, len `20-20` bp)

| Tool | Status | Core Recovered | Top Hit / Summary | Runtime (s) |
|---|---|---|---|---:|
| `damask_c1` | `PASS` | yes | regime=`hybrid`, f1=0.632, rej=277, core=['CACG', 'ACGT'] | 1.18 |
| `streme` | `PASS` | yes | `CACGTGBTYNNCM` (w=13, test_E=5.50e-149) | 3.43 |
| `homer2` | `PASS` | yes | `CACGTG` (len=6, P=logP=-15612.5) | 0.14 |
| `lsgkm` | `PASS` | — | AUC=0.578, p=0.042, cl=613/614, dropped=6491 | 2.12 |

### CTCF_ChIP_fg_vs_bg1x (`PASS`, `2000/2000` seqs, len `201-201` bp)

| Tool | Status | Core Recovered | Top Hit / Summary | Runtime (s) |
|---|---|---|---|---:|
| `damask_c1` | `PASS` | yes | regime=`diffuse`, f1=0.153, rej=303, core=['GCTA'] | 1.03 |
| `streme` | `PASS` | yes | `RGYGCCCYCTRSTGGCCRN` (w=19, test_E=1.30e-65, compat=18/19) | 19.88 |
| `homer2` | `PASS` | yes | `CCACCAGGGGGC` (len=12, P=logP=-4681.8, compat=12/19) | 15.30 |
| `lsgkm` | `PASS` | — | AUC=0.924, p=1.74e-229, cl=1938/1939, dropped=0 | 21.81 |

## B4 — Real diffuse & regulatory grammar (CS1 5' UTR MPRA + CS2 Vaishnav yeast promoters) (`PASS`, 19.55 s)

### CS1_human_5utr_mpra_deciles (`1500/1500` seqs, len `50-50` bp)

| Tool | Status | Key Output | Runtime (s) |
|---|---|---|---:|
| `damask_c1` | `PASS` | rej=17, regimes=`{'hybrid': 4, 'diffuse': 1, 'null': 9}` | 0.62 |
| `streme` | `PASS` | sig(test_p/test_E)=0/0, top=`TTAAAAGAS` (test_E=0.340) | 3.48 |
| `homer2` | `PASS` | sig(0.05/1e-10)=5/5, top=`WTAAHAGM` (P=1.00e-71) | 0.47 |
| `lsgkm` | `PASS` | AUC=0.914, p=1.93e-169 | 3.44 |
| `mi_lag_profile` | `PASS` | peak d=1, ΔMI=-0.00262 bits | 0.002 |
| `kmer_jsd` | `PASS` | 4-mer JSD=0.03065 bits, perm_p=0.005 | 0.099 |

Notable Damask `MaskDecompositionCard` entries:

| Mask | Regime | Subtype | Top Axis | Top Share | f1 |
|---|---|---|---|---:|---:|
| `[0, 1]` | `hybrid` | `isotropic_cloud` | `RY_all` | 0.205 | 0.570 |
| `[0, 2]` | `hybrid` | `isotropic_cloud` | `SW_all` | 0.108 | 0.921 |
| `[0, 3]` | `hybrid` | `isotropic_cloud` | `SW_all` | 0.361 | 0.637 |
| `[0, 4]` | `diffuse` | `degenerate_iupac` | `RY_all` | 0.618 | 0.000 |
| `[0, 5]` | `hybrid` | `structured_low_rank` | `GU_wobble_orth` | 0.506 | 0.562 |

### CS2_vaishnav_yeast_mpra_deciles (`1500/1500` seqs, len `80-80` bp)

| Tool | Status | Key Output | Runtime (s) |
|---|---|---|---:|
| `damask_c1` | `PASS` | rej=36, regimes=`{'hybrid': 3, 'diffuse': 7}` | 0.67 |
| `streme` | `PASS` | sig(test_p/test_E)=5/5, top=`ACCCGGM` (test_E=2.00e-33) | 3.77 |
| `homer2` | `PASS` | sig(0.05/1e-10)=5/5, top=`TTACCCGG` (P=logP=-1847.7) | 0.55 |
| `lsgkm` | `PASS` | AUC=0.993, p=6.45e-132 | 3.72 |
| `mi_lag_profile` | `PASS` | peak d=1, ΔMI=0.00836 bits | 0.002 |
| `kmer_jsd` | `PASS` | 4-mer JSD=0.07250 bits, perm_p=0.005 | 0.089 |

Notable Damask `MaskDecompositionCard` entries:

| Mask | Regime | Subtype | Top Axis | Top Share | f1 |
|---|---|---|---|---:|---:|
| `[0, 1]` | `hybrid` | `isotropic_cloud` | `ID_pair` | 0.282 | 0.519 |
| `[0, 2]` | `diffuse` | `structured_low_rank` | `ID_pair` | 0.725 | 0.479 |
| `[0, 3]` | `hybrid` | `degenerate_iupac` | `SW_all` | 0.270 | 0.587 |
| `[0, 5]` | `diffuse` | `degenerate_iupac` | `RY_all` | 0.556 | 0.380 |
| `[0, 1, 2]` | `diffuse` | `isotropic_cloud` | `SW_all` | 0.039 | 0.292 |
| `[0, 1, 3]` | `diffuse` | `isotropic_cloud` | `SW_all` | 0.039 | 0.237 |

## B5 — Background genome scan & gapped Markov shadow (R'MES-style baseline) (`PASS`, 1.20 s)

Unavailable incumbents: `R'MES`, `RSAT dyad-analysis`, `YMF`.

### B5a: `S2` Markov-2 gapped null (`PASS`, mask `[0, 1, 3]`, `n=20`)

| Method | Status | FWER | Rejections | Mean Runtime (s) |
|---|---|---:|---:|---:|
| `damask_e3` | `PASS` | 0.050 | 1/20 | 0.005 |
| `damask_e2_oracle` | `PASS` | 1.000 | 20/20 | 0.030 |
| `rmes_style_mk2_analytical` | `PASS` | 0.000 | 0/20 | 3.20e-04 |

### B5b: *E. coli* K-12 `CTAG`/`CAAG` (`PASS`)

| Method | Status | Alias Masked | `CTAG` z | `CAAG` z | Total Rej | `CTAG` H1 Shadows | Runtime (s) |
|---|---|---|---:|---:|---:|---:|---:|
| `damask_e3` | `PASS` | yes (`T2a_aliased`/`T2a_aliased`) | NaN | NaN | 89 | 8 (non-aliased) | 0.12 |
| `rmes_style_mk2_analytical` | `PASS` | no | -49.94 | -70.51 | 243 | 12 | 0.001 |

### *H. influenzae* USS `AAGTGCGGT` (`PASS`)

| Method | Status | Core in Top-10 | Total Rej | Non-Core H1 Rejected | Runtime (s) |
|---|---|---|---:|---:|---:|
| `damask_e3` | `PASS` | yes | 100 | 74 | 0.08 |
| `rmes_style_mk2_analytical` | `PASS` | yes | 199 | 77 | 9.24e-04 |

### *N. meningitidis* DUS `GCCGTCTGAA` (`PASS`)

| Method | Status | Core in Top-10 | Total Rej | Non-Core H1 Rejected | Runtime (s) |
|---|---|---|---:|---:|---:|
| `damask_e3` | `PASS` | yes | 96 | 81 | 0.08 |
| `rmes_style_mk2_analytical` | `PASS` | no | 222 | 106 | 9.85e-04 |
