# Damask Phase 5B Incumbent Benchmark Summary

*Generated programmatically from `sandbox/results/bench_incumbents.json` on 2026-12-23T20:36:11Z (`OMP_NUM_THREADS=4`, total runtime 602.40 s).*

**Overall status:** `FAIL`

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
> **STREME strand note:** STREME 5.5.9 --dna scans both strands even when corpus.strand_mode=='single' (B1, B2a, B4 CS1/CS2), whereas Damask, HOMER2 (-strand +), and lsgkm (-R) run single-strand.

## B1 — Equal-frequency differential interaction (S9 synthetic contrast) (`PASS`, 19.86 s)

Matched `n=10` null + `n=10` planted (`delta=0.85` on mask `[0, 1, 3]`, word `ACG`, `40` seqs/group × `300` bp).

| Tool | Status | Null FWER | Planted Detection | Target `ACNG` Rate (strict) | Mean Runtime (s) |
|---|---|---:|---:|---:|---:|
| `damask_c1` | `PASS` | 0.000 | 1.000 | 1.000 | 0.027 |
| `rung1_fisher_oracle` | `PASS` | 0.000 | 0.100 | 0.100 | 0.001 |
| `streme` | `PASS` | 1.000 | 1.000 | 0.600 | 0.509 |
| `homer2` (direct, un-normalised) | `PASS` | 1.000 | 1.000 | 0.300 | 0.033 |
| `lsgkm` | `PASS` | 0.000 | 1.000 | — | 0.422 |

- **STREME hold-out caveat:** hold-out fraction = 0.000; `test_pvalue <= 0.05` null FWER = 0.000, alt detection = 0.000. n=40 seqs/group disables STREME hold-out (test_pvalue=1.0). Null FWER=1.000 reflects unadjusted in-sample motif-search train_pvalue<=0.05 (no T-shift on null), whereas alt fires on the global T-base composition shift in S9. STREME --dna also scans both strands despite single-strand corpus.
- Sample STREME alt top motifs: `['ATWAT', 'AGTGTAA', 'ATTACTA']`.
- **HOMER2 strict threshold (`p <= 1e-10`):** null FWER = 0.700, alt detection = 1.000. Null FWER at p<=0.05 reflects unadjusted in-sample motif search (no T-shift on null), whereas alt fires on the global T-base composition shift in S9 without matching 1-/2-mer background.
- Sample HOMER2 alt top motifs: `['TTTGTT', 'TATTTT', 'ATTTTT']`.
- `lsgkm` mean AUC: null = 0.528, alt = 1.000. Discriminates global T-base composition difference; cannot localize the gapped interaction.

## B2 — Composition-confounded pure nulls (Beta GC mismatch + GC-matched + real e5 P. falciparum) (`COMPLETED`, 484.58 s)

### B2a: Synthetic GC mismatch (Beta(30,50) fg vs Beta(5,3) bg, `n_fast=100`, `n_slow=12`)

| Tool | Status | Null FPR (primary, 95% Wilson CI) | Secondary FPR | Mean Runtime (s) |
|---|---|---:|---:|---:|
| `damask_gc_stratified_c1` (r=3) | `COMPLETED` | 0.050 (5/100) [0.022, 0.112] | — | 0.014 |
| `kmer_chi2_oracle` (r=3) | `COMPLETED` | 1.000 (100/100) [0.963, 1.000] | — | 4.22e-04 |
| `streme` | `COMPLETED` | train `p<=0.05`: 1.000 (12/12) [0.758, 1.000] | test `p<=0.05`: 0.000 (0/12) [0.000, 0.242] | 0.921 |
| `homer_findmotifs` (GC-norm) | `COMPLETED` | `p<=0.05`: 1.000 (12/12) [0.758, 1.000] | `p<=1e-10`: 0.000 (0/12) [0.000, 0.242] | 5.352 |
| `lsgkm` | `COMPLETED` | 1.000 (100/100) [0.963, 1.000] | mean AUC=0.917 | 0.711 |

### B2a-matched: Synthetic GC-matched null (Beta(10.0, 10.0) fg vs Beta(10.0, 10.0) bg)

| Tool | Null FPR (primary, 95% Wilson CI) | Secondary FPR |
|---|---:|---:|
| `damask_gc_stratified_c1` (r=3) | 0.090 (9/100) [0.048, 0.162] | — |
| `kmer_chi2_oracle` (r=3) | 0.620 (62/100) [0.522, 0.709] | — |
| `streme` | train `p<=0.05`: 1.000 (12/12) [0.758, 1.000] | test `p<=0.05`: 0.000 (0/12) [0.000, 0.242] |
| `homer_findmotifs` (GC-norm) | `p<=0.05`: 1.000 (12/12) [0.758, 1.000] | `p<=1e-10`: 0.000 (0/12) [0.000, 0.242] |
| `lsgkm` | 0.050 (5/100) [0.022, 0.112] | mean AUC=0.494 |

- **STREME hold-out caveat:** n=40 seqs/group disables STREME hold-out (test_pvalue=1.0).

### B2b: Real `e5` *P. falciparum* AT-rich null (`PASS`, `n=10` units, bg capped at `500` seqs)

| Tool | Status | Null FPR (primary) | Secondary Metric | Mean Runtime (s) |
|---|---|---:|---:|---:|
| `damask_gc_stratified_c1` | `PASS` | 0.000 (0/10) | — | 0.038 |
| `kmer_chi2_oracle` | `PASS` | 0.600 (6/10) | — | 0.0010 |
| `streme` | `PASS` | test `p<=0.05`: 0.100 (1/10) | test `E<=0.05`: 0.000 (0/10) | 2.434 |
| `homer2` (direct, un-normalised) | `PASS` | `p<=0.05`: 1.000 (10/10) | `p<=1e-10`: 0.000 (0/10) | 0.173 |
| `lsgkm` | `PASS` | 0.100 (1/10) | mean AUC=0.496 | 14.812 |

## B3 — Real focal motif contrasts (MAX HT-SELEX CACGTG + CTCF ChIP-seq) (`PASS`, 69.80 s)

### MAX_HT_SELEX_CACGTG (`PASS`, `4000/4000` seqs, len `20-20` bp, cycle 4)

| Tool | Status | Core Recovered | Top Hit / Summary | Runtime (s) |
|---|---|---|---|---:|
| `damask_c1` | `PASS` | yes | regime=`concentrated`, f1=0.632, rej=277, core=['CACG', 'ACGT'] | 1.38 |
| `streme` | `PASS` | yes | `CACGTGBTYNNCM` (w=13, test_E=5.50e-149) | 3.99 |
| `homer2` | `PASS` | yes | `CACGTG` (len=6, P=logP=-15612.5) | 0.15 |
| `lsgkm` | `PASS` | — | AUC=0.922, p=0.000, cl=3674/3675, dropped=0 | 2.32 |

### CTCF_ChIP_fg_vs_bg1x (`PASS`, `2000/2000` seqs, len `201-201` bp)

| Tool | Status | Core Recovered | Top Hit / Summary | Runtime (s) |
|---|---|---|---|---:|
| `damask_c1` | `PASS` | yes | regime=`diffuse`, f1=0.153, rej=303, core=['GCCA', 'AGGG', 'CCAC'] | 1.13 |
| `streme` | `PASS` | yes | `RGYGCCCYCTRSTGGCCRN` (w=19, test_E=1.30e-65, compat=18/19) | 21.72 |
| `homer2` | `PASS` | yes | `CCACCAGGGGGC` (len=12, P=logP=-4681.8, compat=12/19) | 16.29 |
| `lsgkm` | `PASS` | — | AUC=0.924, p=1.74e-229, cl=1938/1939, dropped=0 | 22.41 |

## B4 — Real diffuse & regulatory grammar (CS1 5' UTR MPRA + CS2 Vaishnav yeast promoters) (`COMPLETED`, 26.67 s)

### CS1_human_5utr_mpra_deciles (`1500/1500` seqs, len `50-50` bp)

| Tool | Status | Key Output | Runtime (s) |
|---|---|---|---:|
| `damask_c1` | `PASS` | rej=0, regimes=`{'untested': 8, 'null': 6}` | 0.51 |
| `streme` (bidir) | `COMPLETED` | fg>bg sig=0 top=`TTAAAAGAS` (E=0.340); bg>fg sig=1 top=`CCATBNYB` (E=2.70e-35) | 6.85 |
| `homer2` | `PASS` | sig(0.05/1e-10)=5/5, top=`WTAAHAGM` (P=1.00e-71) | 0.49 |
| `lsgkm` | `PASS` | AUC=0.914, p=1.93e-169 | 3.48 |
| `mi_lag_profile` | `PASS` | peak d=1, ΔMI=-0.00262 bits | 0.002 |
| `kmer_jsd` | `PASS` | 4-mer JSD=0.03065 bits, perm_p=0.005 | 0.090 |

Notable Damask `MaskDecompositionCard` entries:

| Mask | Regime | Subtype | Top Axis | Top Share | f1 |
|---|---|---|---|---:|---:|
| `[0, 1]` | `untested` | `none` | `RY_all` | 0.205 | 0.570 |
| `[0, 2]` | `untested` | `none` | `SW_all` | 0.108 | 0.921 |
| `[0, 3]` | `untested` | `none` | `SW_all` | 0.361 | 0.637 |
| `[0, 4]` | `untested` | `none` | `RY_all` | 0.618 | 0.000 |
| `[0, 5]` | `untested` | `none` | `GU_wobble_orth` | 0.506 | 0.562 |
| `[0, 6]` | `untested` | `none` | `GU_wobble_orth` | 0.969 | 0.000 |

### CS2_vaishnav_yeast_mpra_deciles (`1500/1500` seqs, len `80-80` bp)

| Tool | Status | Key Output | Runtime (s) |
|---|---|---|---:|
| `damask_c1` | `PASS` | rej=148, regimes=`{'untested': 4, 'diffuse': 5, 'concentrated': 1}` | 0.63 |
| `streme` (bidir) | `COMPLETED` | fg>bg sig=5 top=`ACCCGGM` (E=2.00e-33); bg>fg sig=5 top=`CWATWG` (E=7.80e-13) | 7.45 |
| `homer2` | `PASS` | sig(0.05/1e-10)=5/5, top=`TTACCCGG` (P=logP=-1847.7) | 0.56 |
| `lsgkm` | `PASS` | AUC=0.993, p=6.45e-132 | 3.79 |
| `mi_lag_profile` | `PASS` | peak d=1, ΔMI=0.00836 bits | 0.002 |
| `kmer_jsd` | `PASS` | 4-mer JSD=0.07250 bits, perm_p=0.005 | 0.089 |

Notable Damask `MaskDecompositionCard` entries:

| Mask | Regime | Subtype | Top Axis | Top Share | f1 |
|---|---|---|---|---:|---:|
| `[0, 1]` | `untested` | `none` | `ID_pair` | 0.282 | 0.519 |
| `[0, 2]` | `untested` | `none` | `ID_pair` | 0.725 | 0.479 |
| `[0, 3]` | `untested` | `none` | `SW_all` | 0.270 | 0.586 |
| `[0, 5]` | `untested` | `none` | `RY_all` | 0.556 | 0.379 |
| `[0, 1, 2]` | `diffuse` | `isotropic_cloud` | `SW_all` | 0.039 | 0.292 |
| `[0, 1, 3]` | `diffuse` | `isotropic_cloud` | `SW_all` | 0.039 | 0.237 |

## B5 — Background genome scan & gapped Markov shadow (R'MES-style baseline) (`FAIL`, 1.48 s)

Unavailable incumbents: `R'MES`, `RSAT dyad-analysis`, `YMF`.

### B5a: `S2` Markov-2 gapped null (`PASS`, mask `[0, 1, 3]`, `n=20`)

| Method | Status | FWER | Rejections | Mean Runtime (s) |
|---|---|---:|---:|---:|
| `damask_e3` | `PASS` | 0.000 | 0/20 | 0.007 |
| `damask_e2_oracle` | `PASS` | 1.000 | 20/20 | 0.036 |
| `rmes_style_mk2_analytical` | `PASS` | 0.000 | 0/20 | 3.39e-04 |

- **Analytical baseline variance caveat:** Uses unadjusted plug-in binomial variance mu*(1-q) with in-sample M2 MLEs, which overestimates variance ~2.3x (median Var(z) ≈ 0.43) and is therefore conservative on S2 (no peeling; uncalibrated for block autocorrelation).

### B5b: *E. coli* K-12 `CTAG`/`CAAG` (`PASS`)

| Method | Status | Alias Masked | `CTAG` z | `CAAG` z | Total Rej | `CTAG` H1 Shadows | Runtime (s) |
|---|---|---|---:|---:|---:|---:|---:|
| `damask_e3` | `PASS` | yes (`T2a_alias_group`/`T2a_alias_group`) | -46.46 | -48.88 | 63 | 3 (non-aliased) | 0.11 |
| `rmes_style_mk2_analytical` | `PASS` | no | -49.94 | -70.51 | 129 | 6 | 0.001 |

### *H. influenzae* USS `AAGTGCGGT` (`PASS`)

| Method | Status | Core in Top-10 | Total Rej | Non-Core H1 Rejected | Runtime (s) |
|---|---|---|---:|---:|---:|
| `damask_e3` | `PASS` | yes | 103 | 48 | 0.13 |
| `rmes_style_mk2_analytical` | `PASS` | yes | 107 | 42 | 9.88e-04 |

- **Top-10 core-check chance rate (`DMK-D10`):** A random top-10 subset of 136 canonical 4-mers hits a core motif with ~27–42% probability by chance.

### *N. meningitidis* DUS `GCCGTCTGAA` (`FAIL`)

| Method | Status | Core in Top-10 | Total Rej | Non-Core H1 Rejected | Runtime (s) |
|---|---|---|---:|---:|---:|
| `damask_e3` | `FAIL` | no | 104 | 46 | 0.14 |
| `rmes_style_mk2_analytical` | `PASS` | yes | 118 | 55 | 9.17e-04 |

- **Top-10 core-check chance rate (`DMK-D10`):** A random top-10 subset of 136 canonical 4-mers hits a core motif with ~27–42% probability by chance.
