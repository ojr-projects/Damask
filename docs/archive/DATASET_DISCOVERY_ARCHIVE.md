# Damask Biological Dataset Discovery Archive (Pre-M0 Triage & Stage M0)

> **Status:** Compiled & audited from 5 parallel `Gemini Neon (High)` discovery scouts (`scout-rna` `#65`, `scout-cisreg` `#62`, `scout-microbial` `#63`, `scout-synthetic` `#64`, `scout-wildcard` `#66`) by `archivist` (`#67`).
> **Purpose:** Comprehensive, accession-verified external dataset catalog ready for **Claude Opus pre-M0 ruthless triage** and **Stage M0 narrative scoping** (`docs/GOVERNANCE.md` §4).
> **Inventory:** **39 unique datasets** (`22 Tier 1`, `15 Tier 2`, `2 Tier 3`) across 5 domains, after deduplicating **1** exact cross-category overlap (`Gosai et al. 2024` merged into `D4.1`), plus 5 documented scout-deferred runner-ups in the Appendix.
> **Verbatim Preservation Guarantee:** Every verified accession, DOI, URL, file format, size estimate, Damask design, incumbent gap, and honest pitfall/red flag from the 5 scout reports is preserved verbatim in Section 4 (with additive `[Archivist Audit Note]` callouts clearly tagged where cross-audit checks apply).

---

## 1. Provenance, Deduplication & Exclusion Audit

### 1.1 Source Scout Reports (Untouched in `scratch/dataset_discovery/`)

| Category | Scout | Board Ref | Source File | Raw Entries | Unique Entries Kept |
|---|---|---|---|---:|---:|
| **1. RNA Structure, Processing, Modifications & Translation** | `scout-rna` | `#65` | `scratch/dataset_discovery/cat1_rna.md` | 8 | 8 (`D1.1`–`D1.8`) |
| **2. Cis-Regulatory Grammar, MPRAs & Enhancers** | `scout-cisreg` | `#62` | `scratch/dataset_discovery/cat2_cisreg.md` | 8 | 7 (`D2.1`–`D2.7`; #7 merged into `D4.1`) |
| **3. Microbial, Viral, Phage & Mobile-Element Evolution** | `scout-microbial` | `#63` | `scratch/dataset_discovery/cat3_microbial.md` | 8 | 8 (`D3.1`–`D3.8`) |
| **4. Synthetic Genomics, Generative-Model Audits & Non-B DNA** | `scout-synthetic` | `#64` | `scratch/dataset_discovery/cat4_synthetic_nonb.md` | 8 | 8 (`D4.1`–`D4.8`, incl. merged `D4.1`) |
| **5. Wildcard Cross-Disciplinary Corpora** | `scout-wildcard` | `#66` | `scratch/dataset_discovery/cat5_wildcard.md` | 8 | 8 (`D5.1`–`D5.8`) |
| **Total** | — | — | 5 scout files | **40** | **39 unique** (1 merged/deduped) |

### 1.2 Cross-Category Deduplication & Overlap Audit

| Audit Rule | Result | Specific Entries Audited & Actions Taken |
|---|---|---|
| **1. Cross-Category Duplicates** | **1 exact duplicate merged** | **Gosai et al. (2024) Malinois / CODA Human CRE MPRA** (`zenodo.10698014` / `PRJNA1075667` / `sjgosai/boda2`) appeared as both Cat 2 #7 (`scout-cisreg`, Tier 2) and Cat 4 #1 (`scout-synthetic`, Tier 1). **Action:** Consolidated into a single authoritative entry **`D4.1`** (Tier 1) under Category 4, merging *all* unique insights from both scouts (specifically preserving `scout-cisreg`'s critical **SNP Ref/Alt 1-bp near-duplicate trap**, episomal MPRA confounder, and neural `SK-N-SH` `C3` perspective alongside `scout-synthetic`'s multi-optimizer `C10` Turing Test). Cross-referenced cleanly in Category 2. *Minor thematic/resource synergies (not duplicates):* `D3.1` & `D3.4` both draw subsets from `INPHARED2`; `D3.7` & `D3.8` both reference *B. subtilis* 168 (`GCF_000009045.1`); `D4.6` (G4) & `D4.8` (i-Motif) are intentionally paired for a cross-structure `C1`/`C3` contrast; `D5.5` (synthetic RNA aptamer SELEX) complements `D1.3` (natural riboswitches) and `D2.2` (TF–TF DNA CAP-SELEX) with zero accession overlap. |
| **2. Existing Local `CS1`–`CS5` / Starter-Pack Exclusions** | **0 exact duplicates; 5 hygiene notes** | Verified **ZERO** inclusion of `GSM3130436` (Sample 2019 5' UTR), Vaishnav 2022 yeast random promoters, *E. coli* MG1655 CDS/RegulonDB, *H. inf* `GCA_000197875.1` USS, *N. men* `GCA_000026965.1` DUS, Jolma 2013 single-TF `MAX`/`CTCF` SELEX, `chr7_chr9_{5ss,3ss}_L40.tsv.gz`, or `e5` *P. falciparum* 3D7 null windows. **5 boundary hygiene notes flagged:** (a) **`D1.1` ENCODE RBNS:** local `/home/oliver/data/hgsse_pub_data/rbns_encode_rbfox2/` (`ENCFF002DHC`) is an unusable 14 nM library (`NOT_TESTED` in `DEV_DATA_CATALOG.md`)—use full multi-conc `ENCSR*` files instead; (b) **`D3.5` USS/DUS Dialect Switches:** zero accession overlap with excluded `GCA_000197875.1`/`GCA_000026965.1`, though thematically extends USS/DUS (already Tier 2); (c) **`D4.6` Marsico G4-seq2:** explicitly drops *E. coli*, and also shares the *P. falciparum* reference genome with local `e5` (though experimental G4-seq2 OQ tracks are completely new; drop *P. falciparum* too if strict 10-species separation is preferred); (d) **`D5.3` ONT R10.4.1 ZymoBIOMICS:** microbial community contains an *E. coli* strain among 8 bacteria + 2 yeasts (filter out *E. coli* reads if strict organism separation is desired); (e) **`D5.2` PCAWG open MAF & `D3.8` *H. volcanii* DS2:** sibling paths (`/home/oliver/code/WEFT/data/pcawg`, `/home/oliver/code/geno_data/`) exist locally outside Damask's `CS1`–`CS5` starter pack. |
| **3. Corduroy (`../weft-phase`) Nucleosome / 10-bp Bendability Exclusion** | **0 hard leaks removed; 3 explicit guardrails** | Verified **ZERO** nucleosome-positioning, MNase/chemical-cleavage dyad, or 10.3-bp rotational bendability datasets. **3 proximity guardrails flagged for Opus triage:** (a) **`D5.7` Mouse SPO11-oligo / DMC1 SSDS (`GSE84689`/`GSE35498`) [YELLOW FLAG]:** SPO11 cleavage exhibits known ~10.3-bp nucleosome rotational periodicity and ~150-bp dyad exclusion; strictly cap at `max_span <= 12` for PRDM9 inter-finger epistasis & immediate SPO11 pocket only, or drop during Opus triage; (b) **`D2.7` EPDnew & `D5.2` PCAWG UV `SBS7` [GUARDRAIL]:** restrict EPDnew strictly to core initiation (`-60..+40` / `-100..+100` U1–PAS, never downstream gene-body nucleosome zones) and UV `SBS7` strictly to `max_span <= 12` local flanking grammar (never dyad `C6` bins); (c) **`D3.5` *Pasteurellaceae* USS AT-flanks [NOTE]:** bacterial competence uptake DNA bending (~10–11 bp phased AT-tracts) is prokaryotic, not eukaryotic nucleosome positioning, but keep focus on USS dialect switching & alias peeling. |

---

## 2. Executive Top-10 "Crown Jewel" Shortlist

Balanced across **all 5 categories** (exact 2 per category, including **2 blockbuster Wildcard picks**) and covering every Damask test family (`E3`/`E4`, `C1`, `C2`, `C3`, `C4`, `C5`, `C6`, `C7`, `C8`, `C9`, `C10`, plus structural Rao axes `WC_pair`/`GU_wobble_orth`/`WC_stack`):

| Rank | ID & Dataset | Category | Damask Mode(s) | Novelty Pitch | Main Risk | Download Size / Verified Accession |
|---:|---|---|---|---|---|---|
| **1** | **`D2.2` Jolma 2015 Human TF–TF CAP-SELEX** | Cat 2: Cis-Reg | `C9`, `C1`, `C3` | Purest zero-genomic-confounder showcase of Damask's core math: I-projection literally cancels both monomeric half-sites to isolate irreducible cross-spacer (`0–15 bp`) heterodimer cooperativity across cycles `0→3` and classify rigid `focal` vs flexible `multi_motif`/`diffuse` pairs. | Heavy cycle-3 PCR duplication (20%–60%+) & `behrens_fisher_flag` diversity collapse; intermediate cycles 1–2 missing for some pairs in ENA; barcode trimming required. | ~2–30 MB/run `.fastq.gz`; ENA `PRJEB7934` |
| **2** | **`D3.1` Bipartite Type I RM Avoidance (*S. aureus* Sau1 + REBASE PacBio + Phages)** | Cat 3: Microbial | `E3`/`E4`, `C1`/`C2`, `C3` | Flagship *de novo* discovery of genuinely gapped (`N_5`–`N_7` spacer) restriction-target avoidance in staphylococcal phages & clonal complexes with experimental REBASE ground truth—where contiguous PWM finders (`STREME`/`HOMER`) are structurally blind. | Host chromosomes self-methylate (weak self-avoidance—must target phages/plasmids); `r=4, span=14` combinatorics require 2-stage scan; phage terminal repeats & AT-skew (`32.8%` GC). | ~30–45 MB `.fna`/`.gff`; `GCF_000013425.1`, `GCF_000011505.1`, `GCF_000009645.1`, `GSE69872`, REBASE, `INPHARED2` |
| **3** | **`D5.2` PCAWG ICGC Open-Access Pan-Cancer Somatic Mutations (APOBEC3A DNA Hairpins)** | **Cat 5: Wildcard** | `C1`/`C4`, `C5`, `C3`, `C6` (`WC_pair`, `WC_stack`) | High-impact oncology showcase: Damask's `WC_pair`/`WC_stack` relational-sector decomposition rediscovers **APOBEC3A single-stranded DNA stem-loop hairpin** mutagenesis *de novo* without any folding algorithm, cleanly separating focal `YTCA` from diffuse variable-sequence stems. | Must use **open-tier ICGC MAF only** (no TCGA); kataegis hypermutation clustering (`behrens_fisher_flag`); unanchored dilution in 31-bp windows; coordinates are `hg19` (needs liftover or `hg19.fa`); strict `max_span <= 12` guardrail on UV `SBS7`. | Few hundred MB `.maf.gz`; `s3://icgc25k-open/PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`, `syn7364923` |
| **4** | **`D4.1` Gosai 2024 CODA / Malinois Synthetic vs. Natural Human CRE Atlas** *(merged Cat 2+4)* | Cat 4: Synthetic *(x-ref Cat 2)* | `C10`, `C3`, `C4`, `C5` | Flagship zero-GPU **`C10` Statistical Turing Test** on empirically MPRA-validated 200-bp enhancers across K562/HepG2/SK-N-SH: holds GC and measured activity fixed to diagnose `focal` motif-stuffing vs `diffuse` background corruption across 3 optimizers (FastSeqProp, SA, AdaLead). | **CRITICAL:** endogenous 776k table is packed with 1-bp SNP Ref/Alt near-duplicates, and synthetic optimizers collapse onto near-identical clones—strict locus + cluster deduplication & `behrens_fisher_flag` handling mandatory; strip cloning adapters & restriction-site exclusions. | ~194 MB processed TSV/CSV; Zenodo `10.5281/zenodo.10698014`, `PRJNA1075667`, `sjgosai/boda2` |
| **5** | **`D1.1` ENCODE RNA Bind-n-Seq (RBNS) Panel (`FUS`, `TAF15`, `KHSRP`, `RBFOX2`)** | Cat 1: RNA | `C9`, `C1` (`WC_pair`, `GU_wobble_orth`) | Confounder-free *in vitro* single-strand RNA showcase of Damask's **entire regime taxonomy** (`focal` `RBFOX2` vs `diffuse`/`structured_low_rank` `FUS`/`TAF15` vs bipartite `multi_motif` `KHSRP`) with exact `C9` concentration trajectories and base-pairing Rao axes. | 20-nt libraries hit `<15 bp` length percolation cliff if `max_span > 8` (prefer 40-nt libraries); adapter-insert base-pairing artifact; high-conc non-specific inverted-U drop; ignore broken local 14 nM `ENCFF002DHC`. | ~200 MB–2 GB/conc `.fastq.gz`; `ENCSR936LOF`, `ENCSR827QYL`, `ENCSR915BDY`, `ENCSR441HLP` |
| **6** | **`D5.1` ETH Zurich `dt4dds` Synthetic DNA Data Storage (`GCfix` + `GCall`, 70 °C Aging)** | **Cat 5: Wildcard** | `C5`, `C9`, `C1` (`WC_pair`, `WC_stack`) | Jaw-dropping 100% abiotic, zero-evolution physical-chemistry channel: tests whether phosphoramidite synthesis deletions, PCR dropout, and 70 °C aging (>1,000-yr equivalent) on **GC-locked (`GCfix`)** oligos harbor irreducible higher-order failure grammar or diffuse `WC_stack` hairpin trapping. | Must strip constant ~20-bp primers to exact 108-bp payload; exchangeable unit MUST be the 12,000 parent oligos (never raw PCR reads); verify local sliding-window GC variance inside `GCfix`; `r=5` too sparse in decile splits. | Compact `.fastq.gz` (12k oligos × 143–157 bp); ENA `PRJEB65931`, Zenodo `10.5281/zenodo.12666365`, `fml-ethz/dt4dds` |
| **7** | **`D2.4` Jores 2021 PLANT-STARR-seq Core Promoters (*Arabidopsis*, Maize, Sorghum)** | Cat 2: Cis-Reg | `C6`, `C7`, `C3`, `C4`, `C5` | Lightweight, non-animal eukaryotic powerhouse uniting 5 Damask modes on 79,838 oriented 170-bp promoters: `C6` TSS-anchored grammar, `C7` strand asymmetry, `C3` 3-species contrast, `C4` exact `+35S` vs `-enh` pairs, and clean focal-TATA vs diffuse-Y-patch regime separation. | Severe `C6` bin-variance Simpson's paradox from 5'→3' GC/pyrimidine gradient & TATA+/TATA− mixture; monocot-vs-dicot GC chasm (35% vs 55%+); maize/sorghum TSS ±5–15 bp jitter; opposite GC signs in tobacco vs maize hosts. | ~20–50 MB processed TSV/FASTA; `PRJNA714258` + GitHub `tobjores/Synthetic-Promoter-Designs-...` |
| **8** | **`D3.2` Multi-Host Viral RNA Tropism Beyond CpG/UpA (Mollentze 2021 + *Flaviviridae*)** | Cat 3: Microbial | `C3`, `C1`, `C4`, `C10` (syn-codon) | High-impact virology question leveraging exact single-strand higher-order cancellation: algebraically removes massive `r=2` CpG/UpA suppression (ZAP/RNase L) + `C10` synonymous-codon bias to test whether irreducible `r >= 3` host-tropism motifs exist across ssRNA viruses. | Deep phylogenetic clade confounding in *Flaviviridae* (ISF/MBFV/TBFV/NKV are monophyletic—must replicate across families via Mollentze `C4`); modest ~0.86 Mbp *Flaviviridae* size limits wide `r=4`; heavy prior CpG/UpA literature. | ~20–50 MB FASTA + metadata (100% GISAID-free); Zenodo `10.5281/zenodo.4271479`, `Nardus/zoonotic_rank`, `Flavivirus-GLUE` |
| **9** | **`D4.6` Marsico 2019 G4-seq2 Multi-Species G-Quadruplex Atlas (+ BG4 `GSE76688`)** | Cat 4: Non-B DNA | `E3`/`E4`, `C1`, `C4`, `C7`, `C8` | Premier Non-B DNA & **`C8` cross-species meta-analysis** showcase across 10–11 non-*E. coli* eukaryotes (most reference genomes already on local disk!): cancels `GGG` run density via `C4` + `E4` to isolate higher-order loop-base (`T/A` vs anti-hairpin `C`) and bulged-tract spacing across `K+`, `PDS`, and *in vivo* BG4. | Extreme G-homopolymer `r=2` autocorrelation (`compositional_domain`); BG4 ChIP-seq confounded by open CpG-island promoters (SP1/KLF); 15–50 bp stall-site binning offset; explicitly drop *E. coli* (and note *P. falciparum* ref overlap with `e5`). | ~1–30 MB/species `.bed.gz` (full tar 20.6 GB); `GSE110582`, `GSE63874`, `GSE76688` |
| **10** | **`D1.2` GLORI Single-Base Quantitative Human $m^6\text{A}$ Methylome (Liu et al., 2023)** | Cat 1: RNA | `C1`, `C5`, `C10` (syn-codon) | High-power (176,642 shared sites) quantitative epitranscriptomics test conditioning strictly on exact central `DRACH` 5-mers in EJC-free regions to uncover flanking stem-loop accessibility (`WC_pair`/`WC_stack`) with a built-in **`siMETTL3` causal control** from the exact same GEO series. | EJC ~100–200 nt splice-junction exclusion confounder (must filter `dist > 200 nt`); chemical GLORI dsRNA non-conversion artifact (must verify signal collapses in `siMETTL3`!); must extract spliced transcript windows, not raw hg38 genomic spans; cluster jackknife by gene. | Tens–low hundreds MB tabular (`GSE210563_RAW.tar`); GEO `GSE210563` (`GSM6432590`, `GSM6432591`, `siMETTL3`) |

> **Honorable Mentions & Clean Diagnostic Controls (Just Outside Top 10):**
> - **Wildcard #3 (`D5.3` ONT R10.4.1 Dual-Reader-Head Basecall Errors, `PRJEB65462`):** Exceptional biophysical engineering application probing physical dual-constriction spacing (`lags 3–7 nt`) + `C7` translocation strand asymmetry; needs native bacterial RM-methylation peeling/filtering.
> - **Fastest MSA-Free `WC_stack`/`GU_stack_orth` Diagnostic Positive Control (`D1.3` Rfam 15.0 Bacterial Riboswitches, `<10 MB`):** Zero-preprocessing real-RNA ground truth for `C10` dinucleotide-shuffled structural Rao axes (after `<=80%` identity clustering).
> - **Cleanest Evolution-Free Enhancer Null/Billboard Crucible (`D2.5` Sahu 2022 Random-DNA STARR-seq, `GSE180153`):** Built-in `GP5d Rep1 vs Rep2` real-data null + split-site p53 gapped positive control.
> - **Strongest Genome-Editing Gapped-Repeat `C5`/`C6` Candidate (`D4.4` FORECasT Cas9 MMEJ Repair, Figshare `7312067`):** Physically gapped microhomology repeat pairs across Cas9 cut sites (requires masking invariant `NGG` PAM).

---

## 3. Summary Matrix by Damask Mode

Maps all **39 unique datasets** across every Damask statistical mode so Opus triage and Stage `M0` can assemble a balanced, non-redundant portfolio. **Bold IDs** denote primary/flagship modes for that dataset; plain IDs denote strong secondary modes.

| Damask Mode | Core Statistical Test / Lattice Operation | Tier 1 Datasets | Tier 2 & Tier 3 Datasets |
|---|---|---|---|
| **`C1`** *(Binary Corpus Contrast)* | Extra-coordinate `fg` vs `bg` I-projection (`scan_contrast`) | **D1.1** (RBNS vs 0 nM), **D1.2** ($m^6$A matched-DRACH), D1.4 (APARENT top/bot), **D2.1** (DeepSTARR Dev vs Hk), **D2.2** (CAP-SELEX vs input/monomer), **D2.5** (Random-DNA STARR-seq), **D3.1** (Phage vs *S. aureus* host), **D3.2** (Vert vs insect ssRNA), **D3.4** (Temp vs virulent phage), D4.4 (FORECasT entropy), **D4.6** (G4-seq2 vs matched bg), **D4.7** (R-ChIP vs promoter bg), D5.1 (`dt4dds` dropout deciles), **D5.2** (PCAWG APOBEC3A `TCW`), **D5.3** (ONT R10.4.1 errors vs clean), **D5.4** (BCR SHM mut vs unmut / oof vs prod) | **D1.5** (ADAR non-Alu), D1.6 (Fast-UTR), **D1.8** (IRES active vs inactive), **D2.6** (Silencer vs inactive ATAC), D2.7 (SuRE uni vs bidir), **D3.6** (IAV human vs avian), D3.8 (Thermophile vs mesophile), **D4.8** (i-Motif vs bg / vs RC-G4), D5.5 (Aptamer R0 vs R3/R4), D5.6 (aDNA vs matched hg38), **D5.7** (`Prdm9+/+` vs `Prdm9-/-`), D5.8 (Fungal RIP vs non-RIP) |
| **`C3`** *($K \ge 3$ Multi-Class Omnibus)* | Multi-class extra-coordinate contrast across $K$ taxa, cell types, or assays | **D1.3** (4 riboswitch families), D2.2 (CAP-SELEX shared-partner paralogs), **D2.3** (ENCODE lentiMPRA HepG2/K562/WTC11), **D2.4** (PLANT-STARR *Arabidopsis*/Maize/Sorghum), D2.5 (GP5d/HepG2/Input), **D3.1** (*S. aureus* CC8/CC30/CC5), **D3.2** (4 *Flavivirus* tropisms / pan-viral hosts), **D3.3** (Conj/Mob/Non-mob plasmids), **D3.4** (4-host virulent phages), **D4.1** (3 CODA optimizers + 3 cell lines), **D4.2** (4 DNA-Diffusion cell types), **D4.6** (`K+`/`PDS`/`BG4`/bg), D4.7 (R-ChIP vs S9.6 DRIPc), D5.2 (APOBEC3A vs 3B vs UV `SBS7`), D5.3 (Simplex vs Duplex vs clean) | **D2.6** (Activator vs Silencer vs Inactive ATAC), **D3.5** (4 *Neisseriaceae* DUS / 2 USS dialects), **D4.5** (11 CBE/ABE base editors), **D4.8** (i-Motif MCF7/HEK293T/U2OS & vs G4), **D5.7** (B6 vs CAST/9R PRDM9 alleles) |
| **`C4`** *(Matched-Pair / Stratified)* | Within-stratum matched pairing or tight GC / motif / locus stratification | **D2.1** (GC-stratified), D2.3 (GC + PLS/ELS strata), **D2.4** (Exact `+35S` vs `-enh` on same 79.8k promoters), **D3.2** (Viral-family/GC strata), **D3.3** (Matched plasmid vs exact host chromosome), **D3.4** (Within-host lifestyle strata), **D4.1** (Matched GC + MPRA activity strata), D4.2 (Cell-type × GC strata), **D4.6** (GC + `GGG`-density matched), **D4.7** (GC + GC-skew matched promoters), **D5.2** (GC + chr-arm + `TCW` matched), **D5.3** (Species + GC matched), **D5.4** (V-gene family + donor stratified) | **D1.6** (WT vs mutated ARE matched 160-nt pairs), **D1.7** (WT/rescue vs stem-disrupted -1 PRF pairs), D3.8 (GC-matched thermo/meso pairs), **D4.8** (GC + `CCC`-density matched), **D5.6** (Ancient read vs exact-coordinate modern `hg38`) |
| **`C5` / `C9`** *(Continuous Covariate & Ordered Trajectories)* | `scan_trend`: continuous per-sequence score (`C5`) or ordered rounds/conc/time (`C9`) | **D1.1** (`C9` conc. series), **D1.2** (`C5` $m^6$A stoichiometry), **D1.4** (`C5` proximal APA log-odds), **D2.1** (`C5` Dev & Hk log2), **D2.2** (`C9` CAP-SELEX cycles `0→3`), **D2.3** (`C5` lentiMPRA log2), **D2.4** (`C5` basal & `+35S` inducibility), **D4.1** (`C5` natural & synthetic log2FC), **D4.2** (`C9` CFG / denoising-step sweep), **D4.4** (`C5` MMEJ fraction / +1 ins / entropy), **D5.1** (`C5` dropout & `C9` 70 °C aging Day 0→7), **D5.2** (`C5` donor recurrence count) | **D1.5** (`C5` ADAR editing %), **D1.6** (`C5` T0→T4 decay), **D1.7** (`C5` -1 PRF %), **D1.8** (`C5` IRES score), **D2.6** (`C5` repressive→active log2), **D3.6** (`C5` IAV `collection_year` 1918–2024), **D3.8** (`C5` TEMPURA $T_{\text{opt}}$), **D4.3** (`C9` Evo 2 sampling temp $T$), **D4.5** (`C5` CBE/ABE efficiency & C→G purity), **D5.5** (`C9` Aptamer SELEX R0→R8), **D5.7** (`C5` SPO11-oligo cleavage density) |
| **`C6` / `C7`** *(Positional Bins & Single-Strand Asymmetry)* | Within-sequence landmark/position bins (`C6`) & sense vs antisense polarity (`C7`, `strand="single"`) | **D1.4** (`C6` 205-nt USE/PAS/DSE bins), **D2.3** (`C7` causal fwd vs rev lentiMPRA), **D2.4** (`C6` `-165..+5` TSS bins + `C7` Y-patch/TATA/Inr polarity), **D4.4** (`C6` Cas9 cut-site bins), **D4.6** (`C7` G-strand vs C-strand OQ tracks), **D4.7** (`C7` R-loop non-template vs template + `C6` summit bins), D5.2 (`C6` left/core/right hairpin bins), **D5.3** (`C7` 5'→3' vs 3'→5' pore translocation), **D5.4** (`C7` sense vs antisense AID/Pol-$\eta$ SHM) | **D1.5** (`C6` ADAR disruption periodicity), **D2.7** (`C6` `-60..+40` core promoter + `C7` U1–PAS & SuRE polarity), **D3.6** (`C6` IAV 5'/3' packaging termini vs body), **D3.7** (`C7` bacterial leading vs lagging + `C6` `oriC`→`ter` bins), D4.5 (`C6` stress-test), D4.8 (`C7` C-oriented caveat), **D5.6** (`C6` aDNA 5'/interior/3' end bins + `C7` ss/ds strand), D5.7 (`C7` DMC1 resection asymmetry) |
| **`C10`** *(Real vs Generative / Surrogate Nulls)* | Real corpus vs AI-generated samples, dinucleotide shuffles, or synonymous-codon + junction-dinuc surrogates | **D1.2** (CDS syn-codon), **D1.3** (Dinuc-shuffled riboswitches), **D3.2** (Viral CDS syn-codon + junction-dinuc), D3.3 (Plasmid CDS syn-codon), **D4.1** (Real vs CODA/Malinois synthetic CREs — flagship!), **D4.2** (Real DHS vs DNA-Diffusion — flagship!) | **D1.7** (-1 PRF CDS syn-codon + junction-dinuc), **D1.8** (IRES vs Markov-2/dinuc), D3.5 (USS/DUS in CDS syn-codon), **D3.6** (IAV CDS syn-codon), D3.7 (Leading/lagging CDS syn-codon), **D3.8** (Cross-kingdom bacterial/archaeal/Table-4 *Mycoplasma* syn-codon), **D4.3** (OpenGenome2 / phage vs Evo 2 & regLM) |
| **`E3` / `E4`** *(Uncontrasted Background I-Projection)* | Standalone Markov-$m$ (`E3`/`E4`) background scan + alias-class peeling | **D1.3** (`E4` within-family riboswitch stems), **D2.5** (`E3` within active random-DNA STARR-seq), **D3.1** (`E3`/`E4` *de novo* phage Type I RM avoidance), D3.3 (`E4` conjugative plasmids), **D4.6** (`E3`/`E4` G4 run-length absorption) | **D3.5** (`E4` + alias-class peeling on USS/DUS dialects), D3.8 (`E3`/`E4` hyperthermophiles), D4.3 (`E3`/`E4` real vs Evo 2 standalone), **D5.8** (`E3` `max_span=12` fungal RIP compartments) |
| **`C2` / `C8`** *(Reference Prior & Multi-Genome Meta-Analysis)* | Host/background as fixed prior $q$ (`C2`); cross-species/replicate synthesis (`C8`) | **D3.1** (`C2` host *S. aureus* prior for phages), **D3.4** (`C2` host-genome prior for phages), **D4.6** (`C8` 10–11 species G4 meta-analysis), D4.7 (`C8` HEK293T vs K562 R-ChIP) | D4.3 (`C8` cross-clade Evo 2 audit) |
| **Structural Rao Axes** *(`WC_pair`, `GU_wobble_orth`, `WC_stack`, `GU_stack_orth`)* | Exact Watson–Crick / G–U base-pairing & stacking sectors orthogonal to $(r-1)$ margins | **D1.1** (FUS/TAF15 hairpins), **D1.2** ($m^6$A loop exposure vs stem), **D1.3** (Riboswitch helices — gold standard), **D1.4** (PAS-sequestration stems), **D5.1** (`dt4dds` abiotic hairpin trapping), **D5.2** (APOBEC3A **DNA** stem-loop hairpins!), D5.4 (AID ssDNA hairpin protection) | **D1.5** (ADAR dsRNA duplexes), D1.6 (ARE hairpin sequestration), **D1.7** (-1 PRF stems/pseudoknots), **D1.8** (Viral IRES stems), **D5.5** (Aptamer SELEX stem emergence) |

---

## 4. Complete 5-Category Structured Catalog (39 Unique Datasets)

### 4.1 Category 1: RNA Structure, Processing, Modifications & Translation (8 Datasets: `D1.1`–`D1.8`)

*Compiled verbatim from `scout-rna` (`#65`, `scratch/dataset_discovery/cat1_rna.md`).*

#### D1.1 — ENCODE RNA Bind-n-Seq (RBNS) Multi-Concentration Panel (Dominguez et al., 2018)

> **[Archivist Audit Note]:** Local `/home/oliver/data/hgsse_pub_data/rbns_encode_rbfox2/` (`ENCFF002DHC`) is an unusable 14 nM library (`R=1.015`, untrimmed adapter, flagged `NOT_TESTED` in `docs/DEV_DATA_CATALOG.md`). Do not confuse it with the full multi-concentration `ENCSR441HLP` (`RBFOX2`), `ENCSR936LOF` (`FUS`), `ENCSR827QYL` (`TAF15`), and `ENCSR915BDY` (`KHSRP`) ENCODE panel specified here.

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** ENCODE Phase 3 (ENCORE) *in vitro* RNA Bind-n-Seq (RBNS) panel (Dominguez et al., *Molecular Cell* 70:854–867, 2018).
   - **Verified Accessions & URLs:**
     - Portal search: `https://www.encodeproject.org/search/?type=Experiment&assay_title=RNA+Bind-n-Seq`
     - `FUS` (diffuse/structured G-rich RBP): `ENCSR936LOF` (`https://www.encodeproject.org/experiments/ENCSR936LOF/`)
     - `TAF15` (FET-family diffuse/structured RBP): `ENCSR827QYL` (`https://www.encodeproject.org/experiments/ENCSR827QYL/`)
     - `KHSRP` (4-KH-domain bipartite/diffuse AU/GU-rich RBP): `ENCSR915BDY` (`https://www.encodeproject.org/experiments/ENCSR915BDY/`)
     - `RBFOX2` (sharp focal positive-control anchor): `ENCSR441HLP` (`https://www.encodeproject.org/experiments/ENCSR441HLP/`)
   - **Size & Format:** Raw single-end FASTQ files (`gzip`-compressed, typically ~200 MB–2 GB per concentration library; 4–6 protein concentrations plus 0 nM input pool, ~10–30 million reads per concentration; 20-nt or 40-nt random RNA insert) plus processed $k$-mer enrichment TSVs.

2. **Biological Question & Potential Novelty**
   - Classic RBPs like `RBFOX2` recognize a sharp contiguous 6-mer (`UGCAUG`), whereas many disease-relevant RBPs (e.g., ALS-linked FET proteins `FUS` and `TAF15`, or multi-domain `KHSRP`) bind **diffuse, low-complexity, bipartite-gapped, or secondary-structure-dependent RNA clouds** (e.g., G-rich/GGU clouds, hairpin stems/loops, or spaced half-sites across tandem KH/RRM domains).
   - **Novelty for Damask:** Provides a clean, *in vitro* (genomic-confounder-free) multi-protein showcase of Damask's **entire regime taxonomy** (`focal` for `RBFOX2` vs `diffuse` subtypes `degenerate_iupac` / `structured_low_rank` / `isotropic_cloud` for `FUS`/`TAF15` vs `multi_motif`/bipartite gapped coupling for `KHSRP`), while decomposing concentration-dependent recruitment into exact primary-sequence (`SW_all`, `RY_all`, `KM_all`) vs base-pairing (`WC_pair`, `GU_wobble_orth`, `WC_stack`) Rao axes after cancelling all lower-order $(r-1)$ sub-mask margins.

3. **Exact Damask Design**
   - **Modes:** `C9` (ordered protein-concentration series: `0 nM` input $\to$ low $\to$ optimal/peak affinity concentration, stopping before saturating/non-specific highest concentration where specificity drops) and `C1` (peak-affinity concentration vs `0 nM` input pool).
   - **Strand:** `strand_mode="single"` (single-stranded RNA).
   - **Masks / Orders / Span:** `r = 2, 3, 4` across spans `2..10 nt` (for 20-mer libraries) or `2..24 nt` (for 40-mer libraries), including contiguous 2–4-mers, bipartite gapped 2+2 masks (e.g., `11..11` at gaps 1–12 nt for tandem KH/RRM spacing), and `r = 4` stem-stack pairs (`11...11`).
   - **Expected Regime & Rao Axes:** `RBFOX2` $\to$ `focal` (sharp `r = 3, 4` local masks); `FUS` / `TAF15` $\to$ `diffuse` (`structured_low_rank` or `isotropic_cloud`) with signal on `WC_pair`/`GU_wobble_orth` (hairpin stems) and `SW_all`/`KM_all` (G/U-richness); `KHSRP` $\to$ `multi_motif` / `hybrid` bipartite AU/GU-rich gapped masks (`RY_all`, `SW_all`).
   - **Control / Stratification:** Exact 0 nM input pool from the *same* `ENCSR` experiment controls synthesis base-composition bias; run GC-stratified sensitivity check and set `delta0 > 0` for `r = 2`.

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - `STREME` and `HOMER` force contiguous PWM discovery; on `FUS` and `TAF15` they either fail to converge or hallucinate fragile, non-reproducible G-rich PWMs that capture <10% of bound RNAs and completely miss stem-loop base-pairing (`WC_pair`/`GU_wobble_orth`) or bipartite domain spacing.
   - `lsgkm` can achieve reasonable binary classification AUC on bound vs input via gapped $k$-mers, but mixes 1-mer/2-mer compositional shifts (`G`-richness) with genuine higher-order gapped/structural couplings, cannot subtract exact $(r-1)$ sub-mask margins via I-projection, and offers no calibrated regime classification (`focal` vs `diffuse` subtypes) or exact RNA base-pairing Rao decomposition.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Length percolation (`<15 bp` hazard) on 20-nt libraries:** Many Dominguez 2018 RBNS experiments use a **20-nt** random insert (`40-nt` is used for a subset). On 20-nt reads, testing spans `> 10 nt` leaves fewer than `10` starting offsets per read (`L - span` collapses), inflating overlap variance and boundary effects. **Mitigation:** Prefer 40-nt libraries where available; strictly cap `max_span <= 8` on 20-nt inserts.
   - **Adapter-insert base-pairing & trimming:** Fixed 5'/3' flanking adapters in RBNS can base-pair with the random insert (explicitly documented in Dominguez et al., 2018). Strip adapters cleanly before Damask, and check whether detected `WC_pair` signal is internal to the random region rather than induced by sequences complementary to the stripped adapter!
   - **PCR duplicates & over-concentration non-specificity:** Deduplicate exact read sequences (or subsample unique reads) per concentration to avoid PCR-jackpot variance distortion and `behrens_fisher_flag` triggers. High protein concentrations (e.g., 1300 nM) exhibit non-specific binding (inverted-U enrichment curve); `C9` trend testing must be bounded at or below the peak $R$-value concentration.
   - **`r = 2` GC caveat (`delta0 > 0`):** Strong G/U enrichment in `FUS`/`TAF15` creates massive 1-mer/2-mer shifts; `delta0 > 0` plus `r - 1` margin cancellation is mandatory so compositional domains are not mislabeled as genuine pairwise coupling.
   - **Prior literature:** Dominguez et al. (2018) already documented bipartite motifs, G-rich clouds, and structural preferences qualitatively via $k$-mer $R$-values and RNAplfold; Damask's novelty is the unified, calibrated, alignment-free `r-1`-cancelled taxonomy and exact Rao axis decomposition across RBPs.

6. **Priority Tier**
   - **Tier 1** — Cleanest confounder-free single-stranded RNA testbed demonstrating Damask's full `focal`-vs-`diffuse` regime taxonomy, `C9` concentration trends, and exact `WC_pair`/`GU_wobble_orth` axes on real ENCODE data.

---

#### D1.2 — GLORI Single-Base Quantitative Human $m^6\text{A}$ Methylome (Liu et al., 2023)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** GLORI (*Glyoxal and nitrite-mediated deamination of unmethylated adenosines*) transcriptome-wide absolute single-base $m^6\text{A}$ map in human cells (Liu et al., *Nature Biotechnology* 41:355–366, 2023).
   - **Verified Accessions & URLs:**
     - GEO Series: `GSE210563` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210563`)
     - Key HEK293T WT replicates: `GSM6432590` (`HEK293T_GLORI+_rep1`), `GSM6432591` (`HEK293T_GLORI+_rep2`), plus `siMETTL3`, `siMETTL14`, `siWTAP`, `siYTHDF2`, heat-shock, and hypoxia samples in the same series.
   - **Size & Format:** `GSE210563_RAW.tar` processed site-level tabular files (`.totalCR.txt` / CSV/TSV; tens to low hundreds of MB uncompressed) reporting hg38 `chr`, `pos`, `strand`, read depth, conversion counts, and absolute $m^6\text{A}$ stoichiometry across **176,642 high-confidence shared $m^6\text{A}$ sites** in HEK293T (requiring local hg38 FASTA + GENCODE GTF to extract transcript-strand ±60–100 nt windows around each site).

2. **Biological Question & Potential Novelty**
   - Only a small fraction of genomic `DRACH` motifs are methylated, and methylated sites span stoichiometry from 5% to >95%. Beyond the recently discovered exon-junction-complex (EJC) ~100–200 nt exclusion rule (He et al., 2023; Uzonyi et al., 2023; Yang et al., 2022), **what higher-order flanking sequence couplings and local RNA secondary-structure tendencies determine quantitative $m^6\text{A}$ stoichiometry among identically matched `DRACH` motifs?**
   - **Novelty for Damask:** By conditioning strictly on the *exact* central 5-mer (`GGACU`, `GAACU`, etc.) and restricting to EJC-free regions (>200 nt from exon junctions / terminal-exon 3' UTRs), Damask asks whether residual sparse coupling at spans 4–40 nt reflects local stem-loop exposure/sequestration (`WC_pair`, `GU_wobble_orth`, `WC_stack`) or diffuse flanking purine/pyrimidine clouds (`RY_all`, `SW_all`)—and crucially uses `siMETTL3` knockdown from the *same* `GSE210563` series to distinguish true METTL3-catalyzed structural preferences from chemical GLORI deamination artifacts in dsRNA!

3. **Exact Damask Design**
   - **Modes:**
     - `C1` (high-stoichiometry `>= 0.50` vs unmethylated `< 0.02` expressed adenosines matched 1:1 on exact 5-mer `DRACH` + transcript compartment [last-exon 3' UTR vs internal CDS >200 nt from splice junctions]);
     - `C5` (continuous $m^6\text{A}$ stoichiometry trend across methylated matched-`DRACH` sites);
     - `C10` (CDS high-$m^6\text{A}$ windows vs synonymous-codon + junction-dinucleotide surrogates to separate RNA-level structure/context from amino-acid/codon usage!).
   - **Strand:** `strand_mode="single"` (spliced transcript orientation; never raw genomic window across introns!).
   - **Masks / Orders / Span:** `r = 2, 3, 4` across spans `3..40 nt` on ±75 nt spliced transcript windows (either masking the fixed central 5-mer or excluding offsets overlapping positions `-2..+2` so the central `DRACH` cannot leak into flanking marginals).
   - **Expected Regime & Rao Axes:** Expect `diffuse` (`structured_low_rank` or `degenerate_iupac`) or `hybrid` with negative/positive `WC_pair`, `GU_wobble_orth`, `WC_stack` (reflecting single-stranded loop accessibility for METTL3/14 vs dsRNA sequestration) plus `SW_all`/`RY_all` flanking bias.
   - **Control / Stratification:** Stratify by exact `DRACH` 5-mer, transcript region (3' UTR vs CDS), GC quartile (`delta0 > 0` for `r = 2`), minimum read coverage (`>= 30x` in both replicates), and run the **negative/specificity control** contrasting `siMETTL3`-sensitive sites vs `siMETTL3`-resistant non-converted adenosines.

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - Unconditioned `STREME`/`HOMER` simply rediscover `GGACU`/`DRACH`; once `DRACH` is matched between positives and negatives, contiguous PWM finders see almost nothing because flanking structural accessibility and diffuse context lack a single consensus motif.
   - `lsgkm` can predict $m^6\text{A}$ from sequence, but conflates local GC/di-nucleotide composition, codon bias in CDS, and EJC-proximal sequence composition with true higher-order structural pairing, and cannot isolate `WC_pair`/`GU_wobble_orth`/`WC_stack` orthogonal to $(r-1)$ sub-masks.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **EJC splice-junction exclusion confounder (major known literature effect):** Sites within ~100–200 nt of exon-exon junctions are strongly depleted of $m^6\text{A}$ and enriched in splice-regulatory motifs (ESE/ESS, polypyrimidine tracts). Failure to filter `dist_to_splice_junction > 200 nt` will cause Damask to rediscover splicing motifs rather than $m^6\text{A}$ flanking determinants!
   - **Chemical dsRNA non-conversion artifact in GLORI:** Glyoxal/nitrite deamination is less efficient in rigid double-stranded RNA stems, meaning *unmethylated* adenosines inside strong stems can mimic low-to-moderate $m^6\text{A}$! **Mandatory safeguard:** Validate every `WC_pair`/`WC_stack` signal by requiring it to collapse or invert in `siMETTL3` (`GSE210563`) knockdown samples.
   - **Transcript clustering / overlapping windows:** Closely spaced $m^6\text{A}$ sites (<100 nt apart on the same transcript) create near-duplicate overlapping windows—cluster/deduplicate windows by gene (block jackknife by gene ID) to prevent variance underestimation and `behrens_fisher_flag` artifacts.
   - **Spliced vs genomic coordinates & `r = 2` GC caveat:** Must extract *spliced* transcript sequences (not genomic hg38 intervals spanning introns), stratify by GC / set `delta0 > 0`, and check CDS vs 3' UTR separately (using `C10` synonymous-codon surrogates for CDS).

6. **Priority Tier**
   - **Tier 1** — High-novelty, high-power (176k sites) quantitative RNA modification dataset with built-in `siMETTL3` causal control that exercises `C1`, `C5`, `C10`, and exact RNA secondary-structure Rao axes beyond the solved `DRACH` motif.

---

#### D1.3 — Rfam 15.0 Bacterial Riboswitch Aptamer Families

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Rfam 15.0 Curated Bacterial Riboswitch Aptamer Families (`TPP`, `SAM-I`, `Purine`, `Cobalamin`).
   - **Verified Accessions & URLs:**
     - `RF00059` (TPP / THI-box riboswitch): `ftp://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/fasta_files/RF00059.fa.gz` (~115–119 seed; thousands of full bacterial hits)
     - `RF00162` (SAM-I / S-box riboswitch): `ftp://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/fasta_files/RF00162.fa.gz` (457 seed; ~9,625 full sequences across ~4,158 species)
     - `RF00167` (Purine riboswitch): `ftp://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/fasta_files/RF00167.fa.gz` (133 seed; ~4,097 full sequences across ~1,411 species)
     - `RF00174` (Cobalamin / B12 riboswitch): `ftp://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/fasta_files/RF00174.fa.gz` (~430 seed; thousands of full hits)
   - **Size & Format:** Plain gzipped FASTA (`.fa.gz`, ~0.5–5 MB per family); unaligned single-stranded RNA sequences (~70–220 nt typical aptamer lengths).

2. **Biological Question & Potential Novelty**
   - Riboswitch aptamers fold into conserved multi-stem tertiary architectures (hairpins, three-way junctions, pseudoknots) under strong purifying selection for canonical Watson–Crick stems and specific G–U wobble pairs, despite extensive primary-sequence divergence across bacterial phyla.
   - **Novelty for Damask:** Serves as the **gold-standard unaligned, MSA-free RNA secondary-structure benchmark and discovery test** for Damask's structural Rao axes (`WC_pair`, `GU_wobble_orth`, `WC_stack`, `GU_stack_orth`). Crucially asks: *without multiple sequence alignment, covariance models, or thermodynamic folding*, can sparse I-projection over unaligned sequences detect stacked helix pairing (`r = 4` `WC_stack` and `GU_stack_orth` after cancelling all `r = 3` and `r = 2` sub-masks) and distinguish structural families (`C3`) purely from sparse span profiles?

3. **Exact Damask Design**
   - **Modes:**
     - `C10` (primary test: real riboswitch family sequences vs exact dinucleotide-shuffled surrogates, preserving every sequence's exact mono- and dinucleotide counts);
     - `C3` (4-class contrast across `RF00059`, `RF00162`, `RF00167`, `RF00174` to separate family-specific stem spans and conserved aptamer cores);
     - `E4` (within-family background Markov-2/3 I-projection to verify standalone uncontrasted structural detection).
   - **Strand:** `strand_mode="single"` (RNA transcript strand; map `U -> T` internally if required).
   - **Masks / Orders / Span:** `r = 2` (all spans `4..40 nt`, probing base-pairing distances across hairpins/stems), `r = 3` (bulged/stacked triplets), and `r = 4` dinucleotide-pair stacks (`[0, 1, d, d+1]` for `d = 5..35 nt`, directly activating `WC_stack` and `GU_stack_orth`!).
   - **Expected Regime & Rao Axes:** `structured_low_rank` (or `hybrid`: focal ligand-binding core motifs + structured pairing cloud) with strong positive projection onto `WC_pair`, `WC_stack`, and `GU_wobble_orth`/`GU_stack_orth` at stem-loop spans characteristic of each aptamer (e.g., `RF00167` compact P2/P3 hairpins at spans ~10–25 nt).
   - **Control / Stratification:** Cluster sequences at `<= 80%` sequence identity (`CD-HIT-EST` / `MMseqs2`) before analysis, stratify by genomic GC bin (and/or use `delta0 > 0` for `r = 2`), and include a length-matched shuffled negative control to verify zero false discovery on `WC_stack`.

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - `STREME` and `HOMER` only discover short conserved single-stranded ligand-binding loops (e.g., the `CUGAGA` TPP box or purine-binding junction residues); they are completely blind to covarying base-paired stems whose primary sequence changes across species while preserving Watson–Crick/G–U complementarity.
   - `lsgkm` uses gapped $k$-mers up to modest width (~10–12 nt) and cannot reach long-range stem spans (15–35 nt), nor can it isolate `WC_stack`/`GU_stack_orth` orthogonal to lower-order dinucleotide and 3-mer margins (`C10` dinucleotide-shuffled surrogates).

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Severe phylogenetic redundancy / near-duplicates:** Full Rfam FASTA files contain thousands of near-identical strains (e.g., *E. coli* / *Bacillus* isolates). Running Damask on unclustered `RF*.fa.gz` will catastrophically under-estimate block-jackknife variance and trigger spurious `focal` calls from over-represented clades. **Mandatory fix:** Deduplicate/cluster at `<= 80%` identity and block-jackknife by genus/family!
   - **Indel smearing of fixed-span pairing peaks:** Variable hairpin loop lengths across homologs smear fixed-lag pairing (`[0, d]` and `[0, 1, d, d+1]`) across a band of spans `d` rather than a single sharp lag; test both compact-loop families (`RF00167` Purine) and larger variable-insertion families (`RF00174` Cobalamin) to characterize Damask's indel-tolerance boundary honestly.
   - **Cross-species GC heterogeneity (`r = 2` GC caveat):** Bacterial riboswitches span AT-rich Firmicutes (~30% GC) to GC-rich Actinobacteria (~70% GC). Unstratified pooling across species creates strong cross-sequence GC covariance (`SW_all` / `compositional_domain`); `C10` per-sequence dinucleotide shuffling automatically matches each sequence's exact GC and dinucleotide distribution, and `delta0 > 0` protects `r = 2` background tests.
   - **Prior literature:** Rfam secondary structures are already fully known via Infernal covariance models; value here is as a rigorous **real-biology validation & calibration benchmark** for MSA-free `WC_pair`/`WC_stack`/`GU_stack_orth` detection rather than discovering a new riboswitch fold.

6. **Priority Tier**
   - **Tier 1** — Fastest, cleanest, zero-preprocessing real-RNA ground-truth benchmark for Damask's `WC_pair`, `GU_wobble_orth`, `WC_stack`, and `GU_stack_orth` Rao axes under `C10` dinucleotide-shuffled surrogates.

---

#### D1.4 — APARENT Human 3' UTR Alternative Polyadenylation (APA) MPRA (Bogard et al., 2019)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** APARENT (*APA REgression NeT*) Human 3' UTR Alternative Polyadenylation Massively Parallel Reporter Assay (Bogard, Linder, Rosenberg, & Seelig, *Cell* 178:91–106, 2019).
   - **Verified Accessions & URLs:**
     - GEO Series: `GSE113849` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113849`)
     - Zenodo Processed Data Archive: `https://doi.org/10.5281/zenodo.7317654`
     - GitHub Code & Library Specs: `https://github.com/johli/aparent` (and `https://github.com/johli/aparent-resnet`)
   - **Size & Format:** >3,000,000 random/mutagenized 3' UTR APA reporter sequences (fixed **205-nt** 3' UTR sequence windows with proximal/distal polyA isoform counts and cleavage-site profiles); processed CSV/HDF5/NPZ bundles on Zenodo (several hundred MB to multi-GB across sub-libraries; easily subsampled to 50k–200k unique constructs per sub-library).

2. **Biological Question & Potential Novelty**
   - Human 3' end cleavage and polyadenylation integrate an upstream element (`USE`, e.g., `UGUA`), a central hexamer (`PAS`: `AAUAAA` or weaker variants), a downstream U/GU-rich CstF64 element (`DSE`), G-rich auxiliary elements, and local RNA secondary structure that either sequesters or exposes the PAS/cleavage site.
   - **Novelty for Damask:** Unlike chr7/9 splice sites (excluded), APA operates over a broader, more plastic ~150-nt 3' UTR architecture with weak/degenerate `DSE` clouds and multi-element spacing. By conditioning on a fixed canonical `AAUAAA` hexamer inside the random sub-libraries (eliminating the dominant focal PAS), Damask can cleanly dissect: (i) **higher-order gapped coupling** between `USE`–`PAS`–`DSE` (`r = 3, 4` across spans 10–60 nt), (ii) whether the CstF64 `DSE` is a `diffuse` (`degenerate_iupac` / `KM_all` U/G-rich) cloud vs `multi_motif`, and (iii) whether proximal cleavage suppression maps onto `WC_pair`/`WC_stack` hairpin sequestration of the PAS/cut site!

3. **Exact Damask Design**
   - **Modes:**
     - `C5` (continuous proximal isoform log-odds across random-library constructs sharing identical core `AAUAAA` at the anchored PAS slot);
     - `C1` (top 10% vs bottom 10% proximal PAS usage matched on core PAS hexamer);
     - `C6` (within-sequence position-bin contrast across 4–5 bins of the 205-nt window—upstream USE bin, central PAS bin, cleavage/DSE bin, far-downstream G-rich bin—testing positional architecture with `strand_mode="single"`).
   - **Strand:** `strand_mode="single"`.
   - **Masks / Orders / Span:** `r = 2, 3, 4`, spans `2..45 nt` (both local `2..10 nt` for `DSE`/`USE` diffuse clouds and long-range `15..45 nt` for `USE`-`DSE` or PAS-sequestration stem pairing).
   - **Expected Regime & Rao Axes:** Unconditioned $\to$ `focal` (`AAUAAA`) + `hybrid`; PAS-conditioned $\to$ `hybrid` / `diffuse` (`degenerate_iupac` on `KM_all` U/G-rich `DSE`), plus negative `WC_pair`/`WC_stack` around the PAS/cut zone (stem sequestration inhibits cleavage).
   - **Control / Stratification:** Restrict strictly to **one single random sub-library** per run (e.g., `doubledope` or `simple` random 3' UTR library), strip all constant vector/backbone flanking nucleotides, stratify by GC quartile (`delta0 > 0` for `r = 2`), and require minimum total UMI/read count (`>= 20`) per construct.

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - `STREME`/`HOMER` are overwhelmed by `AAUAAA` and `UGUA`; once conditioned on `AAUAAA`, they struggle to summarize the plastic, positionally diffuse U/GU-rich `DSE` cloud and completely miss base-pairing sequestration (`WC_pair`/`WC_stack`) or higher-order `r = 3, 4` cross-element couplings after subtracting $(r-1)$ marginals.
   - `lsgkm` lacks positional/structural axis decomposition and cannot separate simple U/G mononucleotide/dinucleotide enrichment from true higher-order pairwise/stacking interactions.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **`C6` pooled-bin Simpson's paradox & exchangeability violation:** In APARENT, the PAS hexamer is placed at a designed anchor coordinate in many sub-libraries, so sequence composition (and variance across constructs) differs dramatically between the PAS bin, upstream bin, and downstream DSE bin! Naive `C6` across heterogeneous sub-libraries or non-exchangeable bins can trigger Simpson's paradox and `behrens_fisher_flag`. **Mitigation:** Run `C6` only within a single homogeneous random-flank library where non-PAS regions are truly uniform random RNA in the input, and inspect per-bin dispersion diagnostics!
   - **Multi-sub-library backbone contamination:** APARENT combines >10 distinct sub-library designs with different constant primer/linker sequences. Never pool sub-libraries without stripping fixed vector segments and stratifying by sub-library ID.
   - **Known literature / CNN baseline:** Bogard et al. (2019) and Linder et al. (2022, APARENT2) already trained deep CNNs/ResNets that achieve near-ceiling $R^2$ on APARENT and extracted motifs via attribution. Novelty for Damask is **mechanistic statistical decomposition** (exact `r-1`-cancelled higher-order coupling + calibrated `WC_pair`/`WC_stack` vs `diffuse` `KM_all` cloud testing), not claiming a new polyA motif.
   - **Low-count isoform ratio noise & PCR duplicates:** Constructs with very low read counts have noisy extreme isoform ratios (`0` or `1`); filter to well-supported unique barcodes (`>= 20–50` reads) to avoid variance inflation.

6. **Priority Tier**
   - **Tier 1** — Massive, ultra-clean random-sequence 3' UTR processing dataset (>3M constructs, 205 nt) ideal for `C5`/`C1`/`C6` testing of PAS-conditioned diffuse `DSE` clouds and RNA stem sequestration.

---

#### D1.5 — ADAR1 A-to-I RNA Editing: REDIportal v2.0 + Uzonyi et al. (2021) Probing MPRA

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Paired Endogenous + Synthetic ADAR1 A-to-I RNA Editing Benchmark:
     - **Endogenous:** REDIportal v2.0 Human A-to-I RNA Editing Atlas (Mansi et al., *Nucleic Acids Research* 49:D1012–D1019, 2021).
     - **Synthetic MPRA:** Systematic Probing of the ADAR1 RNA Editing Code (Uzonyi, Nir, Shoshan, et al., *Molecular Cell* 81:2374–2387, 2021).
   - **Verified Accessions & URLs:**
     - REDIportal v2.0 Downloads Portal: `https://rediportal.cloud.ba.infn.it/atlas/download.html` (historical mirror: `http://srv00.recas.ba.infn.it/webshare/ATLAS/donwload/TABLE1_hg38.txt.gz`; **15,683,855** human hg38 sites, gzipped TSV ~400–600 MB).
     - Uzonyi et al. (2021) MPRA: GEO `GSE155490` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155490`), BioProject `PRJNA649938` (~2,000 synthetic dsRNA hairpin constructs, ~100–150 nt variable structured RNA + 10-nt barcode).
   - **Size & Format:** REDIportal: gzipped TSV (`chr`, `pos`, `strand`, repeat/Alu annotation, GTEx editing levels; paired with hg38 FASTA for ±100–150 nt windows). `GSE155490`: GEO raw/processed oligo editing tables.

2. **Biological Question & Potential Novelty**
   - ADAR1 edits adenosines in imperfect double-stranded RNA (especially inverted *Alu* repeats and non-repetitive hairpins) with minimal primary-sequence motif specificity (only a weak 5'-G depletion / 3'-G preference), instead reading **dsRNA duplex geometry, A–C mismatches, G–U wobbles, and fixed spatial periodicities (~30–35 bp) relative to structural disruptions** (Uzonyi et al., 2021).
   - **Novelty for Damask:** ADAR substrates are the quintessential test case where primary-sequence motif enrichment is almost absent yet **long-range base-pairing (`WC_pair`, `GU_wobble_orth`, `WC_stack`, `GU_stack_orth`) and duplex-mismatch periodicity** dominate! In REDIportal **non-Alu (non-repetitive) coding & 3' UTR editing sites** vs unedited matched adenosines, Damask can ask whether unaligned local ±100 nt windows exhibit significant `WC_pair`/`GU_wobble_orth` stem-forming signatures and ~30–35 nt periodic structural signatures without running RNAfold or BLASTing inverted repeats—validated directly against the controlled synthetic hairpins in `GSE155490`.

3. **Exact Damask Design**
   - **Modes:**
     - REDIportal non-Alu sites: `C1` (highly edited non-Alu adenosines, editing `>= 20%`, vs matched unedited adenosines in the same genes/3' UTRs matching the immediate `[-1, 0, +1]` triplet) and `C5` (continuous GTEx median editing level);
     - `GSE155490` synthetic library: `C5` (continuous editing efficiency across hairpin variants) and `C6` (within-construct position bins relative to structural disruption/loop anchor, `strand_mode="single"`).
   - **Strand:** `strand_mode="single"` (transcript RNA strand).
   - **Masks / Orders / Span:** `r = 2` and `r = 4` (`[0, 1, d, d+1]`) across spans `d = 6..60 nt` (capturing local hairpin stems and ~30–35 nt structural disruption intervals).
   - **Expected Regime & Rao Axes:** `structured_low_rank` with strong `WC_pair`, `WC_stack`, and `GU_wobble_orth` enrichment (and depleted `5'-G` local `r = 2` motif only if triplet-unmatched).
   - **Control / Stratification:** **Strictly separate *Alu* vs non-*Alu* sites** in REDIportal (inverted *Alu* pairs are typically 200–2,000 nt apart and also phylogenetically identical repeats!); deduplicate overlapping editing clusters (one site per 200-nt locus / block-jackknife by gene), match `[-1, 0, +1]` flanking bases, and apply `delta0 > 0` for `r = 2`.

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - `STREME` and `HOMER` find only the trivial 3-nt `HAG` (5'-non-G, 3'-G) local ADAR preference—or simply rediscover the *Alu* consensus repeat if *Alu* sites are left in—completely missing non-repetitive dsRNA base-pairing (`WC_pair`/`WC_stack`) and G–U wobble tolerance.
   - `lsgkm` cannot span 30–60 nt hairpin arm distances and cannot decompose duplex pairing vs mismatch/wobble axes (`GU_wobble_orth`).

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - ***Alu* repeat dominance & long-distance pairing (>200 nt):** >90% of REDIportal sites lie in inverted *Alu* elements whose complementary partner is often 300–2,000 nt away! Inside a ±100 nt window, *Alu* sites will either fail to contain their pairing partner *or* simply produce massive near-duplicate *Alu* sequence clusters (`behrens_fisher_flag`, bogus `focal` calls). **Mandatory fix:** Analyze **non-Alu, non-repetitive sites** separately (and test inverted-Alu pairs only as concatenated duplex arms, never raw unclustered *Alu* windows).
   - **Small sample size & non-independence in `GSE155490`:** Uzonyi et al. (2021) has only **~2,000 designed hairpin variants** built as systematic perturbations of a small number of parent dsRNA scaffolds! That is too small/clustered for high-dimensional `r = 4` scanning across many spans; restrict `GSE155490` to `r = 2` / targeted structural Rao axes with scaffold-grouped block jackknife (or `C4` matched WT-vs-mutant pairs) and use REDIportal non-Alu sites for full-power scanning.
   - **REDIportal server mirror reliability & SNP contamination:** The legacy `srv00.recas.ba.infn.it` direct path can experience downtime; use the current `rediportal.cloud.ba.infn.it/atlas/download.html` portal and filter out dbSNP-annotated positions and low-coverage/single-sample sites.
   - **Prior literature:** Both the 5'-non-G/3'-G preference and the ~30–35 bp disruption-offset rule are already reported in Uzonyi et al. (2021); Damask's value is demonstrating MSA-free, alignment-free detection of dsRNA pairing (`WC_pair`/`GU_wobble_orth`) on endogenous non-Alu editing windows.

6. **Priority Tier**
   - **Tier 2** — Compelling biological showcase for `WC_pair`/`GU_wobble_orth`/`WC_stack`, tempered by *Alu* repeat/long-distance pairing confounders in REDIportal and small scaffold-clustered N (~2,000) in `GSE155490`.

---

#### D1.6 — Human 3' UTR Fast-UTR Stability & ARE Registration MPRA (Siegel et al., 2022)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Fast-UTR Massively Parallel Analysis of Human 3' UTRs and AU-Rich Element (ARE) Destabilization (Siegel et al., *G3: Genes, Genomes, Genetics* 12(1):jkab404, 2022).
   - **Verified Accessions & URLs:**
     - GitHub Data Repository: `https://github.com/david-a-siegel/AU-Rich-Elements`
     - Direct Processed CSVs: `sequence_level_data_Jurkat.csv`, `sequence_level_data_Jurkat_T0T4_logRatios.csv`, `sequence_level_data_column_descriptions.txt`
   - **Size & Format:** Ready-to-use CSV tables (tens of MB) covering **41,288** human 3' UTR sequence fragments (**160 nt** each, spanning 13,334 3' UTR regions across 4,653 RefSeq transcripts), including **9,142** native AREs paired with systematically **mutated ARE control fragments**, measured for steady-state abundance and actinomycin-D decay (`T0 -> T4` log-ratios) in Jurkat T cells.

2. **Biological Question & Potential Novelty**
   - AU-rich elements (`AUUUA` pentamers and extended `UUAUUUAUU` nonamers) drive rapid mRNA decay via ZFP36/TTP, KHSRP, and AUF1, yet individual `AUUUA` occurrences often fail to destabilize mRNA. Siegel et al. showed that **ARE length and periodic registration/phasing** strongly predict decay.
   - **Novelty for Damask:** Directly tests **higher-order gapped periodicity and diffuse AU-rich cloud architecture** (`r = 3, 4` across spans 5–25 nt) using both `C4` (**matched WT vs ARE-mutant pairs** on identical 160-nt 3' UTR backgrounds—completely eliminating gene/GC confounding!) and `C5` (continuous `T0 -> T4` decay rate across non-ARE and ARE-matched 3' UTRs to uncover secondary-structure masking via `WC_pair`/`WC_stack` and non-ARE destabilizing/stabilizing diffuse elements).

3. **Exact Damask Design**
   - **Modes:**
     - `C4` (matched-pair contrast: native destabilizing ARE 160-nt fragments vs their matched ARE-mutated siblings, verifying Damask's `C4` calibration and characterizing multi-scale `AUUUA` registration vs diffuse U-rich flanks);
     - `C5` (continuous `T0 -> T4` decay log-ratio across the non-ARE or ARE-count-matched 3' UTR subset, probing flanking structural accessibility and non-canonical decay elements);
     - `C1` (top vs bottom decile stability among 3' UTRs stratified by `AUUUA` count and GC quartile).
   - **Strand:** `strand_mode="single"`.
   - **Masks / Orders / Span:** `r = 2, 3, 4` across spans `2..25 nt`, specifically testing periodic gapped masks at `lag = 4, 5, 8, 9, 10 nt` (pentamer/nonamer registration) and `WC_pair`/`GU_wobble_orth` stems that sequester AREs into double-stranded hairpins (stabilizing mRNA).
   - **Expected Regime & Rao Axes:** `hybrid` or `diffuse` (`degenerate_iupac` / `SW_all` AT-rich clouds + periodic gapped `r = 3, 4` registration); stabilizing interaction on `WC_pair`/`WC_stack` when flanking bases base-pair across the ARE.
   - **Control / Stratification:** Use `C4` pairing to cancel background sequence composition exactly; for `C5`/`C1`, stratify by GC quartile (`delta0 > 0` for `r = 2`), cluster overlapping/tiled fragments from the same parent RefSeq 3' UTR for block jackknife, and filter out low-read-count oligos.

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - `STREME`/`HOMER` simply output a single degenerate `AUUUA` or poly-U PWM, failing to capture multi-copy periodic registration across 10–25 nt spans or separate a genuine phased `r = 4` nonamer/repeat coupling from simple local AU-richness (`SW_all` compositional domain).
   - `lsgkm` cannot leverage `C4` matched WT-vs-mutant pairs or decompose stabilizing base-pairing (`WC_pair`) orthogonal to AU nucleotide composition.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Overlapping tiling & mutagenesis near-duplicates:** The 41,288 fragments derive from 13,334 3' UTR regions across 4,653 transcripts plus mutated controls (~3–9 related oligos per locus). Treating all 41k oligos as i.i.d. will severely under-estimate jackknife variance! **Mandatory fix:** Group block-jackknife units by parent `RefSeq_transcript_ID` (or run strictly on deduplicated native fragments for `C1`/`C5` and paired siblings for `C4`).
   - **`r = 2` GC/AU compositional dominance (`delta0 > 0`):** AREs are strongly AU-rich, and global 3' UTR GC content correlates with baseline stability in Jurkat cells. Without `delta0 > 0`, GC stratification, and `r-1` margin cancellation, `r = 2` masks will fire broadly as `compositional_domain`.
   - **Cell-type specificity & actinomycin-D perturbation:** Stability measurements come from a single human T-cell line (Jurkat, resting/stimulated); ARE-binding factors (e.g., ZFP36) are strongly expressed in T cells, so non-ARE signals may differ in other cell types. *(Note: Zebrafish embryonic UTR-seq `GSE106677`, Rabani et al., 2017, 90,000 110-nt oligos, is a strong orthogonal vertebrate follow-up if cross-species replication is desired.)*
   - **Prior literature:** ARE length and registration effects are already the headline finding of Siegel et al. (2022); novelty for Damask lies in testing **structural sequestration (`WC_pair`/`WC_stack`)** and **residual non-ARE diffuse decay clouds** after cancelling `r - 1` margins.

6. **Priority Tier**
   - **Tier 2** — Immediately downloadable processed CSVs (`N = 41,288`, 160 nt) with rare built-in `C4` WT-vs-mutant pairs and clean `T0 -> T4` decay scores, though parent-transcript clustering and known ARE biology cap standalone novelty relative to Tier 1.

---

#### D1.7 — Programmed -1 Ribosomal Frameshifting (-1 PRF) Synthetic Library (Mikl et al., 2020)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** High-Throughput Interrogation of Programmed -1 Ribosomal Frameshifting in Human Cells (Mikl, Pilpel, & Segal, *Nature Communications* 11:3061, 2020).
   - **Verified Accessions & URLs:**
     - GEO Series: `GSE145684` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145684`)
     - GitHub Processed Dataframes & Code: `https://github.com/martinmikl/PRF_mpra` (`fsdf.csv`, `fsvarsdf.csv`) + *Nature Communications* Supplementary Data 1–3.
   - **Size & Format:** Processed CSV/XLSX tables (~5–20 MB) containing **12,809** systematically designed -1 PRF variants plus **581** HIV *gag-pol* clinical isolate sequences; each 210-nt oligo encodes a **162-nt variable region** (slippery sequence + spacer + ~120 nt downstream coding/structured region) with quantitative FACS-seq % frameshifting efficiency.

2. **Biological Question & Potential Novelty**
   - Efficient -1 PRF requires tight coupling between a local 7-nt **slippery sequence** (`X XXY YYZ`), a strict **5–9 nt spacer**, and a downstream **RNA stem-loop or H-type pseudoknot** that stalls the elongating ribosome—all embedded inside an active reading frame.
   - **Novelty for Damask:** Tests whether Damask detects **multi-scale cross-module RNA structure** (`WC_pair`, `GU_wobble_orth`, `WC_stack`, `GU_stack_orth`) inside translated coding sequence *after* controlling for reading-frame codon usage via **`C10` (synonymous-codon + junction-dinucleotide surrogates)**, and evaluates whether `C4` (matched native vs stem-disrupted/compensatory-rescue pairs) cleanly isolates compensatory base-pairing interactions at `r = 2` and `r = 4`!

3. **Exact Damask Design**
   - **Modes:**
     - `C10` (high-PRF downstream ~120-nt coding regions vs in-frame **synonymous-codon + junction-dinucleotide surrogates**—the single best real-data test of Damask's codon-preserving `C10` surrogate mode!);
     - `C4` (matched pairs of active native/rescue PRF constructs vs stem-disrupted mutant siblings sharing the exact same slippery heptamer);
     - `C5` (continuous % PRF efficiency across variants conditioned on functional slippery site, clustered by parent PRF scaffold).
   - **Strand:** `strand_mode="single"`.
   - **Masks / Orders / Span:** `r = 2, 3, 4` across spans `4..45 nt` on the 120-nt downstream stimulatory element (separately from the upstream slippery site, plus cross-boundary masks spanning spacer + stem start).
   - **Expected Regime & Rao Axes:** `structured_low_rank` / `hybrid` with strong `WC_pair`, `WC_stack`, and `GU_wobble_orth` enrichment on the downstream 120-nt region after synonymous-codon cancellation.
   - **Control / Stratification:** Strip 35-nt flanking priming handles and barcode to leave exact 162-nt coding variable sequence (maintaining exact reading frame for `C10`!); cluster block jackknife by **parent PRF scaffold** (HIV-1, SARS-CoV, PEG10, CCR5, etc.); stratify by GC (`delta0 > 0` for `r = 2`).

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - `STREME`/`HOMER` find only the canonical slippery heptamers (`UUUUUUA`, `GGGAAAC`) and fail completely on downstream stem-loops/pseudoknots whose sequences differ across viruses and human genes while conserving base-pairing geometry.
   - `lsgkm` cannot enforce in-frame synonymous-codon + junction-dinucleotide nulls (`C10`) and therefore confounds amino-acid/codon periodicity (`3-nt` frame bias) with true mRNA secondary-structure coupling.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Severe scaffold non-independence (critical design pitfall!):** The 12,809 variants are *not* 12,809 independent biological sequences—they are combinatorial/mutagenesis sweeps around a modest set of native viral and human PRF scaffolds, plus 581 closely related HIV clinical isolates! Naive sequence-level jackknife will severely inflate $z$-scores and trigger false positives / `behrens_fisher_flag`. **Mandatory fix:** Use parent-scaffold block jackknife, deduplicate HIV isolates, or frame primary inference via `C4` matched pairs and `C10` per-sequence synonymous surrogates.
   - **3-nt codon periodicity aliasing:** Because the 162-nt insert is translated in-frame, nucleotide periodicity at `span = 3, 6, 9, ...` arises trivially from codon usage and amino-acid bias. Uncontrolled `E3`/`E4` or dinucleotide-only `C10` will confuse codon periodicity with RNA structure—`C10` synonymous-codon + junction-dinuc control is *mandatory*.
   - **Pseudoknot heterogeneity & low effective independent N:** Only a subset of scaffolds drive robust (>2–5%) frameshifting in human cells; power for `r = 4` across wide spans will be moderate once clustered by scaffold.
   - **Prior literature:** Mikl et al. (2020) already modeled PRF efficiency using minimum free energy (MFE) and paired-base features; novelty for Damask is demonstrating **codon-controlled `C10` alignment-free structural detection** on real translated human/viral RNA.

6. **Priority Tier**
   - **Tier 2** — Uniquely tailored showcase for Damask's **synonymous-codon + junction-dinucleotide `C10`** mode and `C4` stem-rescue pairs, kept out of Tier 1 solely because the 12.8k library is heavily clustered around a limited number of parent PRF scaffolds.

---

#### D1.8 — Human & Viral Cap-Independent Translation / IRES MPRA (Weingarten-Gabbay et al., 2016)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Systematic Discovery of Cap-Independent Translation Sequences (IRES) in Human and Viral Genomes (Weingarten-Gabbay et al., *Science* 351(6270):aad4939, 2016).
   - **Verified Accessions & URLs:**
     - GEO Series: `GSE74277` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74277`)
     - Publication Supplementary Tables S1–S8 (*Science*, 2016; containing full 55,000 oligo sequences, FACS-seq IRES scores, and promoter/splicing control flags).
   - **Size & Format:** Processed oligo-level tables (~10–50 MB) plus raw GEO sequencing archives covering **55,000** designed 210-nt DNA oligonucleotides each containing a **174-nt test sequence** from human 5' UTRs, viral genomes, 18S rRNA complementarity screens, and systematic mutagenesis sets.

2. **Biological Question & Potential Novelty**
   - Internal ribosome entry sites (IRESs) recruit ribosomes independently of the 5' cap via a notoriously heterogeneous mix of mechanisms: short focal patches complementary to 18S rRNA, polypyrimidine/ITAF-binding tracts (`PTBP1`, `PCBP2`), and structured RNA stem-loops/pseudoknots.
   - **Novelty for Damask:** Ideal real-world test of **heterogeneous multi-mechanism classification**—determining whether human vs viral cap-independent elements separate cleanly into `multi_motif` (focal 18S rRNA hybridization patches / ITAF motifs), `structured_low_rank` (`WC_pair`/`WC_stack` viral stem-loops), and `diffuse` / `compositional_domain` (poly-U/C unstructured landing pads) under a single calibrated I-projection framework.

3. **Exact Damask Design**
   - **Modes:**
     - `C1` (validated active IRES sequences vs inactive controls, analyzed *separately* for human-derived vs viral-derived subsets);
     - `C5` (continuous cap-independent translation activity score);
     - `C10` (active IRES sequences vs local-block Markov-2 / dinucleotide-shuffled surrogates to isolate higher-order motif/structure beyond strong pyrimidine/GC composition).
   - **Strand:** `strand_mode="single"`.
   - **Masks / Orders / Span:** `r = 2, 3, 4` across spans `2..35 nt` on the exact 174-nt test sequence (constant cloning primers stripped).
   - **Expected Regime & Rao Axes:** Viral IRES subset $\to$ `hybrid` / `structured_low_rank` (`WC_pair`, `WC_stack`, `GU_wobble_orth`); human cellular IRES subset $\to$ `multi_motif` + `diffuse` (`RY_all` polypyrimidine clouds and 18S-complementary local 3–4-mers).
   - **Control / Stratification:** **Mandatory exclusion** of all oligos flagged for cryptic promoter or cryptic splicing activity in the bicistronic control assays (Tables S1–S8); deduplicate overlapping tiling windows & mutagenesis series (cluster block-jackknife by parent gene/virus); stratify by GC quartile and viral-vs-human origin (`delta0 > 0` for `r = 2`).

4. **Why Incumbents (`STREME` / `HOMER` / `lsgkm`) Miss It**
   - `STREME`/`HOMER` latch onto poly-C/poly-U runs or a single dominant ITAF motif (`UCUU`) and miss distributed secondary-structure pairing (`WC_pair`/`WC_stack`) and multi-motif heterogeneity across viral vs cellular classes.
   - `lsgkm` blurs GC/pyrimidine composition (`RY_all`/`SW_all` compositional domains) with genuine higher-order gapped/structural features and provides no calibrated distinction between `compositional_domain`, `diffuse`, and `structured_low_rank`.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Cryptic promoter & cryptic splicing artifacts (notorious confounder!):** Bicistronic DNA-plasmid IRES reporters frequently produce false-positive downstream GFP expression via cryptic internal transcription initiation or cryptic 3' splice acceptors inside the 174-nt insert! Failing to filter using the paper's dedicated promoter-control and splicing-control assay scores will cause Damask to rediscover DNA promoter elements (`TATA`, `Inr`, `SP1`) or splice sites instead of RNA IRES biology.
   - **Tiling/mutagenesis near-duplicates:** Many of the 55,000 oligos are overlapping sliding windows along viral genomes or scanning mutagenesis panels of known IRESs (e.g., EMCV, HCV, CrPV). Must isolate the non-redundant native screen subset and cluster by parent locus for block jackknife to avoid variance collapse and `behrens_fisher_flag`.
   - **Human vs viral compositional chasm (`r = 2` GC caveat):** Human 5' UTRs are markedly GC-rich (~60–70% GC, high CpG) whereas many RNA virus genomes are AU-rich (~40–50% GC). Never pool human and viral oligos in an unstratified `C1` contrast; run stratified by origin + GC quartile with `delta0 > 0`.
   - **Prior literature:** Weingarten-Gabbay et al. (2016) already identified poly-U/C elements, 18S rRNA complementarity, and structural accessibility via RNAfold/k-mer regression; Damask's added value is rigorously separating `compositional_domain` vs `structured_low_rank` vs `multi_motif` after exact `r - 1` margin cancellation.

6. **Priority Tier**
   - **Tier 2** — Rich 55k-sequence (174 nt) human+viral RNA translation screen, held back from Tier 1 by bicistronic cryptic-promoter/splicing artifact filtering requirements and tiling/mutagenesis redundancy.

---

### 4.2 Category 2: Cis-Regulatory Grammar, MPRAs & Enhancers (7 Unique Datasets: `D2.1`–`D2.7` + Cross-Ref to `D4.1`)

*Compiled verbatim from `scout-cisreg` (`#62`, `scratch/dataset_discovery/cat2_cisreg.md`). Dataset 7 (Gosai et al., 2024 Malinois/CODA) was deduplicated across Categories 2 and 4 and merged in full into **`D4.1`** below.*

#### D2.1 — DeepSTARR *Drosophila* S2 Developmental vs Housekeeping Enhancers (de Almeida et al., 2022)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** DeepSTARR *Drosophila melanogaster* S2 UMI-STARR-seq Developmental & Housekeeping Enhancer Atlas (de Almeida et al., *Nature Genetics* 2022).
   - **Verified Accessions & URLs:**
     - Processed sequence + activity dataset: Zenodo DOI [`10.5281/zenodo.5502060`](https://doi.org/10.5281/zenodo.5502060) (`Sequences_Train.fa`, `Sequences_Val.fa`, `Sequences_Test.fa`, and matching `Sequences_activity_{Train,Val,Test}.txt`).
     - Raw UMI-STARR-seq sequencing data: NCBI GEO [`GSE183939`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183939).
     - Reference code: GitHub [`bernardo-de-almeida/DeepSTARR`](https://github.com/bernardo-de-almeida/DeepSTARR).
   - **Size & Format:** Plain FASTA + TSV (`~150 MB` uncompressed across splits); **242,026 unique 249-bp** *D. melanogaster* genomic windows (expanded to **484,052** records via reverse-complement augmentation: `402,296` train / `40,570` val / `41,186` test), each annotated with two continuous quantitative scores (`Dev_log2_enrichment` and `Hk_log2_enrichment`).

2. **Biological Question & Potential Novelty**
   - Developmental (`Dev`) and housekeeping (`Hk`) enhancers in *Drosophila* use distinct TF vocabularies (e.g., GATA, AP-1, Twist, Trl/GAGA for `Dev`; Dref, Ohler1/6/7, BEAF-32 for `Hk`) and display short-range **heterotypic/homotypic motif spacing syntax** (e.g., Twist–Twist, AP-1–GATA, Dref–Ohler interactions).
   - **Potential Novelty:** While DeepSTARR probed spacing via *in silico* neural-network perturbation on hand-picked motif pairs, Damask can perform a **hypothesis-free, FWER-controlled, margin-cancelled screen** across all sparse masks `(r=2..5, span <= 24)` to separate genuine irreducible higher-order enhancer syntax (`focal` / `multi_motif` / `hybrid`) from lower-order motif co-density and compositional background (`compositional_domain` / `below_min_effect`), directly quantifying how much of developmental vs housekeeping grammar lives strictly above additive `(r-1)` sub-masks.

3. **Exact Damask Design**
   - **Primary modes:**
     - **`C1` (binary contrast):** Active developmental enhancers (`Dev_log2 > 2`, `Hk_log2 < 0.5`) vs active housekeeping enhancers (`Hk_log2 > 2`, `Dev_log2 < 0.5`), and each active class vs inactive genomic windows (`Dev_log2 < 0`, `Hk_log2 < 0`).
     - **`C5` (continuous covariate):** Separate continuous-trend scans across all 242,026 unique windows using `covariates = Dev_log2_enrichment` and `covariates = Hk_log2_enrichment`.
     - **`C4` (GC-stratified):** 5-bin GC quantile strata to decouple housekeeping promoter-proximal GC enrichment from sparse motif grammar.
   - **Strand mode:** `strand_mode="both"` (enhancers are assayed unoriented relative to minimal promoter; reverse-complement symmetry holds).
   - **Masks / orders / span:** `orders=(2, 3, 4, 5)`, `max_span=20` (plus targeted `max_span=28` at `r=3,4` for short-range TF–TF spacing up to ~20 bp edge-to-edge); `explainer="E3"`.
   - **Expected regime / axis:** `multi_motif` and `hybrid` at `r=3..5` for known `Dev` (AP-1 `TGASTCA`, GATA `WGATAR`, Twist `CATATG`) and `Hk` (`TATCGATA` Dref, Ohler1/6) gapped cores; `diffuse` (`degenerate_iupac` / `structured_low_rank`) for GAGA/Trl dinucleotide-repeat-like tracts (`GA` repeats) and degenerate flanking syntax; `compositional_domain` at `r=2` unless GC-stratified.
   - **Control / stratification:** Deduplicate RC pairs back to the 242,026 unique genomic loci; block jackknife by **chromosome arm / genomic macro-block** (e.g., 500 kb genomic intervals rather than per-sequence blocks); set `min_effect_delta0 > 0` (e.g., `0.05`–`0.10`) for `r=2` and run `sdust` sensitivity check for Trl `(GA)_n` tracts.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Discover individual consensus PWMs (Dref, AP-1, GATA, Twist) independently, treating composite gapped interactions either as separate motifs or as over-long low-IC wings without cancelling lower-order monomeric margins; they also fail on continuous `C5` activity without arbitrary binarization cutoffs and cannot distinguish focal spacing syntax from diffuse `GA`/composition clouds.
   - **`lsgkm`:** Achieves strong classification AUC on `Dev` vs `Hk` (and SVR on `C5`), but mixes additive single-TF k-mer weights with true cross-spacer interactions and GC bias into uncalibrated SVM weights with no formal Rung 1–3 higher-order test, no FWER control, and no `focal` vs `diffuse` decomposition.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **CRITICAL Reverse-Complement Augmentation Trap:** `Sequences_Train.fa` (402,296 rows) explicitly includes **both forward and reverse-complement copies** of every training window (doubling 242,026 unique loci to 484,052 total rows). Feeding the raw Zenodo FASTAs directly into Damask with `strand_mode="both"` counts every locus 4× instead of 2× and severely underestimates jackknife/Rao–Scott variance. **Must deduplicate RC pairs first.**
   - **Overlapping Genomic Windows:** Many 249-bp STARR-seq windows overlap along *D. melanogaster* chromosomes (especially around peaks), creating strong inter-sequence autocorrelation; sequence-level jackknife blocks will be anticonservative—use **genomic coordinate macro-blocks** (`block_unit="macro_block"`).
   - **Promoter-Proximal Confound in `Hk`:** Housekeeping enhancers heavily overlap TSS/5' core promoters (higher GC/CpG and Ohler core motifs) compared to distal intronic/intergenic `Dev` enhancers, guaranteeing an `r=2` GC-mixture leak unless GC-stratified (`C4`) and guarded by `min_effect_delta0 > 0`.
   - **Trl `(GA)_n` Low-Complexity Tracts:** *Drosophila* developmental enhancers are rich in GAGA factor `(GA)_n` tandem repeats, which can trigger high-order self-overlap inflation (`S6` regime) — compare raw vs `sdust`-masked runs.
   - **Prior Literature:** Extensive prior CNN/interpretability work (de Almeida et al. 2022; BPNet/DeepSTARR syntax analyses), so biological novelty hinges on formal margin-cancelled statistical separation of true epistasis from additive motif co-occurrence rather than discovering Dref or Twist *de novo*.

6. **Priority Tier**
   - **Tier 1** — Compact, directly downloadable FASTA + dual continuous-activity benchmark with clean 249-bp windows that exercises `C1`, `C4`, `C5`, and higher-order syntax decomposition immediately with zero BAM/FASTQ preprocessing.

---

#### D2.2 — Jolma et al. (2015) Human TF–TF Pair CAP-SELEX (Variable-Spacer Cooperativity)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Human Transcription Factor Pair CAP-SELEX Atlas (Jolma et al., *Nature* 2015, *"DNA-dependent formation of transcription factor pairs alters their binding specificity"*).
   - **Verified Accession & URL:** European Nucleotide Archive (ENA) BioProject [`PRJEB7934`](https://www.ebi.ac.uk/ena/browser/view/PRJEB7934) (`ERR*` single-end Illumina FASTQ runs).
   - **Size & Format:** Compressed `.fastq.gz` files (individual pair × cycle runs are compact, typically **2–30 MB** per run; 31–55 bp single-end reads covering a **40-nt randomized `40N` ligand**; 9,400 TF–TF pairs screened yielding **315 cooperative pairs** and **618 heterodimeric motifs** across up to 3 consecutive selection cycles). *Note: Completely distinct from Jolma 2013 single-TF `MAX`/`CTCF` HT-SELEX.*

2. **Biological Question & Potential Novelty**
   - Cooperative TF–TF heterodimers bind DNA across specific or variable spacers (0–15 bp gaps) and relative orientations (head-to-head, head-to-tail, tail-to-tail), frequently altering half-site specificity relative to each monomer alone (e.g., FOXO1:ELK3, SOX2:POU5F1, ETS:RUNX, FOXA1:HNF4A, TEAD4:CLOCK).
   - **Potential Novelty:** Damask's **prior-initialised I-projection literally cancels both monomeric half-site margins** (and every `(r-1)` sub-mask) to isolate *strictly irreducible cross-spacer TF–TF coupling* as a function of gap width and selection round (`C9`). Across the 315 pairs (and matched "negative" non-cooperative pairs), Damask can systematically classify cooperative pairs into **rigid-spacer `focal`** vs **flexible-spacer `multi_motif`/`hybrid`** vs **shape/flank `diffuse` (`structured_low_rank`)** regimes, and potentially detect weak, flexible-spacer cooperativity missed by fixed-width PWM discovery.

3. **Exact Damask Design**
   - **Primary modes:**
     - **`C9` (ordered multi-round selection trajectory):** Cycles `0 → 1 → 2 → 3` (where intermediate cycles are deposited in ENA `PRJEB7934` for a given TF pair) to test monotonic emergence of cross-spacer top-order interactions across selection rounds.
     - **`C1` (binary contrast):** Cycle-3 CAP-SELEX (TF1 + TF2) vs Cycle-0 input `40N` pool, and (even more powerfully) **Cycle-3 CAP-SELEX (TF1 + TF2) vs pooled single-TF HT-SELEX of TF1 and TF2** (directly cancelling monomeric affinity!).
     - **`C3` (multi-class paralog contrast):** Comparing one shared partner (e.g., FOXO1 or ELK3) paired with $K \ge 3$ distinct co-factors to map partner-switched spacing preferences.
   - **Strand mode:** `strand_mode="both"` (double-stranded `40N` DNA ligands are unoriented).
   - **Masks / orders / span:** `orders=(2, 3, 4, 5)` with `max_span=24` (up to `32` at `r=2,3,4` for wide composite spacers); `explainer="E3"`. For pairs with known half-sites of 3–4 bp each, `r=4` and `r=5` masks spanning `8..24 bp` directly bridge the inter-motif spacer.
   - **Expected regime / axis:** `focal` for rigid-spacer obligate heterodimers (e.g., FOXO1:ELK3, SOX2:POU5F1); `multi_motif` / `hybrid` for multi-spacing/multi-orientation pairs (e.g., ETS:RUNX binding at 2–3 distinct gap lengths); `null` for non-cooperative negative-control pairs (critical built-in calibration check!).
   - **Control / stratification:** Exact-sequence deduplication (or UMI/copy-cap deduplication) per cycle; strict trimming to the randomized `40N` core; sequence-level macro-blocks (`block_unit="macro_block"` across random sequence shards).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Cannot ingest ordered multi-round `C9` selection trajectories; on cycle-3 vs cycle-0 they overwhelmingly return the two **monomeric half-sites** separately (or greedy ungapped extensions that break across >3 bp variable spacers) and have no mechanism to cancel monomeric `(r-1)` sub-mask enrichment to prove statistically that the cross-spacer joint distribution exceeds independent monomer co-occurrence.
   - **`lsgkm`:** Restricted to binary/SVR contrasts (no native `C9` round trend or $K \ge 3$ paralog contrast), fixed `(l, k)` global kernel without per-mask spacing resolution across `gap = 0..20 bp`, and no exact margin-cancelling epistatic test.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Severe PCR Duplication & Over-Selection Collapse:** Cycle-3 CAP-SELEX pools suffer heavy PCR amplification and exponential clonal collapse (often 20%–60%+ duplicate reads), which severely inflates `G^2` and breaks Poisson/multinomial variance if not deduplicated. **Must run both deduplicated (primary) and raw (sensitivity check)** and inspect Rao–Scott `rs_scale`.
   - **Flanking Constant Primer/Barcode Contamination & Short Reads:** ENA `PRJEB7934` runs have read lengths of 31–55 bp including 5'/3' barcoded constant flanks; **must trim barcodes/adapters cleanly** to the randomized core. Runs shorter than 40 bp (e.g., 31 bp) restrict effective span (`max_span` must stay well below trimmed read length; never allow trimmed length `<15 bp`).
   - **Intermediate-Cycle Availability:** Some `PRJEB7934` CAP-SELEX experiments only archived cycle 0 and final cycle 3 in ENA rather than all intermediate cycles 1–2; audit `ERR` metadata via the ENA Filereport API before selecting the panel of multi-cycle pairs for `C9`.
   - **Library-Depth & Diversity Asymmetry (`behrens_fisher_flag`):** Cycle-0 input pools have near-uniform entropy and huge sequence diversity, whereas cycle-3 pools are lower-diversity/skewed, often triggering `behrens_fisher_flag` in `C1`/`C9` — ensure variance-unequal calibration is active.
   - **Monomeric Palindrome & Sticky-DNA Artifacts:** Rare cycle-3 oligo synthesis biases or primer-dimer bleed-through can mimic focal high-order words; inspect top peeled words against flanking adapter sequences.

6. **Priority Tier**
   - **Tier 1** — Arguably the cleanest possible flagship showcase for Damask's core mathematical innovation (margin-cancelling I-projection + `C9` multi-round selection) on zero-genomic-confounder synthetic DNA with known heterodimer spacing ground truth.

---

#### D2.3 — Agarwal et al. (2025) ENCODE Human lentiMPRA Atlas (HepG2, K562, WTC11)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Large-Scale Human Chromosomally Integrated lentiMPRA Atlas across HepG2, K562, and WTC11 (Agarwal et al., *Nature* 2025, *"Massively parallel characterization of transcriptional regulatory elements"*).
   - **Verified Accessions & URLs:**
     - ENCODE Large-Scale Experiments: HepG2 [`ENCSR022GQD`](https://www.encodeproject.org/experiments/ENCSR022GQD/), K562 [`ENCSR382BVV`](https://www.encodeproject.org/experiments/ENCSR382BVV/), WTC11 [`ENCSR244FWB`](https://www.encodeproject.org/experiments/ENCSR244FWB/).
     - ENCODE Pilot Experiments: HepG2 [`ENCSR463IRX`](https://www.encodeproject.org/experiments/ENCSR463IRX/), K562 [`ENCSR460LZI`](https://www.encodeproject.org/experiments/ENCSR460LZI/).
     - Processed model/benchmark Zenodo records: [`zenodo.10558183`](https://zenodo.org/records/10558183) and [`10.5281/zenodo.13908857`](https://doi.org/10.5281/zenodo.13908857) (`human_legnet`).
   - **Size & Format:** Processed ENCODE `.tsv.gz` / `.bed.gz` element-activity tables (`~50–200 MB` total across the three cell lines) + FASTA/oligo mappings; **>680,000 regulatory measurements** of **200-bp** human cCREs and promoters (synthesized as 230-bp oligos with 15-bp 5'/3' adapters), assayed in **both forward and reverse orientations** after lentiviral genomic integration.

2. **Biological Question & Potential Novelty**
   - Chromosomally integrated lentiMPRA eliminates episomal plasmid artifacts (such as interferon activation and chromatin-free accessibility) while measuring enhancer and promoter activity across three distinct human cell lineages (**hepatic HepG2, erythroid K562, pluripotent stem cell WTC11**) in **both strand orientations**.
   - **Potential Novelty:** Enables two high-value Damask analyses in one harmonized dataset: (a) a **$K=3$ multi-class `C3` cell-type regulatory grammar contrast** separating lineage-specific focal TF combinations (HNF4A/FOXA/CEBP in HepG2; GATA1/TAL1/NFE2 in K562; OCT4/SOX2/NANOG/KLF in WTC11) from pan-cell-type housekeeping grammar, and (b) a **causal functional `C7` orientation-asymmetry test** contrasting elements whose activity is strongly strand-dependent (directional promoters & polarized enhancers) against orientation-invariant enhancers.

3. **Exact Damask Design**
   - **Primary modes:**
     - **`C3` ($K=3$ multi-class contrast):** Lineage-specific active CREs across **HepG2 vs K562 vs WTC11** (plus an optional $K=4$ tier including shared-inactive matched controls).
     - **`C7` (orientation / strand asymmetry):** Within elements tested in both orientations, contrast high-asymmetry forward-preferring sequences (oriented in their active 5'→3' direction) in `strand_mode="single"` to uncover strictly directional sparse motifs beyond symmetric TFBSs.
     - **`C5` (quantitative covariate):** Per-cell-type continuous `log2(RNA/DNA)` activity scan across each full library.
     - **`C4` (matched / stratified):** Stratify by element annotation (promoter-like PLS vs distal enhancer ELS) and GC deciles.
   - **Strand mode:** `strand_mode="both"` for `C3`/`C5` (after collapsing forward/reverse replicates to one canonical genomic sequence per element); `strand_mode="single"` for `C7` orientation asymmetry.
   - **Masks / orders / span:** `orders=(2, 3, 4, 5)`, `max_span=18` (and `max_span=24` for `r=3,4` targeting GATA1–TAL1 ~7–9 bp composite E-box spacing in K562 and OCT4–SOX2 composite spacing in WTC11!); `explainer="E3"`.
   - **Expected regime / axis:** `focal` and `multi_motif` for lineage-defining composite dimers (e.g., K562 TAL1–GATA1 `CANNTG...GATA` gapped signature, WTC11 POU5F1–SOX2); `compositional_domain` for promoter-enriched GC/CpG bins if unstratified; `diffuse` (`degenerate_iupac`) for broader ETS/SP/KLF GC-rich activator syntax.
   - **Control / stratification:** Strip 15-bp flanking adapters; collapse forward/reverse oligo duplicates for `C3`/`C5`; stratify by GC bin and PLS/ELS class; enforce `min_effect_delta0 > 0` for `r=2`; block by chromosome/genomic locus.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Strictly pairwise (`fg` vs `bg`), lacking native $K=3$ multi-class `C3` omnibus contrast testing with margin cancellation across all three lineages simultaneously; also cannot formally test whether composite lineage-specific heterodimer spacing (like GATA1–TAL1 or OCT4–SOX2) is significant *after* conditioning on monomeric GATA1/TAL1/OCT4/SOX2 abundance.
   - **`lsgkm`:** Binary/regression-only (requires ad-hoc one-vs-rest splits for $K=3$), lacks strand-orientation asymmetry tests (`C7`), and cannot separate focal heterodimers from diffuse GC/CpG-island promoter effects.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **MANDATORY Adapter Trimming:** Synthesized oligos are 230 bp with fixed **15-bp 5' and 3' primers/adapters** flanking the 200-bp genomic insert. Leaving adapters attached creates overwhelming spurious k-mers at every order!
   - **Dual-Orientation Pairing Redundancy:** Testing each genomic locus in both forward and reverse orientations means raw ENCODE tables contain exact reverse-complement pairs; **must deduplicate to 1 sequence per genomic element** (averaging or taking max activity) before `strand_mode="both"` runs, while retaining paired `(fwd, rev)` scores exclusively for `C7`!
   - **Unequal Library Sizes Across Cell Types (`behrens_fisher_flag`):** WTC11's large-scale library has substantially fewer elements than HepG2 and K562, and each cell-type library targeted slightly different candidate sets (shared core + cell-specific cCREs). Restrict `C3` to either the shared element subset or activate variance-unequal calibration and check `behrens_fisher_flag`!
   - **PLS vs ELS GC Shift & `r=2` Leak:** Promoter-like sequences (PLS) are strongly GC/CpG-rich and highly active across all three cell types; unstratified `C3`/`C5` scans will produce massive `r=2` `compositional_domain` hits unless stratified by PLS/ELS and GC with `delta0 > 0`.
   - **Overlapping Genomic Tiles & Shuffled Negative Controls:** ENCODE lentiMPRA tables include synthetic dinucleotide-shuffled negative controls and positive controls; **filter out control oligos** before biological `C3`/`C7` contrasts (or reserve shuffled controls explicitly for `C10` calibration checks!).

6. **Priority Tier**
   - **Tier 1** — Gold-standard, chromosomally integrated human MPRA atlas offering native $K=3$ lineage contrast (`C3`) and causal dual-orientation testing (`C7`) in clean 200-bp sequences directly from ENCODE.

---

#### D2.4 — Jores et al. (2021) PLANT-STARR-seq Core Promoters (*Arabidopsis*, Maize, Sorghum)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Plant Core Promoter STARR-seq Atlas across *Arabidopsis*, Maize, and Sorghum (Jores et al., *Nature Plants* 2021, *"Synthetic promoter designs enabled by a comprehensive analysis of plant core promoters"*).
   - **Verified Accessions & URLs:**
     - Processed 170-bp promoter sequences & activity tables: GitHub [`tobjores/Synthetic-Promoter-Designs-Enabled-by-a-Comprehensive-Analysis-of-Plant-Core-Promoters`](https://github.com/tobjores/Synthetic-Promoter-Designs-Enabled-by-a-Comprehensive-Analysis-of-Plant-Core-Promoters).
     - Raw barcode sequencing reads: NCBI BioProject [`PRJNA714258`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA714258).
   - **Size & Format:** Compact TSV/FASTA tables (`~20–50 MB` processed on GitHub); **79,838 native plant core promoters** (**170 bp**, spanning positions **`-165` to `+5`** relative to annotated TSS) from *Arabidopsis thaliana* (dicot), *Zea mays* (monocot), and *Sorghum bicolor* (monocot), assayed by PLANT-STARR-seq in **tobacco leaves** and **maize protoplasts**, each **without enhancer (basal)** and **with a paired CaMV 35S enhancer** (`-enh` vs `+35S`).

2. **Biological Question & Potential Novelty**
   - Plant core promoters combine a classic **focal TATA-box** (`-35..-25`), an **Initiator (`Inr`)** around `+1`, and plant-specific **Y-patches** (strand-asymmetric pyrimidine `C/T` tracts) plus strong monocot-vs-dicot GC divergence (*Arabidopsis* ~35% GC vs maize/sorghum ~55%+ GC). Furthermore, promoters differ dramatically in **enhancer responsiveness** (`+35S` fold induction over basal activity).
   - **Potential Novelty:** Uniquely tests four distinct Damask capabilities in one non-animal eukaryote dataset: (1) **`C6` TSS-anchored positional grammar** across `-165..+5`, (2) **`C7` strand asymmetry** separating directional Y-patches and TATA/Inr polarity from symmetric TFBSs, (3) **`C4` matched-pair enhancer responsiveness** (`+35S` vs `-enhancer` on the exact same 79,838 sequences!), and (4) Damask's **regime taxonomy** cleanly separating **focal TATA/Inr** (`focal`) from **diffuse pyrimidine Y-patches** (`diffuse` / `degenerate_iupac` or `structured_low_rank`) and monocot **GC gradients** (`compositional_domain`).

3. **Exact Damask Design**
   - **Primary modes:**
     - **`C6` (positional bins along oriented promoters):** `strand_mode="single"`, partitioning `-165..+5` into 3–4 biologically anchored bins (e.g., distal `-165..-86`, proximal `-85..-46`, TATA/Y-patch core `-45..-16`, Inr `-15..+5`) within top-active promoters — strictly focused on core-promoter initiation grammar.
     - **`C7` (transcription-coupled strand asymmetry):** `strand_mode="single"` testing sense vs antisense asymmetry of Y-patches, TATA, and Inr across the `-165..+5` coding strand.
     - **`C3` ($K=3$ species contrast):** *Arabidopsis* vs maize vs sorghum core promoters (stratified by activity quartile).
     - **`C4` / `C5` (enhancer responsiveness):** Continuous `C5` scan on `delta_enh = log2(+35S) - log2(-enhancer)` (and matched high-vs-low enhancer-inducible promoter contrast) in both tobacco leaves and maize protoplasts.
   - **Strand mode:** `strand_mode="single"` for `C6`, `C7`, and oriented promoter `C5` (crucial: TATA, Y-patch, and Inr are strictly directional relative to TSS!).
   - **Masks / orders / span:** `orders=(2, 3, 4, 5)`, `max_span=16` (plus `max_span=24` at `r=3,4` for TATA-to-Inr spacing); `explainer="E3"`.
   - **Expected regime / axis:** `focal` for TATA (`TATAWAW`) and Inr (`YR`/`CA`) in TATA-containing promoters; `diffuse` (`degenerate_iupac` / `structured_low_rank`) for strand-asymmetric pyrimidine Y-patches (`C/T` tracts) in TATA-less monocot promoters; `compositional_domain` for monocot-vs-dicot GC shift unless stratified.
   - **Control / stratification:** Always analyze **species separately** (or include species × GC strata in `C4`) before pooling; check TATA-containing vs TATA-less strata separately in `C6` to prevent Simpson's paradox.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Default to unstranded scanning and collapse diffuse pyrimidine Y-patches into noisy, low-IC homopolymer motifs while missing higher-order gapped coupling between upstream TF sites, TATA, and Inr; cannot natively model matched `+35S` vs `-enhancer` continuous responsiveness (`C5`/`C4`) or positional bin-exchangeability (`C6`).
   - **`lsgkm`:** Cannot perform positional `C6` decomposition along `-165..+5`, lacks single-strand asymmetry testing (`C7`), and conflates monocot GC content (`compositional_domain`) with functional Y-patch pyrimidine syntax (`diffuse`) and focal TATA grammar (`focal`).

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **SEVERE `C6` Bin-Variance Simpson's Paradox & GC Gradient:** Plant promoters (especially maize and sorghum) exhibit a sharp **5'→3' GC and pyrimidine gradient** approaching the TSS, AND are a mixture of AT-rich TATA+ promoters and GC-rich TATA−/Y-patch promoters. Naive pooling across positional bins in `C6` violates bin-exchangeability and produces massive artificial `r=2`–`r=3` signals! **Mitigation:** Stratify into TATA+ vs TATA− and GC bins, run per-species `C6`, and require `min_effect_delta0 > 0` for `r=2`.
   - **Monocot vs Dicot Compositional Chasm (`C3`):** *Arabidopsis* (~35% GC) vs maize/sorghum (~55%+ GC) will trivially saturate every `r=2` mask under `C3` as `compositional_domain` unless GC-stratified or evaluated via `E3` higher-order `r >= 3` residuals that cancel dinucleotide/GC margins.
   - **TSS Annotation Jitter:** Annotated TSSs in maize/sorghum can have ±5–15 bp fuzziness compared to CAGE-validated *Arabidopsis* promoters, blurring razor-sharp positional windows in `C6` (keep `C6` bins ≥20–30 bp wide rather than 5 bp!).
   - **Host-System Mismatch (`tobacco` vs `maize`):** Dicot tobacco leaves and monocot maize protoplasts interpret GC-rich monocot promoters differently (GC correlates positively in maize protoplasts and negatively in tobacco leaves!); never pool tobacco and maize scores without host stratification.
   - **Truncated `+5` Downstream Boundary:** Sequences terminate at `+5 bp`, so downstream core-promoter elements (if any) are excluded by design; also ensure any plasmid cloning adapters in raw `PRJNA714258` FASTQs are stripped (use the clean 170-bp processed tables from GitHub).

6. **Priority Tier**
   - **Tier 1** — Exceptionally rich, lightweight, oriented 170-bp functional promoter dataset uniquely combining `C6` positional grammar, `C7` strand asymmetry, `C3` 3-species contrast, `C4` matched ±35S enhancer responsiveness, and a natural focal-TATA vs diffuse-Y-patch regime test.

---

#### D2.5 — Sahu et al. (2022) Human Random-DNA STARR-seq (GP5d & HepG2)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Human Random-DNA Enhancer STARR-seq Library in GP5d & HepG2 (Sahu et al., *Nature Genetics* 2022, *"Sequence determinants of human gene regulatory elements"*).
   - **Verified Accession & URL:** NCBI GEO [`GSE180153`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180153) (processed summary archive `GSE180153_RAW.tar`, ~110 KB; raw paired-end Illumina FASTQ sequencing runs linked via NCBI SRA under Series `GSE180153`).
   - **Size & Format:** Raw SRA `.fastq.gz` libraries (multiple GB per replicate; easily subsampled to 200k–1M unique reads for Damask) capturing **170-bp completely random synthetic DNA inserts** (~$10^9$ library complexity) assayed in **GP5d** (colorectal carcinoma, 2 replicates) and **HepG2** (hepatocellular carcinoma, 1 replicate) alongside matched **input DNA control**.

2. **Biological Question & Potential Novelty**
   - Testing enhancer activity directly from **pure random DNA** completely eliminates evolutionary history, repetitive elements, CpG-island isochores, and genomic paralog duplication. Sahu et al. reported that *de novo* human enhancers are largely driven by additive TF binding sites (billboard model) with only sparse, specific TF–TF spacing constraints.
   - **Potential Novelty:** Ideal **real-data negative/positive-regime crucible** for Damask! By running `E3` and `C1` (active RNA pool vs random input DNA) across `r=2..5`, Damask delivers an **evolution-free, exact statistical verdict** on how much human enhancer sequence grammar is purely additive (`r <= 2` or single-motif `r=3..4`, collapsing to `null`/`below_min_effect` at wider gapped spans) versus genuinely epistatic cross-spacer heterodimer syntax (`focal` / `multi_motif` surviving `r-1` margin cancellation at `span = 10..24`), and directly compares GP5d vs HepG2 cell-type specificity without GC/repeat confounding.

3. **Exact Damask Design**
   - **Primary modes:**
     - **`C1` (binary contrast):** Active RNA-selected 170-bp sequences (GP5d Rep1/Rep2 or HepG2) vs matched random input DNA sequences.
     - **`E3` (within-corpus background scan):** Scan inside the active GP5d RNA pool alone to test whether higher-order gapped masks (`span = 8..24`) carry residual structure after cancelling all lower-order TF monomer margins.
     - **`C1` / `C3` (cell-type contrast):** Active GP5d vs active HepG2 vs input random DNA ($K=3$ `C3`), isolating colon-specific (e.g., CDX/HNF4/p53/AP-1) vs hepatocyte-specific (HNF4A/FOXA/CEBP) grammars in identical uniform-base background.
   - **Strand mode:** `strand_mode="both"` (random DNA inserts cloned unoriented in STARR-seq 3' UTR).
   - **Masks / orders / span:** `orders=(2, 3, 4, 5)`, `max_span=20` (plus targeted `max_span=28` at `r=3,4`); `explainer="E3"`.
   - **Expected regime / axis:** `focal` / `multi_motif` at tight contiguous/short-gapped spans (`span=4..10`) for dominant human TFs (p53, AP-1, ETS, HNF4A, FOXA, GRHL); **predominantly `null` or `below_min_effect` at wide gapped spans (`span=14..28`)** except for true obligate composite dimers (such as p53's 20-bp split half-site `RRRCWWGYYY..RRRCWWGYYY` — a killer positive control for gapped `r=4..5` at `span=14..22`!).
   - **Control / stratification:** Strict sequence/UMI deduplication of RNA and DNA reads; verify uniform ~50% GC in input DNA (confirming `r=2` calibration without genomic isochore confounding); use `GP5d Rep1 vs Rep2` as a **real-data biological null contrast** (`C1` null check!).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Recover single-TF motifs (p53 half-site, AP-1, ETS) easily, but cannot formally prove that wider gapped pairs are *null* (additive billboard) vs genuinely epistatic after exact `(r-1)` margin cancellation, and are prone to false-positive composite calls when two abundant monomers co-occur on the same 170-bp active fragment.
   - **`lsgkm`:** Cannot provide calibrated mask-level null calls (`null` / `below_min_effect`) to distinguish a genuine billboard/additive regime from subtle diffuse cooperativity, nor isolate p53's split half-site gap (`0..13 bp` spacer) cleanly from monomeric half-site enrichment.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **CRITICAL PCR/UMI Duplicate Inflation:** In STARR-seq on a $10^9$ random library, active RNA molecules are heavily amplified by RT-PCR. Uncollapsed duplicate reads will create catastrophic fake higher-order correlations across every `r=3..5` mask! **Must collapse exact/near-exact duplicates (Hamming distance ≤ 2 or UMI-dedup) prior to counting.**
   - **STARR-seq Interferon Artifact:** Transfection of plasmid DNA into human cells (particularly HepG2 and HeLa) triggers the STING/cGAS type-I interferon pathway, artificially enriching IRF/ISRE/NF-κB motifs; GP5d has a much weaker IFN response, so cross-check GP5d vs HepG2 and flag ISRE (`GAAANNGAAA`) hits transparently.
   - **Adapter & Cloning-Site Trimming:** Raw SRA paired-end reads include Illumina adapters and STARR-seq Gibson-assembly vector flanks; merge paired reads (`170 bp` insert) and trim strictly to the internal 170-bp random region before scanning.
   - **Diversity Asymmetry (`behrens_fisher_flag`):** Even after deduplication, input DNA has uniform base entropy whereas active RNA sequences are strongly enriched for TF-motif clusters, which can trigger `behrens_fisher_flag` in `C1`.
   - **Large Raw Download:** Unlike `GSE180153_RAW.tar` (summary tables only), sequence-level Damask scans require fetching raw FASTQ slices from SRA (`fasterq-dump` / ENA streaming of a fixed deterministic subsample, e.g., 500k merged reads/library).

6. **Priority Tier**
   - **Tier 1** — Unmatched evolution-free human enhancer crucible: zero genomic repeats or GC isochores, built-in replicate null (`GP5d Rep1 vs Rep2`), and a direct test of the additive billboard vs gapped-epistasis debate (with split-site p53 as a built-in gapped positive control).

---

#### D2.6 — Hansen & Hodges (2022) GM12878 ATAC-STARR-seq Activators & Silencers (+ Pang & Snyder 2020 ReSE Silencers)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Human GM12878 ATAC-STARR-seq Chromatin-Accessible Activators & Silencers (Hansen & Hodges, *Genome Research* 2022, *"ATAC-STARR-seq reveals transcription factor-bound activators and silencers within chromatin-accessible regions of the human genome"*), paired with orthogonal lentiviral silencer validation from **Pang & Snyder (2020) ReSE** (*Nature Genetics* 2020).
   - **Verified Accessions & URLs:**
     - Primary ATAC-STARR-seq: NCBI GEO [`GSE181317`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181317) (processed active/silent region BEDs, 50-bp bin count/score tables, and linked SRA FASTQs).
     - Orthogonal ReSE Silencer Screen (K562 & HepG2): NCBI GEO [`GSE108536`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108536) (~200-bp FAIRE-captured regions; ~2,600–3,909 K562 silencers and ~1,660 HepG2 silencers, with only ~2% cross-cell-type overlap).
   - **Size & Format:** Processed BED + count/score tables (`< 50 MB`, paired with local `/home/oliver/data/weft_shared/hg38.fa.gz` for exact sequence extraction); `GSE181317` profiles ~50M accessible fragments across **101,896 open-chromatin peaks**, calling **30,078 activator (enhancer) regions**, **21,125 silencer regions**, and ~50k inactive open-chromatin regions.

2. **Biological Question & Potential Novelty**
   - Transcriptional **silencers** remain far less understood than enhancers: unlike enhancers (dominated by strong focal activators like AP-1, NF-κB, IRF/ETS in GM12878), silencers combine known focal repressors (e.g., REST/NRSF, ZBTB/KRAB-ZNFs) with **broad, diffuse GC/CpG-rich or weak multi-factor repressive syntax** inside open chromatin.
   - **Potential Novelty:** Because all three classes (**Activators vs Silencers vs Inactive ATAC peaks**) come from **open chromatin in the same cell line (GM12878)**, Damask's **`C3` ($K=3$) contrast** automatically controls for baseline chromatin accessibility and tests whether silencers have genuine **higher-order focal repressive grammar** (such as REST's gapped 21-bp bipartite motif `TTCAGCACC..GGACAGCGCC`), **diffuse repressive syntax** (`structured_low_rank` / `degenerate_iupac`), or mainly **compositional GC/CpG/repeat domains** (`compositional_domain`), with cross-assay verification against ReSE (`GSE108536`) silencers in K562/HepG2!

3. **Exact Damask Design**
   - **Primary modes:**
     - **`C3` ($K=3$ multi-class contrast):** **Activators (enhancers) vs Silencers vs Inactive accessible chromatin** within GM12878 (`GSE181317`), all extracted as standardized 200-bp or 250-bp windows centered on merged region midpoints from `hg38.fa.gz`.
     - **`C1` (binary silencer focus):** Silencers vs GC-matched Inactive ATAC regions (both in `GSE181317` GM12878 and orthogonally in `GSE108536` K562/HepG2 ReSE).
     - **`C5` (continuous regulatory polarity):** Continuous `log2(RNA/DNA)` across all accessible 200-bp windows spanning negative (repressive) through zero (neutral) to positive (activating) activity.
   - **Strand mode:** `strand_mode="both"`.
   - **Masks / orders / span:** `orders=(2, 3, 4, 5)`, `max_span=20` (plus `max_span=24` at `r=3,4` to capture bipartite repressors like REST); `explainer="E3"`.
   - **Expected regime / axis:** Activators → `focal` / `multi_motif` (NF-κB, IRF/PU.1, AP-1, RUNX in GM12878 B-cells); Silencers → mixture of `compositional_domain` (GC/CpG/polycomb-associated tracts), `diffuse` (`degenerate_iupac` / `structured_low_rank`), and selective `focal` hits (REST, ZBTB/KLF/CTCF-like repressors).
   - **Control / stratification:** Standardize every extracted region to fixed 200 bp (eliminating block-length mismatch); stratify by GC decile (`C4`) and compare unmasked vs RepeatMasker (`hg38_rmsk.txt.gz` already local!) / `sdust`-masked sequences; enforce `min_effect_delta0 > 0` for `r=2`; block by chromosome / 1-Mb genomic window.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Struggle notoriously on silencer datasets because repressive sequence signals are heterogeneous and GC-confounded; pairwise enrichment of silencers vs enhancers mostly rediscovers *depletion* of activator motifs (AP-1/NF-κB) rather than true positive repressive grammar, and lacks a $K=3$ omnibus contrast separating silencers from *inactive* open chromatin.
   - **`lsgkm`:** Can classify silencers vs enhancers, but gives no calibrated decomposition distinguishing whether classification power comes from GC/CpG composition (`compositional_domain`), transposable elements, activator depletion, or genuine higher-order repressive motifs (`focal` / `diffuse`).

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Region-Length Asymmetry (`behrens_fisher_flag`):** In `GSE181317`, merged silencer regions span **longer continuous blocks** than merged activator regions (because silent 50-bp bins merge into wider domains). Using variable-length merged BED intervals directly causes unequal window counts per sequence and variance heterogeneity (`behrens_fisher_flag`). **Mandatory fix:** extract fixed-length 200-bp (or 250-bp) windows centered on peak/region midpoints!
   - **Tn5 Transposase Cut-Site Bias:** Raw ATAC-STARR-seq fragment ends carry strong Tn5 insertion-sequence bias (~15 bp palindromic preference). **Never scan raw Tn5-bordered read ends**; use hg38 reference sequences centered on merged internal regulatory regions (or trim ≥20 bp from fragment ends).
   - **Strong Silencer GC/CpG & Repeat Confounding:** Human silencers are differentially enriched for CpG islands, LTR/Alu/simple repeats, and polycomb-associated GC domains; must run `r=2` with `delta0 > 0`, GC-bin stratification (`C4`), and `hg38_rmsk.txt.gz` sensitivity checks.
   - **ReSE Assay Nuance (`GSE108536`):** Pang & Snyder's ReSE uses a lentiviral apoptotic-gene (`caspase-9`) survival readout (different selection mechanics from STARR-seq RNA/DNA ratio and smaller sample size ~1.6k–3.9k silencers), so treat `GSE108536` strictly as an orthogonal replication contrast rather than pooling raw scores with `GSE181317`.

6. **Priority Tier**
   - **Tier 2** — High biological novelty (silencer vs enhancer vs neutral open-chromatin `C3` grammar) and lightweight via local `hg38.fa.gz`, ranked Tier 2 only because careful fixed-width extraction, GC stratification, and repeat masking are required to avoid ATAC/silencer confounders.

---

#### [Cross-Reference] Gosai et al. (2024) Malinois / CODA Multi-Cell-Type & Machine-Designed CRE MPRA -> *Merged into `D4.1`*

> **Deduplication Notice:** Independently discovered by both `scout-cisreg` (Cat 2 #7, Tier 2) and `scout-synthetic` (Cat 4 #1, Tier 1). Consolidated without loss into **`D4.1`** under Category 4, retaining all accessions (`zenodo.10698014`, `PRJNA1075667`, `sjgosai/boda2`), `C10`/`C3`/`C4`/`C5` designs, neural `SK-N-SH` lineage framing, and `scout-cisreg`'s critical **SNP Ref/Alt 1-bp near-duplicate trap**.

---

#### D2.7 — EPDnew Oriented Core Promoters (`Hs_EPDnew` v006 & `Dm_EPDnew` v005) Paired with Strand-Specific SuRE-seq (`GSE128325`)

> **[Archivist Audit Note — Corduroy Guardrail]:** Keep `Hs_EPDnew`/`Dm_EPDnew` scans strictly bounded to the core initiation / U1–PAS window (`-60..+40` / `-100..+100`); never scan downstream gene bodies for nucleosome positioning or ~10.3 bp periodicity (`../weft-phase` exclusion).

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Eukaryotic Promoter Database CAGE-Validated Oriented Core Promoters (`Hs_EPDnew` v006 & `Dm_EPDnew` v005) paired with van Arensbergen et al. (2019) Strand-Specific Genome-Wide SuRE-seq (*Nature Genetics* 2019).
   - **Verified Accessions & URLs:**
     - Oriented Core Promoters: ExPASy EPDnew portal [`https://epd.expasy.org/`](https://epd.expasy.org/) and bulk FTP `epd.expasy.org/ftp/epdnew` (`H_sapiens/006/` for `Hs_EPDnew` on hg38; `D_melanogaster/005/` for `Dm_EPDnew` on dm6).
     - Functional Strand-Resolved SuRE-seq (K562 & HepG2): NCBI GEO [`GSE128325`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128325).
   - **Size & Format:**
     - EPDnew: Tiny, clean FASTA/BED files (`< 10 MB` total); **`Hs_EPDnew` v006: ~29,598** human hg38 CAGE-validated promoters; **`Dm_EPDnew` v005: ~16,972** *Drosophila* dm6 CAGE-validated promoters, strictly oriented 5'→3' on the transcribed strand.
     - SuRE-seq (`GSE128325`): Processed fragment-coordinate + sense/antisense barcode-activity tables (hundreds of MB to multi-GB full genome; easily sliced to high-confidence active promoters/fragments filtered to **~250–400 bp** around the ~300-bp optimum).

2. **Biological Question & Potential Novelty**
   - Oriented eukaryotic core promoters encode two classic directional, spatially locked phenomena (strictly within the core initiation window `-60..+50`, **independent of chromatin/nucleosome phasing**):
     1. **Positional core-promoter syntax (`C6`):** Exact-spacing relationships among upstream `BREu`–`TATA`–`BREd` (`-40..-20`), `Inr`/`TCT` (`-5..+5`), and downstream `MTE`/`DPE` (`+18..+33`, prominent in *Drosophila* `Dm_EPDnew`!).
     2. **Transcription-coupled strand asymmetry (`C7`):** Sense-vs-antisense polarity of TATA/Inr/DPE plus **asymmetric U1 5'SS vs poly(A) signal (`AATAAA`) depletion/enrichment** immediately downstream of TSS (preventing premature termination in the sense direction while permitting antisense termination — the "U1–PAS axis" of promoter directionality!), directly testable functionally via SuRE-seq (`GSE128325`) comparing **unidirectional vs bidirectional** autonomous promoters!
   - **Potential Novelty:** While single core-promoter motifs are textbook, Damask's **`C6` + `C7` joint analysis** quantifies how much directional promoter asymmetry and positional coupling in human vs *Drosophila* resides in **irreducible higher-order sparse interactions** (`focal` TATA–Inr / Inr–MTE–DPE spacing vs `diffuse` CpG-island / non-template G/T skew) and validates those signatures directly against autonomous **sense vs antisense reporter output** in SuRE-seq `GSE128325`.

3. **Exact Damask Design**
   - **Primary modes:**
     - **`C6` (TSS-anchored positional bins, `strand_mode="single"`):** Tight core-promoter windows `-60..+40` bp (100 bp total, **strictly excluding downstream gene-body nucleosome/phasing zones**), partitioned into 3–4 fixed positional bins: upstream TF/BRE/TATA (`-60..-21`), initiation (`-20..+10`), and downstream core (`+11..+40`). Run separately on `Dm_EPDnew` (where Inr–MTE–DPE is ultra-strong) and `Hs_EPDnew` (stratified by TATA+ vs TATA− / CpG-island vs non-CpG).
     - **`C7` (transcription-coupled strand asymmetry, `strand_mode="single"`):** Compare forward transcribed strand vs reverse complement across `-60..+60` (and separately upstream `-100..-1` vs early transcribed `+1..+100` for U1–PAS polarity).
     - **`C1` / `C7` in SuRE-seq (`GSE128325`):** Contrast **strictly unidirectional** autonomous fragments (sense-active, antisense-inactive) vs **bidirectional** fragments (active in both orientations) and K562 vs HepG2 cell-type-specific SuRE promoters (`C1`).
   - **Strand mode:** `strand_mode="single"` (mandatory for both `C6` and `C7`).
   - **Masks / orders / span:** `orders=(2, 3, 4, 5)`, `max_span=16` (plus targeted `r=3,4`, `max_span=32` in `Dm_EPDnew` to directly bridge `Inr` `[0]` to `MTE`/`DPE` `[+18..+32]` within Damask's 64-bit `span <= 32` register limit!).
   - **Expected regime / axis:** `focal` / `multi_motif` in `Dm_EPDnew` developmental promoters (TATA–Inr and Inr–MTE–DPE) and human TATA+ promoters; `compositional_domain` / `diffuse` (`structured_low_rank`) in human CpG-island TATA-less promoters; clean `C7` strand asymmetry for TATA, Inr, DPE, and downstream PAS (`AATAAA` depleted on sense, enriched on antisense).
   - **Control / stratification:** **Mandatory stratification** of `Hs_EPDnew` into CpG-island vs non-CpG-island (and TATA+ vs TATA−) and `Dm_EPDnew` into housekeeping (`Ohler/DRE`) vs developmental (`TATA/Inr/DPE`) promoters; chromosome macro-blocks; `min_effect_delta0 > 0` at `r=2`; for `GSE128325`, restrict fragments to a tight length band (`250–400 bp`) and deduplicate overlapping genomic fragments.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Collapse opposite strands by default (`revcomp`), do not provide a calibrated **within-sequence positional exchangeability test (`C6`)** or **exact strand-asymmetry test (`C7`)** that cancels lower-order base-skew (G/T transcription skew!), and struggle with bipartite 25–32 bp gapped spans like `Inr...DPE`.
   - **`lsgkm`:** Unstranded and position-agnostic by construction; cannot test `C6` TSS-bin localization or `C7` sense-vs-antisense transcription polarity.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **STRICT Scope Boundary (Zero Chromatin/Phasing Creep):** Keep EPDnew windows strictly bounded to the core initiation/proximal region (e.g., `-60..+40` or `-100..+100` for U1–PAS); **never** scan downstream gene bodies for periodic dinucleotide/chromatin signals.
   - **SEVERE `C6` Bin-Variance Simpson's Paradox (Bimodal CpG Mixture):** Human `Hs_EPDnew` is a stark bimodal mixture of high-GC CpG-island TATA-less promoters (whose GC peaks sharply at the TSS) and low-GC TATA-box promoters. Pooling both classes in `C6` breaks pooled-bin exchangeability and triggers massive spurious `r=2` signals — **MUST stratify by CpG-island / GC class and enforce `delta0 > 0` for `r=2`**.
   - **Alternative Promoters of the Same Gene:** EPDnew includes multiple alternative TSSs per gene (often within 100–500 bp of each other), creating overlapping sequence windows if unfiltered — **deduplicate to 1 primary promoter per gene (or ≥250 bp spacing)** to preserve block independence.
   - **SuRE-seq Variable Fragment Lengths (`GSE128325`) & `behrens_fisher_flag`:** Raw SuRE fragments span **0.2–2.0 kb** with dense overlapping tiling across the genome! Scanning raw variable-length fragments introduces massive length-heterogeneity variance (`behrens_fisher_flag`) and tiling autocorrelation. **Mandatory fix:** filter to the `250–400 bp` window band (matching the ~300-bp fine-structure resolution of `GSE128325`) and select non-overlapping locus-deduplicated fragments grouped into chromosome macro-blocks.

6. **Priority Tier**
   - **Tier 2** — Clean, classic, tiny FASTA benchmark for Damask's `C6` (positional) and `C7` (strand asymmetry) modes with functional SuRE-seq validation, placed in Tier 2 because core-promoter motifs are extensively cataloged (higher validation value than *de novo* biological surprise, and requires strict CpG/alternative-TSS stratification).

---

### 4.3 Category 3: Microbial, Viral, Phage & Mobile-Element Evolution (8 Datasets: `D3.1`–`D3.8`)

*Compiled verbatim from `scout-microbial` (`#63`, `scratch/dataset_discovery/cat3_microbial.md`).*

#### D3.1 — Bipartite Type I RM Avoidance — *Staphylococcus aureus* Sau1 Clonal-Complex Panel, REBASE PacBio Methylomes & Matched Staphylococcal Phages

1. **Name, Verified Accession/URL, Size & Format**
   - **Host lineage panel (NCBI RefSeq, `.fna` + `.gff`, ~8.6 MB total):**
     - *Staphylococcus aureus* subsp. *aureus* NCTC 8325 (CC8; Sau1 bipartite motifs `CCAYNNNNNNTGT`, `AGGNNNNNGAT`): `GCF_000013425.1` (~2.82 Mbp, GC 32.9%).
     - *S. aureus* subsp. *aureus* MRSA252 (CC30; Sau1 motifs `GGANNNNNNNTCG`, `GWAGNNNNNGAT`): `GCF_000011505.1` (~2.90 Mbp, GC 32.8%).
     - *S. aureus* subsp. *aureus* N315 (CC5; lineage-specific Sau1 allele): `GCF_000009645.1` (~2.81 Mbp, GC 32.8%).
   - **Ground-truth bipartite RM epigenome catalog (REBASE + Blow et al. 2016):**
     - REBASE PacBio Methylome Portal & FTP: `http://rebase.neb.com/rebase/rebpbe.html` and `ftp://ftp.neb.com` (flat text/TSV tables linking RefSeq organisms to experimentally verified Type I/II/III methylated motifs).
     - Blow et al. (2016) 230 bacterial & archaeal PacBio epigenomes: NCBI GEO `GSE69872` (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE69872`).
   - **Matched *Staphylococcus* bacteriophages (target corpus experiencing active Sau1 restriction):** Subset of complete *Staphylococcus* phages from `INPHARED2` (`https://github.com/amillard/INPHARED2`) / NCBI RefSeq Viruses (~200–400 non-redundant phage genomes, 40–150 kb each, ~20–35 MB `.fna`).

2. **Biological Question & Potential Novelty**
   - Type I restriction-modification (RM) complexes (HsdR–HsdM–HsdS) recognize **asymmetric bipartite motifs** consisting of two 3–4 bp Target Recognition Domain (TRD) half-sites separated by a strictly sized non-specific 5–8 bp spacer (e.g., `AGGNNNNNGAT`, `CCAYNNNNNNTGT`). While contiguous Type II palindromic RM avoidance is classic (Karlin/R'MES), *de novo* genome-wide discovery of **bipartite Type I avoidance**—and quantification of whether *S. aureus* phages and lineage-restricted mobile elements purge specific bipartite Sau1 half-site couplings across the 5–7 bp gap rather than merely depleting individual 3-mers—remains largely unmapped without prior PacBio methylome knowledge.
   - **Novelty:** Demonstrates unbiased *de novo* recovery of long-gap bipartite restriction targets directly from sequence corpora, and tests whether phages infecting CC8 vs. CC30 vs. CC5 lineages show differential bipartite avoidance matching host Sau1 specificity.

3. **Exact Damask Design**
   - **Modes:**
     - `E3`/`E4` background scans on pooled non-redundant *Staphylococcus* phages (`both`-strand) to discover avoided bipartite sites *de novo*.
     - `C2` (host *S. aureus* chromosome as prior $q$, phage genomes as foreground) and `C1` (phages vs. matched host chromosomes, `both`-strand) to isolate phage-specific avoidance beyond host genome composition.
     - `C3` across *S. aureus* clonal complexes (CC8 `GCF_000013425.1` vs. CC30 `GCF_000011505.1` vs. CC5 `GCF_000009645.1`, plus broader REBASE PacBio Type I+ vs. Type I− sister genomes from `GSE69872`).
   - **Masks / Orders / Span:** Standard exploratory sweep at $r=3$, `max_span=13` (covers 1–2 bases in each half-site across a 5–7 bp spacer, e.g., `XX.....X`, `X.....XX`, `XX......X`), followed by **targeted bipartite $r=4$ mask families** (`XX.....XX`, `XX......XX`, `X.X....XX`, `XX....X.X`, span 11–14) to directly capture 2+2 half-site couplings without combinatorial explosion.
   - **Expected Regime & Axis:** `focal` or `multi_motif` with negative $\hat{\delta}$ (strong depletion) concentrated in bipartite long-gap geometry families, cleanly separable from any `SW_all` compositional shift.
   - **Control / Stratification:** `sdust` masking of phage terminal repeats/tandem repeats; Ani/Mash deduplication of phages ($\le 95\%$ ANI); GC-bin stratification when comparing phages (30–37% GC) against host chromosomes (~32.8% GC); positive-control verification against REBASE Sau1 & Type II (`Sau3AI` `GATC`) motifs.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** search for *over-represented* contiguous (or narrowly degenerate) PWMs; they do not test **depletion/avoidance**, and a 5–7 bp uniform-entropy `N_x` spacer causes greedy seed-and-extend PWM search to terminate on one 3 bp half-site.
   - **`lsgkm`** can include gapped $k$-mers (parameter `-l`, `-k`), but only up to small default word lengths (`l <= 10–12`), outputs an uncalibrated black-box SVM hyperplane rather than per-mask avoidance $p$-values, and cannot cancel lower-order 3-mer/dinucleotide margins (conflating overall phage AT-bias or 3-mer abundance with genuine cross-spacer coupling).

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **`max_span` combinatorics:** Full unconstrained enumeration at $r=4$, `max_span=14` has $\binom{13}{3}=286$ masks (and `max_span=15` has 364 masks, ~180–200 canonical masks); feasible for a single ~20 Mbp corpus if budgeted carefully, but $r=5$ across span 13–15 is intractable—hence the 2-stage ($r=3$ full + targeted bipartite $r=4$) strategy.
   - **Weak host self-avoidance:** Because host bacteria methylate their own chromosome, Type I RM avoidance in *host* genomes is far weaker than in *phages and plasmids* (except under phase-variable Type I RM systems like *S. pneumoniae* SpnD39III or recent RM acquisition). Do not expect strong `E4` signals in *S. aureus* chromosomes alone; phages/plasmids are the decisive target!
   - **AT-rich `r=2` GC caveat & `behrens_fisher_flag`:** *S. aureus* (~32.8% GC) has extreme AT skew (`r=2` compositional leakage if unstratified) and phage genomes contain direct terminal repeats (DTRs) and repetitive tail-fiber/lysin domains that will trigger `behrens_fisher_flag` unless repeat-masked and deduplicated.
   - **Prior literature:** Contiguous Type II avoidance (Karlin et al. 1992; R'MES Schbath et al.) and targeted known-motif Type I avoidance in phages/plasmids (Rusinov et al. 2018; Monk et al. 2012) are established; Damask's distinct claim is *unsupervised de novo gapped discovery* with exact lower-order margin cancellation.

6. **Priority Tier**
   - **Tier 1** — Directly showcases Damask's flagship advantage (de novo avoidance of genuinely gapped $N_5$–$N_7$ bipartite motifs with experimentally verified REBASE ground truth) where contiguous PWM incumbents fail completely.

---

#### D3.2 — Multi-Host Viral RNA Tropism & Zoonotic Adaptation Beyond CpG/UpA (Mollentze et al. 2021 + *Flaviviridae* RefSeq Panel)

1. **Name, Verified Accession/URL, Size & Format**
   - **Pan-viral host-tropism & zoonotic-rank dataset (Mollentze, Babayan & Streicker 2021, *PLOS Biology*, e3001390):**
     - Zenodo archive: `https://doi.org/10.5281/zenodo.4271479` (curated virus genome metadata, host/reservoir annotations, human-infectivity labels across ~861 viral species in 36 families).
     - GitHub repository: `https://github.com/Nardus/zoonotic_rank` (scripts & RefSeq/GenBank accession mappings to pull complete FASTA sequences directly from NCBI).
     - Size & format: ~20–50 MB combined FASTA + CSV/TSV metadata (100% GISAID-free).
   - **Focused 4-class *Flaviviridae* (*Orthoflavivirus*) panel:**
     - Pulled via NCBI RefSeq Viruses / `datasets download virus genome` and annotated via `Flavivirus-GLUE` (`https://github.com/giffordlabcvr/Flavivirus-GLUE`): ~60–100 complete positive-sense ssRNA genomes (~10.5–11 kb each, ~1 MB FASTA) cleanly partitioned into 4 ecological tropisms: Insect-Specific (ISF), Mosquito-Borne Dual-Host (MBFV), Tick-Borne (TBFV), and No-Known-Vector Vertebrate (NKV).

2. **Biological Question & Potential Novelty**
   - Vertebrate innate immune sensors—notably mammalian Zinc-finger Antiviral Protein (ZAP) and RNase L—impose severe **CpG and UpA dinucleotide suppression** on vertebrate-infecting RNA viruses compared with insect-only or plant viruses. Because CpG/UpA depletion is so massive, almost all k-mer/codon-pair analyses of viral host adaptation are completely swamped by `r=2` dinucleotide shadows.
   - **Novelty:** Because Damask's I-projection at order $r=3,4$ algebraically matches *all* $r=2$ dinucleotide margins (including every CpG and UpA count at every lag up to `max_span` under `E3`/`E4` and contrast rungs), Damask cleanly asks an unresolved virology question: **once CpG, UpA, and all other dinucleotide shifts are exactly removed, do vertebrate- vs. insect- vs. plant-infecting ssRNA viruses still carry irreducible higher-order ($r=3,4$) gapped avoidance/enrichment signatures** (such as optimal ZAP multi-CpG spacing, APOBEC3-context trinucleotides, or conserved 3'-UTR xrRNA/pseudoknot motifs)?

3. **Exact Damask Design**
   - **Modes:**
     - `C3` (4-class *Flavivirus* tropism: ISF vs. MBFV vs. TBFV vs. NKV; and pan-viral RNA mammalian vs. avian vs. insect vs. plant hosts in the Mollentze panel).
     - `C1` (vertebrate-infecting vs. insect-specific ssRNA viruses, GC-stratified via `C4`).
     - `C10` (real viral polyprotein CDS vs. **synonymous-codon + junction-dinucleotide** shuffled surrogates) to distinguish RNA-level higher-order host-immunity selection from amino-acid composition and codon-pair bias.
   - **Strand:** Strictly `strand_mode="single"` (positive-sense ssRNA; do *not* collapse reverse complements—negative-sense ssRNA families analyzed separately in genomic or antigenomic sense).
   - **Masks / Orders / Span:** $r=2$ (positive-control sanity check recovering CpG/UpA suppression), followed by primary discovery at $r=3$ (`max_span=12`) and $r=4$ (`max_span=8–10` plus targeted spaced-dinucleotide masks `XX....XX`..`XX..........XX` up to span 14 for ZAP `CG...CG` spacing).
   - **Expected Regime & Axis:** `diffuse` / `structured_low_rank` (`SW_all` / CpG-UpA) at $r=2$; clean test of `focal` vs. `below_min_effect` / `hybrid` irreducible motifs at $r=3,4$.
   - **Control / Stratification:** Stratify by viral family (in pan-viral `C4`) and by GC% deciles; separate 5'/3' UTRs (highly structured xrRNAs) from polyprotein CDS; check negative-control viral families lacking vertebrate/insect divergence.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** default to double-stranded DNA enrichment, do not enforce exact higher-order I-projection cancellation of `r=2` CpG/UpA depletion, and return hundreds of trivial CpG-depleted or GC-shifted words.
   - **`lsgkm`** and gradient-boosted host-prediction models (e.g., `zoonotic_rank`) aggregate correlated dinucleotide, codon-bias, and k-mer features into a predictive score; they cannot partition whether predictive accuracy comes from `r=2` CpG/UpA + codon usage versus genuinely irreducible $r \ge 3$ sparse-word interactions.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Deep phylogenetic confounding:** In *Flaviviridae*, ISF, MBFV, TBFV, and NKV largely correspond to deep monophyletic clades; clade-shared conserved polyprotein sequences (e.g., RdRp catalytic motifs) can masquerade as "host-adaptation motifs" unless evaluated across multiple independent host-switching lineages (using `C4` family-stratified contrasts in the pan-viral Mollentze set or clade-aware block jackknife + `C10` synonymous-codon controls!).
   - **Sample-size / power ceiling in *Flaviviridae*:** ~80 species × 10.8 kb is only ~0.86 Mbp total—ample power for $r=3$, but marginal for sparse $r=4$ across wide spans unless pooled across ssRNA families.
   - **Period-3 coding shadows & `max_span`:** Polyprotein CDS dominates ~95% of flavivirus genomes, generating strong lag-3/lag-6 codon periodicity; `C10` synonymous-codon + junction-dinuc control is mandatory. Additionally, optimal ZAP CpG-spacing (~14–16 nt) pushes against practical `max_span` limits.
   - **Prior literature:** CpG/UpA suppression across viral hosts (Karlin et al. 1994; Lobo et al. 2009; Takata et al. 2017; Fros et al. 2021; Mollentze et al. 2021) is heavily published; any claimed discovery MUST explicitly vanish at $r=2$ and survive `C10` synonymous-codon + junction-dinucleotide projection.

6. **Priority Tier**
   - **Tier 1** — High-impact virology question that leverages Damask's exact single-strand higher-order margin cancellation (`r >= 3` + `C10`) to move rigorously beyond the ubiquitous CpG/UpA dinucleotide literature.

---

#### D3.3 — Matched Plasmid vs. Host-Chromosome Evolution (`PLSDB 2025` + Shaw et al. 2023 R-M Avoidance Panel)

1. **Name, Verified Accession/URL, Size & Format**
   - **PLSDB 2025 (Plasmid Database, Molano et al. 2025 / Schmartz et al. 2022):**
     - Download portal: `https://www.ccb.uni-saarland.de/plsdb2025/download` (archived snapshots on Figshare: `https://figshare.com/projects/PLSDB/60139`).
     - Format & size: Bulk `.fna.gz` + rich TSV metadata (`NUCCORE_ACC`, host `BIOSAMPLE`/`ASSEMBLY`, taxonomy, GC%, length, MOB-suite mobility prediction: conjugative / mobilizable / non-mobilizable, Mash clusters). Full archive is multi-GB; a Mash-deduplicated matched-pair subset of ~500–1,000 complete bacterial genomes with native plasmids (from NCBI RefSeq Complete Assemblies linked by `ASSEMBLY`) is ~50–150 MB.
   - **Shaw, Rocha & MacLean (2023, *Nucleic Acids Research* 51:6806–6818, DOI `10.1093/nar/gkad452`):**
     - GitHub repository: `https://github.com/liampshaw/R-M-and-plasmids` (reproducible plasmid-chromosome pairings, mobility annotations, and REBASE-linked RM target avoidance tables).

2. **Biological Question & Potential Novelty**
   - Conjugative and broad-host-range plasmids traverse taxonomically distant bacterial hosts and face three distinct sequence-level evolutionary pressures relative to their current host chromosome: (i) **avoidance of host RM sites** (both Type II palindromes and bipartite Type I / Type III sites), (ii) **evasion of host H-NS xenogeneic silencing** (which targets AT-rich gapped DNA tracts), and (iii) **enrichment of plasmid-maintenance architecture** (`oriT` nicking sites, iterons, `parS` centromeres).
   - **Novelty:** Shaw et al. (2023) quantified avoidance of *known* contiguous Type II palindromes using classical Markov-based exceptionality scores. Damask's matched-pair `C4` contrast (plasmid vs. its own host chromosome, stratified by mobility class) discovers *de novo* **gapped/bipartite RM avoidance AND H-NS-evasion/maintenance motifs** simultaneously while cancelling the notorious 3–8% AT-enrichment of plasmids relative to host chromosomes.

3. **Exact Damask Design**
   - **Modes:**
     - `C4` (matched-pair stratified contrast: each plasmid paired directly with its exact host chromosome from the same RefSeq assembly, `both`-strand).
     - `C3` (3-class plasmid mobility contrast: conjugative vs. mobilizable vs. non-mobilizable plasmids, stratified by host family & GC decile) — testing the core evolutionary prediction that *conjugative* broad-host-range plasmids show strongest higher-order RM avoidance.
     - `E4` on pooled deduplicated conjugative plasmids + `C10` (synonymous-codon + junction-dinuc null on plasmid CDS).
   - **Masks / Orders / Span:** $r=2,3,4$ with `max_span=10` (core sweep) plus targeted bipartite $r=3,4$ masks up to `max_span=13` for host Type I RM sites.
   - **Expected Regime & Axis:** `diffuse` (`SW_all`, negative GC shift) at $r=2$ if unstratified; `multi_motif` at $r=3,4$ combining negative-$\hat{\delta}$ RM avoidance words (palindromic & bipartite) and positive-$\hat{\delta}$ maintenance/replication signals.
   - **Control / Stratification:** Deduplicate plasmids by Mash distance / cluster ID (1 representative per cluster) before pairing; `sdust`-mask insertion sequences (IS elements) and iteron tandem arrays; stratify by plasmid size ($\ge 20$ kb conjugative vs. small $<10$ kb ColE1-like plasmids).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** have no matched-pair (`C4`) stratified contrast mode, ignore negative-effect avoidance signals, and are dominated by conserved plasmid transposase/IS-element repeats rather than subtle genome-wide avoidance.
   - **`lsgkm`** separates plasmids from chromosomes with high AUC purely from `r=1,2` GC/dinucleotide differences and mobility-gene k-mers, failing to separate diffuse AT-enrichment from focal higher-order RM target depletion.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Clonal hospital-outbreak plasmid redundancy:** PLSDB is heavily skewed toward clinical *Enterobacteriaceae* (`Klebsiella pneumoniae`, *E. coli*) epidemic resistance plasmids (e.g., IncF/IncK/pOXA-48 clones); failing to deduplicate by Mash cluster destroys independence and inflates `C4` test statistics by orders of magnitude.
   - **Iterons & IS-element tandem repeats (`behrens_fisher_flag`):** Plasmid origins (`oriV`) contain dense arrays of 17–22 bp iteron repeats and composite transposons (IS26, Tn3) that will trigger `behrens_fisher_flag` and dominate unmasked `E4`/`C4` scans; repeat masking and sequence-level block jackknife are essential.
   - **`r=2` GC caveat:** Plasmids are systematically 2–8% more AT-rich than their hosts; unstratified `r=2` scans simply rediscover plasmid AT-richness (`SW_all`), so biological claims must rest on $r \ge 3$ residuals and GC-matched strata.
   - **Prior literature:** Shaw et al. (2023, *NAR*) and Oliveira et al. already established Type II palindrome avoidance in plasmids; novelty must emphasize *de novo* gapped/Type I/Type III avoidance and H-NS-relevant higher-order structure.

6. **Priority Tier**
   - **Tier 1** — Cleanest real-world `C4` matched-pair microbial benchmark in existence, pairing huge public metadata (`PLSDB 2025` + Shaw 2023) with a clear mechanistic gradient (conjugative > mobilizable > non-mobilizable).

---

#### D3.4 — Bacteriophage Lifestyle (Temperate vs. Virulent) & Host-Range Evolution (`INPHARED2` + `PhagesDB` / `PhaTYP`)

1. **Name, Verified Accession/URL, Size & Format**
   - **INPHARED2 / MillardLab Phage Genomes:**
     - GitHub & bulk portal: `https://github.com/amillard/INPHARED2`, `https://github.com/RyanCook94/inphared`, and `https://millardlab.org/bacteriophage-genomics/phage-genomes-aug-2025/`.
     - Format & size: Complete phage genomes (`.fna`, >25,000–35,000 genomes, ~1.5–3 GB full; easily subsetted via accompanying CheckV + host + taxonomy TSV to ~50–150 MB of high-completeness non-redundant genomes).
   - **PhagesDB (Actinobacteriophage Database):**
     - Portal & API/bulk FASTA: `https://phagesdb.org` (~4,500+ sequenced actinobacteriophages with curated host species—*Mycobacterium smegmatis*, *Gordonia*, *Arthrobacter*, *Streptomyces*—cluster/subcluster ID, and temperate vs. lytic lifestyle annotations; ~200 MB FASTA).
   - **PhaTYP lifestyle benchmark:**
     - GitHub: `https://github.com/KennthShang/PhaTYP` (curated temperate vs. virulent training/test datasets in `train/`).

2. **Biological Question & Potential Novelty**
   - **Lifestyle contrast (within-host!):** Temperate phages integrate into the host chromosome and co-replicate over long timescales (leading to compositional amelioration toward host genome signatures), whereas strictly virulent (lytic) phages experience intense acute host-defense selection—driving strong **anti-RM site avoidance**, DNA-modification adaptation, and lytic promoter/terminator/packaging architecture.
   - **Host-range contrast:** Phages infecting distinct bacterial hosts (*Pseudomonas* vs. *Staphylococcus* vs. *Mycobacterium* vs. *Klebsiella*) evolve distinct sparse avoidance and transcriptional motifs reflecting each host's defense repertoire and RNAP specificity.
   - **Novelty:** Comparing temperate vs. virulent phages **strictly within the same host species** (e.g., *M. smegmatis* mc²155 in PhagesDB, or *Pseudomonas*/*Staphylococcus* in INPHARED2) removes host-taxon confounding and tests whether Damask discovers *both* lifestyle-specific avoidance (virulent anti-RM purging) and gapped regulatory/repressor dyads (temperate operator/integrase motifs) across non-homologous phage clusters.

3. **Exact Damask Design**
   - **Modes:**
     - **Design A (Lifestyle `C1`/`C4`):** Temperate vs. Virulent phages infecting the *same* bacterial host (e.g., *M. smegmatis* phages in PhagesDB, 1 representative per subcluster; or multi-host `C4` stratified by host genus in INPHARED2), `both`-strand.
     - **Design B (Host-Range `C3` + `C2`):** 4-host contrast (*Staphylococcus* vs. *Pseudomonas* vs. *Mycobacterium* vs. *Klebsiella* virulent phages), plus `C2` using each host's chromosome as prior $q$.
   - **Masks / Orders / Span:** $r=2,3,4$, `max_span=10–12` (`both`-strand), plus targeted bipartite $r=3,4$ masks (`span <= 13`) for host Type I RM avoidance.
   - **Expected Regime & Axis:** `multi_motif` (asymmetric avoidance in virulent phages vs. operator/attP enrichment in temperate phages) overlaid on a modest `diffuse` GC/composition difference (`SW_all`) between lifestyles.
   - **Control / Stratification:** Strict cluster/ANI deduplication (1 genome per PhagesDB subcluster or $\le 90\%$ Mash/ANI cluster in INPHARED2); stratify `C4` by GC% and genome length (excluding giant jumbo phages >200 kb or analyzing separately); trim terminal repeats before scanning.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** fail across diverse, mosaic phage clusters that lack a single shared homologous repressor/promoter consensus, and cannot detect virulent-specific *avoidance* of host RM sites.
   - **`lsgkm` & `PhaTYP`** predict phage lifestyle well via integrase/repressor gene k-mers or protein embeddings, but provide no statistical decomposition separating diffuse host-composition amelioration (`r=2`) from focal higher-order anti-defense avoidance (`r >= 3`).

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Extreme sampling bias & mosaicism:** PhagesDB contains >1,000 closely related Cluster A *Mycobacterium* phages, and INPHARED has massive T4/T7/lambda-like clusters; un-deduplicated scans will report conserved structural-protein coding k-mers with astronomical fake $Z$-scores. Subcluster-level deduplication + cluster-level block jackknife is mandatory.
   - **Genome-size & GC confounding:** Temperate phages often differ systematically in GC% and genome length from virulent phages of the same host (e.g., virulent phages often carry their own tRNAs and diverge further from host GC); unstratified `r=2` scans trigger the `r=2` GC caveat.
   - **Terminal repeats & mosaic modules (`behrens_fisher_flag`):** Direct terminal repeats (DTRs), cohesive ends (`cos`), and repetitive tape-measure/tail-fiber proteins trigger `behrens_fisher_flag` unless repeat-masked.
   - **Label noise:** Automated lifestyle annotations (`BACPHLIP`/`PhaTYP`) have non-zero error on novel phages; anchor primary benchmarks on experimentally curated PhagesDB clusters and ICTV/RefSeq-verified temperate/virulent sets.

6. **Priority Tier**
   - **Tier 1** — Rich, rapidly growing open phage resources (`INPHARED2` + `PhagesDB`) enabling both within-host lifestyle (`C1`/`C4`) and multi-host (`C3`/`C2`) sparse-motif discovery with strong anti-defense biology.

---

#### D3.5 — Natural-Competence Uptake Signal Sequence (USS & DUS) Dialect Switches in *Pasteurellaceae* & *Neisseriaceae*

> **[Archivist Audit Note]:** Zero accession overlap with excluded local *H. influenzae* (`GCA_000197875.1`) or *N. meningitidis* (`GCA_000026965.1`), though thematically extends USS/DUS (rated Tier 2 accordingly). Note that the ~10–11 bp phased AT-tracts downstream of *Pasteurellaceae* USS cores reflect prokaryotic competence DNA bending, not eukaryotic nucleosome positioning; keep primary framing on dialect switching, alias-class peeling, and `C10` CDS accommodation.

1. **Name, Verified Accession/URL, Size & Format**
   - *(Strictly excludes H. influenzae `GCA_000197875.1` and N. meningitidis `GCA_000026965.1`.)*
   - ***Pasteurellaceae* Hin-USS vs. Apl-USS dialect panel (NCBI RefSeq/GenBank, `.fna` + `.gff`, ~9 MB total):**
     - **Apl-USS (`ACAAGCGGT`) clade:** *Actinobacillus pleuropneumoniae* serovar 5b str. L20 (`GCF_000015885.1`, ~2.27 Mbp, GC 41.3%) and *Mannheimia haemolytica* M42548 (`GCF_000341625.1` / GenBank `GCA_000376645.1`, ~2.73 Mbp, GC 41.0%).
     - **Hin-USS (`AAGTGCGGT`) clade (non-*H. inf*):** *Pasteurella multocida* subsp. *multocida* str. Pm70 (`GCF_000006825.1`, ~2.26 Mbp, GC 40.4%) and *Aggregatibacter actinomycetemcomitans* D7S-1 (`GCA_000163615.3`, ~2.31 Mbp, GC 44.3%).
   - ***Neisseriaceae* DUS dialect switch panel (Frye et al. 2013, *PLOS Genetics*, DOI `10.1371/journal.pgen.1003458`; NCBI RefSeq `.fna` + `.gff`, ~10 MB total):**
     - *Neisseria elongata* NCTC11050 (`GCF_900475815.1`, ~2.27 Mbp, `AG-mucDUS`).
     - *Neisseria mucosa* ATCC 25996 (`GCF_000173875.1`, ~2.52 Mbp, `AG-mucDUS`).
     - *Kingella oralis* DSM 18271 (`GCF_014054985.1`, ~2.41 Mbp, `kingDUS`).
     - *Eikenella corrodens* ATCC 23834 (`GCF_000158615.1`, ~2.14 Mbp, `eikDUS`).

2. **Biological Question & Potential Novelty**
   - Naturally competent *Pasteurellaceae* and *Neisseriaceae* accumulate 1,000–2,000 copies of species-specific uptake sequences (USS/DUS) across their genomes, creating lineage barriers to horizontal gene transfer when the uptake machinery's recognition **dialect switches** (e.g., `Hin-USS` → `Apl-USS`; 8 DUS dialects across *Neisseriaceae* sharing a conserved `CTG` core).
   - **Novelty:** Beyond recovering the famous 9–10 bp contiguous core as a high-signal benchmark of Damask's **alias-class peeling**, this panel tests two genuinely sparse questions: (i) in *Pasteurellaceae*, do the **extended ~29 bp gapped AT-rich flanking tracts** (phased ~10–11 bp downstream of the USS core for DNA bending during uptake) exhibit irreducible long-range $r=3,4$ coupling with the core once lower-order margins and local AT-richness are projected out? (ii) in *Neisseriaceae*, how cleanly does `C3` separate dialect-specific substitutions while peeling away the shared `CTG` core and DUS-pair inverted-repeat rho-independent terminators?

3. **Exact Damask Design**
   - **Modes:**
     - `E4` background scans with **alias-class peeling** (`both`-strand) on each genome individually (recovering core + flanking gapped architecture).
     - `C3` multi-class contrast across *Pasteurellaceae* dialects (`Apl-USS` vs. `Hin-USS`) and across the 4 *Neisseriaceae* DUS dialects (`C4` GC-stratified where needed).
     - `C10` (synonymous-codon + junction-dinuc null on CDS vs. intergenic regions) to quantify reading-frame accommodation of USS/DUS copies inside coding sequences.
   - **Masks / Orders / Span:** $r=3,4$, `max_span=10–12` (full sweep), plus targeted long-gap masks (`span=12–16`, e.g., `XX.......XX`, `XX.........XX`) to test coupling between the 9 bp USS core and its downstream phased AT-tracts.
   - **Expected Regime & Axis:** Textbook `focal` / `hybrid` (massive positive $\hat{\delta}$ with dense alias-class chains along the 9–10 bp core, cleanly collapsed by Damask's peeling into 1–2 primary alias groups plus flanking gapped residuals).
   - **Control / Stratification:** Partition each genome into CDS vs. intergenic regions; `sdust`-mask simple tandem repeats and CRISPR arrays; verify negative control on a non-competent relative or shuffled control.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** easily find the dominant 9–10 bp contiguous core, **but** they cannot statistically test whether the weak flanking gapped AT-tracts carry irreducible $r=3,4$ coupling with the core (beyond local AT composition), nor do they collapse overlapping sub-motifs via formal I-projection alias-class peeling.
   - **`lsgkm`** classifies dialect genomes trivially from genus-level k-mer/GC composition (phylogenetic background) without isolating the exact dialect-switch positions and flanking sparse interactions.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Massive alias-class cascades:** 1,500 copies of a 9–10 bp motif generate hundreds of significant overlapping sparse masks at $r=3,4$; without Damask's alias-class peeling, naive word counts severely overcount independent discoveries.
   - **Intergenic DUS inverted-repeat terminators (`behrens_fisher_flag`):** In *Neisseriaceae*, DUS motifs frequently occur in closely spaced inverted pairs acting as rho-independent transcription terminators; dense local clusters can trigger `behrens_fisher_flag` if block sizes are too small.
   - **Cross-genus GC divergence (`r=2` GC caveat):** *Kingella*/*Eikenella* (~54–58% GC) vs. *Neisseria* (~51–53% GC) and *A. actinomycetemcomitans* (44.3% GC) vs. *P. multocida* (40.4% GC) differ in baseline GC%, requiring GC stratification or strict reliance on $r \ge 3$ I-projection residuals in `C3`.
   - **Prior literature:** USS/DUS cores and dialects are classic literature (Smith et al. 1995; Redfield et al. 2006; Frye et al. 2013); frame novelty strictly around **alias-peeling precision, gapped flanking AT-tract coupling, and coding-frame `C10` selection**.

6. **Priority Tier**
   - **Tier 2** — Outstanding controlled multi-dialect showcase for Damask's alias-class peeling and `C3` cross-species contrast without duplicating *H. inf*/*N. men*, though lower discovery novelty than Datasets 1–4 because core motifs are known.

---

#### D3.6 — Open Influenza A Virus Avian-vs.-Human Host Shift & Century-Long Temporal Adaptation (Strictly GISAID-Free)

1. **Name, Verified Accession/URL, Size & Format**
   - **NCBI Virus / NCBI Datasets CLI (100% public GenBank, zero GISAID restrictions):**
     - Web & API portal: `https://www.ncbi.nlm.nih.gov/labs/virus/v3/` (TaxID `11320`, *Alphainfluenzavirus influenzae*).
     - CLI command: `datasets download virus genome taxon "Alphainfluenzavirus influenzae"` (filtered by Host = `Human` vs. `Avian`, Segment = internal genes `PB2`, `PB1`, `PA`, `NP`, and `collection_year` 1918–2024).
   - **Bulk flat-file mirror:** Legacy NCBI Influenza Virus Resource FTP (`ftp://ftp.ncbi.nih.gov/genomes/INFLUENZA/influenza.fna` + `genomeset.dat` metadata table).
   - **Open Nextstrain GenBank-sourced workflow reference:** `https://github.com/nextstrain/avian-flu`.
   - **Working size & format:** Deduplicated panel of ~1,500 avian + ~1,500 human full-length internal segments (PB2/PB1/PA/NP, ~1.5–2.3 kb each): ~15–25 MB FASTA + TSV metadata (`host`, `subtype`, `collection_year`, `segment`, `clade`).

2. **Biological Question & Potential Novelty**
   - Following zoonotic spillover from wild aquatic birds into humans (e.g., 1918 H1N1, 1968 H3N2, 2009 H1N1pdm), Influenza A internal RNA segments undergo decades-long nucleotide adaptation—most famously progressive **CpG dinucleotide depletion** (Greenbaum et al. 2008).
   - **Novelty:** Using Damask's **continuous-covariate mode (`C5`, covariate = `collection_year`)** alongside binary host contrast (`C1`, human vs. avian) at $r=3,4$ on single-strand RNA—while algebraically projecting out `r=2` CpG/UpA drift and testing `C10` synonymous-codon + junction-dinuc surrogates—directly tests whether century-long human adaptation drives **progressive higher-order ($r \ge 3$) gapped RNA selection** (e.g., multi-CpG ZAP spacing, RNA splicing/packaging constraint in M/NS or PB2/PB1/PA termini, or dicodon drift) beyond dinucleotide loss and canonical protein-level mutations (like PB2 E627K).

3. **Exact Damask Design**
   - **Modes:**
     - `C1` (Human vs. Avian internal segments `PB2`/`PB1`/`PA`/`NP`, analyzed per segment and pooled; `strand_mode="single"` in viral cRNA/mRNA +sense).
     - `C5` (continuous `collection_year` covariate within single uninterrupted human lineages: 1918–2008 seasonal H1N1, 2009–2024 H1N1pdm, and 1968–2024 H3N2 analyzed separately!).
     - `C6` (within-segment position bins: 5'/3' ~120 nt conserved vRNA packaging termini vs. internal coding body).
     - `C10` (synonymous-codon + junction-dinuc null on segment CDS).
   - **Masks / Orders / Span:** $r=2$ (sanity-check recovery of Greenbaum CpG loss over time), primary discovery at $r=3$ (`max_span=12`) and $r=4$ (`max_span=8–10`).
   - **Expected Regime & Axis:** `diffuse` (`SW_all` / CpG-UpA) at $r=2$; sharp hypothesis test of `focal`/`hybrid` vs. `below_min_effect` at $r=3,4$ after `r=2` and `C10` cancellation.
   - **Control / Stratification:** Exclude hypervariable antigenic `HA`/`NA` segments; subsample strictly to ≤1–5 non-redundant isolates per year-subtype-region ($\le 98.5\%$ identity clustering) to prevent recent surveillance explosion (2015–2024) from swamping `C5` regression leverage.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** lack a continuous-covariate (`C5`) regression mode, cannot cancel time-dependent `r=2` CpG/UpA drift when testing $r \ge 3$ sparse motifs, and ignore coding-frame constraints (`C10`).
   - **`lsgkm` (`gkmtrain-svr`)** can regress on collection year, but trivially memorizes clock-like neutral SNP k-mers along the phylogenetic backbone rather than separating irreducible higher-order RNA motif selection from phylogenetic drift and dinucleotide shifts.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Severe clonal/phylogenetic autocorrelation (CRITICAL RED FLAG):** Because Influenza A evolves ladder-like in humans, every neutral synonymous substitution fixed in 1995 vs. 1975 correlates strongly with `collection_year`! Without aggressive temporal/phylogenetic subsampling and **clade/year-block jackknife** (plus checking replication across *independent* spillovers: H1N1 1918 vs. H3N2 1968 vs. H1N1pdm 2009!), `C5` will flag neutral phylogenetic SNPs as significant.
   - **2009 H1N1pdm reassortment break:** Pooling pre-2009 seasonal H1N1 with post-2009 swine-origin H1N1pdm creates a massive discontinuous jump in `C5`; lineages MUST be analyzed separately.
   - **Surveillance skew & short segment lengths:** >80% of GenBank IAV sequences post-date 2005 (needs stratified sampling per decade); individual segments are short (~1.5–2.3 kb), so `r=4` power requires pooling across internal polymerase/NP segments.

6. **Priority Tier**
   - **Tier 2** — Exceptional showcase for Damask's continuous-covariate (`C5`) and within-sequence terminal-vs-internal (`C6`) modes on 100% open viral data, tempered to Tier 2 by the strict phylogenetic-autocorrelation discipline required for `C5`.

---

#### D3.7 — Bacterial Leading- vs. Lagging-Strand Replication Asymmetry (`C7`) & Ori–Ter Architectural Gradients (`C6`)

1. **Name, Verified Accession/URL, Size & Format**
   - **Bacterial reference chromosomes (NCBI RefSeq `.fna` + `.gff`, ~9.5 MB total):**
     - *Bacillus subtilis* subsp. *subtilis* str. 168: `GCF_000009045.1` (4.22 Mbp single circular chromosome, GC 43.5%; ~74% leading-strand gene bias, Chi `AGCGG`, KOPS/FtsK polar sequences).
     - *Borrelia burgdorferi* (*Borreliella burgdorferi*) B31: `GCF_000008685.2` (~0.91 Mbp linear chromosome + native plasmids, GC 28.6%; extreme replication-fork GC/AT skew radiating from central `oriC`).
     - *Caulobacter crescentus* (*Caulobacter vibrioides*) NA1000: `GCF_000022005.1` (~4.04 Mbp single circular chromosome, GC 67.2%; classic cell-cycle `GANTC` CcrM methylation & `oriC`–`ter` gradient).
   - **Verified `oriC` landmark coordinates:** **DoriC 12.0** (`https://tubic.org/doric/download.php`, Dong et al. 2023 *NAR*; CSV + FASTA of curated bacterial/archaeal replication origins).

2. **Biological Question & Potential Novelty**
   - Bidirectional bacterial DNA replication creates two replichores with strong leading- vs. lagging-strand mutational asymmetry (Lobry GC/AT skew, `r=1,2`) **superimposed** on genuine strand-polarized architectural motifs that guide chromosome segregation and repair: **FtsK-orienting polar sequences (KOPS)** pointing toward `dif`/`ter`, **Chi recombination hotspots** (`AGCGG` in *B. subtilis*), and **DnaA-box** clusters near `oriC`.
   - **Novelty:** Directly benchmarks Damask's single-strand orientation contrast (`C7`) and landmark-distance binning (`C6`, `oriC`→`ter`) across three divergent chromosome architectures (Firmicute circular, Spirochete linear, high-GC Alphaproteobacterium circular) while **projecting out `r=1,2` GC/AT replication skew** AND disentangling true replication-strand polarity from transcription/coding-strand bias via CDS-orientation stratification + `C10`.

3. **Exact Damask Design**
   - **Modes:**
     - `C7` (`strand_mode="single"`): Orient both replichores uniformly 5'→3' along the leading strand (using `DoriC 12.0` `oriC` and `dif`/ter midpoints) and contrast leading strand vs. lagging strand.
     - `C6` (`strand_mode="single"`): Partition each oriented replichore into 8–10 equal distance bins from `oriC` (bin 0) to `ter`/`dif` (bin 9) to capture monotonically ramping KOPS polarity vs. `oriC`-proximal DnaA-box enrichment.
     - `C10` (synonymous-codon + junction-dinuc null) applied separately to leading-strand CDS vs. lagging-strand CDS, plus an **intergenic-only `C7` run** to prove replication-fork signals persist outside coding sequences.
   - **Masks / Orders / Span:** $r=2$ (positive-control check of diffuse GC/AT skew), primary discovery at $r=3,4$, `max_span=10` (covering 5–8 bp polarized motifs like *B. subtilis* Chi `AGCGG`, KOPS octamers, and gapped DnaA/ParS-adjacent patterns).
   - **Expected Regime & Axis:** `diffuse` at $r=2$ (`SW_all` / keto-amino skew), cleanly separated from `focal` polarized motifs at $r=3,4$ whose `C6` effect peaks near `ter` (KOPS) or `oriC` (DnaA).
   - **Control / Stratification:** Mask rRNA operons (10 copies clustered near `oriC` in *B. subtilis*!), tRNA clusters, and prophages (`SPbeta`, `PBSX`, `skin` in *B. subtilis*) before `C6`/`C7` scans.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** default to double-stranded (`both`) scanning, where leading and lagging strands are exact reverse complements and the `C7` signal is identically zero; even in single-strand mode, neither tool cancels the massive chromosome-wide `r=1,2` G>C / T>A leading-strand skew, nor do they provide a multi-bin `oriC`→`ter` gradient test (`C6`).
   - **`lsgkm`** classifies leading vs. lagging windows with >95% accuracy from simple base/dinucleotide skew alone, burying sparse architectural signals like KOPS/Chi beneath diffuse skew weights.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Replication vs. Transcription Strand Confounding (CRITICAL):** In *B. subtilis* (~74% of genes on leading strand) and *B. burgdorferi* (~66%), a naive whole-chromosome leading-vs.-lagging `C7` scan primarily rediscovers **bacterial CDS codon bias and Shine-Dalgarno (`AGGAGG`) motifs** rather than replication-fork signals! Stratifying by gene orientation (leading-CDS vs. lagging-CDS vs. intergenic) and pairing with `C10` is non-negotiable.
   - **rRNA operons & prophages trigger `behrens_fisher_flag` and fake `C6` gradients:** Because *B. subtilis* concentrates 8 of its 10 rRNA operons near `oriC`, unmasked `C6` scans produce huge false `oriC`-proximal hits; masking rRNA/tRNA/prophage loci is mandatory.
   - **Short genome length of *B. burgdorferi*:** The ~910 kb linear chromosome has limited intergenic DNA (~60 kb), restricting `r=4` intergenic power (use $r=3$ for intergenic-only validation in *B. burgdorferi*, reserving $r=4$ for *B. subtilis* and *C. crescentus*).
   - **Prior literature:** Lobry skew, KOPS (Bigot et al. 2005; Hendrickson & Lawrence 2006), and Chi sites (Chedin et al. 1998) are well known; novelty lies in rigorous skew-free sparse scanning (`r >= 3`) across diverse chromosome topologies and testing whether gapped/non-contiguous polar motifs exist beyond KOPS/Chi.

6. **Priority Tier**
   - **Tier 2** — Ideal bacterial demonstration of Damask's single-strand `C7` + `C6` landmark-binning modes with crisp biological controls, ranked Tier 2 because the main known signals (KOPS/Chi/DnaA) are classic textbook controls.

---

#### D3.8 — Extremophile Thermal Adaptation (`TEMPURA` + Hyperthermophilic Archaea/Bacteria) & Cross-Kingdom `C10` Synonymous-Codon/Dicodon Selection

> **[Archivist Audit Note]:** *Haloferax volcanii* DS2 (`GCF_000025685.1`) is already present locally in `/home/oliver/code/geno_data/` (not an excluded `CS1`–`CS5` benchmark; local synergy). Note also that *B. subtilis* 168 (`GCF_000009045.1`) is shared with `D3.7`.

1. **Name, Verified Accession/URL, Size & Format**
   - **TEMPURA Growth-Temperature Database (Sato et al. 2020, *Microbes & Environments* 35:ME20074):**
     - Download portal: `http://togodb.org/db/tempura` (CSV/TSV of experimentally measured $T_{\min}, T_{\text{opt}}, T_{\max}$ across 8,639 prokaryotic strains mapped to NCBI TaxIDs, ~2 MB).
   - **Anchor Hyperthermophilic vs. Mesophilic Archaea & Bacteria + Cross-Kingdom `C10` CDS Panel (NCBI RefSeq `.fna` + `.gff`, ~25 MB total):**
     - **Hyperthermophiles ($T_{\text{opt}} \ge 80^\circ\text{C}$):** *Pyrococcus furiosus* DSM 3638 (`GCF_008245085.1`, ~1.91 Mbp, GC 40.8%, $T_{\text{opt}} \approx 100^\circ\text{C}$), *Thermococcus kodakarensis* KOD1 (`GCF_000009965.1`, ~2.09 Mbp, GC 52.0%, $T_{\text{opt}} \approx 85^\circ\text{C}$), *Sulfolobus acidocaldarius* DSM 639 (`GCF_000011405.1`, ~2.23 Mbp, GC 36.7%, $T_{\text{opt}} \approx 75\text{–}80^\circ\text{C}$), *Thermotoga maritima* MSB8 (`GCF_000008545.1`, ~1.86 Mbp, GC 46.2%, $T_{\text{opt}} \approx 80^\circ\text{C}$).
     - **Matched-GC Mesophilic Archaea & Cross-Kingdom Bacterial `C10` Controls:** *Methanosarcina acetivorans* C2A (`GCF_000007345.1`, ~5.75 Mbp, GC 42.7%, mesophilic Euryarchaeote), *Haloferax volcanii* DS2 (`GCF_000025685.1`, ~4.01 Mbp, GC 65.5%, halophilic archaeon), *Bacillus subtilis* 168 (`GCF_000009045.1`, ~4.22 Mbp, GC 43.5%, Gram-positive Firmicute), *Mycobacterium tuberculosis* H37Rv (`GCF_000195955.2`, ~4.41 Mbp, GC 65.6%, high-GC Actinobacterium with widespread leaderless translation), and *Mycoplasmoides pneumoniae* M129 (`GCF_000027345.1`, ~0.82 Mbp, GC 40.0%, minimal genome with alternative genetic code Table 4: `UGA`=Trp). *(Can scale up to ~200–400 non-redundant TEMPURA-linked RefSeq genomes across $15^\circ\text{C}$–$105^\circ\text{C}$ for `C5`.)*

2. **Biological Question & Potential Novelty**
   - Two tightly coupled evolutionary debates in prokaryotic genomics:
     1. **Thermal nucleic-acid adaptation (`E3`/`E4`/`C5`):** Hyperthermophiles exhibit famous **purine loading (ApG/purine-tract stacking)** and `IVYWREL` amino-acid enrichment (Zeldovich et al. 2007; Paz et al. 2004). Does high growth temperature ($T_{\text{opt}}$) impose **genuine higher-order ($r \ge 3$) gapped DNA/RNA stabilization motifs** (e.g., phased purine/pyrimidine stacking or archaeal TATA-box/BRE/CRISPR structure) *once* `r=2` dinucleotide stacking and amino-acid/codon usage are exactly projected out?
     2. **Cross-kingdom `C10` synonymous-codon & dicodon selection (beyond *E. coli* MG1655):** Comparing real CDS against **synonymous-codon + junction-dinucleotide** surrogates across Firmicutes (*B. subtilis* — strong internal Shine-Dalgarno `AGGAGG` avoidance), high-GC Actinobacteria (*M. tuberculosis* — heavy leaderless translation), hyperthermophilic/halophilic Archaea (*T. kodakarensis*, *H. volcanii*), and alternative-code *Mycoplasma* (*M. pneumoniae*) maps how higher-order gapped/dicodon translation-pausing and internal-SD avoidance rules shift across domains of life.
   - **Novelty:** Serves simultaneously as a **rigorous falsification test** of claimed higher-order genomic thermostability signals (separating real $r \ge 3$ signal from `r=2` ApG stacking + amino-acid bias via `C10`) and a **cross-kingdom prokaryotic `C10` dicodon atlas** far beyond *E. coli* MG1655.

3. **Exact Damask Design**
   - **Modes:**
     - `E3`/`E4` background scans (`both`-strand) on individual hyperthermophile genomes (*P. furiosus*, *T. kodakarensis*, *S. acidocaldarius*, *T. maritima*) with `sdust` + CRISPR-array masking.
     - `C5` (continuous $T_{\text{opt}}$ from TEMPURA across ~200 GC-balanced, phylum-stratified non-redundant prokaryotic genomes, `both`-strand) and `C1`/`C4` (GC-matched hyperthermophile vs. mesophile pairs, e.g., *P. furiosus* 40.8% GC vs. *M. acetivorans* 42.7% GC).
     - `C10` (`strand_mode="single"`, CDS only): Real CDS vs. **synonymous-codon + junction-dinucleotide** shuffles (using genetic code Table 11 for bacteria/archaea and **Table 4** for *M. pneumoniae* M129!) at $r=3,4$, `max_span=6–9` (covering intra-codon, codon-junction, and dicodon span 6 plus gapped span 7–9).
   - **Expected Regime & Axis:** `diffuse` (`SW_all` / `RY_all` purine-pyrimidine stacking) at $r=2$ for thermal `C5`/`C1`; sharp test of whether `E4`/`C5` thermal signal collapses to `below_min_effect` or retains `focal`/`structured_low_rank` motifs at $r=3,4$; strong `focal`/`multi_motif` positive and negative $\hat{\delta}$ in `C10` (internal `AGGAGG` avoidance in *B. subtilis* vs. reduced SD avoidance in leaderless-heavy *M. tuberculosis* / Archaea, plus species-specific dicodon pauses).
   - **Control / Stratification:** Strictly separate CDS from intergenic DNA and structured ncRNAs (rRNA/tRNA, which *do* show strong GC-stem thermostability); mask CRISPR direct repeats (which are huge and abundant in hyperthermophilic archaea like *P. furiosus* and *S. acidocaldarius*!); match GC% across $T_{\text{opt}}$ strata.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` & `HOMER`** have no `C10` synonymous-codon + junction-dinucleotide null generator and no `C5` continuous-$T_{\text{opt}}$ test; on raw hyperthermophile genomes they trivially pull out CRISPR direct repeats or purine runs.
   - **`lsgkm`** predicts $T_{\text{opt}}$ with high $R^2$ from `r=1,2` purine-dinucleotide and `IVYWREL` amino-acid coding k-mers alone, incapable of testing whether any *nucleic-acid* higher-order interaction ($r \ge 3$) survives synonymous-codon + junction-dinucleotide preservation.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **CRISPR arrays & IS elements (`behrens_fisher_flag`):** Hyperthermophilic archaea (*P. furiosus*, *T. kodakarensis*, *S. acidocaldarius*) pack massive CRISPR repeat arrays (dozens to hundreds of identical ~24–30 bp repeats) that will instantly trigger `behrens_fisher_flag` and dominate `E4` scans unless masked with CRISPR-annotated coordinates / `sdust`.
   - **Deep Archaea-vs.-Bacteria phylogenetic confounding in `C5`:** Most hyperthermophiles ($>85^\circ\text{C}$) are Archaea (plus *Thermotogales*/*Aquificae*), whereas most mesophiles in TEMPURA are Bacteria; a naive `C5` scan over TEMPURA will merely discover **Archaea vs. Bacteria** sequence differences (e.g., archaeal TATA/BRE promoters, distinct codon usage) unless run *within* Archaea and *within* Bacteria separately (`C4` domain/phylum stratification!).
   - **Alternative genetic code in *M. pneumoniae*:** Standard Table 11 synonymous shuffling will break *M. pneumoniae* M129 (`UGA` encodes Trp, not Stop) — Damask's `C10` codon-shuffle helper must honor NCBI Translation Table 4 when processing *Mycoplasma* CDS.
   - **Potential true null at $r \ge 3$ for thermal DNA:** Unlike RM avoidance or USS/DUS, whole-genome thermostability may genuinely be explained almost entirely by `r=2` purine-stacking + protein `IVYWREL` composition (leaving only weak/null $r \ge 3$ residuals outside ncRNAs). That makes it a valuable **honest negative/falsification benchmark**, not a guaranteed positive hit.

6. **Priority Tier**
   - **Tier 3** — Scientifically sharp cross-kingdom `C10` dicodon showcase and principled `C5` thermal-adaptation falsification test, ranked Tier 3 relative to Datasets 1–7 because `r=2` purine-stacking, protein `IVYWREL` bias, and Archaea/Bacteria phylogenetic structure absorb most of the thermal signal (higher risk of a subtle/null $r \ge 3$ thermal residual).

---

### 4.4 Category 4: Synthetic Genomics, Generative-Model Audits & Non-B DNA (8 Datasets: `D4.1`–`D4.8`)

*Compiled verbatim from `scout-synthetic` (`#64`, `scratch/dataset_discovery/cat4_synthetic_nonb.md`), with cross-category `scout-cisreg` (`#62`) insights merged into `D4.1`.*

#### D4.1 — Gosai et al. (*Nature* 2024) CODA / Malinois Synthetic vs. Natural Human CRE MPRA Atlas

> **[Cross-Category Merge Note]:** Consolidates `scout-synthetic` Cat 4 #1 (Tier 1) and `scout-cisreg` Cat 2 #7 (Tier 2). The full `scout-synthetic` entry is preserved verbatim first, followed by the additional `scout-cisreg` technical details (exact ~194 MB table size, neural `SK-N-SH` `C3` lineage framing, **CRITICAL SNP Ref/Alt 1-bp near-duplicate trap**, and episomal MPRA confounder).

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Gosai, Castro, Tewhey, Reilly et al. (*Nature*, 2024), *"Machine-guided design of cell-type-targeting cis-regulatory elements"* — natural human CRE MPRA corpus paired with CODA-designed synthetic CREs (FastSeqProp, Simulated Annealing, and AdaLead).
   - **Verified Accessions / URLs:**
     - Zenodo archive: `https://zenodo.org/records/10698014` (DOI: `10.5281/zenodo.10698014`; raw/processed MPRA data, notebooks, and Malinois weights)
     - Code & optimization scripts: `https://github.com/sjgosai/boda2`
     - Raw sequencing BioProject: NCBI `PRJNA1075667`
   - **Size & Format:** 776,474 unique 200-bp natural human regulatory sequences used to train Malinois (798,064 total records across aggregated UK Biobank/GTEx MPRA tables) plus thousands of 200-bp CODA-designed synthetic CREs empirically assayed across three human cell types (K562, HepG2, SK-N-SH). Tabular TSV/CSV sequence + log2FC activity files (~hundreds of MB unpacked; trivially sliceable into <20 MB FASTA pairs).

2. **Biological Question & Potential Novelty**
   - When sequence-to-function optimizers (CODA: FastSeqProp, Simulated Annealing, AdaLead) design synthetic 200-bp enhancers that **match or exceed natural human CREs in measured MPRA activity and cell-type specificity**, what higher-order gapped sequence grammar still distinguishes synthetic DNA from evolved human DNA?
   - **Novelty:** Most evaluations of synthetic CREs only check predicted/measured expression, GC content, and single-motif PWM hit counts. Damask can perform a formal **Statistical Turing Test (`C10`)** on *activity-matched* and *GC-matched* synthetic vs. natural CREs to separate **focal motif over-packing / artificial spacing** (e.g., hyper-regular TFBS tiling or depleted negative/repressor spaced words) from **diffuse background distortion** (`isotropic_cloud` or `structured_low_rank` artefacts left behind by gradient-based vs. evolutionary optimizers).

3. **Exact Damask Design**
   - **Primary mode:** `C10` (real natural CREs vs. CODA-synthetic CREs, stratified by cell type and activity quantile via `C4`), plus `C3` (3-way contrast across generator algorithms: FastSeqProp vs. Simulated Annealing vs. AdaLead vs. natural) and `C5` (continuous measured MPRA log2FC activity within natural CREs and within synthetic CREs separately).
   - **Strand:** `strand_mode="both"` (unoriented 200-bp enhancer inserts; verify orientation invariance).
   - **Masks / orders / span:** Orders `r in {2, 3, 4}` (plus targeted `r=5` on top `r=4` masks), `max_span=12` (extending to `16` for `r=2,3` to capture inter-motif spacing), explainer `E3` (full lower-order marginal I-projection cancelling 1..r-1 sub-masks, plus `E4` Markov-$m$ baseline on spans $\le 8$).
   - **Expected regime / axis:** At `r=3,4`, expect `hybrid` or `multi_motif` regime in CODA-synthetic vs. natural contrasts: `focal` excess of canonical cell-type activator sub-motifs (e.g., GATA/HNF4A/SOX spaced tuples) paired with `diffuse` (`isotropic_cloud` or `degenerate_iupac`) depletion of evolved genomic background constraints (CpG-depletion interactions, low-rank dinucleotide/trinucleotide transition geometry).
   - **Control / stratification:** Exact `C4` stratification on 5%-wide GC bins AND matched measured MPRA activity deciles; run a negative-control `C10` split (held-out natural CREs vs. natural CREs) to confirm empirical calibration (`null` regime).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Collapse higher-order structure into contiguous position-weight matrices; if synthetic enhancers already match natural TF motif frequency (which CODA explicitly optimizes via Malinois), PWM discovery either misses subtle inter-motif spacing artefacts (`r=3,4` gapped masks) or flags ubiquitous motifs without distinguishing whether a `G^2` discrepancy is `focal` (a few over-packed motifs) versus `diffuse` (corrupted background grammar across hundreds of words).
   - **`lsgkm` (gkm-SVM):** Easily achieves high AUROC separating synthetic from natural enhancers, but conflates 1-mer/2-mer/3-mer compositional shift with true irreducible higher-order (`r=3,4`) interaction residuals; it provides neither sub-mask marginal cancellation nor a calibrated FWER-controlled decomposition into `focal` vs. `diffuse` regimes.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Model-generated duplicate / near-duplicate collapse:** Iterative optimizers (especially Simulated Annealing and AdaLead) frequently converge to families of near-identical synthetic sequences differing by only a few point mutations. **Mandatory safeguard:** cluster/deduplicate synthetic sequences (e.g., at 80–90% identity or shared 12-mer Jaccard) and use cluster-level `block_unit` for block jackknife / Rao–Scott variance scaling—otherwise `G^2` and word Z-scores will explode catastrophically.
   - **`behrens_fisher_flag`:** Natural human CREs come from diverse genomic isochores and repeat contexts (high sequence-to-sequence dispersion $\hat{c}_{\text{real}}$), whereas synthetic CREs from one optimizer have tighter, homogeneous composition ($\hat{c}_{\text{syn}} \ll \hat{c}_{\text{real}}$). Expect `behrens_fisher_flag` to trigger in unstratified `C10` contrasts; rely on unpooled/Behrens–Fisher-safe variance estimation and `C4` GC+activity stratification.
   - **`r=2` GC caveat:** Pooling CREs across GC-rich CpG-island promoters and AT-rich distal enhancers creates a strong `r=2` `compositional_domain` (`sw_all_share > 0`) Simpson's-paradox artefact at every gap distance; always interpret `r=2` only after `C4` GC stratification and focus headline discoveries on `r >= 3`.
   - **Fixed MPRA flanking adapters & library-design biases:** Ensure only the exact 200-bp variable CRE payload is extracted (strip constant 5'/3' MPRA cloning adapters) and check for engineered restriction-site exclusions (e.g., SfiI/AsiSI avoidance in oligo synthesis, which creates artificial focal depletion of specific 6–8-mer words!).
   - **Prior literature:** Gosai et al. (2024) already noted that CODA synthetic sequences pack more activator motifs and differ in GC/motif-density distributions from natural CREs; Damask's genuine novelty depends on conditioning on **both** GC and measured activity and revealing residual `r >= 3` gapped grammar that survives marginal cancellation.

6. **Priority Tier**
   - **Tier 1:** Pre-generated, empirically MPRA-validated 200-bp synthetic and natural human CREs across three cell types and multiple optimizer families make this the single cleanest, zero-GPU-cost showcase for Damask's `C10` Statistical Turing Test and `focal`-vs-`diffuse` decomposition.


**Merged Cross-Category Supplement from `scout-cisreg` (Cat 2 #7):**

- **Processed Table Size & Neural Lineage Framing:** Tabular CSV/TSV (`~194 MB` for the processed ~735k–776k sequence-activity table; larger archive on Zenodo with model weights and designed CREs); spans **3 germ layers** (mesoderm K562, endoderm HepG2, ectoderm/neural SK-N-SH—complementing Agarwal 2025 `D2.3`'s WTC11). Expected `C3` lineage grammars: neural PHOX2B/ASCL1/GATA3/REST-avoidance in SK-N-SH vs GATA1/TAL1 in K562 vs HNF4A/FOXA in HepG2.

- **CRITICAL SNP Ref/Alt Near-Duplicate Trap (`scout-cisreg` red flag):** The 776,474 endogenous oligos are heavily composed of **human SNP reference/alternate allele pairs** (differing at just 1 bp out of 200 bp!) and overlapping genomic tiles. Running Damask on the raw table violates sequence independence catastrophically, collapsing standard errors and inflating every `G^2` statistic by ~2× or more! **Must deduplicate to one representative sequence per genomic locus (e.g., reference allele only + non-overlapping coordinate filter, clustering >=90% sequence identity) before any scan.**

- **Episomal MPRA Confounder:** Unlike Agarwal 2025 lentiMPRA (`D2.3`), Malinois training data comes from episomal plasmid MPRAs (which can differ from chromatinized activity at repressive/silencer loci).


---

#### D4.2 — DaSilva et al. (*Nature Genetics* / Pinello Lab) DNA-Diffusion Synthetic Enhancer Benchmark

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** DaSilva, Senan, Patel, Pinello et al. (2024; *Nature Genetics*), *"DNA-Diffusion: Leveraging Generative Models for Controlling Chromatin Accessibility and Gene Expression via Synthetic Regulatory Elements"*.
   - **Verified Accessions / URLs:**
     - Official GitHub repo & curated real DHS benchmark: `https://github.com/pinellolab/DNA-Diffusion` (includes `K562_hESCT0_HepG2_GM12878_12k_sequences_per_group.txt`)
     - Open-weights Hugging Face checkpoint: `https://huggingface.co/ssenan/DNA-Diffusion` (`model.safetensors`, U-Net DDPM weights)
   - **Size & Format:** 48,000 real 200-bp human DHS regulatory sequences (12,000 per cell type across K562, hESCT0, HepG2, GM12878; ~10 MB text/FASTA) paired with matched-N locally sampled 200-bp synthetic sequences generated directly via `sample.py` from the open-weights checkpoint (lightweight 1D/2D U-Net runnable on a single consumer GPU in minutes).

2. **Biological Question & Potential Novelty**
   - Continuous-space denoising diffusion models (mapping one-hot DNA into Gaussian noise and rounding back via argmax) match real enhancers on global GC, dinucleotide frequencies, and FIMO TF-motif hit distributions—but do they faithfully reproduce **discrete higher-order gapped base dependencies (`r=3,4`)**, or does continuous relaxation blur exact multi-base syntax into a `diffuse` (`isotropic_cloud` / `structured_low_rank`) residual?
   - **Novelty:** Directly benchmarks a **modern diffusion generative architecture** (architecturally orthogonal to Gosai's CNN-guided optimization in Dataset 1 and Evo 2's autoregression in Dataset 8). By sweeping diffusion sampling hyperparameters (guidance scale, denoising steps) in `C9`/`C3`, Damask can measure exactly *when* and *at what order $r$* higher-order DNA grammar breaks down—a novel statistical diagnostic for generative genomics.

3. **Exact Damask Design**
   - **Primary mode:** `C10` (held-out real DHS enhancers vs. DNA-Diffusion generated sequences per cell type), `C3` (4-cell-type interaction contrast: does the generator's failure mode vary by cell state?), and `C9` (ordered trajectory across classifier-free guidance weights or denoising step counts: e.g., 50 → 200 → 1000 steps).
   - **Strand:** `strand_mode="both"` (unoriented 200-bp DHS windows).
   - **Masks / orders / span:** `orders=(2, 3, 4)`, `max_span=12`, explainer `E3` (and `E4` on spans $\le 8$). Compare `E3` on real-only vs. generated-only corpora as well as joint `C10` extra-coordinate lattice contrasts.
   - **Expected regime / axis:** Under well-tuned sampling, expect `r=2` near `null` (diffusion models match low-order dinucleotides well), transitioning at `r=3,4` to `diffuse` (`isotropic_cloud` from rounding/denoising noise) and/or `focal` deficits in long-span spaced composite motifs and CpG-context depletion (`top_phys_axis` potentially lighting up `SW` or `RY` axes if denoising distorts purine/pyrimidine tracts).
   - **Control / stratification:** `C4` GC stratification within each cell type; strict train/test separation (compare generated sequences ONLY against held-out real DHS test sequences, AND run a real-train vs. real-test `C10` calibration control!).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** DNA-Diffusion was explicitly validated by its authors using FIMO motif distributions and motif-co-occurrence heuristics; standard PWM finders report "motifs match" and fail to detect distributed higher-order degradation across non-motif spaced words or subtle homopolymer/bulge softening.
   - **`lsgkm`:** Can train a discriminator between real and diffused sequences, but provides an opaque black-box score without pinpointing the exact irreducible order $r$, mask span $w$, or whether the discrepancy is a fixable `focal` motif artefact vs. an intrinsic `diffuse` (`isotropic_cloud`) failure of continuous diffusion.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Memorization & duplicate collapse:** Diffusion models trained on 12k sequences/cell-type can memorize training sequences or collapse onto repeated modes at high classifier-free guidance (CFG). **Safeguard:** screen generated sequences for exact/near-exact BLAST or Hamming matches to the training set, deduplicate generated samples before `C10`, and audit `behrens_fisher_flag` across CFG levels.
   - **Strict exclusion compliance:** Although the training corpus derives from ENCODE DHS elements, Damask MUST strictly run unanchored `C10` real-vs-generated grammar audits—**never** position-phased chromatin-accessibility or 10-bp nucleosome-periodicity analyses (excluded due to `weft-phase`).
   - **`r=2` GC caveat & cell-type heterogeneity:** Never pool all 4 cell types into a single unstratified `C10` contrast (hESCT0 vs. K562 GC distributions differ); run per-cell-type `C10` and `C4` GC-stratified contrasts.
   - **Soft-masked genomic repeats in real DHS:** Real DHS training sequences contain endogenous Alu/LINE/simple-repeat fragments that diffusion models often fail to synthesize verbatim (producing blurred pseudo-repeats). Run Damask both raw and `sdust`-masked to separate repeat-copy fidelity from genuine regulatory syntax!

6. **Priority Tier**
   - **Tier 1:** Lightweight open-weights diffusion checkpoint paired with its exact 48k real 200-bp human DHS benchmark enables a fast, reproducible, architecture-specific `C10` Turing test (including guidance-scale `C9` sweeps) directly complementing Dataset 1.


---

#### D4.3 — Brixi et al. (*Nature* 2026 / Arc Institute) Evo 2 & OpenGenome2 Autoregressive Foundation-Model Audit *(with RegLM human-CRE comparator)*

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Brixi, Durrant, Nguyen, Hie, Poli et al. (*bioRxiv* 2025 / *Nature* 2026), *"Genome modeling and design across all domains of life with Evo 2"* (paired with Arc Institute Microviridae phage-design benchmark & OpenGenome2 held-out splits; optional lightweight autoregressive comparator: Lal et al., *Genome Research* 2024, **regLM** human CRE checkpoint only).
   - **Verified Accessions / URLs:**
     - Evo 2 code & generation scripts: `https://github.com/ArcInstitute/evo2`
     - Evo 2 open checkpoints (Apache 2.0): `https://huggingface.co/arcinstitute/evo2_1b_base` (1B params, 8,192-nt context) and `https://huggingface.co/arcinstitute/evo2_7b` (7B params, up to 1M-nt context)
     - Training/held-out reference corpus: `https://huggingface.co/datasets/arcinstitute/opengenome2` (FASTA/JSONL across domains of life)
     - Arc Institute phage-design dataset/supplementary release: Zenodo DOI `10.5281/zenodo.17101843`
     - *(Optional lightweight autoregressive comparator — human CREs only, excluding yeast):* `https://github.com/Genentech/regLM` and Zenodo `https://zenodo.org/records/12668907` (HyenaDNA-based autoregressive human enhancer generator).
   - **Size & Format:** Standard FASTA / JSONL DNA strings. Sampling e.g. 500–2,000 × 2–5 kb sequences from `evo2_1b_base` (1–10 Mbp total, <15 MB FASTA) conditioned on held-out prokaryotic/phage or eukaryotic intergenic prompts from `opengenome2` (explicitly excluding *E. coli* MG1655, *H. influenzae*, *N. meningitidis*, and yeast promoters).

2. **Biological Question & Potential Novelty**
   - Autoregressive long-context genomic language models (`StripedHyena` / `HyenaDNA`) achieve low next-token perplexity and generate plausible ORFs and phage genomes—yet autoregressive sampling (temperature, top-$k$, nucleus $p$) is notorious in NLP for **n-gram degeneration, subtle repetition loops, and drift in long-range spaced-word statistics**. Does Evo 2 preserve **codon-frame spaced periodicity (`span=3,6,9`, `r=3,4`)**, restriction-site avoidance, and non-coding gapped word statistics at true biological calibration, or does sampling temperature induce detectable higher-order drift?
   - **Novelty:** First rigorous, FWER-controlled higher-order lattice audit (`C10`) of a flagship genomic foundation model (`Evo 2`), comparing **autoregressive** generation errors against **diffusion** (Dataset 2) and **discriminative optimization** (Dataset 1) under one unified mathematical framework.

3. **Exact Damask Design**
   - **Primary mode:** `C10` (held-out real genomes/loci from `opengenome2` or natural Microviridae phages vs. Evo 2 prompt-conditioned continuations), plus `C9` across sampling temperatures ($T \in \{0.6, 0.8, 1.0, 1.2\}$) and `E3`/`E4` standalone scans on real vs. generated sequences.
   - **Strand:** `strand_mode="single"` for oriented coding/phage genomes (preserving reading-frame & leading-strand asymmetry!) and `strand_mode="both"` for unoriented eukaryotic intergenic/enhancer slices.
   - **Masks / orders / span:** `orders=(2, 3, 4)`, `max_span=12` (captures 3-nt codon frame lags `0,3,6,9` and spaced regulatory dyads); explainer `E3` and `E4` (Markov order $m=2,3$ on spans $\le 8$).
   - **Expected regime / axis:** At low temperature ($T \le 0.7$), expect `focal` / `multi_motif` excess of repetitive/high-probability k-mers and over-sharpened codon-frame `r=3,4` masks; at $T \approx 1.0$, expect near-`null` low-order statistics (`r=2`) with subtle `diffuse` (`structured_low_rank` or `isotropic_cloud`) decay at long spans ($w \ge 8$) where autoregressive attention/Hyena convolutions lose exact multi-base phase locking.
   - **Control / stratification:** Match prompt clade, GC bin (`C4`), and coding vs. non-coding fraction; exclude prompt prefixes (score only freshly generated continuation tokens!).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Designed for short focal TF motifs, not genome-scale autoregressive fidelity; completely blind to subtle temperature-dependent decay in distributed spaced-word (`r=3,4`) probabilities or over-regularized codon-pair spacing.
   - **`lsgkm`:** Cannot decompose *why* generated DNA differs from real DNA across orders $r=2,3,4$ or isolate whether a failure is a local `focal` repetition loop vs. a `diffuse` global calibration error across all $4^r$ words.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Prompt leakage & clade mismatch:** If Evo 2 is prompted with short prefixes without phylogenetic clade tags, it drifts into a different taxon's GC/codon regime than the held-out real corpus—turning `C10` into a trivial taxonomic/GC contrast (`r=2` `compositional_domain` explosion). Always strip the prompt, match GC/clade via `C4`, and verify `r=2` `sw_all_share` first.
   - **Autoregressive repetition loops & `behrens_fisher_flag`:** Even 1–2% of generated sequences falling into tandem-repeat loops will blow up pooled `G^2` and trigger `behrens_fisher_flag` (extreme inter-sequence variance in generated vs. real sequences). Run `sdust` repeat screening and report both loop-rate and post-`sdust` `C10` statistics!
   - **Compute barrier:** Unlike Dataset 1 (pre-generated) and Dataset 2 (lightweight U-Net), generating fresh sequences from `evo2_1b_base` / `evo2_7b` requires modern GPU VRAM (FP8/BF16 Hopper/Ada GPU or NVIDIA NIM API), unless relying on pre-published phage-design FASTAs (`zenodo.17101843`) or the lighter `regLM` human-CRE checkpoint (`zenodo.12668907`).

6. **Priority Tier**
   - **Tier 2:** High-impact, high-visibility `C10` audit of a flagship autoregressive foundation model, placed in Tier 2 solely because fresh multi-temperature sequence generation requires GPU inference (whereas Datasets 1–2 are immediately runnable/pre-generated).


---

#### D4.4 — Allen et al. (*Nature Biotechnology* 2019) FORECasT CRISPR–Cas9 DSB Repair-Outcome Library

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Allen, Crepaldi, Alsinet, Strong, Kleshchevnikov, De Angeli, Páleníková, Khodak, Kiselev, Kosicki, Bassett, Harding, Galanty, Muñoz-Martínez, Metzakopian, Jackson & Parts (*Nature Biotechnology*, 2019), *"Predicting the mutations generated by repair of Cas9-induced double-strand breaks"* (FORECasT).
   - **Verified Accessions / URLs:**
     - Primary collated dataset on Figshare: `https://doi.org/10.6084/m9.figshare.7312067` (Figshare article `7312067`)
     - Code & parsing scripts: `https://github.com/felicityallen/SelfTarget`
   - **Size & Format:** **41,630** synthetic gRNA–target constructs with **79-bp** target sequence contexts profiled across K562, RPE1, HAP1, mESC, and repair-deficient lines, with full quantitative indel outcome distributions (fraction of +1 templated insertions, microhomology-mediated end joining [MMEJ] deletion fractions by deletion length, frameshift fraction, and outcome Shannon entropy). Tabular/compressed text files (~100s of MB for full per-allele counts; <20 MB for summary sequence + covariate tables).

2. **Biological Question & Potential Novelty**
   - Cas9 double-strand break (DSB) repair splits between non-homologous end joining (NHEJ, producing precise +1 templated insertions governed by the base at position `-4` upstream of PAM) and microhomology-mediated end joining (MMEJ, producing deletions flanked by short direct repeats spanning the cut site). Beyond the obvious `-4` single-base rule and exact contiguous microhomology length, **what higher-order gapped sequence interactions (`r=3,4`, span up to 16–20 bp) across and flanking the cut site govern repair predictability (low Shannon entropy) vs. chaotic deletion spectra?**
   - **Novelty:** MMEJ is physically a **gapped repeat interaction**—two homologous $k$-mers separated by deletion length $d$ across the break! Unanchored spaced-word I-projection (`C5` against MMEJ fraction or repair entropy, plus `C6` across cut-site distance bins) directly tests whether gapped homology pairs `(s_0, s_1, s_2, s_3)` carry irreducible higher-order signal after cancelling lower-order (`r-1`) base/dinucleotide margins, and compares MMEJ-proficient vs. DNA-repair-knockout cell lines via `C3`.

3. **Exact Damask Design**
   - **Primary mode:** `C5` (quantitative per-sequence covariate: MMEJ deletion fraction, +1 insertion fraction, or repair-outcome Shannon entropy across the 41,630 target contexts), complemented by `C1` (top-decile predictable/low-entropy vs. bottom-decile high-entropy targets) and `C6` (within-sequence position bins relative to the Cas9 cut site: upstream `-30..-10`, cut-adjacent `-9..+9`, downstream `+10..+30`).
   - **Strand:** `strand_mode="single"` (Cas9 R-loop, HNH/RuvC cleavage, and PAM orientation are strictly strand-specific on the non-target `5'-spacer-NGG-3'` strand!).
   - **Masks / orders / span:** `orders=(2, 3, 4)`, `max_span=16` (wide span to bridge microhomology repeats spaced 4–14 bp across the break!), explainer `E3`. **Crucial preprocessing:** mask (`N`) the invariant `GG` PAM dinucleotide (positions `+2,+3` relative to spacer end) during unanchored `C5` scans so Damask tests genuine variable sequence grammar rather than constant-PAM cross-terms!
   - **Expected regime / axis:** `multi_motif` or `hybrid` in `C5` for MMEJ fraction: strong `focal` enrichment of symmetric gapped-repeat words `(a,b,...,a,b)` at `r=4` spanning the cut site (microhomology pairs!), contrasted with sharply localized `focal` cut-site signals for +1 insertion (`-4` T/A context).
   - **Control / stratification:** Stratify by local GC content (`C4` / covariate residualization) and total read depth (filter targets with <500 repair reads to prevent noisy entropy estimates).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Strictly require binary foreground/background splits (`C1`, losing continuous `C5` entropy/MMEJ resolution) and cannot discover **variable-gap symmetric repeat grammar** `(XY...XY)` across the cut site because PWM finders search for fixed ungapped consensus words rather than gapped higher-order co-occurrence tensors.
   - **`lsgkm` (`gkmtrain-svr`):** Can regress repair entropy on gapped k-mers, but its kernel mixes PAM-adjacent 1-mer/2-mer effects (like the dominant `-4` base rule) with genuine 3- and 4-base microhomology interactions; it cannot cancel lower-order sub-mask margins to prove which spaced interactions are genuinely irreducible.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Cas9 PAM anchoring vs. unanchored masks (CRITICAL):** Every 79-bp FORECasT sequence has an invariant `NGG` PAM anchored at a fixed coordinate! If left unmasked in an unanchored sliding-window scan, every mask overlapping the fixed `GG` accumulates massive positional aliasing (`GG` paired with the cut-site `-4` nucleotide at exact lag `d=5,6`), inflating `r=3,4` statistics with trivial PAM-anchored 1-mer effects. **Mandatory fix:** either hard-mask the invariant `GG` bases to `N` (exploiting Damask's frozen N-in-gap validity rule!) or run separate anchored `C6` bins (`upstream`, `cut-bridging`, `downstream`) and verify `C5` signal survives PAM masking.
   - **`C6` bin-variance Simpson's paradox:** Because the cut-site bin (`-9..+9`) contains the engineered synthetic gRNA protospacer (constrained by library synthesis/GC rules) while distal flanks contain constant or semi-constant barcode/primer padding, pooling across `C6` bins without cropping constant oligo primers will create massive Simpson's-paradox bin-by-word artefacts. Strip all constant cloning flanks before running `C6`!
   - **Library sub-design mixtures:** FORECasT includes both endogenous human target sites and deliberately engineered synthetic microhomology/homopolymer test targets; separate the unbiased endogenous-target subset from synthetic-design sub-libraries so artificial repeat constructs do not dominate `G^2` or trigger `behrens_fisher_flag`.
   - **Prior literature:** Allen et al. (2019) and Shen et al. (2018, *inDelphi*) already established `-4` T-insertion and exact microhomology rules; Damask's added value is isolating *imperfect/gapped* higher-order (`r=3,4`) repair grammar and testing whether non-microhomology flanks carry `diffuse` or `focal` residual structure after lower-order cancellation.

6. **Priority Tier**
   - **Tier 1:** 41,630 79-bp target contexts with rich continuous outcomes and physically gapped MMEJ microhomology biology make FORECasT the single highest-value genome-editing benchmark for Damask's `C5`, `C6`, and single-strand gapped-word machinery.


---

#### D4.5 — Arbab, Shen, Liu et al. (*Cell* 2020) BE-Hive Base-Editing Efficiency & Bystander Library

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Arbab, Shen, Mok, Wilson, Matuszek, Cassa & Liu (*Cell*, 2020), *"Determinants of Base Editing Outcomes from Target Library Analysis and Machine Learning"* (BE-Hive).
   - **Verified Accessions / URLs:**
     - Figshare efficiency data release: `https://doi.org/10.6084/m9.figshare.10673816` (article `10673816`)
     - Figshare bystander / per-allele genotype release: `https://doi.org/10.6084/m9.figshare.10678097` (article `10678097`)
     - GitHub code & processed model pipelines: `https://github.com/maxwshen/be_predict_efficiency` and `https://github.com/maxwshen/be_predict_bystander`
   - **Size & Format:** **38,538** unique integrated gRNA–target sequence pairs profiled across **11 cytosine and adenine base editors** (CBEs: BE4, BE4-CP, evoAPOBEC1, AID, CDA1, eA3A; ABEs: ABEmax, ABE-CP, etc.) in mESC and HEK293T cells, providing per-target editing efficiency, bystander co-editing distributions, and C-to-G/A transversion purity in CSV/TSV format (~tens to hundreds of MB).

2. **Biological Question & Potential Novelty**
   - Cytosine and adenine deaminases act on the single-stranded displaced R-loop DNA inside the Cas9 complex and show well-known immediate dinucleotide preferences (e.g., `TC` for APOBEC1, `GC`/`RC` for AID). Beyond immediate `r=2` dinucleotide context, **do different deaminase domains exhibit distinct higher-order (`r=3,4`) local and gapped sequence grammars governing processive multi-base bystander co-editing and C-to-G transversion outcomes?**
   - **Novelty:** Enables a **11-class multi-editor comparative contrast (`C3`)** on the *exact same* underlying target library (paired targets across editors!), isolating editor-specific higher-order sequence preferences (`r=3,4`) after exact lower-order (`r=2` dinucleotide motif) cancellation—something never formally decomposed via I-projection.

3. **Exact Damask Design**
   - **Primary mode:** `C5` (continuous editing efficiency or C-to-G transversion purity per target, per editor) and `C3` (multi-class contrast comparing top-editing targets across the 11 base editors—e.g., evoAPOBEC1 vs. AID vs. CDA1 vs. ABEmax—on the identical sequence pool).
   - **Strand:** `strand_mode="single"` (deaminase acts exclusively on the displaced single-stranded non-target DNA strand, `5' -> 3'`).
   - **Masks / orders / span:** `orders=(2, 3, 4)`, `max_span=10`, explainer `E3`. Restrict sliding windows to the variable protospacer + immediate upstream/downstream flanks (crop or `N`-mask the invariant `NGG` PAM!).
   - **Expected regime / axis:** `focal` at `r=2,3` (known deaminase dinucleotide/trinucleotide catalytic pockets), testing whether `r=3,4` gapped masks reveal `focal` bystander-coupling syntax (e.g., spaced `C...C` or `R..C..T` processivity motifs) vs. `null`/`below_min_effect` once `r=2` is projected out.
   - **Control / stratification:** Because every editor is assayed on the same library, comparing editors via `C3` / `C4` (matched target strata) naturally controls for library composition; stratify `C5` by target C/A count within the editing window (positions 4–8) so base-count availability does not trivially confound efficiency!

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Dominated by the overwhelming `r=2` deaminase dinucleotide (`TC`, `AC`, `YC`) and cannot cleanly test whether `r=3` or `r=4` flanking/gapped bases add irreducible information beyond `r=2` margins, nor natively run an 11-way continuous `C3`/`C5` interaction test.
   - **`lsgkm`:** Cannot partition variance into `r=2` catalytic-site dinucleotide effects vs. `r=3,4` higher-order processivity/R-loop-stability interactions, and struggles with short (~20–30 bp) PAM-cropped windows without explicit marginal cancellation.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Extreme PAM & editing-window anchoring (PRIMARY RED FLAG):** Base editing only occurs inside a narrow ~5-nt activity window (positions 4–8 of the 20-nt protospacer, fixed distance from the `NGG` PAM). An unanchored sliding window over a 56–61 bp construct mixes 15–20% informative editing-window positions with 80% unedited flanking positions (diluting `delta_hat`) while risking severe PAM aliasing if `NGG` is not masked. **Mitigation:** crop tightly to the 20-nt protospacer (or `-5..+20` with PAM masked to `N`) and treat this honestly as a harder stress-test for unanchored masks than FORECasT.
   - **Target-base count confounding:** Targets with 3–4 cytosines in the activity window have trivially higher aggregate editing efficiency than targets with 1 cytosine—creating a spurious `r=2,3` `C..C` enrichment in `C5` unless stratified by in-window `C` (or `A`) count!
   - **`C6` bin-variance Simpson's paradox:** Dividing a short 20-nt spacer into `C6` position bins gives tiny bin widths (<10 bp) where mask spans $w \ge 6$ straddle bin boundaries unevenly and variance varies sharply across bins; prefer tightly cropped `C5`/`C3` over `C6` here.
   - **Prior literature:** Arbab et al. (2020) trained deep autoregressive/MLP models (BE-Hive) showing that flanking sequence around the target base strongly predicts C-to-G editing and bystander correlation; Damask must explicitly test whether *gapped* `r >= 3` interactions survive exact `r=2` cancellation.

6. **Priority Tier**
   - **Tier 2:** Large, clean multi-editor library (38,538 targets × 11 editors) with strong `C3`/`C5` potential, rated Tier 2 because tight 5-nt editing-window and PAM anchoring dilutes unanchored sliding-window power compared to FORECasT (Dataset 4).


---

#### D4.6 — Marsico et al. (*NAR* 2019) G4-seq2 12-Species Experimental G-Quadruplex Atlas *(paired with Human `GSE63874` & Endogenous BG4 ChIP-seq `GSE76688`)*

> **[Archivist Audit Note — Exclusion Hygiene]:** Explicitly drop the *E. coli* track from `GSE110582` (*E. coli* MG1655 exclusion). Also note that `GSE110582` includes *P. falciparum* (whose reference genome overlaps local `e5`, though experimental G4-seq2 OQ tracks are completely new): either restrict to the **10 strictly disjoint eukaryotic/protozoan species** or explicitly note the shared reference.

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Marsico, Chambers, Sahakyan, McCauley, Boutell, Antonio & Balasubramanian (*Nucleic Acids Research*, 2019), *"Whole genome experimental maps of DNA G-quadruplexes in multiple species"* (G4-seq2); paired with Chambers et al. (*Nat. Biotechnol.* 2015, human G4-seq) and Hänsel-Hertsch et al. (*Nat. Genet.* 2016, endogenous chromatin BG4 ChIP-seq).
   - **Verified Accessions / URLs:**
     - Multi-species G4-seq2: NCBI GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110582` (`GSE110582_RAW.tar`, ~20.6 GB full tar; individual species `.bed.gz` OQ peak tracks downloadable separately, ~1–30 MB each)
     - Original human G4-seq (>700,000 observed G4s): NCBI GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63874`
     - Endogenous human BG4 ChIP-seq (HaCaT / NHEK): NCBI GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76688`
   - **Size & Format:** Strand-specific Observed G-Quadruplex (OQ) `.bed.gz` coordinates under physiological `K+` and ligand-stabilized `K+ + PDS` conditions across **12 species** (*H. sapiens*, *M. musculus*, *D. rerio*, *D. melanogaster*, *C. elegans*, *A. thaliana*, *S. cerevisiae*, *P. falciparum*, *L. major*, *T. brucei*, *R. sphaeroides*, plus *E. coli* which we **exclude** per exclusion rules). **Major local synergy:** 8 of the reference genomes (`hg38`, `mm9`, `D. rerio`, `D. melanogaster`, `C. elegans`, `A. thaliana`, `S. cerevisiae`, `P. falciparum`) are *already on disk* in Damask's `DEV_DATA_CATALOG.md`!

2. **Biological Question & Potential Novelty**
   - Canonical G4 motifs (`G_{3+}N_{1-7}G_{3+}N_{1-7}G_{3+}N_{1-7}G_{3+}`) explain only part of experimentally observed G4-seq polymerase-stalling loci; many observed G4s have **long loops, bulged G-tracts (`GGNG`), or two-quartet architectures**, while many canonical G-rich sequences fail to fold! After cancelling mononucleotide G-richness, dinucleotide `GG`, and even trinucleotide `GGG` homopolymer density, **what irreducible spaced-word (`r=3,4`, span up to 16–20) loop-nucleotide, bulge-spacing, and flanking-base grammar distinguishes (a) *in vitro* folded OQs (`K+` vs. `PDS`) from G-rich non-folding controls, (b) *in vivo* endogenous BG4 G4s (`GSE76688`) from *in vitro*-only G4s, and (c) conserved vs. lineage-specific G4 grammar across 11 diverse eukaryotes/protozoa (`C8`)?**
   - **Novelty:** Classic G4 predictors (`G4Hunter`, `pqsfinder`, regex) reduce G4 propensity to G-run skewness or hand-tuned loop penalties. Damask's `E3`/`E4` I-projection formally cancels all lower-order G-tract density and tests **pure higher-order loop-base coupling and inter-tract phase grammar** across 11 species (`C8`) and between *in vitro* vs. *in vivo* folding (`C1`/`C3`).

3. **Exact Damask Design**
   - **Primary mode:**
     - `C1` + `C4` (GC- and `GGG`-density-stratified contrast of OQ intervals vs. matched non-OQ genomic intervals),
     - `C3` (`K+`-only physiological OQs vs. `PDS`-only ligand-induced OQs vs. endogenous `BG4` ChIP-seq G4s vs. matched background),
     - `C7` (single-strand asymmetry on oriented OQ tracks—verifying sharp strand specificity of G-tract/loop grammar vs. opposite C-strand!),
     - `C8` (cross-species meta-analysis across 11 non-*E. coli* species spanning 19%–68% GC!).
   - **Strand:** `strand_mode="single"` (G4-seq2 OQ BED files are explicitly strand-resolved into `+` and `-` G-strand hits!).
   - **Masks / orders / span:** `orders=(2, 3, 4)`, `max_span=16` (capturing `G..G..G` spaced quartets, bulge offsets `0,1,3`, and loop-boundary bases flanking G-runs), explainer `E3` (plus `E4` on spans $\le 8$ to absorb Markov-2/3 `GGG` run lengths!).
   - **Expected regime / axis:** Without `GGG`/GC stratification, `r=2` explodes as `compositional_domain` (`SW` / `G`-homopolymer); **after `C4` GC+`GGG` stratification and `E4` Markov run-length absorption**, expect `hybrid` / `multi_motif` at `r=3,4` showing `focal` loop-pyrimidine (`T`/`A` vs. `C` destabilization—since `C` in loops competes via Watson–Crick hairpinning!) and specific inter-tract spacing lags (`w=5..12`) distinguishing `K+` physiological G4s from `PDS`-stabilized long-loop/bulged G4s.
   - **Control / stratification:** Match background sequences strictly on **both GC bin AND `GGG` trinucleotide count** (`C4`), and compare `sdust`-unmasked vs. tandem-repeat-filtered (excluding telomeric `(TTAGGG)_n` and satellite repeats).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Collapse every G4-seq dataset into a single degenerate poly-G PWM (`GGGGGGGGGG`), completely blinding the user to variable loop lengths, bulged `GGNG` spacing, and loop-base (`T`/`A` vs. `C` anti-hairpin) higher-order interactions.
   - **`lsgkm`:** Dominated by raw `GGG`/`GGGG` k-mer weights; cannot analytically project out `GGG` homopolymer density (`E3`/`E4`) to isolate irreducible spaced loop-composition and inter-tract spacing couplings, nor provide cross-species calibrated `C8` meta-analysis.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Severe GC & homopolymer (`GGG`) confounding (CRITICAL):** G4 loci have extreme G-content and long poly-G runs, which create massive autocorrelation at *every* lag $d=1..16$ (`r=2` `compositional_domain`, `sw_all_share` near 1.0, and huge block-variance inflation). **Mandatory safeguards:** (1) stratify `C1` via `C4` on GC *and* `GGG` density (or use `E4` Markov-2/3 null to absorb homopolymer run-length distributions), (2) exclude telomeric `(TTAGGG)_n` / simple satellites via RepeatMasker/`sdust`, and (3) check `delta0_mask` minimum-effect threshold!
   - **G4-seq polymerase-stalling resolution:** G4-seq2 OQ BED intervals are binned in 15–50 bp sliding mismatch windows around polymerase stall sites (slightly offset 3' of the G4 fold on the template strand); extend/center intervals carefully and verify with `C6` that detected grammar sits on the G-quadruplex rather than a sequencing-adapter or stall-offset artefact.
   - **BG4 ChIP-seq chromatin confounding:** Endogenous BG4 peaks (`GSE76688`) strongly enrich in open CpG-island promoters (distinct from *in vitro* G4-seq2); when contrasting BG4 vs. G4-seq2-only loci, stratify by promoter/CpG-island annotation or CpG density so `C1` does not merely rediscover promoter TF motifs (SP1/KLF `GGGCGGG`).
   - **`behrens_fisher_flag`:** Highly repetitive G4 clusters (e.g., rDNA, subtelomeres) cause heavy right-tail block variance; use macro-block jackknife grouped by genomic locus (non-overlapping 50 kb windows, never treating adjacent overlapping OQs as independent!).
   - **Exclusion hygiene:** Explicitly drop the *E. coli* track from `GSE110582` to respect the *E. coli* MG1655 exclusion rule.

6. **Priority Tier**
   - **Tier 1:** 11 non-excluded species (8 already on local disk!), strand-specific physiological vs. ligand-stabilized experimental maps, and direct contrast with endogenous BG4 ChIP-seq make G4-seq2 the premier Non-B DNA showcase for Damask's `E3`/`E4`, `C4`, `C7`, and `C8` machinery.


---

#### D4.7 — Chen et al. (*Molecular Cell* 2017) R-ChIP High-Resolution Strand-Specific Human R-Loop Atlas *(paired with DRIPc-seq `GSE70189`)*

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Chen, Chen, Zhang, Li, Zhou, Shao, Zhang, Qian, Sun, Li, Li & Fu (*Molecular Cell*, 2017), *"R-ChIP Using Inactive RNase H Reveals Dynamic Coupling of R-loops with Transcriptional Pausing at Gene Promoters"*; paired with Sanz et al. (*Molecular Cell*, 2016), strand-specific DRIPc-seq.
   - **Verified Accessions / URLs:**
     - R-ChIP (dRNaseH1 in HEK293T & K562): NCBI GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97072`
     - DRIPc-seq / DRIP-seq (NT2 & K562): NCBI GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70189`
   - **Size & Format:** **12,906** high-confidence R-ChIP peaks (12,521 after WKKD catalytic-control subtraction; ~6,000 stringent replicate-consensus peaks per cell line) in HEK293T and K562, with **median narrow peak width of 199 bp** (broad peaks 318 bp) — dramatically sharper than antibody-based DRIP-seq (~1–2 kb) — plus strand-resolved peak coordinates (narrowPeak / BED + BigWig files, <20 MB for processed peaks; extractable directly against local `hg38.fa.gz`).

2. **Biological Question & Potential Novelty**
   - R-loops are three-stranded RNA:DNA hybrids with a displaced single-stranded G-rich non-template DNA strand; known drivers include coarse GC-skew (`(G-C)/(G+C)`) and proximal G-clusters (`RIZ` initiation zones). Because R-ChIP uses catalytically dead RNase H1 *in vivo* (avoiding S9.6 antibody dsRNA/GC-cross-reactivity artefacts) at ~200-bp resolution, Damask can ask: **beyond bulk GC content and mononucleotide GC-skew, what strand-asymmetric, higher-order gapped sequence motifs (`r=3,4`) govern R-loop nucleation (`RIZ`) vs. elongation (`REZ`) and distinguish genuine *in vivo* RNase H1-bound R-loops from GC-skew-matched transcribed promoters that do not form R-loops?**
   - **Novelty:** R-loops are a textbook **single-stranded (`C7`)** physical structure on double-stranded chromosomes. Testing `C7` (non-template vs. template strand) and `C1`/`C4` (R-ChIP peaks vs. GC- and GC-skew-matched expressed gene promoters) + `C6` (distance from R-ChIP narrow-peak summit) separates **irreducible higher-order RNA:DNA hybrid / G-cluster spacing grammar** from trivial bulk GC-skew (`r=2` `compositional_domain`).

3. **Exact Damask Design**
   - **Primary mode:**
     - `C7` (single-strand asymmetry on oriented R-ChIP peaks aligned to transcription direction: non-template vs. template strand),
     - `C1` + `C4` (R-ChIP peaks vs. expressed promoter/gene-body background matched on **both GC% and GC-skew**),
     - `C6` (within-sequence position bins around the 199-bp R-ChIP narrow-peak summit: `-200..-75`, `-75..+75`, `+75..+200` to separate R-loop initiation zone `RIZ` from flanking promoter/elongation zones),
     - `C3` (dRNaseH1 R-ChIP vs. S9.6 DRIPc-seq `GSE70189` peaks in K562 to directly audit S9.6 antibody-specific sequence bias!).
   - **Strand:** `strand_mode="single"` (oriented to the transcribed/non-template strand; mandatory for R-loop physics!).
   - **Masks / orders / span:** `orders=(2, 3, 4)`, `max_span=12`, explainer `E3` (and `E4` on spans $\le 8$).
   - **Expected regime / axis:** Unstratified `C1` will show huge `r=2` `compositional_domain` (`SW` + `G/C` skew); after `C4` GC+GC-skew matching and `E3`/`E4` lower-order cancellation, expect `hybrid` regime at `r=3,4`: `focal` G-cluster/G4-like spaced tuples on the non-template strand (`C7`-asymmetric) plus `diffuse` (`structured_low_rank`, `RY` purine-pyrimidine tract axis) reflecting thermodynamic RNA:DNA duplex stability (`rG:dC` stacking energy vs. `rC:dG`).
   - **Control / stratification:** Match background strictly to **transcribed promoters/5'-UTRs** (using GENCODE v46 already on local disk!) binned by both GC% and GC-skew (`C4`), and compare HEK293T vs. K562 replicates (`C8` / replication check).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Default to reverse-complement-collapsed double-stranded motif scanning (destroying intrinsic `C7` R-loop strand asymmetry!), and even in single-strand mode they recover generic GC-rich promoter motifs (`SP1`/`EGR1`/`GGGG`) without cancelling bulk GC-skew or separating `focal` G-cluster nucleation from `diffuse` purine-skewed `rG:dC` stacking (`structured_low_rank`).
   - **`lsgkm`:** Cannot perform formal single-strand `C7` symmetry testing with lower-order marginal cancellation, nor decompose summit-centered `C6` transition zones (`RIZ` vs. `REZ`) with calibrated multiplicity control.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Promoter & CpG-island confounding (CRITICAL):** R-ChIP peaks localize heavily to active RNA Pol II promoters and 5' splice junctions. Comparing R-ChIP peaks against random genomic DNA will trivially recover TATA/SP1/CpG-island/5'SS motifs instead of R-loop physics! Background MUST be drawn from **active, non-R-ChIP promoters matched on GC%, GC-skew, and distance to TSS**.
   - **GC-skew vs. `r=2` GC caveat:** Even when GC% (`G+C`) is matched, mismatched GC-skew (`(G-C)/(G+C)`) on `strand="single"` induces spurious `r=2` `G..G` vs. `C..C` imbalance across all lags (`compositional_domain`). Stratify `C4` jointly on GC% AND GC-skew (and verify `r=2` calibration before interpreting `r=3,4`).
   - **`C6` bin-variance Simpson's paradox:** Near TSSs, CpG density and GC-skew peak sharply at the TSS and decay over ~300 bp. When running `C6` across summit distance bins (`-200..+200`), bin-specific composition variance differs markedly between the core peak and flanks—requiring per-bin `E3` marginal fitting and GC-stratified sensitivity checks to avoid Simpson's-paradox bin interactions.
   - **S9.6 bias in paired DRIPc-seq (`GSE70189`):** S9.6 antibody is known to cross-react with dsRNA and AT-rich/AU-rich tracts in some protocols; treat `GSE97072` (dRNaseH1 R-ChIP) as the primary gold standard and use `GSE70189` specifically as a `C3` assay-bias comparator!

6. **Priority Tier**
   - **Tier 1:** High-resolution (~199 bp), antibody-bias-free, strand-specific human R-loops (`12.9k` peaks, directly extractable from local `hg38.fa.gz` + `gencode.v46`) provide the strongest real-genome showcase for Damask's single-strand `C7`, `C6`, and `C4` GC-skew-stratified contrasts.


---

#### D4.8 — Peña Martínez et al. (*EMBO Journal* 2024) Genome-Wide Human i-Motif DIP-seq Atlas

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Peña Martínez, Zeraati, Rouet, Mazigi, Henry, Gloss, Kretzmann, Evans, Ruggiero, Zanin, Richter, Smith, Dinger, Kummerfeld & Christ (*The EMBO Journal*, 2024), *"Human genomic DNA is widely interspersed with i-motif structures"* (iMab antibody DNA immunoprecipitation sequencing, DIP-seq).
   - **Verified Accessions / URLs:**
     - Primary DIP-seq dataset: NCBI GEO `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248445` (companion MCF7 RNA-seq: `GSE248441`)
     - Processed source data / BioStudies archive: `https://www.ebi.ac.uk/biostudies/studies/S-SCDT-10_1038-S44318-024-00210-5`
   - **Size & Format:** **53,153** high-confidence consensus human i-motif regions shared across three cell lines (individual cell lines: 96,086 peaks in MCF7; 86,826 in HEK293T; 73,320 in U2OS). Processed genomic peak intervals (BED / supplementary tables mapped to `hg19`—liftover cleanly to local `hg38.fa.gz`, <15 MB for processed BEDs).

2. **Biological Question & Potential Novelty**
   - i-Motifs are cytosine-rich four-stranded intercalated (`C:C+`) DNA secondary structures that form on the **complementary strand** opposite G-quadruplexes, yet biophysical studies show that i-motifs and G4s often fold **mutually exclusively** and favor subtly different loop lengths (i-motifs tolerate longer first/third loops and T/A-rich cap interactions, whereas G4s favor shorter loops). Using the first 53k-peak human genome-wide i-motif atlas (`GSE248445`), **what higher-order C-tract spacing, loop-nucleotide coupling (`r=3,4`), and flanking sequence grammar distinguish experimentally folded i-motifs from (a) C-rich non-folding genomic DNA, and (b) experimentally folded G-quadruplexes (`GSE110582` / `GSE76688`, flipped to their C-rich strand)?**
   - **Novelty:** Directly pairing `GSE248445` (2024 i-motifs) with `GSE76688`/`GSE110582` (G4s, Dataset 6) in a **cross-structure `C3` / `C1` contrast** (with G4s reverse-complemented onto the C-strand so 1-mer/2-mer/3-mer `C`-tract density is nearly matched!) is a genuinely novel biophysical test: any surviving `r=3,4` Damask residual isolates *true structural grammar differences* between intercalated `C:C+` i-motif folding and Hoogsteen G-quartet folding!

3. **Exact Damask Design**
   - **Primary mode:**
     - `C1` + `C4` (53,153 consensus i-motif peaks vs. GC- and `CCC`-density-matched genomic controls),
     - `C1` / `C3` **cross-structure symmetry-breaking contrast:** i-motif DIP-seq peaks (`GSE248445`, oriented to C-rich strand) vs. endogenous BG4 G4 ChIP-seq peaks (`GSE76688`, reverse-complemented to their C-rich strand!) and G4-seq2 OQs (`GSE110582`),
     - `C3` across cell lines (MCF7 vs. HEK293T vs. U2OS cell-type-specific vs. constitutive i-motifs).
   - **Strand:** `strand_mode="both"` for unoriented DIP-seq peaks (and `strand_mode="single"` after orienting peaks to the C-rich strand via local C-vs-G dominance, noting the orientation-selection caveat below!).
   - **Masks / orders / span:** `orders=(2, 3, 4)`, `max_span=16`, explainer `E3` (and `E4` on spans $\le 8$ to absorb poly-C run lengths).
   - **Expected regime / axis:** In i-motif vs. random DNA, `r=2` explodes as `compositional_domain` (poly-C/poly-G runs); in the **C-strand-matched i-motif vs. reverse-complemented G4 contrast**, expect `r=2` near `null` / `below_min_effect`, isolating `focal` / `multi_motif` differences at `r=3,4` in loop-base identity (`T`-cap / `AA`/`TT` loop couplings vs. `G` loop avoidance) and longer inter-tract span lags ($w = 8\text{–}16$).
   - **Control / stratification:** Match background on GC% AND `CCC` trinucleotide frequency (`C4`); lift over `hg19` peaks strictly via UCSC `liftOver` (dropping unmapped/split intervals) and filter RepeatMasker simple C/G-rich satellites.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - **`STREME` / `HOMER`:** Collapse i-motif peaks into a trivial poly-C homopolymer PWM (`CCCCCCCC`), completely failing to distinguish i-motif loop/spacing grammar from reverse-complemented G4 sequences or generic C-rich low-complexity regions.
   - **`lsgkm`:** Cannot formally project out `r=1,2` C-run statistics (`E3`/`E4`) to prove that loop-spacing or loop-base coupling at `r=3,4` differentiates i-motifs from G4s beyond simple C-run length differences.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **GC & poly-C homopolymer confounding:** Identical in severity to G4-seq2—poly-C runs induce massive `r=2` `compositional_domain` (`SW` axis) and autocorrelation across all lags; `C4` stratification on GC + `CCC` count and `E4` Markov run-length absorption are mandatory.
   - **Peak width & strand-orientation selection bias:** Unlike strand-specific G4-seq2 (`GSE110582`), iMab DIP-seq peaks are double-stranded immunoprecipitation intervals (~200–400 bp) without native strand tags. If you orient every peak by picking whichever strand has more `C`s, you *induce* artificial C-skew selection bias—so any `strand="single"` comparison MUST apply the exact same C-dominance orientation rule identically to both foreground (i-motifs) and control (background / reverse-complemented G4s)!
   - **Antibody specificity & pH sensitivity:** iMab DIP-seq is performed on purified/fixed genomic DNA under slightly acidic/specific buffer conditions (and recent methodological debates note potential iMab cross-reactivity with non-canonical C-rich single-stranded regions or open-chromatin bias in CUT&Tag); verify whether `C1` signals replicate across both constitutive (53k shared) and cell-type-specific peaks, and audit `behrens_fisher_flag` against repeat-cluster overdispersion.
   - **Genome build mismatch (`hg19` vs. `hg38`):** `GSE248445` processed coordinates were originally published on `hg19`, whereas Damask's local reference is `hg38.fa.gz`; require deterministic `liftOver` and verify zero liftover-induced coordinate shifts.

6. **Priority Tier**
   - **Tier 2:** Brand-new (2024) 53k-peak human structural atlas enabling a unique cross-structure symmetry-breaking contrast against G4s (Dataset 6), rated Tier 2 (behind G4-seq2 and R-ChIP) because unstranded DIP-seq peaks and `hg19` coordinates add preprocessing caveats.


---

### 4.5 Category 5: Wildcard Cross-Disciplinary Corpora (8 Datasets: `D5.1`–`D5.8`)

*Compiled verbatim from `scout-wildcard` (`#66`, `scratch/dataset_discovery/cat5_wildcard.md`).*

#### D5.1 — ETH Zurich `dt4dds` Synthetic DNA Data Storage — Synthesis, PCR & 70 °C Accelerated Thermal Aging

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** *A digital twin for DNA data storage based on comprehensive quantification of errors and biases* (Gimpel, Stark, Heckel & Grass, *Nature Communications* 2023; `dt4dds`), with optional companion benchmarking archives from Erlich & Zielinski *DNA Fountain* (2017) and Bar-Lev et al.
   - **Verified Accession / URL:**
     - Primary experimental sequencing reads (100% open): ENA **`PRJEB65931`** (`https://www.ebi.ac.uk/ena/browser/view/PRJEB65931`)
     - Companion digital-twin code & metadata: GitHub `https://github.com/fml-ethz/dt4dds`, Zenodo DOI `https://doi.org/10.5281/zenodo.12666365` (and `10.5281/zenodo.8329037`)
     - Optional larger cross-check pool (DNA Fountain, 72,000 oligos): ENA **`PRJEB19305`** & **`PRJEB19307`**; consolidated multi-study binned archive on Zenodo `https://doi.org/10.5281/zenodo.14296588` (700.1 GB full archive — download individual sub-archives, not all 700 GB).
   - **Size & Format:** Paired-end Illumina `.fastq.gz` across synthesis, PCR-cycle, and 70 °C accelerated-aging timepoints (up to 7 days, simulating >1,000 years at 10 °C), derived from synthetic pools of **12,000–12,472 unique designed oligonucleotides**, length **143–157 bp** (108 bp unique encoded payload flanked by constant PCR primers), including both unconstrained **`GCall`** and **GC-locked (`GCfix`)** oligo pools.

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Every biological genome is entangled with 3.5 billion years of evolution, codon bias, repeats, and chromatin. Synthetic DNA data storage is a **100% abiotic, zero-evolution physical-chemistry channel** where arbitrary digital payloads are written to DNA, amplified by PCR, and chemically degraded by heat (70 °C aging). Testing `GCfix` oligos asks a pure molecular-physics question: *Do phosphoramidite synthesis deletions, PCR dropout, and hydrolytic thermal decay (1,000-year simulated aging) exhibit irreducible higher-order gapped sequence epistasis or diffuse self-hybridization (`WC_pair`/`WC_stack` hairpin trapping) beyond mononucleotide/dinucleotide/homopolymer composition?* Finding a reproducible higher-order abiotic failure grammar in a GC-locked DNA storage pool bridges statistics, molecular biophysics, and coding theory — and gives Damask a breathtaking cross-disciplinary showcase outside biology altogether.

3. **Exact Damask Design**
   - **Preprocessing:** Trim constant 5' and 3' primer adapters to isolate the **108 bp unique payload** per oligo. Map reads back to the 12,000 ground-truth reference oligos to compute (i) per-oligo recovery count / dropout rate across PCR cycles and aging days, and (ii) per-oligo error rate (deletions, `C→T`/`G→A` thermal deamination).
   - **Primary Modes:**
     - **`C5` (`scan_trend`, `strand_mode="single"` on synthesized sense oligo):** Continuous covariate $y_j$ = log-dropout ratio (Day 7 aged vs Day 0 input, or late vs early PCR cycle) across the 12,000 independent designed oligos.
     - **`C1` (`scan_contrast`, `strand_mode="single"`, `max_t` with `n_perm=1000`):** Bottom-decile dropped-out / high-deletion oligos (`fg`) vs top-decile surviving / low-error oligos (`bg`) within `GCfix` (already GC-locked!) and `GCall` (with 8-bin GC stratification).
     - **`C9` (`scan_trend`, `strand_mode="single"`):** Ordered thermal-aging timepoints (Day 0 → Day 1 → … → Day 7) on deduplicated surviving sequences (or oligo abundance weights).
   - **Masks / Orders / Span:** `orders=(2, 3, 4)`, `max_span=10` (plus targeted `r=4` `(0,1,d,d+1)` for `WC_stack` self-hairpin checks); split-sample confirmation (6,000 oligos discover / 6,000 held-out confirm).
   - **Expected Regime / Axis:** **Diffuse** (`WC_pair`/`WC_stack` intramolecular hairpin trapping reducing PCR/sequencing efficiency, or `SW_all`/`RY_all` local thermodynamic stacking) vs **Focal** (specific synthesis-coupled deletion motifs or error-prone polymerase arrest words).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - `STREME` and `HOMER` hunt for a handful of over-represented contiguous motifs; abiotic PCR dropout and thermal hydrolysis are driven either by **diffuse intramolecular Watson–Crick stem stability** (every hairpin has a different stem sequence!) or subtle higher-order context effects beyond homopolymer/GC run rules.
   - `lsgkm` can predict oligo dropout (black-box AUC), but cannot decompose *whether* signal is Rung-1/2 composition/homopolymer leakage versus irreducible Rung-3 higher-order epistasis, nor separate diffuse `WC_stack` secondary-structure failure from focal motif poisons.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Fixed primer adapters (easy-miss red flag):** Exactly like Vaishnav MPRA in `CS2`, failing to strip the constant ~20 bp 5'/3' primers will let primer-derived k-mers dominate every mask.
   - **Clone-size / PCR duplicate inflation:** Raw FASTQ reads cannot be treated as independent sequences (`behrens_fisher_flag` will explode); the **exchangeable statistical unit MUST be the 12,000 designed parent oligos** (for `C5`/`C1` dropout/error-rate analysis), or unique error-bearing windows collapsed per oligo.
   - **Homopolymer / synthesis-array position confounders:** Electrode-array synthesis creates a known 3'-to-5' positional deletion gradient along the 149-bp strand (`C6` within-oligo bins can actually *test* this explicitly, but watch `C6` bin-variance Simpson's paradox if one end has much higher error variance).
   - **Sample size for `r=4`:** 12,000 oligos × ~100 windows ≈ $1.2 \times 10^6$ windows total (~$1.2 \times 10^5$ per decile in `C1`, so ~470 expected counts per $4^4$ cell — plenty for `r=2, 3, 4`, too sparse for `r=5` inside a decile contrast!).
   - **`r=2` GC caveat:** Even in `GCfix`, verify local sliding-window GC variance (an oligo with 50% global GC can have a 75% GC 5' half and 25% GC 3' half!); include `auto_gc_strata=True` and within-sequence GC variance checks.

6. **Priority Tier**
   - **Tier 1** — A 100% open, zero-evolution, GC-locked (`GCfix`) physical-chemistry time-course (`C5`/`C9`/`C1`) with exact ground-truth sequences that turns Damask into a universal sequence-physics instrument beyond biology.

---

#### D5.2 — PCAWG ICGC Open-Access Pan-Cancer Somatic Mutations — APOBEC3A DNA Hairpins & Beyond-Trinucleotide Mutational Grammar

> **[Archivist Audit Note — Local Path & Corduroy Guardrail]:** Sibling project `/home/oliver/code/WEFT/data/pcawg` exists locally outside Damask's `CS1`–`CS5` starter pack; for reproducible open-tier Damask runs, fetch `final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` directly from `s3://icgc25k-open`. On UV melanoma (`SBS7`), strictly stay at `max_span <= 12` local flanking grammar with zero nucleosome-dyad `C6` bins or 10.3-bp phasing (`../weft-phase` exclusion).

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Pan-Cancer Analysis of Whole Genomes (PCAWG) ICGC Open-Access Consensus Somatic SNV/MNV/Indel Callset (`final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`), paired with the APOBEC3A mesoscale hairpin analysis framework (Buisson, Langenbucher et al., *Science* 2019).
   - **Verified Accession / URL:**
     - **Direct anonymous S3 download (100% open, no credentials):** Endpoint `https://object.genomeinformatics.org`, bucket `s3://icgc25k-open/PCAWG/consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` (`aws s3 cp ... --endpoint-url https://object.genomeinformatics.org --no-sign-request`)
     - **Synapse mirror:** `syn7364923` (consensus SNV/indel release); PCAWG-7 signature matrices at `syn11726616`; UCSC Xena hub `https://pcawg.xenahubs.net`
     - **APOBEC3A hairpin reference code:** `https://github.com/alangenb/apobec` and `https://github.com/alangenb/ApoHP` (PMC6731024).
   - **Size & Format:** Compressed tab-delimited MAF (`.maf.gz`, a few hundred MB compressed; tens of millions of somatic WGS SNVs across ~1,800+ open-tier ICGC donors on `GRCh37`/`hg19`, lifting cleanly to `hg38` or extracting directly from `hg19`).

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Cancer mutational signature catalogues (COSMIC SBS96 trinucleotide / SBS1536 pentanucleotide) are locked to **contiguous** 3–5 nt flanks. Yet Buisson et al. (*Science* 2019) proved that **APOBEC3A** hypermutates cytosines inside **transient single-stranded DNA stem-loop hairpins** (3–4 nt loops flanked by variable-sequence 3–6 bp Watson–Crick stems!). Using Damask on 31–51 bp reference windows centered on APOBEC-rich (`SBS2`/`SBS13`) `TCW` somatic mutations (single-strand oriented to the mutated C) vs matched unmutated genomic `TCW` controls lets Damask's **`WC_pair` ($r=2$) and `WC_stack` ($r=4$) relational-sector decomposition** rediscover DNA-hairpin mutagenesis *de novo without any folding algorithm* — while cleanly separating focal contiguous `YTCA` preference from diffuse variable-stem hairpin complementarity, and scanning **UV melanoma (`SBS7`)** and **Pol-$\epsilon$ (`SBS10`)** for unknown higher-order gapped mutational contexts!

3. **Exact Damask Design**
   - **Window Construction:** Filter open-tier ICGC donors with high SBS2/13 (bladder, breast, cervical, head-and-neck, lung) for `C→T`/`C→G` mutations at `TCW` (`TCA`/`TCT`), orient every window single-stranded (`strand_mode="single"`) so the mutated base is `C` at center, and extract **31 bp windows** (tight enough that a 10–14 bp hairpin occupies most sliding windows, well above `<15 bp`). Build `bg` from same-chromosome, same-trinucleotide (`TCW`), GC-matched unmutated genomic loci (excluding RepeatMasker simple repeats and coding exons if testing non-coding passenger neutrality).
   - **Primary Modes:**
     - **`C1` / `C4` (`scan_contrast`, `strand_mode="single"`, GC + chromosome-arm stratified, `max_t`):** Mutated `TCW` windows (`fg`) vs matched unmutated `TCW` windows (`bg`) on `orders=(2, 3, 4)`, `max_span=12` — specifically monitoring `r=2` `(0,d)` (`WC_pair`) and `r=4` `(0,1,d,d+1)` (`WC_stack`) across lags `d=4..10`!
     - **`C5` (`scan_trend`):** Continuous mutation recurrence count across donors (passenger hotspot recurrence `1` vs `2` vs `>=3` donors at the exact `TCW` site) to test whether `WC_stack` scales monotonically with mesoscale mutability!
     - **`C3` (pairwise `C1` + Bonferroni):** APOBEC3A-dominant (`YTCA`) vs APOBEC3B-dominant (`RTCA`) vs UV melanoma (`SBS7`) somatic mutation windows to contrast focal vs diffuse regimes across cancer mutagens.
   - **Expected Regime / Axis:** **Hybrid / Diffuse `WC_pair` + `WC_stack`** on APOBEC3A windows (peeling focal `YTCA`/`TCW` first, leaving diffuse Watson–Crick stem-loop residual!).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - Standard cancer signature tools (SigProfiler / COSMIC SBS96 & SBS1536) only count contiguous 3-mers/5-mers and are **mathematically blind** to gapped inverted-repeat stems separated by variable 3–6 nt loops.
   - `STREME` and `HOMER` fail on DNA hairpins because every individual hairpin uses a **different stem sequence** (`GCAT...ATGC` vs `CGTA...TACG`), leaving zero consensus PWM — only the *relational* Watson–Crick pairing constraint is shared!
   - `lsgkm` can classify mutated vs unmutated windows via gapped k-mers, but cannot tell a cancer biologist *whether* the gain comes from GC/trinucleotide mismatch (Rung 1/2), focal extended motifs, or diffuse `WC_stack` stem-loop geometry.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Controlled-access boundary (CRITICAL):** Only the **ICGC open-tier file** (`final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` via `icgc25k-open`) is freely downloadable without credentials; TCGA-derived PCAWG donors require dbGaP `phs000178` / EGA access. Confirm donor counts in the open ICGC file (~1,800 donors) before locking sample-size expectations.
   - **Unanchored sliding-window dilution:** Because Damask scans unanchored windows across each 31 bp slice, a site-anchored `TCW` mutation at position 15 is diluted across ~20 window starts. Mitigation: keep windows compact (`25–35 bp`), match `bg` to exact center `TCW` (so the shared central `TCW` cancels cleanly at Rung 1–3!), and use `C6` (3 bins: left flank, center hairpin core, right flank) to confirm localization.
   - **Kataegis & clonal clustering (`behrens_fisher_flag`):** Localized hypermutation storms (kataegis) place multiple SNVs within 100 bp, creating overlapping windows and severe dispersion heterogeneity; MUST collapse/deduplicate windows within 100 bp (or test isolated vs clustered kataegis separately!) and split train/confirm by **chromosome** (odd vs even chr).
   - **Strict `../weft-phase` exclusion:** When analyzing UV melanoma (`SBS7`), stay strictly at `max_span <= 12` on local flanking grammar and **NEVER** run nucleosome-dyad `C6` bins or 10.3 bp rotational periodicity analyses.
   - **Reference genome version:** PCAWG MAF coordinates are **`hg19`/`GRCh37`** (not `hg38`, which is what sits locally at `/home/oliver/data/weft_shared/hg38.fa.gz`); either lift over to `hg38` or fetch `hg19.fa.gz`.

6. **Priority Tier**
   - **Tier 1** — High-impact oncology showcase where Damask's built-in `WC_pair`/`WC_stack` relational-sector decomposition can discover non-canonical **DNA** stem-loop mutagenesis *de novo* in truly open pan-cancer WGS data.

---

#### D5.3 — Oxford Nanopore R10.4.1 (5 kHz) Dual-Reader-Head Basecall-Error Context Corpus

> **[Archivist Audit Note]:** The ZymoBIOMICS microbial community includes an *E. coli* strain alongside 7 other bacteria and 2 yeasts; filter out *E. coli* reads if strict organism-level separation from local *E. coli* MG1655 is preferred (leaving 7 bacteria + 2 yeasts across ~32%–66% GC).

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Kirkegaard 2023 ONT R10.4.1 (5 kHz, E8.2.1) ZymoBIOMICS Microbial Community Basecalling Benchmark (`PRJEB65462`), paired optionally with ONT Open Data GIAB HG002 LSK114 (`s3://ont-open-data` / `gtgseq`).
   - **Verified Accession / URL:**
     - **Primary haploid microbial benchmark (100% open):** ENA **`PRJEB65462`** (`https://www.ebi.ac.uk/ena/browser/view/PRJEB65462`), specific basecalled FASTQ runs **`ERR11901474`** (Dorado SUP simplex) and **`ERR11901475`** (Dorado SUP duplex); raw POD5 archive at ENA **`PRJEB64570`**; benchmark scripts at `https://github.com/Kirk3gaard/2023-basecalling-benchmarks`.
     - **Optional human R10.4.1 companion:** AWS Open Data `s3://ont-open-data` (`aws s3 ls --no-sign-request s3://ont-open-data/`) and `https://gtgseq.s3.amazonaws.com/index.html#ont-r10-5khz-dna/NA24385_e821/` (GIAB HG002 Dorado `dna_r10.4.1_e8.2_400bps_sup` `.fastq.gz`).
   - **Size & Format:** Compressed `.fastq.gz` long reads (several GB per run; subsample 50k–200k aligned reads cleanly for rapid scans) + closed ZymoBIOMICS reference genomes (8 bacteria + 2 yeasts spanning ~32%–66% GC).

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Unlike legacy R9.4.1 pores (single constriction), **ONT R10.4.1 uses a CsgG/CsgF nanopore with a physical DUAL READER HEAD** whose two sensing constrictions interrogate two separate segments of the translocating DNA strand spaced **~3–5 nt apart simultaneously**. Existing basecaller error diagnostics tabulate homopolymer lengths or contiguous 5-mers — completely missing **gapped higher-order epistatic interactions between the two reader heads** (e.g. masks `{0, 1, 4, 5}`, `{0, 1, 5, 6}`, `{0, 4}`, `{0, 5}`!). Even better, comparing **forward-strand vs reverse-strand errors (`C7`)** exploits the physical 5'→3' asymmetry of DNA threading through the pore, and contrasting **simplex (`ERR11901474`) vs duplex (`ERR11901475`) residual errors (`C1`/`C3`)** reveals which gapped pore-context failures survive even bidirectional duplex consensus!

3. **Exact Damask Design**
   - **Window Construction:** Align `ERR11901474` (simplex) and `ERR11901475` (duplex) reads with `minimap2` to the ZymoBIOMICS reference genomes. Extract **31 bp reference-sequence windows** (single-strand oriented in the **5'→3' direction of pore translocation!**) around every basecall error site (separated by error type: substitution, deletion, insertion) as `fg`, and match 1:1 to error-free reference windows from the **same species, strand, and local GC bin** as `bg`. Deduplicate/downsample by genomic coordinate (at most 1–2 reads per locus) so coverage depth does not collapse effective sample size.
   - **Primary Modes:**
     - **`C1` / `C4` (`scan_contrast`, `strand_mode="single"`, species + GC stratified, `max_t`):** Error-bearing pore windows (`fg`) vs error-free windows (`bg`) across `orders=(2, 3, 4)`, `max_span=12` — directly mapping the **interaction-vs-lag profile across the dual-reader-head spacing (lags 3–7 nt)**!
     - **`C7` (`scan_within_sequence` / paired strand contrast):** Forward-mapped vs reverse-mapped error contexts on identical reference loci — directly isolating **strand-asymmetric pore translocation physics** (e.g., entering a homopolymer or methylated site 5'→3' vs 3'→5').
     - **`C3` (pairwise `C1`):** Simplex errors vs Duplex residual errors vs Clean reference.
   - **Expected Regime / Axis:** **Hybrid** (focal modified-base / RM-site motifs if native DNA is unmasked + **gapped dual-reader-head interactions at `span=5..9`** + homopolymer-boundary `ID_pair` / `SW_all` diffuse effects).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - `STREME` and `HOMER` search for contiguous sequence motifs and will immediately saturate on trivial poly-A/poly-T homopolymers or native bacterial methylation motifs (`GATC`, `CCWGG`), burying subtle gapped two-constriction interactions underneath Rung-1/2 marginal composition.
   - `lsgkm` cannot separate a contiguous 5-mer homopolymer effect from an **irreducible gapped interaction** between reader head 1 (`pos 0..1`) and reader head 2 (`pos 4..5`), nor produce a calibrated per-mask lag curve pinpointing the physical spacing of the two pore constrictions.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Native DNA methylation confounding (HUGE — must handle explicitly!):** Native bacterial DNA in ZymoBIOMICS carries species-specific Dam/Dcm/RM methylation (`m6A`, `m4C`, `5mC`), which is a **major driver of ONT basecall errors**! This is a fantastic positive control on raw reads (Damask should peel methylated RM motifs cleanly), *but* if claiming pure unmodified dual-reader-head pore physics, you MUST either (a) peel/mask known RM motifs & compare across species with different methylomes, or (b) run on a PCR-amplified (unmethylated) R10.4.1 subset.
   - **Reference-strain divergence:** Any single genuine SNP between the ZymoBIOMICS stock strain and the downloaded reference genome will look like a 100%-penetrant "basecalling error" across all reads! **Mandatory filter:** exclude any genomic site with error allele frequency $>50\%$ across both strands (true strain variant, not basecall error); if using human HG002 (`s3://ont-open-data`), restrict strictly to GIAB high-confidence homozygous-reference intervals.
   - **Homopolymer dispersion (`behrens_fisher_flag`):** Error windows are heavily enriched in homopolymers/tandem repeats relative to clean windows, creating unequal within-window autocorrelation across classes — monitor `behrens_fisher_flag` and stratify or mask homopolymers $\ge 5$ bp as a sensitivity run.
   - **Coverage duplication:** Never pool 50 reads over the same locus as 50 independent sequences; collapse to **unique genomic error loci** (or use `C5` continuous per-locus error rate across unique reference windows!).

6. **Priority Tier**
   - **Tier 1** — Wildly creative biophysical/engineering application with direct physical-mechanism interpretability (testing the R10.4.1 dual-reader-head spacing via Damask's gapped-mask lattice!) on 100% open haploid data.

---

#### D5.4 — Adaptive Immunity Out-of-Frame Human B-Cell Receptor (BCR) Somatic Hypermutation Parent–Child Pairs

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** *B cell receptor parent-child pairs for studying somatic hypermutation* (Matsen Lab, *Thrifty wide-context models of B cell receptor somatic hypermutation*, *eLife* 2024; aggregating out-of-frame human IgH sequences from Briney et al. / Spisak et al. `shmoof`, Tang et al. `tangshm`, plus synonymous-filtered productive repertoires from Wyatt et al. and Rodriguez et al.).
   - **Verified Accession / URL:**
     - **Dryad Digital Repository (100% open, direct archive `for_dryad.v2.zip`):** DOI **`https://doi.org/10.5061/dryad.np5hqc044`**
     - Companion pipeline & schema: GitHub (`thrifty-experiments-1` referenced in the Dryad metadata).
   - **Size & Format:** Compressed CSV tables (`.csv.gz`, tens of MB) of aligned **parent → child nucleotide sequence pairs** (~300–400 bp IgH V-region sequences). Key files:
     - `shmoof_pcp_2023-11-30_MASKED.csv.gz` & `shmoof_pcp_2023-11-30_notbig_NI_noN.csv.gz` (**~49,016 out-of-frame human IgH PCPs** across 6 donor pools: 22,424 + 13,186 + 4,686 + 3,067 + 3,028 + 2,625)
     - `tang-deepshm-oof_pcp_2024-04-09_MASKED_NI.csv.gz` (independent out-of-frame cohort)
     - `wyatt-10x-1p5m_fs-all_pcp_2024-04-29_NI_noN_no-naive.csv.gz` & `rodriguez-airr-seq-race-prod_pcp_2024-04-01_MASKED_NI_noN_no-naive.csv.gz` (productive memory/antigen-selected IgH PCPs).

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Activation-induced cytidine deaminase (**AID**) and error-prone Pol-$\eta$ drive somatic hypermutation (SHM) in germinal-center B cells. Out-of-frame (unproductive) IgH transcripts cannot encode functional antibodies and therefore evolve **free of antigen selection**, isolating the pure biochemical targeting grammar of AID/Pol-$\eta$. For over a decade, immunology has modeled SHM via contiguous 5-mers (`S5F`, canonical `WRCY`/`RGYW` and `WA`/`TW` motifs) or opaque deep CNNs (`DeepSHM`/`Thrifty`). Damask can answer three razor-sharp open questions: (1) *Beyond contiguous 5-mers, is there irreducible gapped higher-order epistasis (`span 6–12`) or diffuse ssDNA hairpin protection (`WC_pair`/`WC_stack`) during transcription-coupled AID deamination?* (2) *What is the exact Rung-3 strand asymmetry (`C7`) between top and bottom strands across out-of-frame V-regions?* (3) *By contrasting **unproductive (`shmoof`/`tangshm`) vs productive (`wyatt`/`rodriguez`)** IgH repertoires (`C1`), what higher-order nucleotide grammar is sculpted purely by **antigen selection** rather than mutational bias?*

3. **Exact Damask Design**
   - **Primary Modes:**
     - **`C1` / `C4` (`scan_contrast`, `strand_mode="single"`, V-gene-family + donor + GC stratified, `max_t`):** Extract 31–41 bp parent-sequence windows centered on observed point mutations (`fg`) vs unmutated sites on the exact same parent V-regions (`bg`) in out-of-frame `shmoof` (discover) with cross-cohort replication on `tangshm` (confirm)!
     - **`C7` (`scan_within_sequence`, `strand_mode="single"`):** Sense vs antisense strand contrast across whole out-of-frame child IgH sequences (testing transcribed-strand AID/Pol-$\eta$ asymmetry beyond single-base A/T & C/G skew!).
     - **`C1` (Selection Contrast):** Out-of-frame (`shmoof`) vs productive non-naive (`wyatt`/`rodriguez`) IgH sequences, matched by germline V-gene family, to isolate antigen-selection residual structure.
   - **Masks / Orders / Span:** `orders=(2, 3, 4)`, `max_span=10`, plus `WC_pair`/`WC_stack` relational checks; **strict donor- and V-gene-cluster split-sample confirmation** (train on Donors 51/59/88, confirm on Donor 13/97 and independent `tangshm`).
   - **Expected Regime / Axis:** **Hybrid** — strong focal `WRCY`/`RGYW`/`WA` hotspots peeled cleanly at `r=3,4`, testing whether residual wide-context signal seen by `Thrifty` CNNs is **diffuse local DNA-shape/stem-loop (`WC_stack`/`SW_all`)** or **focal gapped motifs**.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - `S5F` (the immunology field standard) is restricted to contiguous 5-mers and cannot see gapped interactions at `span=6..12`; conversely, `Thrifty`/`DeepSHM` neural networks achieve better likelihood on wide contexts (up to 15–21 bp) but are **black boxes** that cannot tell you whether the wide-context gain is lower-order regional composition/V-gene memorization (Rung 1/2), focal spaced motifs, or diffuse secondary structure.
   - `STREME`/`HOMER` are instantly swamped by germline V-gene homology and canonical `AGCT`/`WRCY` hotspots, lacking both Rung-3 lower-order cancellation and peel-and-decompose diagnostics.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Germline V-gene homology & clonal correlation (CRITICAL RED FLAG):** All human IgH sequences are templated on only ~40–50 functional germline `IGHV` genes sharing 70–95% sequence identity! Pooling 49,000 PCPs naively treats identical germline scaffolds as independent sequences, causing **massive jackknife/permutation anti-conservatism and `behrens_fisher_flag`**. Mitigation is mandatory: (i) deduplicate to **one representative PCP per clonal family** (or per unique germline V-gene × mutation site), (ii) stratify strictly by `IGHV` gene family (`corpus.strata`), and (iii) split discovery vs confirmation across **disjoint donors AND disjoint `IGHV` gene families** (or `shmoof` → `tangshm`).
   - **Masked `N` regions:** The `MASKED` files mask CDR3/ambiguous stretches with `N`; use `noN` versions or verify that sequences retain $\ge 100$ bp contiguous valid ACGT runs (Damask skips `N`-spanning windows automatically via its `uint64` `N`-bitmask).
   - **Parent-inference uncertainty:** PCPs are phylogenetically inferred parent–child pairs; deep branches can accumulate multiple nearby mutations, slightly blurring exact local context if not filtered to low-divergence branches (e.g., $\le 5$ mutations per branch).

6. **Priority Tier**
   - **Tier 1** — Cleanly packaged, 100% open Dryad dataset from a 2024 *eLife* wide-context SHM paper (`shmoof` + independent `tangshm` validation cohort) directly answering an active open puzzle in computational immunology (what lives inside wide-context AID targeting beyond 5-mers?).

---

#### D5.5 — In Vitro Non-Natural Aptamer Multi-Round HT-SELEX Trajectories (TG2 & Integrin $\alpha_V\beta_3$)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Multi-Round Synthetic Aptamer HT-SELEX Benchmark Datasets A & B (Ishida et al., *Nucleic Acids Research* 2020 `RaptRanker`; Iwano et al., *Nature Computational Science* 2022 `RaptGen`).
   - **Verified Accession / URL:**
     - **Dataset A (Target: human recombinant transglutaminase 2, TG2; Rounds 0–8):** DDBJ/SRA **`DRA009383`** (`https://ddbj.nig.ac.jp/resource/sra-submission/DRA009383`, also mirrored on NCBI SRA/ENA)
     - **Dataset B (Target: human recombinant integrin $\alpha_V\beta_3$; Rounds 3–6):** DDBJ/SRA **`DRA009384`** (`https://ddbj.nig.ac.jp/resource/sra-submission/DRA009384`)
     - Companion preprocessing/analysis repos: `https://github.com/hmdlab/RaptRanker` (and `selexprep` utilities for primer trimming).
   - **Size & Format:** Per-round `.fastq.gz` libraries (hundreds of thousands to millions of reads per round; tens to hundreds of MB compressed) of **single-stranded synthetic RNA aptamers** with a **30 nt randomized variable region** flanked by fixed 5'/3' constant primers.

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Unlike TF HT-SELEX (`scout-cisreg`, dsDNA binding motifs) or natural cellular RNAs (`scout-rna`), aptamer SELEX is **de novo Darwinian evolution of non-natural nucleic acids in a test tube** against non-nucleic-acid protein targets (TG2 and integrin $\alpha_V\beta_3$). Across **9 consecutive rounds (R0→R8)** in `DRA009383`, an initially uniform random 30-mer pool evolves simultaneously toward **focal protein-contacting loops AND diffuse, variable-sequence Watson–Crick/G:U hairpin stems (`WC_pair`, `GU_wobble_orth`, `WC_stack`)** that scaffold those loops! Damask's **`C9` (`scan_trend`) + `MaskDecompositionCard`** can resolve the exact *order* and *selection round* at which diffuse structural stems versus focal binding motifs emerge — turning Damask into a live microscope on *in vitro* sequence-structure co-evolution.

3. **Exact Damask Design**
   - **Preprocessing:** Strictly trim exact-matching 5' and 3' constant primer regions (discarding reads with indels in primers or random-region length outside 28–32 nt), convert `U→T`, and **collapse/deduplicate to unique sequences per round** (and optionally cluster at edit distance $\le 2$ into aptamer families) to defeat late-round clonal PCR explosion!
   - **Primary Modes:**
     - **`C9` (`scan_trend`, `strand_mode="single"`):** Ordered selection rounds `R0 → R1 → … → R8` on `DRA009383` (with `DRA009384` R3→R6 as an independent target replication!).
     - **`C1` (`scan_contrast`, `strand_mode="single"`, GC-stratified, `max_t`):** Early unselected (`R0`/`R1`) vs mid-selection (`R3`/`R4`, before total clonal collapse!) and late-selection (`R7`/`R8`) unique aptamer sequences.
   - **Masks / Orders / Span:** `orders=(2, 3, 4)`, `max_span=10` — explicitly evaluating `r=2` `(0,d)` (`WC_pair`, `GU_wobble_orth`) and `r=4` `(0,1,d,d+1)` (`WC_stack`, `GU_stack_orth`) alongside peeled focal words!
   - **Expected Regime / Axis:** **Hybrid trajectory across rounds** — `null` at R0, transitioning through **diffuse `WC_pair`/`GU_wobble_orth`/`WC_stack` stem emergence** + **focal binding-pocket motifs** by R3–R5, then hardening toward **focal** clonal dominance by R7–R8.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - `STREME` and `HOMER` assume fixed-sequence focal motifs and have no multi-round `C9` trend test; they completely miss diffuse stem-loop covariation (`WC_pair`/`GU_wobble_orth`/`WC_stack`) where different aptamer families stabilize the same fold with orthogonal stem sequences.
   - Specialized aptamer tools (`RaptRanker`, `AptaTRACE`, `RaptGen`) require running thermodynamic folding (`RNAfold`/ViennaRNA) *a priori* to annotate secondary structure, whereas Damask detects both focal motifs and diffuse Watson–Crick/G:U base-pairing **purely from raw unaligned 4-letter strings via exact I-projection**, with rigorous FWER control.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **Extreme late-round clonal collapse (`behrens_fisher_flag` GUARANTEED on raw reads):** By rounds R6–R8, 50%–90% of raw reads belong to a few winning aptamer clones; analyzing raw read counts violates exchangeability catastrophically. **Mandatory:** run on **unique deduplicated sequences** (and cluster-representative sequences at Hamming/edit distance $\ge 3$) and highlight early/mid rounds (R0→R4) where sequence diversity remains rich!
   - **Tight 30 nt random region:** `L = 30` is safely above `<15 bp`, but caps `max_span <= 10` (giving 21 sliding windows per aptamer) and means aptamer stems that pair nucleotides >12 nt apart (or pair with the constant primer!) will be invisible once primers are trimmed.
   - **Primer-folding artifact:** Some aptamers co-opt the constant 5'/3' primer sequences into their functional stem; trimming primers removes that partner strand (an honest biological limitation to report!).
   - **Scope check vs `scout-rna`:** Because `DRA009383`/`DRA009384` are *in vitro* synthetic RNA aptamers (non-natural directed evolution, zero cellular/transcriptomic biology), confirm with Opus triage that it does not step on `scout-rna`; if pure DNA aptamers are preferred instead, swap to a DNA-aptamer HT-SELEX BioProject.

6. **Priority Tier**
   - **Tier 2** — Outstanding `C9` ordered-round showcase with rich `WC_stack`/`GU_wobble_orth` physics, held to Tier 2 only because of the short 30 nt random region and severe late-round clonal collapse requiring careful deduplication/clustering.

---

#### D5.6 — 430,000-Year Non-UDG Ancient DNA (aDNA) Post-Mortem Deamination & Fragmentation Gradients (*Sima de los Huesos*)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Middle Pleistocene *Sima de los Huesos* Hominin Non-UDG Ancient DNA Sequencing Libraries (Meyer et al., *Nature* 2016), with optional comparative Pleistocene non-UDG/partial-UDG runs from Siberian mammoths (van der Valk et al., *Nature* 2021) and Ust'-Ishim (Fu et al., *Nature* 2014).
   - **Verified Accession / URL:**
     - **Primary non-UDG hominin aDNA (100% open):** ENA **`PRJEB10597`** (`https://www.ebi.ac.uk/ena/browser/view/PRJEB10597`; programmatic FTP listing via `https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=accession=PRJEB10597&fields=run_accession,fastq_ftp,fastq_bytes&format=tsv`)
     - **Companion comparative aDNA projects (check per-run UDG metadata!):** ENA **`PRJEB42269`** (million-year Krestovka/Adycha/Chukochya Siberian mammoths, *Nature* 2021) and ENA **`PRJEB6622`** (45,000-year Ust'-Ishim early modern human, *Nature* 2014).
   - **Size & Format:** Raw `.fastq.gz` / mapped `.bam` short-read libraries (hundreds of MB to multi-GB per library; endogenous aligned human/hominin reads yield hundreds of thousands to millions of authentic ancient molecules, length ~35–80 bp after quality/mapping filter).

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Paleogenomics routinely quantifies post-mortem DNA decay (`mapDamage2`) via **1-base** terminal `C→T` (5') and `G→A` (3') deamination curves and 1-base purine enrichment at strand breaks. Nobody has tested with exact lower-order lattice cancellation whether 430,000 years of **spontaneous hydrolytic deamination and backbone fragmentation** exhibit **irreducible higher-order gapped/flanking epistasis** (e.g., methylation-coupled CpG contexts, purine-stack breathing, or local flanking stabilization protecting cytosines from water attack) that decays monotonically from the 5' and 3' molecule ends across **`C6` within-sequence position bins** and flips asymmetrically across **`C7` strands**! Demonstrating Damask on 430,000-year-old hominin DNA would be an unforgettable cross-disciplinary headline.

3. **Exact Damask Design**
   - **Preprocessing:** Use **strictly non-UDG** endogenous reads mapped to `hg38` (BWA-aln `-l 16500 -n 0.01`, `MAPQ >= 30`, adapter-trimmed, deduplicated by coordinates, filtered to length `45–80 bp` so 3 non-overlapping within-read bins are well-populated). Keep reads in their **original sequenced 5'→3' molecule orientation** (`strand_mode="single"`).
   - **Primary Modes:**
     - **`C6` (`scan_within_sequence` / `within_sequence_bins_c6`, `strand_mode="single"`):** 3 within-read position bins per endogenous ancient read — **Bin 1:** 5'-terminal 15 bp (`pos 0..14`), **Bin 2:** interior 15+ bp, **Bin 3:** 3'-terminal 15 bp — testing whether higher-order interactions (`orders=(2, 3)`, `max_span=6`) shift systematically at damaged overhangs beyond the huge 1-base 5' `T`-enrichment and 3' `A`-enrichment!
     - **`C7` (`within_sequence_strand_c7`):** Strand asymmetry within ancient reads (5' `C→T` vs 3' `G→A` creates asymmetric higher-order footprints in single-stranded vs double-stranded library preps!).
     - **`C1` / `C4` (`scan_contrast`, matched by exact reference locus!):** Observed **ancient read sequence (`fg`)** vs the **matched modern `hg38` reference sequence at the exact same genomic coordinates (`bg`)** — a *perfect* zero-GC-confounding paired `C4` contrast where the ONLY difference between `fg` and `bg` is 430,000 years of post-mortem chemical diagenesis (plus a tiny fraction of true archaic SNPs)!
   - **Expected Regime / Axis:** **Hybrid / Diffuse** (focal `CpG→TpG` deamination + diffuse flanking purine/pyrimidine stacking around strand breaks).

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - `mapDamage2` only tabulates marginal mononucleotide substitution rates by distance from read ends; `STREME` and `HOMER` are instantly overwhelmed by the massive Rung-1/Rung-2 terminal base-composition gradient (excess `T` at 5' ends, excess `A` at 3' ends, excess `A`/`G` just upstream of breaks) and have **no Rung-3 cancellation** to ask whether higher-order flanking contexts matter *beyond* marginal base composition.
   - `lsgkm` cannot run within-molecule paired `C6` / `C7` Rademacher wild-bootstrap tests that cancel each read's own local base composition.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **UDG-treatment trap (KILLER RED FLAG if unchecked!):** Many famous high-coverage aDNA datasets (e.g., Vindija 33.19 `PRJEB21157`, and the majority of nuclear libraries in mammoth `PRJEB42269`) were **UDG-treated or partial-UDG-treated** specifically to erase uracils! You MUST verify per-run library metadata and check a 5'-end `C→T` diagnostic plot (`>15%` terminal `C→T`) before running Damask, using strictly **non-UDG** libraries from `PRJEB10597` (or explicitly contrasting non-UDG vs UDG libraries as a killer internal positive/negative control!).
   - **Short fragment length (`~35–60 bp`) & `C6` bin size:** Ultra-old aDNA fragments peak around 35–50 bp; splitting a 45 bp read into 3 × 15 bp bins gives only `15 - w + 1` windows per bin (just barely above the `<15 bp` cliff!). Must keep **`max_span <= 6` (`orders=2,3`)** for `C6` bins and filter reads to `>= 45 bp` (or use `C4` whole-read ancient vs matched modern `hg38` reference locus for `r=2..4, max_span=10`!).
   - **`C6` Simpson's paradox & residual adapter/contamination risk:** Steep 5'→interior→3' base-composition and damage-variance gradients can trigger `C6` bin-variance Simpson's paradox; furthermore, raw unmapped aDNA FASTQs are >90% soil bacteria and adapter dimers — **NEVER** run Damask on raw unmapped aDNA FASTQs; strictly filter to endogenous mapped reads (`MAPQ >= 30`, adapter-trimmed, PCR-deduplicated).
   - **Single-stranded vs double-stranded library prep:** ssDNA libraries show `C→T` at **both** 5' and 3' ends, whereas dsDNA libraries show 5' `C→T` and 3' `G→A`; never pool ssDNA and dsDNA libraries in the same `C6`/`C7` scan!

6. **Priority Tier**
   - **Tier 2** — Unforgettable paleogenomics showcase (`C4` paired ancient-read vs exact-locus `hg38` + `C6` read-end bins), placed in Tier 2 due to short 45–60 bp fragment lengths restricting `C6` span and strict non-UDG + endogenous alignment preprocessing needed.

---

#### D5.7 — Mouse Meiotic Recombination DSB Hotspots — `Prdm9+/+` vs `Prdm9-/-` DMC1 SSDS & Nucleotide-Resolution SPO11-Oligo Maps

> **[Archivist Audit Note — YELLOW CORDUROY GUARDRAIL]:** Mouse SPO11-oligo cleavage (`GSE84689`) has well-documented ~10.3-bp nucleosome rotational periodicity and ~150-bp dyad exclusion. This entry is retained conditionally ONLY under a hard `max_span <= 12` cap targeting PRDM9 multi-zinc-finger inter-finger epistasis and immediate SPO11 pocket flanks (zero nucleosome/dyad/helical-phasing analyses). Flagged explicitly for Opus pre-M0 triage to keep-with-cap or drop.

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** Mouse Meiotic Recombination Initiation Maps: `Prdm9+/+` vs `Prdm9-/-` & Multi-Allele DMC1 Single-Stranded DNA Sequencing (SSDS) (Brick, Smagulova, Khil, Camerini-Otero & Petukhova, *Nature* 2012) paired with Nucleotide-Resolution Mouse SPO11-Oligo Maps (Lange, Yamada, Tischfield, Pan, Kim, Zhu, Socci, Jasin & Keeney, *Nature* 2016).
   - **Verified Accession / URL:**
     - **DMC1 SSDS (`Prdm9` WT/KO/alleles, 100% open):** NCBI GEO **`GSE35498`** (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE35498`)
     - **SPO11-oligo nucleotide-resolution DSB map (100% open):** NCBI GEO **`GSE84689`** (`https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84689`)
   - **Size & Format:** Processed hotspot coordinate tables (`.bed`/`.txt.gz`, a few MB — ~15,000–20,000 hotspots per strain/genotype in `mm9`/`mm10`) plus raw SRA sequencing reads; paired with mouse reference genome FASTA (`mm9` available locally at `/home/oliver/code/weft-phase/data/ref/mm9_dev.fa.gz`, or `mm10` from UCSC/Ensembl).

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Mammalian meiotic crossovers are ignited by SPO11 double-strand breaks guided by **PRDM9**, a hyper-evolving multi-zinc-finger protein whose array of C2H2 zinc fingers recognizes degenerate **12–15 bp** motifs via modular 3-bp finger triplets. In `Prdm9-/-` knockouts, DSBs collapse onto CpG islands/promoters with no PRDM9 motif. Damask can test two genuinely novel hypotheses: (1) *Inside `Prdm9+/+` hotspots (and across distinct PRDM9 alleles like B6 vs CAST/9R), do non-adjacent zinc fingers exhibit **irreducible gapped inter-finger epistasis** (`span 6–12`) invisible to additive PWMs?* (2) *Inside `Prdm9-/-` hotspots and across continuous SPO11-oligo cleavage intensity (`C5` on `GSE84689`), what **short-range (`<= 12 bp`) local SPO11 cleavage-site grammar** survives strict GC + CpG stratification once PRDM9 is removed?*

3. **Exact Damask Design**
   - **Window Construction:** Extract 101–201 bp sequences centered on hotspot summits (`GSE35498` for `Prdm9+/+` vs `Prdm9-/-` and across mouse strains) and tight **41 bp sequences** centered on single-nucleotide SPO11-oligo cleavage peaks (`GSE84689`, restricting to top unique cleavage sites per hotspot to eliminate overlap!).
   - **Primary Modes:**
     - **`C1` / `C3` (`scan_contrast`, `strand_mode="both"`, GC-stratified, `max_t`):** `Prdm9+/+` B6 hotspots vs `Prdm9-/-` hotspots (and B6 vs 9R/CAST PRDM9 alleles, plus each vs GC-matched cold intergenic control loci!).
     - **`C5` (`scan_trend`, `strand_mode="both"`):** Continuous SPO11-oligo read density (log-RPKM / cleavage score) across `GSE84689` hotspots/cleavage sites, stratified by local GC.
     - **`C7` (`within_sequence_strand_c7`, `strand_mode="single"`):** DMC1 SSDS explicitly maps resected 3' ssDNA **left vs right** of the DSB center — testing strand-oriented resection asymmetry around hotspot cores.
   - **Masks / Orders / Span:** `orders=(2, 3, 4)`, `max_span=12` (strictly capped at `<= 12 bp` to probe 2-to-4 zinc-finger inter-finger epistasis and local SPO11 cleavage pocket!).
   - **Expected Regime / Axis:** **Focal / Hybrid** in `Prdm9+/+` (peeling PRDM9 core sub-words to test residual gapped inter-finger epistasis) vs **Diffuse / Null** in `Prdm9-/-` after strict GC/CpG stratification.

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - `STREME` and `HOMER` return a single additive PWM for each PRDM9 allele, assuming complete positional independence across the 4–5 zinc fingers — they **cannot test or quantify inter-finger epistasis** across variable 3–9 bp gaps!
   - Conversely, on `Prdm9-/-` hotspots, `STREME`/`HOMER` report dozens of spurious GC-rich/CpG-island transcription-factor motifs (Rung-1/2 composition confounding), whereas Damask's GC-stratified Rung-3 lattice cancellation tests whether any higher-order SPO11 cleavage grammar actually exists beyond GC/CpG-island composition.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **STRICT `../weft-phase` EXCLUSION BOUNDARY (MANDATORY):** Meiotic SPO11-oligo cleavage exhibits well-known nucleosome-positioning periodicity (~10.3 bp rotational cleavage / ~150 bp dyad exclusion). Any Damask analysis of `GSE84689`/`GSE35498` MUST be **strictly restricted to short-range (`max_span <= 12`) PRDM9 inter-finger epistasis and immediate SPO11 cleavage-pocket flanks**, and MUST NEVER perform nucleosome dyad overlays, >12 bp helical phasing, or rotational-bendability analyses!
   - **Severe GC/CpG-island mismatch (`Prdm9-/-` vs `Prdm9+/+`):** `Prdm9-/-` hotspots fall overwhelmingly in high-GC promoters and CpG islands, whereas `Prdm9+/+` hotspots are mostly intergenic — an unstratified `C1` contrast will explode with CpG/GC artifacts! Use tight GC stratification + matched-promoter controls, and apply `min_effect_delta0 > 0` for any `r=2` background test (`P4-B4`).
   - **Hotspot width dilution:** DMC1 SSDS hotspots are ~1–2 kb wide (due to ssDNA resection), whereas PRDM9 binding occupies ~15 bp near the center; scanning full 1 kb intervals massively dilutes the focal signal — MUST crop tightly to the central **150–200 bp hotspot core** (or use nucleotide-resolution SPO11-oligo summits in `GSE84689`).
   - **Coordinate build:** Verify `mm9` vs `mm10` build on the downloaded GEO supplementary files before extracting sequences.

6. **Priority Tier**
   - **Tier 2** — Strong evolutionary-genetics test of multi-zinc-finger gapped epistasis (`Prdm9+/+` vs `Prdm9-/-`), placed in Tier 2 because of extreme CpG-island confounding in `Prdm9-/-` and the need to steer carefully clear of `../weft-phase` nucleosome-periodicity territory.

---

#### D5.8 — Fungal Repeat-Induced Point Mutation (RIP) Two-Speed Genome (*Leptosphaeria maculans* JN3)

1. **Name, Verified Accession/URL, Size & Format**
   - **Name:** *Leptosphaeria maculans* JN3 (v23.1.3) Reference Genome Assembly — textbook fungal phytopathogen with a compartmentalised "two-speed" genome shaped by Repeat-Induced Point mutation (RIP), optionally paired with local *Neurospora crassa* OR74A (`/home/oliver/code/dl_data/Neurospora_crassa...`, 41.1 Mb) as a zero-download companion.
   - **Verified Accession / URL:**
     - **NCBI RefSeq Assembly (100% open):** **`GCF_000230375.1`** (`https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000230375.1/`)
   - **Size & Format:** ~45.1 Mb genomic FASTA + GFF annotation (**76 scaffolds**, ~12,500 predicted genes), cleanly segmented into massive AT-rich RIP-mutated transposable-element isochores (~33% of the genome, ~34% GC) vs GC-equilibrated gene-rich compartments (~51% GC).

2. **Biological Question & Potential Novelty**
   - **Why this could blow a reviewer's mind:** Filamentous fungi possess one of biology's weirdest genome-defense systems: **Repeat-Induced Point mutation (RIP)** detects duplicated DNA sequences during the sexual cycle and bombards them with `C→T` transitions preferentially at `CpA` (`TpG`) dinucleotides. Astonishingly, Gladyshev & Kleckner (*Nature* 2014) demonstrated that RIP's DNA homology-recognition machinery operates **without RecA/Rad51 recombination** by sensing **matching base-pair triplets spaced every 11–12 bp**! Running Damask's **`E3` (`max_span=12`)** and **`C1` (RIP vs non-RIP compartments)** on a 45 Mb RIP-sculpted fungal genome tests whether RIP leaves an **irreducible gapped higher-order mutational footprint** (at order $r=3,4$ and spans up to 11–12 bp) *beyond* the famous `CpA→TpA` dinucleotide depletion!

3. **Exact Damask Design**
   - **Preprocessing:** Segment the 45.1 Mb genome into non-overlapping 2 kb blocks, classify into **RIP-affected AT-isochores** (high RIP composite index `TpA/ApT` & low GC) vs **gene-rich non-RIP compartments**, and mask exact tandem/satellite simple repeats (`sdust`) while retaining diverged RIP-degenerated TE compartments (tested both masked and unmasked as a sensitivity check!).
   - **Primary Modes:**
     - **`scan_background` (`E3`, `strand_mode="both"`, `gc_block_jackknife`, `min_effect_delta0=0.05` if `r=2` included):** Scan RIP compartments vs non-RIP compartments separately across `orders=(2, 3, 4)`, `max_span=12`, testing specifically for gapped masks spanning 10–12 bp beyond Markov-$m$ (`E3`) expectations.
     - **`C1` (`scan_contrast`, `strand_mode="both"`, GC-stratified on the overlapping 40%–48% GC transition boundary, `max_t`):** RIP-affected blocks (`fg`) vs GC-matched non-RIP blocks (`bg`) to ask what higher-order `r=3,4` grammar differentiates RIP-mutated DNA at matched GC!
   - **Expected Regime / Axis:** **Diffuse / Compositional-Domain** (`SW_all` + extreme `CpA`/`TpA` lower-order shifts) — testing whether any genuine **gapped `span=11–12` residual** survives `E3` + GC stratification, or whether RIP's genomic footprint is entirely explained by order-2 `CpA→TpA` dinucleotide mutation! *(Either answer is publishable: positive = first genome-wide confirmation of triplet-spaced RIP scar; negative = clean demonstration that Damask's `E3` + GC stratification refuses to hallucinate higher-order motifs out of extreme dinucleotide mutational skew!)*

4. **Why Incumbents (`STREME`/`HOMER`/`lsgkm`) Miss It**
   - `STREME` and `HOMER` immediately collapse onto AT-rich homopolymers and `TATA`/`TA`-repeat motifs driven by the massive `CpA→TpA` compositional shift, completely lacking an `E3` Markov-marginalised prior or Rung-3 cancellation to test whether anything beyond `CpA→TpA` exists at `r >= 3`.
   - `lsgkm` achieves near-1.0 AUC trivially from GC and `TpA/CpA` dinucleotide ratios alone, offering zero insight into whether higher-order gapped interactions exist.

5. **Honest Pitfalls, Confounders & Easy-Miss Red Flags**
   - **17-percentage-point GC chasm (MAJOR KILLER CAVEAT for `C1`):** RIP compartments sit around ~34% GC while gene-rich compartments sit around ~51% GC, leaving **very thin support in overlapping GC strata** for a GC-stratified `C1` contrast! Only boundary/weakly-RIP'd blocks overlap in GC, shrinking effective sample size and risking `r=2` GC-leak (`P4-B4` — MUST set `min_effect_delta0 > 0` for `r=2`!).
   - **Ancestral transposable-element (TE) family homology (`behrens_fisher_flag`):** Even after RIP mutates TEs, hundreds of degraded copies of the same ancestral retrotransposon family remain partially homologous, creating long-range sequence non-independence across RIP blocks that can inflate variance (`behrens_fisher_flag` likely triggered in `C1`; requires large `50–100 kb` spatial macro-blocks for `block_jackknife` and strict repeat-family clustering!).
   - **Lower-order saturation:** Extreme `CpA` depletion can push specific `CpA`-containing 4-mer/5-mer cells below `min_expected_cell=5.0` (triggering Damask's `mask_nan` sparse policy at `r=4,5`).

6. **Priority Tier**
   - **Tier 3** — Fascinating non-model genome-defense hypothesis with an honest negative-or-positive payoff, demoted to Tier 3 because the 17% GC chasm and ancestral TE repeat homology create steep calibration hazards relative to our cleaner Tier 1/2 datasets.

---

### 4.6 Appendix: Scout-Evaluated & Deferred Runner-Up Candidates (Not Counted in the 39)

*Preserved verbatim from scout exclusion/runner-up notes for audit completeness:*


**From Category 1 (`scout-rna`):**
- **VastDB Human Neural Microexons (`http://vastdb.crg.eu/libs/vastdb.hsa.23.06.20.tar.gz`):** Excluded from the main 8 because (i) microexons themselves are 3–27 nt (directly hitting Damask's `<15 bp` length percolation cliff if tested exonic), and (ii) once restricted to flanking 150-nt introns, the set of robustly neural-regulated human microexons is small (`N ≈ 300–600`), limiting power for `r = 3, 4` sparse mask discovery relative to our 8 selected datasets (`N = 2k–3M+`).
- **Chen et al. (2021, *Mol Cell*) Circular RNA IRES Screen (`PXD025235`):** Primary public repository entry is mass-spectrometry proteomics (ProteomeXchange/PRIDE) rather than a clean self-contained oligo sequence + quantitative score table; `GSE74277` (same co-authors, 55k oligos) provides a much cleaner verified sequence dataset for IRES testing.


**From Category 4 (`scout-synthetic`):**
To document search breadth without exceeding the 6–8 dataset cap, two additional verified candidates were evaluated and deferred:
- **PRIDICT / PRIDICT 2.0 Prime-Editing pegRNA Library** (Mathis et al., *Nature Biotechnology* 2023 & 2024 — NCBI `PRJNA1025026`, GitHub `https://github.com/uzh-dqbm-cmi/PRIDICT2`, Zenodo `14545068`; 92,423 pegRNAs): **Tier 2 (deferred)** — huge quantitative `C5` dataset, but prime editing efficiency is jointly driven by **paired pegRNA components** (PBS length/melting temp, RTT length, nicking distance, edit type) rather than a single unanchored target sequence alone, making unanchored Damask interpretation less direct than FORECasT (Dataset 4).
- **Human Zaa Z-DNA ChIP-seq** (Shin et al., *DNA Research* 2016 — GEO `GSE71682`) & **Plant Z-DNA ZIP-seq/CUT&Tag** (GEO `GSE252954`) & **Permanganate/S1 Non-B Footprinting** (Kouzine et al., *Cell Systems* 2017 — `SRA072844`): **Tier 3 (deferred)** — human `GSE71682` has far fewer called peaks than G4/R-loop/i-motif atlases and is overwhelmingly dominated by alternating `(CA)_n / (CG)_n` simple dinucleotide repeats (`r=2` low-complexity tandem tracts already absorbed by `E4` + `sdust`), offering much lower irreducible `r >= 3` discovery headroom than Datasets 6–8.


**From Category 5 (`scout-wildcard`):**
- ***Trypanosoma brucei* Kinetoplast DNA (kDNA) Complete Minicircle Network** (Cooper et al., *NAR* 2019; GenBank **`LBIR00000000`** — 391 complete ~1 kb catenated mitochondrial minicircles + maxicircle **`MK584625`**; GitHub `https://github.com/nicksavill/kDNA-annotation`; Figshare follow-up `https://doi.org/10.6084/m9.figshare.16885363`). Truly bizarre chainmail genome encoding guide RNAs with extreme `C7` strand asymmetry and conserved 18-bp inverted-repeat cassettes, but held out of the main 8 as **Tier 3** because the total corpus (~391 kb) is small for `r=4,5` and heavily dominated by conserved 18-bp repeat cassettes across all 391 rings.

---

## 5. Opus Pre-M0 Dataset Triage Meta-Prompt

> Copy and paste the single coordinator prompt below into **Claude Opus (5.5 / Fable 5.2)** to execute a ruthless, parallelized pre-M0 audit of all 39 unique datasets in this archive (formatted per `docs/GOVERNANCE.md` §1.3).

````markdown
You are the **Pre-M0 Dataset Triage Coordinator** for **Damask** (`/home/oliver/code/Damask`), auditing the 39 unique candidate datasets cataloged in `docs/DATASET_DISCOVERY_ARCHIVE.md` before Stage **M0** narrative scoping.

### Mission
Ruthlessly stress-test the archive to catch every "easy miss" before any compute or manuscript space is invested, then synthesize a crisp **3–5 dataset M0 shortlist** cleanly separated into **(A) Flagship Biological-Novelty Bets** (2–3 datasets where Damask's exact higher-order I-projection / Rao axes can make a genuinely new or decisive scientific claim) and **(B) Clean Diagnostic Controls** (1–2 lightweight, confounder-minimal positive/negative benchmarks proving Damask's calibration, `r-1` margin cancellation, and `focal`-vs-`diffuse` regime taxonomy).

### Execution Protocol (`docs/GOVERNANCE.md` §1.3)
1. **Read** `docs/DATASET_DISCOVERY_ARCHIVE.md` (§§1–4) and `docs/DEV_DATA_CATALOG.md` (strictly NEVER open `local_maxent_models/maxent.py` or modify any file under `scratch/dataset_discovery/`).
2. **Enumerate the 5 category slices yourself** (`Cat 1: D1.1–D1.8`, `Cat 2: D2.1–D2.7`, `Cat 3: D3.1–D3.8`, `Cat 4: D4.1–D4.8`, `Cat 5: D5.1–D5.8`) and spawn **one isolated subagent per category** (5 parallel read-only audit subagents) so no category suffers fatigue or context bleed.
3. **Safety-filter resilience (mandatory in every subagent brief):** Instruct every subagent that if an upstream safety filter blocks any specific item, it must immediately log `STATUS: SAFETY_FILTER_SKIPPED` plus a 1-line factual note for that item and proceed without aborting sibling items.
4. **Each category subagent must audit every dataset in its slice against 6 kill-criteria** (verifying URLs/accessions where web/HTTP lookup is available, and returning a compact verdict `KEEP_SHORTLIST` / `KEEP_RESERVE` / `CONDITIONAL` / `KILL` per ID):
   - **Access & Format Check:** Dead/broken URLs, controlled-access gates (e.g., TCGA vs ICGC open-tier in `D5.2`), huge raw-only FASTQ bottlenecks lacking clean processed tables, genome-build mismatches (`hg19` vs local `hg38.fa.gz`), or broken local duplicates (e.g., `D1.1` vs local 14 nM `ENCFF002DHC`).
   - **Hidden Prior-Literature Kill Check:** Has the exact claimed higher-order or structural finding *already* been published by a CNN/Biophysics/Virology/Genomics paper (reducing novelty to a mere re-verification)? Distinguish genuine open questions from solved textbook controls.
   - **Damask Statistical & Calibration Traps:** Flag fatal or costly exposure to the **`r=2` GC caveat** (requiring `min_effect_delta0 > 0` / GC stratification), **`C6` bin-variance Simpson's paradox** (especially `D1.4`, `D2.4`, `D2.7`, `D4.4`, `D4.7`, `D5.6`), **`behrens_fisher_flag`** dispersion asymmetry across classes/rounds, **`<15 bp` length percolation cliff** (e.g., 20-nt RBNS in `D1.1`, 45-bp aDNA 3-bin `C6` in `D5.6`, 20-nt BE-Hive window in `D4.5`), and combinatorial `max_span` ceilings.
   - **Preprocessing, Adapter & Independence Hazards:** Constant primers/adapters, reverse-complement augmentation (`D2.1`, `D2.3`), 1-bp SNP Ref/Alt near-duplicates (`D4.1`), PCR/SELEX clonal collapse (`D1.1`, `D2.2`, `D2.5`, `D5.5`), phylogenetic/scaffold/V-gene non-independence (`D1.3`, `D1.7`, `D3.2`, `D3.3`, `D3.4`, `D3.6`, `D5.4`), UDG vs non-UDG aDNA traps (`D5.6`), or cryptic-promoter/chemical-artifact confounders (`D1.2` GLORI dsRNA, `D1.8` bicistronic IRES).
   - **Exclusion & Boundary Hygiene:** Zero overlap with Damask's local `CS1`–`CS5` / starter pack, and **strict Corduroy (`../weft-phase`) exclusion** (zero nucleosome positioning, dyad phasing, or 10.3-bp rotational bendability — explicitly rule `KEEP_WITH_HARD_CAP` vs `KILL` on **`D5.7` SPO11-oligo**, and verify guardrails on `D2.7`, `D3.5`, `D5.2`).
   - **Download & Engineering ROI:** Realistic disk/compute footprint on a 24-core / 15 GB RAM / RTX 4070 12 GB WSL2 workstation (e.g., flag GPU barriers like `D4.3` Evo 2).

### Deliverable & Git Commit
Synthesize all 5 subagent audits into a concise, decision-ready report at **`docs/audit/OPUS_PRE_M0_DATASET_TRIAGE.md`** containing:
1. **Executive Verdict Table (All 39 IDs):** `ID`, `Verdict` (`KEEP_SHORTLIST` / `KEEP_RESERVE` / `CONDITIONAL` / `KILL`), `Primary Risk / Kill Reason`, `Role` (`Flagship Bet` / `Diagnostic Control` / `Rejected`).
2. **Easy-Misses Caught:** Bullet list of every dead accession, prior-literature overlap, confounder trap, or boundary leak caught across the 39 entries.
3. **Recommended 3–5 Dataset M0 Shortlist:**
   - **Flagship Biological-Novelty Bets (2–3 datasets):** Why each wins reviewer respect, exact primary Damask mode(s), mandatory preprocessing/safeguards, and concrete falsifiable hypothesis.
   - **Clean Diagnostic Controls (1–2 datasets):** Why each cleanly proves Damask's core statistical guarantees (`r-1` cancellation, `WC_pair`/`WC_stack` axes, `focal` vs `diffuse`, or real-data null calibration) at low engineering cost.
   - **Mode Coverage Check:** Confirm the 3–5 dataset shortlist gives balanced, non-redundant coverage across Damask's headline modes without over-stuffing the paper.

Stage **ONLY** `docs/audit/OPUS_PRE_M0_DATASET_TRIAGE.md` explicitly, verify `git diff --cached --name-only`, and commit + push inside `flock -w 60 /tmp/damask-git.lock bash -c '...'`.
````
