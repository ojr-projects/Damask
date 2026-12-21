# Damask Phase 3 Validation Summary (`S1`–`S11`)

> *Generated programmatically by [`sandbox/summarize_validation.py`](summarize_validation.py) directly from committed JSON artifacts under `sandbox/results/` (zero hard-coded metrics).*

**Overall tally:** `11` experiments — **`10` `PASS`**, **`1` `CAVEAT`**, **`0` `FAIL`**.

## 1. Experiment Matrix

| ID | Description | Result JSON | Size | Runtime | Seed | Status |
|---|---|---|---:|---:|---|---|
| **S1** | i.i.d. & Markov 1–5 nulls, exact leverage, palindromic both-strand | [`results/s01_null_calibration.json`](results/s01_null_calibration.json) | 110.6 KB | 58.1 s | `20261221` | **`PASS`** |
| **S2** | Gapped masks E2 vs E3 vs E4, Pierce LOO, smaller-span gapped explainers | [`results/s02_gap_shadows.json`](results/s02_gap_shadows.json) | 51.0 KB | 8.2 s | `20261222` | **`PASS`** |
| **S3** | Planted word attenuation λ²E(3/4)^r & lowest irreducible order | [`results/s03_power_attenuation.json`](results/s03_power_attenuation.json) | 165.6 KB | 8.6 s | `fixed` | **`PASS`** |
| **S4** | 2^r vs 4^r alphabet-collapse leak (synth + human 5'SS, D. rerio, S. cerevisiae) | [`results/s04_alphabet_leak.json`](results/s04_alphabet_leak.json) | 161.9 KB | 4.0 s | `202604` | **`PASS`** |
| **S5** | GC mixtures: unstratified vs gc_cmh vs minimum-effect δ₀ | [`results/s05_gc_mixtures.json`](results/s05_gc_mixtures.json) | 249.4 KB | 18.2 s | `202605` | **`PASS`** |
| **S6** | Self-overlap, repeats, BARHL2 SELEX dups & P. falciparum soft-masking | [`results/s06_repeats_overlap.json`](results/s06_repeats_overlap.json) | 100.6 KB | 1.9 s | `fixed` | **`PASS`** |
| **S7** | Exact E1 Tarone pruning ON vs OFF across r=2..5 & sparsity | [`results/s07_tarone.json`](results/s07_tarone.json) | 62.8 KB | 97.1 s | `20261227` | **`PASS`** |
| **S8** | Sequential orbit peeling ON vs OFF around strong planted words | [`results/s08_peeling.json`](results/s08_peeling.json) | 253.7 KB | 4.5 s | `fixed` | **`PASS`** |
| **S9** | Equal-frequency differential interaction vs Rung-1 Fisher | [`results/s09_equal_freq_contrast.json`](results/s09_equal_freq_contrast.json) | 24.5 KB | 16.4 s | `fixed` | **`PASS`** |
| **S10** | Contrast calibration under GC mismatch, e5/e6 nulls & CTCF ChIP | [`results/s10_contrast_calibration.json`](results/s10_contrast_calibration.json) | 32.9 KB | 10.9 s | `fixed` | **`PASS`** |
| **S11** | Real-genome sanity (E. coli, H. influenzae, N. meningitidis, promoters, RBFOX2) | [`results/s11_real_genomes.json`](results/s11_real_genomes.json) | 154.7 KB | 76.9 s | `fixed` | **`CAVEAT`** |

## 2. Verbatim Key Findings from Result JSONs

### S1 — i.i.d. & Markov 1–5 nulls, exact leverage, palindromic both-strand (`PASS`)
- i.i.d. baseline (r=2..5, single & both strands, n=30 reps): lambda_gc in [0.944, 1.038], global Holm FWER = 0.033 (single), 0.000 (both).
- Markov m=1..5 matched-prior nulls (r=2..5, single & strand-symmetric both, n=25 reps): raw lambda_gc in [0.856, 1.223], block-jackknife lambda_gc in [0.859, 1.255], max global Holm FWER = 0.12; native E3 on valid null orders (m<=4) keeps FWER <= 0.12, while Markov-5 exceeds E3's r-1=4 cap at r=5 (single-strand rej=1.00).
- Skewed composition (GC=30%/70%, r=2..5, n=40 reps): exact Haberman leverage keeps Holm FWER in [0.025, 0.125] and rare-word r=5 lambda_gc in [1.04, 1.12], whereas naive (3/4)^r blows up r=5 FWER to [0.25, 0.28] with rare-word lambda_gc [1.89, 2.09] and abundant-word lambda_gc [0.45, 0.46].
- Palindromic double-strand masks (r=2..5, 7 masks, n=120 reps): calibrated T1(d_+(r)) mean(G^2)/df in [0.943, 1.091] (rej_05 in [0.025, 0.083]), while naive unhalved 3^r fails via even-r rej=[0.21, 0.29] and var/(2*3^r)=[1.77, 3.45]; T2b lambda_gc in [0.876, 1.082], T2a lambda_gc in [0.876, 1.082].

### S2 — Gapped masks E2 vs E3 vs E4, Pierce LOO, smaller-span gapped explainers (`PASS`)
- Gap shadows cleanly eliminated on single-strand Markov-1/2/3 and strand-symmetric Markov-2 (both): E2 rejects shadows at rate [1.00, 1.00], while E3 stays in [0.00, 0.08] and E4 in [0.00, 0.12].
- Double-strand asymmetry caveat confirmed: non-strand-symmetric Markov-2 in strand_mode='both' triggers strand-mixture Simpson's paradox on {0,1,3} for BOTH E3 (rej=1.00) and E4 (rej=1.00), whereas strand-symmetric Markov-2 stays calibrated.
- Pierce (1982) in-sample E3 variance deflation: on Markov-2 {0,1,3}, MC E[G^2_in]/E[G^2_true]=0.774 (22.6% deflation) vs LOO-IPF ratio=0.778; on Markov-3 {0,1,2,4}, MC ratio=0.841 vs LOO-IPF ratio=0.830 (slight conservatism, not anti-conservative).
- Proposal §4.5 [open] settled: a strong planted contiguous {0,1,2} word (lambda=1.5) induces a shadow on {0,1,3} under E2 (rej=1.00) that BOTH E3 (0.00) and E4 (0.07) eliminate; crucially, BOTH a planted gapped {0,1,3} word (lambda=1.5) AND a generative gapped {0,1,3} Markov-3 chain induce strong shadows on wider {0,1,4}/{0,2,4} that leak through standard E3(m=2) (planted rej=1.00/1.00, chain rej=1.00/1.00) but are removed by E4 (planted rej=0.00/0.13, chain rej=0.00/0.13).

### S3 — Planted word attenuation λ²E(3/4)^r & lowest irreducible order (`PASS`)
- Exact noise-free tables confirm (3/4)^r attenuation across r=2..5, lambda=0.15..0.4, E=500..5000: G^2_1/(lambda^2 E (3/4)^r) spans 1.033-1.170 (exceeding 1.0 slightly at larger lambda due to O(lambda^3) exp(lambda)-1 skewness), and delta_hat/lambda = 1.0000-1.0000.
- Empirical sequence planting (contiguous & gapped, 72 grid cells) tracks non-central chi^2(1) closely: median (E[G^2_1]-1)/ncp_exact = 1.050 (for ncp>=10), mean |emp_power - pred_power| at alpha=1e-4 is 0.025 vs exact-table NCP (0.033 vs quadratic lambda^2 E (3/4)^r).
- Contiguous and gapped masks obey identical attenuation: mean (E[G^2_1]-1)/ncp_exact across r=2..5 is r=2: contig=1.205 vs gapped=1.242, r=3: contig=1.051 vs gapped=1.055, r=4: contig=0.972 vs gapped=0.991, r=5: contig=0.998 vs gapped=0.999.
- lowest_irreducible_order recovery: 4/4 pure zero-lower-margin r=3,4 (contig & gapped) interactions recovered exact target order with 0 lower-order rejections (True); order-2 control recovered order 2 (True); all 5 single-word synth.plant_word spikes were detected and faithfully credited lower-order sub-words whenever sub-word excess (z_{r-1}^2 ~ (1/3) z_r^2) crossed Holm significance (True).

### S4 — 2^r vs 4^r alphabet-collapse leak (synth + human 5'SS, D. rerio, S. cerevisiae) (`PASS`)
- r=2 zero-leak sanity check passed (max |u_2r(m0_4r)| = 1.78e-15).
- Synthetic CpG-depleted (cpg_factor=0.25, exact 4^r null for r>=3): analytical max pure leak |u_2r| = 0.1436 (min implied N for |z|=5.3 = 4.49e+05); at N=2M, E1-only Holm rejections = 21 vs E2 = 0.
- Synthetic codon-structured (N=2M): strong 3-periodic bias produces max pure leak |u_2r(m0_4r)| = 0.1811 (min implied N for |z|=5.3 = 3.42e+05), yielding 53 E1-only Holm rejections (reduced to 2 at delta0=0.10, 0 at delta0=0.15).
- Real vertebrate genomes: human 5'SS all (CpG O/E=0.338285) max pure leak |u_2r(m0_4r)| = 0.2233 (decoys y=0: 0.2082); D. rerio chr1 10 Mbp (CpG O/E=0.538943) max pure leak = 0.1064 (p99 = 0.0922, min implied N for |z|=5.3 = 6.36e+05, E1-only Holm rejections = 60); non-CpG-depleted S. cerevisiae 12 Mbp (CpG O/E=0.800446) max pure leak = 0.0563 (min implied N = 1.96e+06, E1-only Holm rejections = 40).
- Minimum-effect absorption of pure lower-order leak (|u_2r(m0_4r)| <= delta0): on D. rerio 10 Mbp, delta0=0.05 absorbs 86.2%, delta0=0.10 absorbs 99.4%, delta0=0.15 absorbs 100.0% of words; E1-only discordant rejections on D. rerio drop from 60 to 6 (0.05), 0 (0.10), 0 (0.15).

### S5 — GC mixtures: unstratified vs gc_cmh vs minimum-effect δ₀ (`PASS`)
- Synthetic bimodal (0.3, 0.7) E2: unstratified lambda_gc=33.9534 (801 Holm FPs) -> gc_cmh true strata lambda_gc=1.0415 (0 FPs), auto k=4 lambda_gc=1.0415 (0 FPs).
- Synthetic bimodal (0.25, 0.75) E2: unstratified lambda_gc=126.495 (1358 Holm FPs) -> gc_cmh true strata lambda_gc=1.0946 (0 FPs), auto k=4 lambda_gc=1.0946 (0 FPs); unstratified min_effect alone leaves 50 FPs even at delta0=0.20.
- Continuous GC gradient Uniform[0.25, 0.75] (E2): unstratified lambda_gc=1.63 (50 FPs) -> auto k=2 lambda_gc=1.1784 (49 FPs), k=4 (width 0.132) lambda_gc=1.2512 (0 FPs), k=8 (width 0.071) lambda_gc=1.1144 (0 FPs).
- 3-species bacterial matched-GC i.i.d. null (E2): unstratified lambda_gc=3.0341 (372 FPs); auto k=2 insufficient (lambda_gc=2.1317, 52 FPs), while auto k=4 (max bin width 0.037) and k=8 restore exact calibration (lambda_gc=1.1495 / 1.1495, 0 / 0 FPs).
- Real 3-species bacterial genome mixture (E2): unstratified lambda_gc=407.9706 (1421 Holm rej) -> true strata lambda_gc=207.3984 (1314 rej), auto k=4 lambda_gc=206.834 (1305 rej), auto k=8 lambda_gc=205.8613 (1308 rej); unstratified min_effect d0=0.10/0.20 reduces rejections to 376/84.
- S. cerevisiae balanced chrI (39% GC) + chrMT (17% GC) E2: unstratified lambda_gc=26.3809 (727 rej) -> true strata lambda_gc=5.0648 (176 rej), auto k=4 lambda_gc=4.6042 (164 rej); matched i.i.d. null drops from lambda_gc=1.7485 (54 FPs) to 1.0071 (0 FPs) at auto k=4.

### S6 — Self-overlap, repeats, BARHL2 SELEX dups & P. falciparum soft-masking (`PASS`)
- Self-overlapping r=6 i.i.d. count variance (400 reps) matches Robin-Schbath-Waterman theory: AAAAAA emp=1.612 (theory=1.666), ACACAC emp=1.131 (theory=1.133), ACGTTC emp=1.014 (theory=1.000).
- Local tandem 4x segmental-duplication null (zero true interaction, 10 kbp clusters inside 100 kbp contigs): naive lambda_GC=5.06 (T1 G2/df=4.28, 16 FPs); 50k block-jackknife measures median_deff=4.07, restoring lambda_GC=1.16 (0 FPs) and Rao-Scott scale=4.12 (p=0.400). Conversely, cross-sequence 4x duplication (separate contigs) has naive lambda_GC=3.74 but block-jackknife median_deff=0.99 because copies span separate blocks.
- BARHL2 HT-SELEX (20000 raw -> 15033 unique, 24.8% PCR dups, Kish factor=4.40): on r=4 contiguous E3, naive T1 G2/df drops from 396.7 (raw) to 228.0 (dedup). Crucially, in unsorted file order macro-block jackknife yields median_deff=1.02 because scattered PCR copies average across blocks, whereas sequence-sorted blocks yield median_deff=5.79 — proving dedup_sequences=True is mandatory for SELEX/amplicon libraries.
- P. falciparum 3D7 5 Mbp slice (60.7% soft-masked lowercase repeats, GC=20.0%): on r=4 contiguous E3, lowercase_policy='mask' slashes naive T1 G2/df from 425.0 to 26.7 (Holm hits 111 -> 72), and 50k block-jackknife further reduces Holm hits on masked sequence to 54 (median_deff=2.00).
- Block-size recommendation (10k vs 50k vs 100k): default block_size=50_000 (with max_blocks=256) balances autocorrelation decay against Wishart block count B (on 5 Mbp, 50k gives B=100 -> 2nd-order Rao-Scott up to r=4 d_+=45, cleanly falling back to 1st-order at r=5 d_+=117; 10k risks splitting long tandem tracts while 100k drops B=50 below 2*d_+(4)=90). Always pair block_jackknife/Rao-Scott with dedup_sequences=True (SELEX/PCR) and lowercase_policy='mask' (soft-masked genomes).

### S7 — Exact E1 Tarone pruning ON vs OFF across r=2..5 & sparsity (`PASS`)
- Tarone pruning regime map (max_span=6, M_raw=8400, r=2..5): large pruning in sparse/skewed regimes (uniform N=2k -> R/M=0.772; extreme-AT GC=19% N=2k -> 0.324, N=20k -> 0.759), while dense corpora saturate at R/M=1.000 (uniform N>=20k -> 1.000; GC=19% N=200k -> 0.993). At larger max_span=9 (M_raw=87936), GC=19% prunes to R/M=0.369 at N=5k and 0.635 at N=20k.
- Exact E1 null FWER strictly controlled across all 4 regimes (n=30 reps, alpha=0.05): max empirical FWER = 0.033 across Holm, Tarone-Holm, and Bonferroni-Tarone (p_min <= p invariant passed 100% of replicates).
- Asymptotic E2 T2b + Tarone (mode='asymptotic') empirical null FWER ranged [0.033, 0.167] (elevated on sparse 3k-5k nulls due to asymptotic tail breakdown), confirming exact E1 is required for strict Tarone FWER.
- Planted-signal detection power gain (max_span=7, M_raw=21536, n=40 reps): Tarone-Holm matches or beats Holm across all 4 scenarios (power gain [+0.000, +0.050]), matching or exceeding Bonferroni-Tarone.

### S8 — Sequential orbit peeling ON vs OFF around strong planted words (`PASS`)
- Exact noise-free tables (r=3..5, lambda=0.5..1.5): peeling OFF produces 201 neighbour Holm FPs; peeling ON removes 100% (0 FPs) with max |delta_hat - lambda| = 3.21e-10.
- Across 36 identifiable single-word sequence configs (r=3..5, contig+gapped, single & palindromic both-strand, lambda=0.5..1.5), peeling OFF produces 1282 mask-Holm FPs (d_H=1: 380, d_H=2: 761, d_H=3: 139); peeling ON (peel_alpha=1e-3) reduces this to 2 total FPs (d_H=1: 1, d_H=2: 0, d_H=3: 1), with 36/36 peeled at peel_step=1 and median |delta_hat - lambda_true| = 0.0501.
- Identifiable dual planted words (6 cases, including 4 asymmetric d_H=1 adjacent pairs): peeling ON recovers 100% of both planted words at peel_step in {1,2} (True), cuts non-planted Holm FPs from 318 to 1, and improves mean |delta_hat - lambda| on d_H=1 pairs from 0.422 (unpeeled) to 0.180 (peeled; unmasked step-2 mean error=0.070).
- Alphabet-4 2-vs-2 fibre gauge symmetry documented (d_H(AAT,ATT)=1 palindromic double-strand & equal-strength d_H=1 pair ACGT+ACGA): enriching 2 of 4 cells in a 1D fibre by +lambda is algebraically equivalent to depleting the complementary 2 cells by -lambda; greedy peeling may peel the complementary pair with -lambda and zero out the remaining 2 cells cleanly with 0 non-fibre FPs.
- peel_alpha sensitivity: all three thresholds (1e-2, 1e-3, 1e-4) eliminate neighbour FPs (totals: 1e-2->2, 1e-3->2, 1e-4->2); on clean i.i.d. nulls (r=3..5), mean unintended peels/mask is 0.38 at peel_alpha=1e-3 vs 0.03 at peel_alpha=1e-4 (recommend default peel_alpha=1e-3 or 1e-4, max_peel=16).

### S9 — Equal-frequency differential interaction vs Rung-1 Fisher (`PASS`)
- Across all 9 equal-frequency signal scenarios (r=2..4, contiguous & gapped, positive & negative delta, single & both strands), fg/bg marginal frequency ratio stayed within 5.756% of 1.000.
- Rung-1 per-sequence Fisher power averaged 0.011 mask-Bonferroni (max 0.05, raw <= 0.25), whereas Damask C1 Rung-3 achieved >= 1.00 raw power (>= 0.90 mask-Bonferroni) with 100% correct joint_delta_diff sign recovery.
- In end-to-end run_contrast_scan (max_span=6, orders=2..4, global Holm FWER), all 3/3 planted gapped words were Holm-rejected with irreducible_rung=3 (A.C..G: within-order #1 (global #1, R1 p=0.039, R3 p_adj=1.68e-22), GA.T.C: within-order #1 (global #13, R1 p=0.066, R3 p_adj=7.19e-09), CG..T: within-order #1 (global #1, R1 p=0.108, R3 p_adj=2.03e-03)).
- Null control (delta=0.0, n_reps=20) showed Rung-3 raw FPR=0.00 and mask-Bonferroni FPR=0.00.

### S10 — Contrast calibration under GC mismatch, e5/e6 nulls & CTCF ChIP (`PASS`)
- Synthetic GC-mismatched null (fg 70% high-GC / bg 70% low-GC): unstratified C1 (lambda_gc=26.40, FWER=1.00) and unstratified perm max-T (FWER=1.00) fail; stratified perm max-T (true FWER=0.10, GC-binned FWER=0.10), matched C1 (lambda_gc=0.92, FWER=0.00), and large-ref 10x matched C2 (lambda_gc=1.15, FWER=0.20) restore calibration (whereas 1:1 matched C2 inflates to lambda_gc=1.49 because C2 ignores bg sampling variance unless bg >> fg).
- Real AT-rich P. falciparum 3D7 null (e5 pf3d7_n100__r0, GC=12.9%/13.2%): C1 lambda_gc=2.01, asymptotic Holm rejs=3, GC-stratified perm max-T rejs=0 (min p_adj=0.099).
- Real E. coli null screen (10 e6 units): median C1 lambda_gc=1.132 (range 0.76..1.36), Holm FWER=1/10, GC-stratified perm max-T FWER=1/10.
- Real GC-matched K562 CTCF ChIP-seq (fg vs bg1x, GC=57.8%/57.8%): 814 Holm-rejected words in r=2..4 (max_span=6); 8/10 top r=2..4 enriched words and 0/10 top r=5 contiguous words match canonical CTCF core CCACCAGGGGGCGC.

### S11 — Real-genome sanity (E. coli, H. influenzae, N. meningitidis, promoters, RBFOX2) (`CAVEAT`)
- E. coli K-12 MG1655 (4.64 Mbp, E3 scan 5.42s): CCAG/CTGG (Dcm/Chi core) ranked #1 in r=4 (E3 z=68.4, BJ z=51.6); Chi sub-words GCTG (E3 z=18.1) and GGTG (z=9.8) Holm-rejected; CTAG strongly depleted unpeeled (obs=1770 vs exp=5875.6, z=-46.5, BJ z=-48.9), while aggressive max_peel=16 triggers a step-10 C*AG 2-cell alias (CTAG vs CAAG) under E3; Dam GATC (obs=38248 vs 3-mer lattice exp=41270.0, z=-20.1) is absorbed by codon-enriched 3-mer sub-masks (GAT/ATC/GA.C/G.TC).
- H. influenzae USS (AAGTGCGGT, E3 10.44s): 9/20 top E3 hits match USS (best global rank #5 ACCG, best gapped rank #7 AG..CG).
- N. meningitidis DUS (GCCGTCTGAA, E3 21.54s): 5/20 top E3 hits match DUS (best global rank #4 CTGA, best gapped rank #7 C.TCT.A).
- E. coli promoters vs randoms (CRLF verified=True, 7513 pos / 7513 neg, C1 9.55s): -10 core TAT is rank #11 globally at Rung 3 (G2=315.7, p_adj=7.82e-67, R1 p=0.089), while longer -10/-35 4-mers (TAAT R1 p=7.98e-04, TTGA R1 p=7.11e-15, TGAC R1 p=1.65e-08) peak at Rung 1-2 and cancel at Rung 3.
- RBFOX2 RNA Bind-n-Seq (50k bound vs 50k input, single-strand RNA, 13.24s): ENCFF002DHC on disk has raw GCATG fold-enrichment 1.026x (0.0400 vs 0.0390, matching the ~14 nM low-conc RBNS point); GCAT r=4 shows nominal Rung-3 enrichment (p=0.018, delta=+0.069) and GCATG r=5 is positive (delta=+0.116) vs revcomp CATGC (delta=-0.038).

## 3. Empirical Resolution of Proposal `[open]` Questions & Phase-4 Defaults

| Proposal `[open]` Question / Design Choice | Evidence Source | Locked Default / Guidance for Phase 4 |
|---|---|---|
| **Self-conjugate & palindromic double-strand correction** (§3, `CRITICAL-1`) | `S1`, `S8` | Exact `0.5 * G^2` on `d_+(r)` for `T1`, orbit blanking `{a, rc(a)}` for `T2a`/peeling, `Sigma_aa + Sigma_{a,rc(a)}` for `T2b` (exact `mean(G^2)/df` near `1.0`). |
| **Exact vs approx `(3/4)^r` leverage** (§4.2) | `S1` | Always use exact `NullSpaceFisher` Haberman leverage (`ker(B[S_0])`); `(3/4)^r` fails severely on skewed GC corpora. |
| **`E3` vs `E4` & smaller-span gapped explainers** (§4.5, `Q1`) | `S2` | Default `E3` (`m = min(r-1, span-2)`) for large spans; pair with `E4` (`e4_max_span=8`) as strict confirmation when wider-span gapped shadows of same-order sparser patterns are suspected. Note strand-symmetry requirement in `both`-strand mode. |
| **`E3` estimated-prior variance correction** (§4.5, Pierce 1982) | `S2` | In-sample `E3` estimation mildly deflates null `G^2` (tracked accurately by `loo_ipf_e3_variance`, slightly conservative). Retain `E3` nominal/block-jackknife and report LOO diagnostic when interpreting borderline masks. |
| **Real-genome `2^r` alphabet-collapse leak & role of §4.4** (`Q2`) | `S4` | Keep full `4^r` (`E2`/`E3`) as primary null. Reserve `E1` (`2^r` exact 1D fibre) for sparse-cell confirmation / Tarone pruning, or pair `E1` with `delta_0 >= 0.10–0.15` on multi-Mbp eukaryotic/codon-rich corpora. |
| **GC-mixture stratification vs `delta_0`** (§5) | `S5`, `S10` | Apply `gc_cmh` first targeting bin width `<= 6–8%` GC (`n_strata=8` default), optionally paired with `delta_0 = 0.05–0.10` on very large genomes. |
| **Overlap, repeat families, PCR duplicates & soft-masking** (§5) | `S6` | Default `block_size=50_000` (`max_blocks=256`) with `block_jackknife` / `rao_scott`; enforce `dedup_sequences=True` for amplicon/SELEX libraries and `lowercase_policy="mask"` for soft-masked genomes. |
| **Tarone pruning exact vs asymptotic** (§6) | `S7` | Default Tarone strictly to exact conditional `E1` / `2^r × 2` fibres (big pruning gain on sparse/AT-rich corpora with `FWER <= alpha`). Do not enable asymptotic `E2` + Tarone on sparse tables. |
| **Sequential orbit peeling defaults** (§4.2) | `S8`, `S11` | Default `peel_alpha=1e-3` (conservative `1e-4`), `max_peel=16` on sparse hits; note the real-genome *E. coli* `r=4` step-10 `C*AG` 2-cell alias caveat when peeling densely enriched masks. |
| **Contrast ladder & composition-mismatch calibration** (§7) | `S9`, `S10` | Default `C1` Rung 3 with GC-stratified sequence-label permutation max-T when corpora differ in GC; reserve `C2` prior mode for `bg >> fg` reference corpora. |
