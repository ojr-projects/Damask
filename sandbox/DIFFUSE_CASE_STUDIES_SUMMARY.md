# Damask Phase 4B Case Studies Summary (CS1–CS5)

Generated programmatically by `sandbox/summarize_case_studies.py`.

| Case | Status | Runtime | Description |
|---|---|---:|---|
| `CS1` | **COMPLETED** | 10.3 s | Human 5' UTR MPRA (GSM3130436) |
| `CS2` | **COMPLETED** | 11.4 s | Vaishnav yeast random promoters |
| `CS3` | **PASS** | 26.8 s | C10 E. coli CDS surrogates + e5/e6 null screens |
| `CS4` | **PASS** | 2.9 s | Focal/Hybrid/Diffuse triad + spike-in recovery |
| `CS5` | **COMPLETED** | 2.3 s | Junction-cropped human 5'/3' splice sites |

## Findings

### CS1: Human 5' UTR MPRA (GSM3130436) (`COMPLETED`)
- CS1 unique UTRs (total>=100, trim_3p=9): 245504; decile C1 (r>=3) disc rej=0, conf rej=0, base-shuffled ctrl rej=0
- uATG prevalence (direct count, no r=3 mask tested): low MRL=98.4% vs high MRL=25.4%; uATG-filtered (n=96/grp, weak evidence) r=4 rej=0, d=4,5 sig=0/2 (RNA base-pairing claim retracted)
- C5 continuous rl trend (r>=3): 1/3 testable masks
- lsgkm (cluster-split): available=True, auc=0.9139893333333333, p=1.2505284766313446e-169

### CS2: Vaishnav yeast random promoters (`COMPLETED`)
- CS2 unique 80-bp promoters: 71103; decile C1 (r>=3) disc rej=200, conf rej=190, base-shuffled ctrl rej=0
- CS2 family structure (DMK-D11): 75.6% reads in multi-seq clusters; one-per-family (n=3289) rej=79
- C5 continuous expression trend (r>=3): 3/3 testable masks
- lsgkm (cluster-split): available=True, auc=0.9953463234248329, p=7.497823947412262e-136

### CS3: C10 E. coli CDS surrogates + e5/e6 null screens (`PASS`)
- C10 CDS vs within_seq_base_shuffle: rej=124, regimes={'[0, 1, 2]': 'diffuse', '[0, 1, 3]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- C10 CDS vs markov2_5kb: rej=57, regimes={'[0, 1, 2]': 'null', '[0, 1, 3]': 'concentrated', '[0, 1, 2, 3]': 'diffuse'}
- C10 CDS vs markov3_5kb: rej=0, regimes={'[0, 1, 2]': 'null', '[0, 1, 3]': 'null', '[0, 1, 2, 3]': 'null'}
- C10 CDS vs dinuc_shuffle: rej=111, regimes={'[0, 1, 2]': 'diffuse', '[0, 1, 3]': 'concentrated', '[0, 1, 2, 3]': 'diffuse'}
- C10 CDS vs codon_free: rej=42, regimes={'[0, 1, 2]': 'concentrated', '[0, 1, 3]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- C10 CDS vs codon_junc: rej=48, regimes={'[0, 1, 2]': 'concentrated', '[0, 1, 3]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- e5 null screen: 2/80 = 0.025
- e6 null screen (100 modules): 10/200 = 0.050

### CS4: Focal/Hybrid/Diffuse triad + spike-in recovery (`PASS`)
- CS4 genome ecoli: regime=diffuse, f1=0.196, rej=100 (expected diffuse at r=4)
- CS4 genome hinf: regime=diffuse, f1=0.207, rej=103 (expected diffuse at r=4)
- CS4 genome nmen: regime=diffuse, f1=0.216, rej=104 (expected diffuse at r=4)
- CS4 MAX HT-SELEX focal contrast (cycle 3, fg=MAX_TGACCT20NGA_Y_3_ERR195307.fastq.gz, bg=ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz): regime=concentrated, f1=0.661, rej=43, top=['CACG', 'ACGT', 'CGCG', 'CGTA']
- CS4 CDS vs intergenic: rej=16, regimes={'[0, 1, 2]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- CS4 RegulonDB promoters vs intergenic: rej=4, regimes={'[0, 1, 2]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- CS4 spike-in recovery (default n_seqs=None): [(0.0, 0.00039314516129032237, False), (20.0, 0.0017237903225806456, False), (60.0, 0.0037600806451612914, False), (150.0, 0.005756048387096771, True)]

### CS5: Junction-cropped human 5'/3' splice sites (`COMPLETED`)
- 5'SS cropped [17:26]: disc rej=8, conf rej=3, col-permuted rej=5 (r3 G2 obs=137.5 vs colperm=132.7), base-shuf rej=0, lsgkm auc=0.9759791490560721
- 3'SS cropped [8:23]: disc rej=7, conf rej=6, col-permuted rej=0 (r3 G2 obs=161.1 vs colperm=61.0), base-shuf rej=0, lsgkm auc=0.771192

