# Damask Phase 4B Case Studies Summary (CS1–CS5)

Generated programmatically by `sandbox/summarize_case_studies.py`.

| Case | Status | Runtime | Description |
|---|---|---:|---|
| `CS1` | **PASS** | 12.3 s | Human 5' UTR MPRA (GSM3130436) |
| `CS2` | **PASS** | 6.4 s | Vaishnav yeast random promoters |
| `CS3` | **PASS** | 29.2 s | C10 E. coli CDS surrogates + e5/e6 null screens |
| `CS4` | **PASS** | 2.0 s | Focal/Hybrid/Diffuse triad + spike-in recovery |
| `CS5` | **PASS** | 1.2 s | Junction-cropped human 5'/3' splice sites |

## Findings

### CS1: Human 5' UTR MPRA (GSM3130436) (`PASS`)
- CS1 unique UTRs (total>=100, trim_3p=9): 245504; decile C1 disc rej=20, conf rej=22
- Confirmed mask regimes: [([0, 1], 'hybrid', 'hybrid', 'RY_all'), ([0, 2], 'multi_motif', 'hybrid', 'KM_all'), ([0, 3], 'hybrid', 'multi_motif', 'SW_all'), ([0, 4], 'multi_motif', 'focal', 'WC_pair'), ([0, 5], 'multi_motif', 'focal', 'GU_wobble_orth'), ([0, 7], 'diffuse', 'null', 'RY_all'), ([0, 1, 2, 3], 'diffuse', 'diffuse', 'SW_all')]
- C5 continuous rl trend: 4/7 sig masks
- lsgkm (cluster-split): available=True, auc=0.9139893333333333, p=1.2505284766313446e-169

### CS2: Vaishnav yeast random promoters (`PASS`)
- CS2 unique 80-bp promoters: 71103; decile C1 disc rej=33, conf rej=35
- C5 continuous expression trend: 7/7 sig masks
- Confirmed regimes: [([0, 1], 'hybrid', 'hybrid'), ([0, 2], 'diffuse', 'diffuse'), ([0, 3], 'hybrid', 'hybrid'), ([0, 5], 'diffuse', 'diffuse'), ([0, 1, 2], 'diffuse', 'diffuse'), ([0, 1, 3], 'diffuse', 'diffuse'), ([0, 2, 4], 'diffuse', 'diffuse'), ([0, 1, 2, 3], 'diffuse', 'diffuse')]
- lsgkm (cluster-split): available=True, auc=0.9953463234248329, p=7.497823947412262e-136

### CS3: C10 E. coli CDS surrogates + e5/e6 null screens (`PASS`)
- C10 CDS vs markov2_5kb: rej=73, regimes={'[0, 1, 2]': 'null', '[0, 1, 3]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- C10 CDS vs markov3_5kb: rej=0, regimes={'[0, 1, 2]': 'null', '[0, 1, 3]': 'null', '[0, 1, 2, 3]': 'null'}
- C10 CDS vs dinuc_shuffle: rej=111, regimes={'[0, 1, 2]': 'diffuse', '[0, 1, 3]': 'multi_motif', '[0, 1, 2, 3]': 'diffuse'}
- C10 CDS vs codon_free: rej=42, regimes={'[0, 1, 2]': 'hybrid', '[0, 1, 3]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- C10 CDS vs codon_junc: rej=48, regimes={'[0, 1, 2]': 'multi_motif', '[0, 1, 3]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- e5 null screen: 2/80 = 0.025
- e6 null screen (100 modules): 10/200 = 0.050

### CS4: Focal/Hybrid/Diffuse triad + spike-in recovery (`PASS`)
- CS4 genome ecoli: regime=diffuse, f1=0.195, rej=111 (expected diffuse at r=4)
- CS4 genome hinf: regime=diffuse, f1=0.208, rej=100 (expected diffuse at r=4)
- CS4 genome nmen: regime=diffuse, f1=0.216, rej=96 (expected diffuse at r=4)
- CS4 MAX HT-SELEX focal contrast: regime=hybrid, f1=0.669, rej=47, top=['CACG', 'CGCG', 'ACGT', 'CGTC']
- CS4 CDS vs intergenic: rej=16, regimes={'[0, 1, 2]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- CS4 RegulonDB promoters vs intergenic: rej=4, regimes={'[0, 1, 2]': 'diffuse', '[0, 1, 2, 3]': 'diffuse'}
- CS4 spike-in recovery (default n_seqs=None): [(0.0, 0.00039314516129032237, False), (20.0, 0.0017237903225806456, False), (60.0, 0.0037600806451612914, False), (150.0, 0.005756048387096771, True)]

### CS5: Junction-cropped human 5'/3' splice sites (`PASS`)
- 5'SS cropped [17:26]: disc rej=20, conf rej=25, lsgkm auc=0.9759791490560721
- 3'SS cropped [8:23]: disc rej=11, conf rej=12, lsgkm auc=0.7726242011956298

