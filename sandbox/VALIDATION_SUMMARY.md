# Damask Validation Summary (Consolidated, Opus 5.6 P4-X10)

Generated programmatically by `sandbox/summarize_validation.py` from the three consolidated JSON result files.

## 1. Suite Overview

| Suite | Status | Runtime | OMP Threads | Scope |
|---|---|---:|---:|---|
| `validate_nulls.json` | **PASS** | 26.4 s | 4 | Null calibration, P4-B3/B4/B6/B9/B11/B12/B22, Beta(5,3) vs Beta(30,50) |
| `validate_power_and_regimes.json` | **PASS** | 4.3 s | 4 | Joint max-T S9, P4-B1 focal recovery, X1 confusion, P4-B13 G8 |
| `validate_real_data.json` | **PASS** | 31.1 s | 4 | E. coli CTAG/alias + Markov-2 neg ctrl, USS, DUS, MAX, max_span=12 bench |

## 2. Detailed Checks & Key Findings

### `validate_nulls.json` (PASS)
- Total checks: 24, passed: 24/24
- gcrep oracle explore=119/120 vs default scan_background=7/120
- Beta(5,3) vs Beta(30,50) unstratified=78/100 vs stratified=6/100
- Unaligned isochores r=2 descriptive=0/80, r=3 calibrated=3/80

| Check | Passed | Details |
|---|---|---|
| `b22_isotr_b10_a0025` | PASS | 0/400 = 0.0000 (Wilson 95% [0.000, 0.010]) |
| `b22_isotr_b10_a05` | PASS | 11/400 = 0.0275 (Wilson 95% [0.015, 0.049]) |
| `b22_isotr_b40_a0025` | PASS | 0/400 = 0.0000 (Wilson 95% [0.000, 0.010]) |
| `b22_isotr_b40_a05` | PASS | 12/400 = 0.0300 (Wilson 95% [0.017, 0.052]) |
| `b22_rank1_b24_a0025` | PASS | 1/400 = 0.0025 (Wilson 95% [0.000, 0.014]) |
| `b22_rank1_b24_a05` | PASS | 21/400 = 0.0525 (Wilson 95% [0.035, 0.079]) |
| `b22_rank1_b64_a0025` | PASS | 1/400 = 0.0025 (Wilson 95% [0.000, 0.014]) |
| `b22_rank1_b64_a05` | PASS | 19/400 = 0.0475 (Wilson 95% [0.031, 0.073]) |
| `beta_gc_mismatch_stratified` | PASS | 6/100 = 0.0600 (Wilson 95% [0.028, 0.125]) |
| `beta_gc_mismatch_unstratified` | PASS | 78/100 = 0.7800 (Wilson 95% [0.689, 0.850]) |
| `c4_matched_pairs` | PASS | 5/200 = 0.0250 (Wilson 95% [0.011, 0.057]) |
| `c5_selex_4x_r4` | PASS | 9/200 = 0.0450 (Wilson 95% [0.024, 0.083]) |
| `c6_gcgrad_tandem` | PASS | 11/200 = 0.0550 (Wilson 95% [0.031, 0.096]) |
| `c7_gskew_tandem` | PASS | 8/200 = 0.0400 (Wilson 95% [0.020, 0.077]) |
| `direct_bj_sparse_guard` | PASS |  |
| `gcrep_oracle_explore` | PASS | 119/120 = 0.9917 (Wilson 95% [0.954, 0.999]) |
| `gcrep_r3_scan_background` | PASS | 7/120 = 0.0583 (Wilson 95% [0.029, 0.116]) |
| `iid_r3_scan_background` | PASS | 19/400 = 0.0475 (Wilson 95% [0.031, 0.073]) |
| `k3_tandem_1class_pairwise` | PASS | 4/200 = 0.0200 (Wilson 95% [0.008, 0.050]) |
| `markov2_gapped_r3_e3` | PASS | 9/400 = 0.0225 (Wilson 95% [0.012, 0.042]) |
| `sparse_e4_guard` | PASS |  |
| `tandem_1to5_contrast_max_t` | PASS | 3/120 = 0.0250 (Wilson 95% [0.009, 0.071]) |
| `unaligned_isochores_r2_descriptive` | PASS | 0/80 = 0.0000 (Wilson 95% [0.000, 0.046]) |
| `unaligned_isochores_r3_gc_bj` | PASS | 3/80 = 0.0375 (Wilson 95% [0.013, 0.105]) |

### `validate_power_and_regimes.json` (PASS)
- S9 joint max-T: null=0/25, power=25/25
- P4-B1 focal recovery: gc_cmh=8/8, E4=8/8
- X1 accuracy=0.895 (94/105), subtype=1.000 (34/34)
- P4-B13 G8: motif_flagged=0, gcdomain_flagged=4

| Check | Passed | Details |
|---|---|---|
| `p4_b13_g8_gcdomain_caught` | PASS | flagged=4 |
| `p4_b13_g8_motif_no_false_flag` | PASS | flagged=0 |
| `p4_b1_e4_focal` | PASS | k=8, n=8, rate=1.0 |
| `p4_b1_gc_cmh_focal` | PASS | k=8, n=8, rate=1.0 |
| `s9_joint_max_t_null` | PASS | 0/25 = 0.0000 (Wilson 95% [0.000, 0.133]) |
| `s9_joint_max_t_power` | PASS | k=25, n=25, rate=1.0 |
| `x1_four_label_accuracy` | PASS | correct=94, total=105, accuracy=0.8952 |
| `x1_pre_peel_subtype_accuracy` | PASS | correct=34, total=34, accuracy=1.0 |

### `validate_real_data.json` (PASS)
- E. coli CTAG/CAAG alias group (T2a_alias_group)=True; CCAG unpeeled_z=+68.40
- E. coli pooled Markov-2 neg ctrl [(0,1,3),(0,1,2,3)] rejected=0
- E. coli max_span=12 orders=(3,4) timed benchmark: 28.66 s, 125 masks, 2216 rejections
- H. influenzae USS AAGTGCGGT (raw count ratio vs Markov-2 surrogate): obs=1545, mk2=19, ratio=81.3x, scan_rej=119, core_top10=True
- N. meningitidis DUS GCCGTCTGAA (raw count ratio vs Markov-2 surrogate): obs=1915, mk2=6, ratio=319.2x, scan_rej=88, core_top10=True
- MAX HT-SELEX r=4 contrast (bg=ZeroCycle_TAGCGA20NCG_0_0_ERR195858.fastq.gz): 49 rejections (top: ['CACG', 'ACGT', 'CGCG', 'CGCA', 'CGTC', 'CACC'])

| Check | Passed | Details |
|---|---|---|
| `ecoli_ctag_caag_alias` | PASS | caag_kind=T2a_alias_group, ctag_kind=T2a_alias_group, ccag_unpeeled_z=68.4001 |
| `ecoli_markov2_neg_ctrl` | PASS | n_rejected=0 |
| `ecoli_max_span12_bench` | PASS | elapsed_sec=28.6606, n_masks=125, n_words=23080, n_rejected=2216 |
| `hinf_uss_enrichment` | PASS | obs=1545, mk2_exp=19, fold=81.3158, scan_n_rejected=119, top10_enriched=['CCGC', 'AACA', 'AATA', 'CGAC', 'CGCC', 'CGAG', 'GCGA', 'GATA', 'CTAA', 'AAGT'], scan_has_uss_core=True |
| `max_selex_cacgtg` | PASS | bg_file=ZeroCycle_TAGCGA20NCG_0_0_ERR195858.fastq.gz, fg_file=MAX_TGACCT20NGA_Y_3_ERR195307.fastq.gz, n_rejected=49, has_cacg_or_acgt=True, top_hits=['CACG', 'ACGT', 'CGCG', 'CGCA', 'CGTC', 'CACC'] |
| `nmen_dus_enrichment` | PASS | obs=1915, mk2_exp=6, fold=319.1667, scan_n_rejected=88, top10_enriched=['CAGG', 'CAAG', 'CTGA', 'CTCA', 'ATCC', 'ATCG', 'GACA', 'ACGG', 'ACCT', 'AACC'], scan_has_dus_core=True |

