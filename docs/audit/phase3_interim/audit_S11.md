# Damask Phase 3 interim audit — S11 (real-genome sanity)

Auditor: Claude Opus 5.5, read-only, commit 906443a. No repo file was edited. Driver was NOT re-run in place. Scratch scripts: /tmp/claude-1000/s/873360028418/scratchpad/{peel.py,gatc.py,chance.py,promo.py,promo2.py,rbns.py}.

Bottom line: S11 should not be CAVEAT. Applied honestly, IMPLEMENTATION_PLAN.md:215 ("recovers canonical over-/under-represented words") gives: CTAG recovered; USS and DUS partly recovered (better than chance); Dcm, Chi and RBFOX2 not recovered or not testable; the promoter sub-test is not a valid positive control. The default peeling configuration also produces a sign-reversed, Holm-significant false discovery (CAAG) on E. coli. The status should be FAIL or INCONCLUSIVE, with CTAG, USS and DUS reported as the real successes.

---

## Findings

### 1. [CRITICAL] [BLOCKING] Default peeling outputs a false, sign-reversed CAAG over-representation in E. coli. The "aggressive" setting is actually the default.
- Evidence: I re-ran the E. coli r=4 contiguous mask (`peel.py`). Peel order under E3 is CCAG(1), CGAG(2), AAAA, GCCC, CCTC, GACC, AGCA, GAAA, ATCC, then **CAAG(10) with signed G²=+523.1424041559, z=+21.79, p=8.77e-116**. CTAG is left with exp=obs=1770, z=0, p=1.
- Unpeeled E3 (`gatc.py`) says the opposite: **CAAG obs=19330 vs exp=24131.7, z=−48.9**, so CAAG is strongly under-represented.
- Mechanism (confirmed): CCAG and CGAG were peeled at steps 1–2. That leaves only CAAG and CTAG free in the {0,2,3} margin line C.AG. Freeing either cell forces the other to fit exactly, so the two augmented models are identical and |G²| ties at the 1e-12 level. E2 picked CTAG; E3 picked CAAG because of floating-point noise. The CTAG deficit then shows up as a CAAG "excess".
- The algebraic tie is real (REVIEW_LOG pass 4 has the algebra right). Its consequence was missed: the default output reports a Holm-rejected **enrichment** of a word that is depleted.
- `max_peel=16` is the default (`pipeline.py:594`; `peel_alpha=1e-3`, `types.py:615`). Calling it "aggressive max_peel=16" (S11 narrative, VALIDATION_SUMMARY §3 row "Sequential orbit peeling defaults") is misleading. That row also locks 16 as the Phase-4 default.
- Fix:
  - Detect when a peel candidate's augmented model coincides with another's: compare leverage/fibre after peeling, or treat |ΔG²| < tol·G² as a tie.
  - Report an alias class, e.g. {CTAG, CAAG | C.AG line}, instead of choosing arbitrarily, and never report a sign for one member alone.
  - Alternatively, stop peeling in a margin line that has ≤ 2 free cells.
  - Add a regression test on this exact E. coli case.

### 2. [MAJOR] [BLOCKING] Non-identifiable words are reported as z=0, p=1, delta=0 and still count in the Holm family
- Evidence: `stats.py:871-879` initialises `z_all=0` and `p_all=1`, and changes them only for `identifiable` rows.
- In the default output, E. coli CTAG (the most depleted canonical tetranucleotide) is reported as p=1, peel_step=0 (`canonical_signals.Depleted_CTAG.E3_peel16`). Only `g2_1=null` hints at a problem.
- Fix: emit NaN p/z, add an `aliased_with`/`non_identifiable` flag, and exclude these rows from `family_size`.

### 3. [MAJOR] [BLOCKING] The CAVEAT gate turns failures into caveats
- Evidence (run_s11_real_genomes.py:730, 740-743, 751-766):
  - `ec_gatc_cancelled_by_3mers = delta_hat <= 0`: the "failed to see GATC enrichment" outcome is defined as a caveat, so GATC can never FAIL.
  - `rbfox2_low_conc_caveat = fold < 1.10`: "no signal" is defined as a caveat.
  - `rbfox2_direction_ok` is **not** in `core_all_ok`, so RBFOX2 cannot cause FAIL under any outcome.
  - The Dcm and Chi checks were narrowed to 4-mer sub-words that happen to pass (see 4 and 5). The real Dcm/Chi words are depleted or null and are not gated.
  - Thresholds `hinf/nmen: >=5/20 and best rank <=5` (lines 731-732) sit exactly at the observed values (H.inf best rank 5; N.men 5/20). They were written in the same commit as the results (d580345), so they cannot be shown to be pre-registered.
- Fix: pre-register a pass/fail rule for each target in the plan. Report S11 as FAIL/INCONCLUSIVE for Dcm, Chi and RBFOX2, and PASS for CTAG, USS and DUS.

### 4. [MAJOR] [WORDING] "CCAG/CTGG (Dcm/Chi core) ranked #1" is attributed to the wrong cause; the scan's own Dcm results contradict it
- Evidence:
  - Dcm site CCWGG as a 5-mer, unpeeled E3: CCAGG obs=12050 vs exp=13091, **z=−29.8, depleted**. Peeled: z=−1.66, not rejected.
  - Gapped CC.GG: z=−19.2 unpeeled, −5.3 peeled, **depleted**.
  - The CCAG excess over the 3-mer lattice is 7,656 counts. Chi (~1,000 sites, inference) cannot account for it, and Dcm 5-mers are under-represented given CCAG.
  - The likeliest driver is codon usage: CTG (Leu) and CAG (Gln) are the top E. coli codons (inference). CAG 3-mer z=+154 (`gatc.py`).
- Fix: drop the "Dcm" label. Report Dcm CCWGG as under-represented, or not recovered, relative to the 4-mer lattice.

### 5. [MAJOR] [WORDING] Chi (GCTGGTGG) was never tested; "Chi sub-words Holm-rejected" overstates
- Evidence:
  - The 8-mer is never scanned (max r=5).
  - Every Chi 5-mer is null or depleted. Peeled: GCTGG −0.9, CTGGT −6.1 (depleted, rejected), TGGTG −1.3, GGTGG −0.35. Gapped GCT..TG +0.28, GCT.G..G −2.1.
  - The two "rejected" 4-mers are generic. GCTG=CAGC includes codon CAG. GGTG is significant only after 15 conditioning peels (unpeeled z=2.57, not rejected, BJ z=2.26).
- Fix: test r≥6–8 Chi masks (e.g. with E3/E4 lattice nulls), or report Chi as not recovered.

### 6. [MAJOR] [WORDING] "Dam GATC is absorbed by codon-enriched 3-mer sub-masks" is unsupported and internally inconsistent
- Evidence:
  - GATC unpeeled E3 delta=−0.27, z=−20.1, BJ z=−16.0. That is significant under-representation, not absorption (absorption would give delta≈0).
  - Of the named sub-masks, ATC/GAT are enriched (z=+30.0), but **GA.C/G.TC are depleted (z=−7.45)**, not "codon-enriched" (`gatc.py`).
  - In the default peeled output GATC is z=−3.0, p_adj=1.
  - Inference: GATC is not a well-established strongly over- or under-represented word in E. coli. Dam methylation does not by itself predict a frequency skew, so no expected direction was pre-registered.
- Fix: report "GATC under-represented relative to the 3-mer lattice (z=−20)", or drop GATC as a positive control.

### 7. [MAJOR] [BLOCKING] The promoter sub-test is not a valid motif positive control: the "randoms" are per-sequence shuffles of the promoters
- Evidence (`promo.py`, `promo2.py`):
  - All 7,513 `_0` sequences have exactly the base composition of a `_1` sequence, and mononucleotide frequencies are identical (A 0.27547 in both groups).
  - DEV_DATA_CATALOG.md:23 calls them "random non-promoters", which is inaccurate.
  - C1 therefore contrasts real DNA with shuffled DNA. The top 15 are dinucleotide or structure words (AA, C.G, GC, TG, TGG, CTG …), matching dinucleotide ratios AG 0.80, TA 0.81, GC 1.24.
  - Raw TATAAT promoter/shuffle ratio is 0.966 and TATA is 0.71, i.e. the -10 box is *not* enriched in unanchored counts. TATAAT (±1 mismatch) is positional: 346 at position 48 vs ~80 at any position in shuffles.
  - "-10 core TAT rank #11" has R1 p=0.089 and a raw ratio of 0.962. It is a Rung-3 lattice effect, not -10 recovery.
  - All -35 sub-words are negative at Rung 3 (TTG jd −0.126, rejected; TTGA −0.054; TGAC −0.068). TTGACA raw ratio is 1.046.
  - `matches_minus10_or_minus35` on the top 15 is at chance: 6 observed vs 4.78 expected for random 6-mer pairs, P=0.33.
  - The `promo_ok` gate uses two-sided `rung1_p<1e-6` with no sign check. The direction happens to be positive (raw TTGA 1.24, TGAC 1.19).
- Fix: drop the sub-test or use a positional (C6) design. Correct the catalog description.

### 8. [MAJOR] [WORDING] RBFOX2: recovery failed or was untestable, and it is labelled a caveat with a "direction consistent: true" check
- Evidence:
  - GCATG r5: jd=+0.116, rung3 p=0.095, **p_adj=1**, rank 51/1024.
  - GCAT r4: rung3 p=0.018, p_adj=1.
  - Only 5 Holm rejections in the entire scan, and the r=5 top 10 are noise (all p_adj=1).
  - The direction check passes on coin-flip evidence.
- Low-concentration claim, checked independently on 1M reads trimmed to 40 nt (`rbns.py`):
  - GCATG R=1.014, TGCATG R=1.087, and the top words are poly-A/T (~1.18–1.25). This matches the ENCFF002DFE/DFF 14 nM column (GCATG 1.015, TGCATG 1.072, AAAAA 1.156).
  - So "low concentration (~14 nM)" is **true**. The driver only asserted it (it never reads the TSVs or metadata) and used a different metric (fraction of reads containing GCATG).
  - The TSVs show GCATG R=13.5 at 365 nM. The chosen file cannot test recovery.
- Additional defect: reads are **untrimmed**. 50 nt reads end in the 3' adapter TGGAATTCTC (≈97% of reads). Junction k-mers (GGATTC, TGGATT, R≈1.29 untrimmed) appear only because of this.
- Fix: label the sub-test NOT TESTED or FAIL, trim to the 40 nt random region, and use the 121–365 nM library.

### 9. [MAJOR] [WORDING] The narrative claim that Damask recovers motifs in "CTCF ChIP-seq" is false (cross-reference to S10)
- Evidence: s10 JSON `part4_ctcf_chip_positive`. The "8/10 matches" are 2–3-mers (CG, GC, CGC, A..G, C....G), which match a 14-mer core almost trivially. 0/10 top r=5 words match. The narrative bundles CTCF into "recovers canonical contiguous and gapped motifs".
- Fix: remove CTCF from the recovery claim, or add a chance-corrected match statistic.

### 10. [MINOR] [WORDING] "full multi-megabase genome scans finish in seconds" is overstated
- Evidence:
  - E. coli E3 took 4.14 s for 23 masks (all r=2–4 at span ≤6, plus 5 targeted r=5).
  - N. men took 16.9 s and H. inf 7.83 s for 24–25 masks (r=4,5 at span ≤7, plus targeted).
  - These are restricted mask families, not full scans at span 10–12. N. men exceeds the plan's ~2 s/scan micro-benchmark gate (IMPLEMENTATION_PLAN.md:87) by ~8×. Thread count was not recorded.
- Fix: state the mask family, orders, spans and threads next to each runtime.

### 11. [MINOR] Targeted gapped masks were chosen with knowledge of the motif
- Evidence: driver lines 683-702. For USS and DUS, masks were picked with the motif in hand and added to the family. Their within-mask ranks (2–4/1024) are fine, but they are not discovery evidence.
- Also: USS core 4-mers are weak or opposite in sign: GTGC z=−1.1, GCGG z=−12.5 (depleted), AAGT z=2.4 (n.s.). DUS: GTCT z=−4.9 (depleted), TGAA −1.3, gapped GC.G.C.G −1.8.
- Fix: report this. Recovery of 9–10-mers at r≤5 is fragmentary by construction.

### 12. [NOTE] Correct behaviour confirmed
- USS and DUS beat chance (`chance.py`, 3,000 random motifs per null, using the driver's own `_matches_motif`):
  - USS 9/20 vs expected 0.54 (uniform 9-mers, P(≥9)=3e-4; shuffled-USS null P=1.3e-3).
  - DUS 5/20 vs 0.73 (P=0.006; shuffled P=0.009).
  - "Best rank ≤5" alone is weak evidence: 12–26% by chance.
- CTAG depletion: obs 1770 vs exp 5875.6, z=−46.5, BJ z=−48.9. Valid, and consistent with the known E. coli CTAG avoidance (inference).
- The C.AG alias tie is genuinely algebraic, not an IPF or arithmetic bug. Values reproduced: E2 −523.1424041566, E3 +523.1424041559.
- Inputs are clean:
  - CRLF parse: 0 invalid bases, all lengths 81.
  - The genomes contain no non-ACGT bases.
  - The RBFOX2 bound file is a single barcode (TGACCAG), and the input file is a single barcode (GGCTACG).
  - RNA is scanned in strand_mode="single" (reads are already DNA letters).
- Every number in `key_findings` matches the JSON keys. Strings are interpolated from them (fixed in 906443a).

---

## Files inspected
- sandbox/run_s11_real_genomes.py (full)
- sandbox/results/s11_real_genomes.json (all sections)
- sandbox/VALIDATION_SUMMARY.md (S10, S11, §3)
- sandbox/results/s10_contrast_calibration.json (CTCF part only)
- src/damask/stats.py:840-900, 1174-1360 (Haberman scoring, peeling selection)
- src/damask/pipeline.py (grep: max_peel default)
- src/damask/types.py (grep: peel_alpha)
- docs/IMPLEMENTATION_PLAN.md (S11 rows)
- docs/REVIEW_LOG.md pass-4 row
- docs/DEV_DATA_CATALOG.md (relevant rows)
- External data: the ENCFF002DF{E,F,G}.tsv headers and target rows, both RBNS FASTQ heads plus 1M reads each, the promos_with_randoms E. coli FASTA

## Files not inspected
- src/damask/priors.py (E3 order/transfer matrix)
- src/damask/contrasts.py (Rung definitions)
- calibration.py, ipf.py, io.py, counting.py, fibre.py, multiplicity.py
- src/cpp/*
- tests/*
- sandbox/summarize_validation.py
- source_data proposal
- Other S-drivers
- E. coli GFF (no codon-position stratification was run, so the codon attribution in findings 4 and 6 is inference, not a verified result)
