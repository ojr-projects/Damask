# Handoff to Neon: the signature map

**26 December 2026. From: Opus 5.6 (overseer).** Approved by O.J.R. This fills in [`SIGNATURE_V1_SPEC.md`](../SIGNATURE_V1_SPEC.md) §4.1 and wins where they differ.

**In one line:** put as many signatures as we can on one map, showing which resemble each other (Part A) and where each is strong or weak along chromosomes (Part B).

The map is **exploratory**. It gives the paper context and leads, not confirmed findings.

## 1. Ground rules

- **One job, one hand-back.** Work through §§3 to 6 in order. Stop early only where this document says so.
- Damask `v1.0.0` unchanged: `src/` must equal the tag. If you find a library fault, stop and report it. Put new code in `sandbox/`.
- New branch `signature-map` from `main`, in its own worktree. Run in `/home/oliver/code/Damask/.venv` with that worktree's `src` first on the path and the same compiled file (SHA-256 `88912770…97fc0`).
- **Human chromosomes:** 1 and 3 to build ChIP signatures; 17, 20, 21 and 22 for the map tracks. **Open no other chromosome.** The contest is on hold, not cancelled, so its held-out chromosomes stay closed. Filter files while reading, as `run_transfer22.py` does, and print or save nothing about other chromosomes.
- Never open `fg.fa`, `bg.fa` or `bg1x.fa` in `/home/oliver/data/chip/`: they are genome-wide.
- Local data only. No downloads.
- Memory is 15 GB. Use at most 10 workers, or 3 once a genome is loaded, and drop the genome before starting workers where you can.
- Deliver tables, not figures. Opus makes the figures.

## 2. Why the window is not 100 kb

The spec suggested starting at 100 kb. The coordinator measured it on chromosomes 17, 20, 21 and 22 ([`check_map_window.py`](../../sandbox/check_map_window.py)): 15 frozen protein signatures, repeats masked, each window split into odd and even 5 kb blocks. The last column is how well the two halves agree across windows (median correlation over the 15).

| Words | Window | Windows with enough counts | Half-to-half agreement |
|---|---|---|---|
| 4 letters | 100 kb | 63% | .08 |
| 4 letters | 500 kb | 94% | .22 |
| 4 letters | 1 Mb | 99% | .28 |
| 3 letters | 100 kb | 100% | .30 |
| 3 letters | 250 kb | 100% | .48 |
| **3 letters** | **500 kb** | **100%** | **.65** |
| 3 letters | 1 Mb | 100% | .75 |

So **tracks use 3-letter words in 500 kb windows** (about 430 windows), with 1 Mb as the check. No 4-letter tracks. The 4-letter words are used in Part A, where each signature has far more data. These figures had no shuffle control, so they may change with it.

## 3. The library

Build each signature with masks 0,1,2,3 and 0,1,2, the built-in control at its defaults, and two disjoint halves. A signature is **reproducible** if the one-sided 95% lower limit of `reproducibility_cosine` is at least 0.70. Judge each word length separately: Part A needs the 4-letter result, Part B the 3-letter one. Keep the failures in the table, labelled "not reproducible enough".

| Group | Source | How |
|---|---|---|
| **Test-tube binding (SELEX)** | Every set in `/home/oliver/data/selex/` with both files present (212 sets, 166 name prefixes) | Exactly as the sources in `run_transfer22.py`: both strands, duplicates removed, 200 read blocks per class. Reuse the 15 frozen files in `transfer22_sources/` unchanged. For the other proteins, build every set |
| **In-cell binding (ChIP)** | The 83 `*.bed.gz` peak files in `/home/oliver/data/chip/_downloads/` | As the targets in `run_transfer22.py`, but on **chromosomes 1 and 3 only**, so that no signature is built from sequence shown on the map. Background avoids the peaks of all 83. At least 300 peak regions. Split peaks, each with its own five background regions, into the two halves |
| **Single-strand reporters** | APARENT upstream insert, loaded as in arm B of `run_v1_control_gate.py`; human 5′ UTR library `GSM3130435` and its replicate `GSM3130436` in `/home/oliver/data/hgsse_pub_data/random_library_mpra/` | `strand_mode` single, top against bottom third of the measured activity. For the UTR library, `GSM3130435` builds the signature; drop sequences with fewer than 100 total reads (`total_reads`) and use mean ribosome load (`rl`); `GSM3130436` is a repeat measurement for Part A only |

- **One per protein.** Where a protein has several SELEX sets, the main one follows the transfer-test rule (most `fg` records, then longest insert, then name). The other sets appear in Part A only, as repeat measurements.
- Check each SELEX set's `truth.json` name, and use that name, not the folder prefix, to group sets by protein. A set that disagrees with its folder is listed and left out.
- Leave out the local RBFOX2 bound reads (`ENCFF002DHC`), which are known to be broken.
- Do not add the APARENT **downstream** insert or any mutation signature. They belong to the contest.
- **Freeze the library before Part B.** Commit and push the signatures, their hashes and the table of kept and failed sets. To limit size, store one compressed file per group with the vectors, standard errors, reproducibility and content hash, not the full 70,000-line files. Each file under 50 MB.

## 4. Part A: which signatures resemble each other

On the reproducible 4-letter signatures, one per protein and assay:

1. The full table of cosines, with an average-linkage clustering of 1 − cosine and its leaf order. Name each cluster by its members. Do not guess a mechanism.
2. **How many separate directions the library covers:** the participation ratio of the unit-length signatures (squared sum of the squared singular values, over the sum of their fourth powers), beside the most possible for strand-pooled words. Compute that maximum from the actual space. Do the same for 3 letters.
3. **Same protein, two assays:** for every protein with both a SELEX and a ChIP signature, the rank of its own ChIP signature, as in the transfer test. Report the proteins of the 22-protein test separately from the others. The others are new, but this is descriptive: no pass or fail.
4. **Batch check.** Compare cosines between *different* proteins whose SELEX sets share a batch (the last part of the folder name, such as `AI`) with those that do not. Shuffle the batch labels between proteins 9,999 times. If sets from the same batch look more alike, say so beside the map. Related proteins may share a batch, so also give the result with the transfer-test families removed.
5. Repeat sets of one protein against sets of different proteins: median cosine of each.

The reporter signatures are single-stranded. Compare them only with each other, not with the strand-pooled proteins.

## 5. Part B: where each signature is strong or weak

**Window vectors, computed once.** Cut each chromosome into 500 kb windows from its start. Use upper-case (unmasked) sequence only. Leave out windows with under 100 kb of it. For each window call `build_signature` with `unit_mode="block"`, `block_size=5000`, the built-in control and mask 0,1,2:
- `kind="state"`, both strands, for the protein signatures;
- `kind="strand"`, on the chromosome's plus strand, for the reporters.

Store every vector with its covariance.

**Tracks.** A single window mostly shows what the whole genome looks like, so subtract the average vector of all the other windows first. The track value is that difference projected on the unit-length signature. For the reporters, use the strand-specific part of the signature, `(w − Rw)/2`, rescaled to unit length; that part must itself pass the 0.70 rule. Also store the values without the average removed.

**One check before any p-value.** Run it once, on made-up sequence with 430 windows of 500 kb, masked in the same places as the real windows, using 20 library signatures picked by seed:

| Made-up sequence | Limit |
|---|---|
| **Plain:** one first-order Markov chain fitted to chromosome 20 | At most 6.5% of values at p ≤ .05, and 1.6% at p ≤ .01 |
| **Mixed:** first-order chains whose G+C changes every 2 to 50 kb, between 35% and 65% | The same |

The p-value is two-sided, from the estimate over its block-jackknife standard error, with a *t* distribution on (blocks − 1) degrees of freedom. **If either limit is missed, the map carries estimates, error bars and decoy ranks, and no p-values.** Do not tune and rerun. If both pass, give Benjamini–Hochberg adjusted values over all windows and signatures together.

**For every track, report:**
- **Agreement between halves:** odd against even 5 kb blocks across windows, raised to full-window size with 2r/(1 + r). A track is shown in the main map only if this is at least 0.70. Also give its correlation with the 1 Mb version.
- **Decoys:** the spread (standard deviation) of the track, ranked against 200 random directions in the same space, and against 99 copies of the signature with its words shuffled and then put back into that space. Real DNA varies in every direction, so a random signature also gives a smooth-looking track. This says whether ours is anything special.
- **Plain explanations:** correlation with G+C, CpG observed over expected, masked fraction and gene density, and the share of variance they explain together. Genes are the `protein_coding` gene rows in `/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz` (hg38), on the four map chromosomes only. Also store the track with these four regressed out.
- For the reporters, the correlation with the net direction of genes in each window (bases in plus-strand genes less those in minus-strand genes).

**Does a track follow real binding?** For every protein with a SELEX track and a ChIP peak file, count its peaks in each window. Correlate log(1 + peaks) with every SELEX track, both sides adjusted for the four plain explanations. Rank the protein's own track among them, ties against. Compare the mean rank with 99,999 reshuffles of the protein labels, one-sided. **Wording fixed now:** at p ≤ .05 the map may say its tracks relate to binding. Otherwise it must say the tracks show sequence texture, not where proteins bind.

That last outcome is quite possible. Peaks cover little of a 500 kb window, so their words may be swamped.

## 6. Tests, record and hand-back

- Rehearse on made-up data before opening real files: a planted signature raised in known windows is recovered there and nowhere else; the sign flips for a reporter when the sequence is reverse-complemented; other chromosomes reach no output; missing files and a failed signature are handled. **Run every stage end to end on the made-up data**, including the real entry points and the ledger. The transfer test's one bug sat in a step that the rehearsal had skipped.
- Real stages refuse to start if the tree is not clean or `src/` differs from `v1.0.0`.
- One fresh-context review, logged in `docs/REVIEW_LOG.md`.
- Ledger rows in `safari_ledger.tsv` for every signature (including failures), the made-up check and each analysis. One row per track, not per window.
- Commit and push results unedited, each file under 50 MB.

**Hand back:** the commit; how many signatures were built, reproducible and shown, by group; Part A's five results; the made-up check against its limits; the track table; the binding answer; run times; and anything unclear or that looks wrong. Do not interpret further, draw figures, or start the contest.

## 7. Result and check (26 December 2026, Opus 5.6)

Neon's results at `b7bcdfa` are confirmed. "Extra" marks checks the coordinator added after seeing the results: descriptive only.

**Library (4 letters / 3 letters, one per protein):** SELEX 121 / 126 of 166 reproducible, ChIP 29 / 48 of 83, reporters 1 / 2 of 2. No SELEX set had a name mismatch; five had a missing file.

**Part A: the map of resemblance works.**
- Repeat sets of one protein agree at a median cosine of .93 (23 pairs), against .04 for different proteins.
- The library covers about 16 effective directions of a possible 45 (4 letters), and 8 of 12 (3 letters).
- Clusters follow known families: homeodomain, posterior HOX, ETS, forkhead, POU, KLF/SP/EGR, nuclear receptors.
- *Extra:* the nearest neighbour is from the same family for 59 of 76 proteins that have a relative in the map (78%; about 3% by chance). Families were assigned from gene names by the coordinator, so this needs repeating with a published classification. The plain version without the control gets 57 of 76. **Damask is not better at this.**
- **Batch effect:** sets from the same batch are slightly more alike (mean cosine .10 against .07, p = .005). It remains with the transfer-test families removed. *Extra:* it also remains with same-family pairs removed (difference .03), and families are still found when only other batches are searched (71%). It must be stated beside the map.
- **ChIP signatures look alike whatever the protein** (*extra:* median cosine .51; one shared direction holds about half the total). SELEX and ChIP should be shown as separate layers.
- The same-protein comparison has only 8 proteins, all from the 22-protein test. §4 expected new ones; there are none, so this adds no new evidence.

**Part B: the chromosome tracks do not show binding.**
- The made-up check passed: 4.2% and 5.1% at .05, 0.6% and 0.9% at .01. P-values are allowed; 9.9% of values pass the 5% false discovery rate.
- **Binding test: mean rank 8.6 of 16 (8.5 by chance), p = .67.** The wording fixed in advance applies: *the tracks show sequence texture, not where proteins bind*.
- 87 of 176 tracks are reliable enough to show, but few are distinct. *Extra:* they amount to about 3.6 independent tracks.
- They are not special. Only 4.6% beat 95% of their word-shuffled copies, about what chance gives. In the shown tracks, G+C, CpG, masking and genes explain a median 40% of the variance.
- Neither reporter track is reliable enough to show (.47 and .24, against .70).
- *Extra:* the same test on tracks from ChIP signatures does find a weak link (mean rank 21.4 of 48, 24.5 by chance, p = .0001), so the test can detect one. This was not planned and is not a claim.
