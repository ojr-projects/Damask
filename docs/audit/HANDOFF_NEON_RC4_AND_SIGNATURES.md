# Handoff to Neon: `v0.1.0-rc4`, then signature mode

**23 December 2026. From: Opus 5.6 (overseer). Base commit: `main` at or after the commit that adds this file.**

There are two jobs. **Part A** is a small release candidate that closes the last blocking steers. **Part B** builds `signature` and `project`, validated on synthetic data only. They are independent and can run in parallel, but must not share a branch.

| | Part A: rc4 | Part B: signatures |
|---|---|---|
| Branch | `main` | `signature-mode`, in its own `git worktree` with its own environment and compiled kernel |
| Closes | `DMK-S17`, `DMK-S20`, `DMK-D13` follow-up | [Signature plan](../SIGNATURE_TRANSFER_PLAN.md) §7 step 1 |
| Ends with | Tag `v0.1.0-rc4` and a re-verification handoff | Branch pushed, **not merged** |

## Decision behind this handoff

O.J.R. waived the remainder of `DMK-S1` on 23 December 2026. Damask no longer promises to name the exact planted word for **weak two-letter-degenerate motifs**. It claims that a mask has top-order structure, and lists words as leads.

The waiver covers naming only. It does not cover false-positive control, or naming of strong or single-word motifs. **Do not tune the grouping thresholds any further** (`1.05x`, `min_member_z`, `min_member_z_jk`).

---

## Part A: `v0.1.0-rc4`

### A1. `rejected` follows each word's own adjusted p-value (`DMK-S17`, blocking)

The fault is in [`pipeline.py:1374-1380`](../../src/damask/pipeline.py#L1374-L1380): when one member of a 2-vs-2 group is rejected, all four are marked rejected. `rejected` then contradicts `p_adj`.

1. Delete the propagation. `rejected` is whatever `_apply_background_multiplicity` returns.
2. Add a separate boolean column, `alias_group_rejected`: true for every member of a 2-vs-2 group in which at least one member is rejected on its own `p_adj`. This keeps the information the propagation carried, and needs no new test.
3. Carry the column through the dataclass, dictionary, row view, concatenation and every CLI export. Rows outside a 2-vs-2 group are false.
4. Keep `alias_group`, `alias_group_z` and `alias_group_p`. Document the last two as descriptive: they have no family-wise adjustment.
5. Check everything that reads `rejected`, including `lowest_irreducible_order`, the diffuse-word suppression just below the deleted block, the decomposition cards and the drivers in `sandbox/`. Suppression must update both columns consistently.
6. Rewrite the `BackgroundScanResult` docstring and the `DMK-S1`/`S17`/`S18` bullet in `README.md`.

**Wording for the README and summaries.** Say: "at least one rejected word means this mask departs from its lower-order expectation. Rejected words, and members of a rejected group, are leads, not identified motifs." State the limits measured in the table below.

**Expected behaviour.** The "own p" columns were measured on rc3 by applying the new rule to its output (400 runs per row, 100 sequences of 2 kb, default `scan_background`, `E2`). "Wrong words only" means the run rejects something, but no planted word.

| Planted (per word, per sequence) | Wrong words only, rc3 | Wrong words only, new rule |
|---|---:|---:|
| `TAG`+`TCG` (3) | 71 | 93 |
| `TAG`+`TCG` (4) | 60 | 103 |
| `CACG`+`CATG` (3) | 66 | 140 |
| `CACG`+`CATG` (4) | 51 | 118 |
| `TAG`+`TCG` (6) | 6 | 11 |
| `CACG`+`CATG` (6) | 6 | 9 |
| `TAG`+`TCG` (8) | 0 | 0 |
| `CACG`+`CATG` (8) | 0 | 0 |
| `TAG` alone (4) | 8 | 8 |
| `CACG` alone (4) | 6 | 6 |

The rise on weak pairs is expected and is the accepted cost: rc3 looked better because it also marked words that had not passed their own test. **Publish the new-rule column, not the old one.** Runs with any rejection should not change.

**Acceptance**
- `rejected` is true exactly where the finite `p_adj` meets the word-level alpha in use, before any diffuse-word suppression. Test this for the `holm`, `bh` and `tarone` modes, with and without jackknife calibration, and with `joint_fwer_split` set. Compare against the actual word-level alpha, which the split changes.
- `alias_group_rejected` is constant within a group.
- An oracle-fail test: re-applying the old propagation breaks the first check.
- Replace `assert wrong_only <= 3` in [`test_audit_rc3.py`](../../tests/test_audit_rc3.py#L127). Weak-motif naming is no longer a pass criterion. Keep the 8-per-sequence naming check, and add a single-word check at 4 per sequence with a limit you justify from the table.
- Regenerate the table with a committed script in `sandbox/`, using new seeds and at least 400 runs per row. If a row differs from the new-rule column by more than sampling error, explain why.

### A2. Trend-test limit and control (`DMK-S20`, wording)

The base-composition fix works. Neighbouring-base shifts still leak: with CpG depletion following the covariate at r=3, 134/1600 masks and 140/1600 words were called, against 76/1600 and 78/1600 for random sequence.

- State this in the README beside the `C5` note, and in the `scan_trend` docstring.
- Tell users to run every `C5`/`C9` scan next to a control made with [`generate_dinucleotide_shuffle`](../../src/damask/surrogates.py#L545), keeping each sequence's covariate. A hit that also appears in the control is not evidence of higher-order structure. Add a test that the shuffle keeps covariates attached to the right sequences.
- Do not change the test statistic in rc4.

### A3. Flag uncommitted code in result files (`DMK-D13` follow-up)

[`current_git_commit()`](../../sandbox/val_common.py#L19) stamps `HEAD` even when the code has been edited since. Add a `git_dirty` field to every result file. Base it on modified **and untracked** files under the source, native-code, build-configuration and `sandbox/*.py` paths. Exclude `sandbox/results/` and the summaries, because writing results would otherwise mark later drivers dirty. If git cannot be read, record `null`, not `false`.

### A4. Release

1. Commit the code first. Then regenerate all nine result files and the summaries from that commit. All must show the same commit and `git_dirty: false`.
2. Keep reporting *N. meningitidis* DUS as `FAIL`. Do not relax the check.
3. Run the full test suite at `OMP_NUM_THREADS=1` and `4`.
4. Get a fresh-context review ([governance §2.1](../GOVERNANCE.md)) and log it.
5. Tag `v0.1.0-rc4` and write `docs/audit/HANDOFF_RC4_REVERIFICATION.md`. Request the **full** external check: `DMK-S3`, `S5`, `S6`, `S10`, `S17`, `S20`, `D13`, the non-CMH `T2a` jackknife fix (`776e3e0`) and the null panel. List `DMK-S1` as waived, with the new-rule figures.

When comparing with an earlier release, compare the same design at the same rate. The rc3 log set `CACG+CATG` at 4 per sequence against an rc2 figure measured at 3.

---

## Part B: `signature` and `project`

Read §§2–7 of the [signature plan](../SIGNATURE_TRANSFER_PLAN.md) first, and §5.2 with most care. This covers §7 **step 1 only**.

**Hard limits**
- Synthetic data only. No APARENT, intron, 3′ UTR or other real sequence, and no hold-out chromosomes. Real data waits for rc4 clearance and the control gate.
- Do not change existing scan statistics or result schemas.
- Out of scope: per-sequence prediction, learned source models, the signature matrix. The matrix follows once `project` is validated.

### B1. `signature`

For each mask, estimate `v = P_r(log p_X − log p_Y)` and write a versioned, frozen file. Reuse [`top_interaction`](../../src/damask/ipf.py#L37) for the centring and the existing counting and strand code. A single-corpus **state** signature is allowed but must be labelled as such, because it mostly measures genome-wide structure (plan §3).

The file must hold:

- **Coordinates:** alphabet, axis order, mask offsets, strand mode, sign convention (`X − Y`), and whether it is a state, contrast or strand signature.
- **Estimate:** the raw vector and its norm. `project` does the unit scaling.
- **Uncertainty:** covariance, or the delete-one replicates that produce it, from a resampling unit the user names (gene, construct or block). Record the number of units and the effective number.
- **Reproducibility:** split-half cosine, splitting by unit. For a triplet or longer signature, also report it for the antisymmetric part.
- **Support:** which cells fall below the count floor.
- **Provenance:** hash of the inputs, Damask commit, `git_dirty`, seed, and a hash of the signature content.
- **Decoys built from the source** (B3), because they cannot be made later without the source sequences.

> **Support trap.** Centring mixes every cell, so one empty cell corrupts the *whole* vector, not just its own coordinate. In this first version, a mask with any cell below the floor in either corpus is **untested** as a whole. Do not hide empty cells with a pseudocount. Choose the floor from simulation and record why.

### B2. `project`

Takes a frozen signature and a target, and returns, per mask:

- `θ = wᵀû` with `w` the frozen unit vector, its interval and its p-value;
- alignment `cos(w, û)`, labelled as shrunk towards zero by noise in the target;
- number of units, effective number, and largest single-unit share;
- decoy ranks, one per decoy family;
- the omnibus result as a separate test with its own error budget;
- a status: `tested` or `untested`, with the reason.

Rules:

1. `w` is fixed. The interval covers target sampling only; say so in the output.
2. The null is `θ = 0` **while lower-order differences and orthogonal top-order structure are allowed**. Label permutation destroys both, so it is not a valid test of this null. Use a cluster-aware method that resamples whole units.
3. Both strands of a unit stay together in every resample.
4. For a strand target, use only the antisymmetric part `(v − Rv)/2` of the source, and draw decoys from the same subspace. If that part is negligible or not reproducible, return `untested`.
5. Refuse mismatched masks, alphabets, axis orders or strand conventions. Never whiten or rotate the source and target separately.
6. With several signatures or masks, adjust for all of them. Never report only the best one.
7. Verify the signature's content hash on load.

### B3. Decoys (mandatory)

A significant `θ` is **not** evidence of transfer. On the exploratory introns, a column-permuted signature gave z = +8.5.

| Family | How | Needed for a transfer claim |
|---|---|---|
| Permuted source | Column permutation within class for aligned, equal-length libraries. Otherwise a within-sequence base shuffle, labelled as such | Yes |
| Unrelated assays | Frozen signatures supplied by the user | Yes |
| Random directions | Drawn from the same subspace | No. Reported as a weak reference |

- Fix the panel, seeds and ranking statistic before looking at the target.
- Report rank as `(1 + number at least as extreme) / (1 + N)` for each family. Do not pool families, because many random directions would swamp the two that matter.
- Output `transfer_claim_supported: false` with a reason unless both mandatory families are present and the signature beats them under a declared rule. A small family cannot give a small rank p-value; show `N` beside it.

### B4. Validation panel

One committed script, with results written as JSON. Set the true `θ` exactly: compute the target's top-order vector `u` from the generating model, then build `w` orthogonal to it (null) or at a chosen angle (power).

| Case | Required | Flawed comparison that must fail |
|---|---|---|
| Lower-order shift only, `θ = 0` | Nominal size | Raw log-ratio projection without centring |
| Strong orthogonal structure, `θ = 0` | Nominal size, while the omnibus rejects | Claiming transfer from the omnibus |
| Weak aligned and weak reversed effects | Correct sign, coverage and power curve | Unsigned statistic |
| Units of very unequal size, and one dominant unit | Nominal size, or `untested` | Treating windows as independent |
| Both strands and duplicated units | Same answer as the correctly paired data | Counting strands or copies as separate units |
| Choosing among several signatures on a null target | Family-wise error controlled | Reporting the best, unadjusted |
| Sparse support | `untested` | Pseudocount and proceed |
| Large target structure, unrelated source | `θ` may be significant, `transfer_claim_supported` false | Claiming transfer from the p-value alone |

- Cover r=3 and r=4, contiguous and gapped masks, single and both strands, and overlapping windows from long sequences as well as separate short ones.
- **Size:** at least 2,000 runs per null setting at alpha 0.05. Pass if the upper 95% Clopper–Pearson limit is at most 0.07. Report conservative settings too.
- **Coverage** of 95% intervals: the lower 95% Clopper–Pearson limit must be at least 0.93 in every tested setting.
- **Flawed comparisons:** each must miss its requirement clearly. For size, its lower 95% limit must exceed 0.10.
- Use separate seeds for development and for the final panel. Run the final panel once per frozen commit, and log every run.

**Stop rule.** If size is not controlled under the broad null, stop and report. Do not loosen a limit, drop a setting or narrow the null to get a pass.

### B5. Finish

Fresh-context review, review-log entry, short usage section in the branch's README, then push `signature-mode` **without merging**. Rebase onto `main` once rc4 has cleared external re-verification.

---

## Not in this handoff

- **Do not run the control gate (`CG1`–`CG6`).** It is a one-time run on the candidate that clears re-verification, and the numbers in the `CG5`(b) binomial rule are not set yet. The overseer will propose them for O.J.R. to approve.
- Do not mark any steer waived. Only O.J.R. can.
- Stage explicit paths only, and commit under the usual `flock`.

## Report back

For Part A: commits, tag, test counts, the regenerated naming table and any result that changed. For Part B: branch head, the validation table with intervals, and anything returned as `untested` or failing. Lead with failures.
