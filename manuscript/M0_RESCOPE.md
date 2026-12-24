# Stage M0 — Purpose Reflection & Narrative Rescoping (`DONE / SKIPPED — SUPERSEDED`)

- **Status:** **`DONE / SKIPPED (SUPERSEDED)`** per O.J.R. (23–24 December 2026)
- **Superseded by:**
  - Signatures-first dataset & gate review: [`../docs/SAFARI_SIGNATURE_REVIEW.md`](../docs/SAFARI_SIGNATURE_REVIEW.md) and [`../docs/SIGNATURE_TRANSFER_PLAN.md`](../docs/SIGNATURE_TRANSFER_PLAN.md) §10
  - Reduced signature-transfer & dataset safari execution plan: [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md) *(archiving the earlier three-wave plan at [`../docs/archive/DATASET_SAFARI_PLAN_WAVES1_3.md`](../docs/archive/DATASET_SAFARI_PLAN_WAVES1_3.md))*
  - External model audits through `v0.1.0-rc5` (`CLEARED` for scan/contrast statistics, `92d0c9c` + `c43f2ba`) and `signature-mode` Pass 7 ([`../docs/audit/AUDIT_LOG.md`](../docs/audit/AUDIT_LOG.md), [`../docs/audit/SIGNATURE_MODE_AUDIT_OPUS56.md`](../docs/audit/SIGNATURE_MODE_AUDIT_OPUS56.md))

## Why Stage M0 Is Closed Without a Separate Essay

The narrative rescoping questions normally addressed in `M0`—putting one falsifiable biological contest in charge of the paper (`D1.4` APARENT downstream cleavage-reporter signature vs strand-polarised germline mutation signature on human coding-gene deep-intron strand asymmetry, with `"both"` and `"unresolved"` as valid outcomes), retiring the three-wave safari, simultaneous `CG1`–`CG6` six-gate veto, and five-incumbent mandate, and pre-registering fixed-count decoy panels and companion/backup pairs (`D5.1` and `M6`)—have been settled directly by O.J.R. in [`../docs/SAFARI_SIGNATURE_REVIEW.md`](../docs/SAFARI_SIGNATURE_REVIEW.md) and [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md).

## Hard Gate Before Stage M1 Opens

Stage **`M1`** (manuscript outline, figure briefs, and calibration audit) **remains closed** until the pre-`M1` gates in [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md) complete (`v0.1.0-rc5` scan/contrast clearance and `damask windows` are already complete on `main`):

1. **Clear `signature-mode` external re-verification (`DMK-S29`–`DMK-S38`):** Remediate and re-verify `theta_excess` (100-nt windowed dinucleotide-shuffle correction), paired shared-unit deletion, decoy hash/reliability/fixed-count guards, and the two-independent-signature one-sided 95% LCB estimator on synthetic data, then merge `signature-mode` to `main`.
2. **Pass the one-time Small Two-Part Real-Data Control Gate:** Arm A (`e5` 80-unit AT-rich FWER + target-matched false-transfer challenge) and Arm B (`Option B2`: `D1.4` APARENT upstream `TGTA` `#1` recovery with `0` column-permuted hits). Either failure stops the programme. *(All seven PI planning choices `Q1`–`Q7`, including public germline `Choice 3A`, `M-1st` + `M-eq` transformation checks, $c_{\max} = 0.85$, and $\Delta_{\text{eq}} = 0.10$, are now locked in [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md) §7.)*
3. **Execute Stages 1–4 of [`../docs/DATASET_SAFARI_PLAN.md`](../docs/DATASET_SAFARI_PLAN.md) under §6 chromosome hold-outs and `safari_ledger.tsv` multiplicity rules:** Non-pilot $\mathrm{LCB}_{0.95}(\cos) \ge 0.70$ source freezing (`D1.4` downstream Comparator 1; pre-target $\mathcal{T}_{\text{mut}}$ germline Comparator 2 trained on `chr1, 3, 17, 20, 21, 22`; fixed-count decoys $N_{\text{perm}} \ge 99$ and ENCODE RBNS $N_{\text{unrelated}} \ge 19$), Stage 2 discovery contest + decoys + UTR-half/localisation checks on uninspected `chr5, 7, 9, 11` **strictly before** conditional `GSE250342` functional adjudication (Stage 3), and one-shot joint confirmation on the 8-chromosome vault (`chr6, 8, 10, 12, 14, 16, 18, 19`) at Holm $\alpha = 0.01$ (alongside separately budgeted pairs `D5.1` and `M6`).

> **Reminder for O.J.R. before launching `M1`:** invoke `/swarm` so `M1b` calibration audit runs on **Gemini 4 Carbon** immediately after `M1a` fresh Strategic-PI **Gemini Neon** (`docs/GOVERNANCE.md` §4).
