# Specialist Open Questions Ledger (`docs/SPECIALIST_QUESTIONS.md`) — Damask

> **STRICT RULE — NON-BLOCKING & CUMULATIVE (APPEND-ONLY):**
> - Questions logged here cannot be settled solely by an LLM + literature search (e.g., whether an effect size or alphabet-collapse leak matters biologically, which published baseline specialists expect first, or real-genome confounder conventions).
> - Questions are **NEVER `[BLOCKING]`** and **NEVER overwritten or deleted**—append sequentially (`Q1`, `Q2`, …), updating only `Status` when answered by full text or a human specialist.

---

## Project Metadata
- **Project:** Damask — Lattice-residual statistical tests for sparse (gapped) $k$-mers
- **Target Field / Specialist Profile Needed:** Word statistics / probabilistic sequence modelling, regulatory motif discovery, log-linear & information geometry

---

## Cumulative Open Questions for a Human Domain Specialist

| ID | Stage / Pass & Date | Raised By | Domain Question (Plain Language) | Claim / Interpretation Affected | Status |
|---|---|---|---|---|---|
| `Q1` | `Bootstrap (2026-12-21)` | `Proposal §4.5 / §10` | For gapped masks, should same-order gapped words of *smaller span* also count as explainers (beyond E3's contiguous Markov chain of order $m = \min(r-1, \mathrm{span}-2)$), or is E3 + E4 the cleanest boundary biologists expect? | Definition of irreducible gapped signal (`E3` vs `E4`) and literature novelty claim `O4` | `OPEN — FOR SPECIALIST` |
| `Q2` | `Bootstrap (2026-12-21)` | `Proposal §4.4` | On real eukaryotic/bacterial genomes (with CpG depletion, codon bias, and repeat structure), how large is the $2^r$ alphabet-collapse leak relative to biologically interesting effect sizes ($\delta_0$)? | Whether the exact $2^r$ fibre test is recommended for routine discovery or solely sparse-cell confirmation / Tarone pruning | `OPEN — FOR SPECIALIST` |
