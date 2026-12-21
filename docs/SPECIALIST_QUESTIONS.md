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
| `Q3` | `Diffuse proposal v0.1 review (2026-12-21)` | `Fable review DC-F1 / DC-A1` | What mask-level RMS top-order log-interaction ($\epsilon_{\text{rms}}$) would a biologist regard as worth reporting for a distributed (non-motif) sequence tendency, and should that floor differ between genome scans and random-library MPRA contrasts? | Minimum-effect null for the `diffuse` regime label; whether genome-scale diffuse calls at $\epsilon \approx 0.01$ are meaningful | `OPEN — FOR SPECIALIST` |
| `Q4` | `Diffuse proposal v0.1 review (2026-12-21)` | `Fable review DC-A7 / DC-A8` | For coding-sequence and RNA-structure claims, which surrogate does the field accept as the control: synonymous-codon shuffle with or without junction dinucleotides preserved, and dinucleotide-preserving shuffle for folding? Is "codon-pair bias beyond junction dinucleotides" still regarded as an open question? | Choice of `C10` surrogates and whether the codon-pair case study is a contribution or a known result | `OPEN — FOR SPECIALIST` |
