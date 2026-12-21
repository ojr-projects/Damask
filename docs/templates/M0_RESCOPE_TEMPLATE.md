# Post-Feature-Complete Purpose Reflection & "Best Possible Paper" Rescoping (`M0_RESCOPE_TEMPLATE.md`)

> Copy to `manuscript/M0_RESCOPE.md` once Damask is feature complete and the Full External Model Audit (`docs/GOVERNANCE.md` §2.2) clears—**before** `M1` outline or `M2` figures begin.

---

## Part 1 (`M0.1`) — Purpose Reflection & Candidate Narratives

### 1.1 Blunt Purpose & Field-Alignment Audit
*(Incorporate accumulated open questions from `docs/SPECIALIST_QUESTIONS.md` and findings from `docs/audit/AUDIT_LOG.md`.)*

- **Validated core truth (what actually held up empirically):** `<2–3 sentences in plain domain English>`
- **Does this project make sense as a standalone paper in the target field?** `<Honest assessment of what practitioners care about>`
- **Where are we still misaligned with the target field?** `<Missing biological ground truth, incumbent benchmarks, practitioner metrics, or specialist questions>`

### 1.2 Candidate Paper Narratives (2–3 Distinct Framings)

| # | Candidate Narrative / Title | Target Reader & Venue Tier | Strongest Defensible Claim | Weakest Flank / Reviewer Attack |
|---|---|---|---|---|
| **N1** | `<Flagship framing...>` | `<...>` | `<...>` | `<...>` |
| **N2** | `<Focused method/tool or narrower discovery...>` | `<...>` | `<...>` | `<...>` |
| **N3** | `<Minimal technical note / negative report / park>` | `<...>` | `<...>` | `<...>` |

### 1.3 Coordinator Prompt for Claude Fable-B (`M0.1` External Narrative Challenge)
```text
You are Claude Fable-B running Stage M0.1 (Purpose Reflection & Narrative Challenge) on Damask.
Read manuscript/M0_RESCOPE.md (Part 1), docs/SPECIALIST_QUESTIONS.md, docs/audit/AUDIT_LOG.md, and docs/LITERATURE_INDEX.md / scratch/literature/text/.

Assume the audited statistical implementation works as reported. Ask ruthlessly:
1. Does this project make sense as a standalone scientific paper in sequence statistics / bioinformatics, or are we misaligned with what practitioners use and care about?
2. Stress-test candidate narratives N1–N3 against field standards and current literature (live web search if needed; cache any newly fetched open papers in gitignored scratch/literature/ and append to docs/LITERATURE_INDEX.md): which narrative survives peer scrutiny, what must be dropped or reframed, or should this be a concise note?
3. Answer M0.2 directly: If time were no object and we simply wanted the best possible paper outcome from Damask, what concrete follow-up work (if any) would elevate it from "valid" to "indispensably useful and high-impact"?
4. Append numbered domain-fit steers ([DMK-D#]) to docs/audit/AUDIT_LOG.md and append strictly non-blocking specialist questions (Q...) to docs/SPECIALIST_QUESTIONS.md.
```

---

## Part 2 (`M0.2`) — "Best Possible Work" Rescoping & Onward Plan

- **Decision:** `[ ] Proceed Directly to M1` **OR** `[ ] Execute Focused Onward Plan Below` **OR** `[ ] Park / Shelve`
- **Why this choice makes the strongest possible paper:** `<2–4 sentences>`

| Milestone | Concrete Scientific Goal & Stop Bar | Internal Fresh-Context Review Checkpoint | External Milestone Audit |
|---|---|---|---|
| **`P1`** | `<...>` | `<Fresh review subagent after P1>` | `<Optional external audit>` |
| **`P2`** | `<...>` | `<...>` | `<Sign-off before M1>` |

### O.J.R. Sign-Off
- **Selected Route:** `[ ] Execute Onward Plan (P1..PN)` | `[ ] Proceed Directly to M1 as-is` | `[ ] Park / Shelve`
- **O.J.R. Notes / Scope Adjustments:** `<...>`
