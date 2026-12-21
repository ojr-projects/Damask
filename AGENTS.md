# Damask Implementer & Coordinator Charter (`AGENTS.md`)

> **Read at the start of every session** alongside [`docs/GOVERNANCE.md`](docs/GOVERNANCE.md), [`docs/IMPLEMENTATION_PLAN.md`](docs/IMPLEMENTATION_PLAN.md), [`docs/REVIEW_LOG.md`](docs/REVIEW_LOG.md), [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md), and [`source_data/sparse_kmer_lattice_tests_proposal.md`](source_data/sparse_kmer_lattice_tests_proposal.md).

---

## 1. Project Overview

**Damask** is a statistical testing tool for **sparse (gapped) $k$-mers** on unanchored biological sequence corpora. Every test is unified as a maximum-entropy / I-projection problem—project a prior $q$ onto the set of distributions matching all $(r-1)$-order sub-mask margins of a mask $S$, then test top-order residual structure (background tests `E1`–`E4`, calibration & multiplicity control, and contrast contexts `C1`–`C10` where a corpus label is an extra lattice coordinate).

- **Specification:** [`source_data/sparse_kmer_lattice_tests_proposal.md`](source_data/sparse_kmer_lattice_tests_proposal.md)
- **Algebraic Claim Checks:** [`source_data/sparse_kmer_claim_checks.py`](source_data/sparse_kmer_claim_checks.py)
- **Dev Data & Benchmark Catalog:** [`docs/DEV_DATA_CATALOG.md`](docs/DEV_DATA_CATALOG.md) *(created by data-scout)*
- **Implementation Plan:** [`docs/IMPLEMENTATION_PLAN.md`](docs/IMPLEMENTATION_PLAN.md)
- **Python env with NumPy/SciPy (currently available):** `/home/oliver/code/HGSSE/.venv/bin/python` (until Damask creates its own `.venv`).

---

## 2. Mandatory Review & Audit Rules

### 2.1 Fresh-Context Review Agent on Every Substantial New Leg (`docs/GOVERNANCE.md` §2.1)
Whenever you finish a substantial new leg of development—including:
- adding a new statistical test or estimator (`T1`, `T2a`, `T2b`, `T2c`, peeling, exact 1D fibre),
- adding a new null or prior construction (`E1`–`E4`, Markov transfer-matrix marginalisation, reference-corpus prior `C2`, contrast extra-coordinate lattice),
- adding a new calibration or variance-scaling method (block jackknife, Rao–Scott, GC/gap stratification, self-conjugate correction, minimum-effect null),
- adding a new multiplicity controller (Holm, BH, Tarone, Meinshausen, Westfall–Young max-T),
- adding a new contrast context (`C1`–`C10`), compiled C++/CUDA kernel, or any large class/module—

**you MUST spawn a fresh-context review agent** (`invoke_subagent` or a dedicated swarm verifier with clean context and zero author tunnel-vision) to audit:
1. Mathematical & statistical fidelity to `source_data/sparse_kmer_lattice_tests_proposal.md` and theory.
2. Edge cases (zero counts, boundary/face zeros, disconnected margins, self-conjugate words, `log(0)` guards, numerical stability/convergence).
3. Sign, indexing, axis-order, and strand-canonicalization bugs.
4. Oracle-fail test coverage (proving naive/broken estimators fail) and compiled-kernel parity (`< 1e-10` vs pure-Python reference).
5. Interface contract adherence (`src/damask/types.py`).

Log every review pass, commit, findings, resolution commit, and status in [`docs/REVIEW_LOG.md`](docs/REVIEW_LOG.md).

### 2.2 Full External Model Audit at Feature Completeness (`docs/GOVERNANCE.md` §2.2)
Once Damask is feature complete (core tests, nulls/priors, calibration, multiplicity, prioritized contrasts, `S1`–`S11` validation experiments, and incumbent benchmarks finished):
1. Freeze a tagged release-candidate commit.
2. Write `docs/audit/HANDOFF_FEATURE_COMPLETE_AUDIT.md`.
3. Hand off for a **full external model audit** (e.g., **Claude Fable 5.2 / Opus 5.5**) focused on **technical accuracy and statistical correctness**.
4. Track numbered steers (`[DMK-S#]`, `[DMK-D#]`) in [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md). Resolve and re-verify all `[BLOCKING]` steers before Manuscript Stage **M1**.

### 2.3 Baseline Calibration & Oracle-Fail Discipline
- Clean derivations and passing toy checks are baseline expectation—report progress in terms of calibration accuracy, edge-case coverage, and real-data validation.
- Every simulator, null panel, and benchmark must include an **oracle-fail test** proving a naive/broken estimator fails on it. Never hard-code results in reports, tables, or figures.

---

## 3. Swarm-Parallel Development Rules

- Freeze shared data contracts in `src/damask/types.py` before fanning out parallel workers.
- Assign **disjoint file ownership** to every parallel worker (or use `workspace:"share"` if builds/edits overlap). Two workers editing the same file is the failure mode to design out.
- Pair every batch of implementation workers with a fresh-context verifier (`verifier-*`) who reviews and reports without silently colliding in authors' files.
- Keep coordinator turns short; put verbose logs/tables in committed files, not chat walls.

---

## 4. Manuscript Creation (`docs/GOVERNANCE.md` §§3–4)

Follow the full **M0–M7** pipeline harvested from `Multicollis-maximalis`:
- **Neon owns:** math/stats, pipelines, validation, prose narrative (`M3`), `FIGURE_SPEC.md` §1 abstract briefs ONLY (never dictate chart types!), fresh sense/de-peppering check (`M4`), independent ref check (`M6`).
- **Claude Opus 5.5 / Fable 5.2 owns:** visual design, composite figures, baked-in `weft-phase` legends & visual auditing (`M2`), external editorial sparring (`M0.1`, `M5`), independent ref check (`M6`), single-PDF typesetting (`M6.5` via `tectonic` + `docs/templates/MANUSCRIPT_PREAMBLE.tex` + lint gate).
- **Mandatory `/swarm` reminder before `M1`:** remind O.J.R. to invoke `/swarm` so `M1b` calibration audit runs on **Gemini 4 Carbon** after `M1a` fresh Strategic-PI **Gemini Neon**.
- **Whole-paper process-free rule:** no audit logs, steer IDs, or AI workflow narration inside the paper (retain substantive negative results/deviations/corrections in plain prose in Methods or `Supplementary Note 1`, and only the closing exact-version AI declaration in *Code and Data Availability*).

---

## 5. Git & Process Hygiene

1. **Commit and push regularly automatically** (do not wait to be asked): wrap `git add` + `git commit` + `git push origin main` in `flock -w 60 /tmp/damask-git.lock bash -c '...'` after every completed milestone.
2. **Explicit staging only:** NEVER run `git add .`, `git add -A`, or `git commit -a`. Always inspect `git diff --cached --name-only` before committing.
3. Verify no staged blob exceeds `50 MB` and no `.pem`/`.key`/`.env`/secret file is staged.
4. Never run `git checkout`, `git reset --hard`, `git stash`, or `git clean` while sibling agents are active.
5. Never run `pkill -f` or `killall python3`; kill only explicit PIDs you launched.
