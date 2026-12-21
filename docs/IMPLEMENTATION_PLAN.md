# Damask Implementation Plan (`docs/IMPLEMENTATION_PLAN.md`)

> *Drafted 2026-12-21 from [`source_data/sparse_kmer_lattice_tests_proposal.md`](../source_data/sparse_kmer_lattice_tests_proposal.md) and [`source_data/sparse_kmer_claim_checks.py`](../source_data/sparse_kmer_claim_checks.py).*
> *Early phases (Phases 0–3) are specified tightly for parallel swarm execution. Later phases (Phases 4–6) are intentionally higher-level and adaptive because their exact defaults and scope depend on empirical results from validation experiments `S1`–`S11` and the local dataset catalog ([`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md)).*
> *All substantial new legs require a **fresh-context review agent** pass logged in [`docs/REVIEW_LOG.md`](REVIEW_LOG.md), and feature completeness requires a **full external model audit** logged in [`docs/audit/AUDIT_LOG.md`](audit/AUDIT_LOG.md) before Manuscript Stage `M1` ([`docs/GOVERNANCE.md`](GOVERNANCE.md) §2).*

---

## 1. Proposal Review & Verified Mathematical Baseline

### 1.1 Verified Algebraic Claim Checks (Appendix A)
`source_data/sparse_kmer_claim_checks.py` was executed with `/home/oliver/code/HGSSE/.venv/bin/python` (NumPy 2.5.5) on 2026-12-21 (exit code 0) and matched Appendix A of `source_data/sparse_kmer_lattice_tests_proposal.md` verbatim:

| Check | Result verified locally | Matches Appendix A |
|---|---|---|
| **A. Alphabet-collapse leak** ($4^3$ CpG-like pairwise only) | Full $4^3$ `max |u_S| = 0.0`; collapsed $2^3$ log-ORs: `(A,T,A) = -0.0101` ($N=3.75\times 10^7$), `(C,G,A) = +0.0276` ($1.39\times 10^7$), `(A,C,G) = +0.0276` ($1.39\times 10^7$), `(C,C,G) = -0.0000` ($\infty$) | Yes |
| **B. Gap shadows** (random Markov chains) | Order-2 on `{1,2,4}`: $G^2/\text{win} = 0.03289$ (contiguous `{1,2,3}`: `0.39927`); order-1 on `{1,3,5}`: `max|u_S| = 7.77e-16`; order-1 on `{1,3}`: $G^2/\text{win} = 0.13993$ | Yes |
| **C. Prior-initialised IPF** | `max|u_S(m) - u_S(q)| = 6.70e-14`; margins matched to `2.78e-17` | Yes |
| **D. Single-word spike** ($\lambda=0.2, E=2000$) | $r=2..5$: $G^2_1 = 48.80, 36.22, 26.77, 19.81$; $2^r$ Wald $z^2 = 49.43, 36.42, 26.83, 19.83$; $\lambda^2 E(3/4)^r = 45.00, 33.75, 25.31, 18.98$; $d/G^2_1 = 0.536, 0.389, 0.284, 0.208$; $r=5$ mean rel. residual by Hamming distance: `{0: 0.0423, 1: -0.0162, 2: 0.0055, 3: -0.0018, 4: 0.0006, 5: -0.0002}` | Yes |

### 1.2 Unified Statistical Architecture
Every core test in Damask is one mathematical object—the **I-projection** of a prior $q$ onto the polytope of distributions matching all $(r-1)$-order sub-mask margins of a mask $S$:

$$\tilde m^{\,q} = \arg\min_m \mathrm{KL}(m \,\|\, q) \quad \text{s.t.} \quad m_{S\setminus\{i\}} = n_{S\setminus\{i\}} \ \forall i \in S, \qquad u_S(\tilde m^{\,q}) = u_S(q).$$

- **Uniform $q$ (`E2`):** Classical no-$r$-way-interaction background test.
- **Markov-marginalised $q$ (`E3`):** Removes contiguous gap shadows using Markov order $m = \min(r-1,\ \mathrm{span}(S)-2)$.
- **Reference corpus $q$ (`C2`):** One-sample contrast against a large background corpus.
- **Extra lattice coordinate (`C1`, `C3`):** Stack $K$ corpora into $X_S \times L$ (order $r+1$); testing homogeneity of $u_S$ across $L$ is the identical no-top-interaction model.
- **Secondary collapsed $2^r$ / $2^r \times 2$ (`E1`):** Exact 1D fibre test for sparse cells, fast screening, and strictly valid Tarone pruning.
- **Gap-stratified (`E4`):** Stratify on all unobserved gap bases inside the span and combine scores (Cochran–Mantel–Haenszel form).

### 1.3 Six Critical Mathematical & Algorithmic Pitfalls (Must Handle Explicitly)
1. **IPF convergence & boundary/face zeros:** Never use a blind fixed iteration count (like `iters=2000`). Use explicit stopping criteria on max relative margin residual and relative iterate change (`tol=1e-10`, configurable `max_iter`). For $r \ge 3$, strictly positive $(r-1)$-margins do **not** guarantee a strictly positive MLE (face/boundary zeros can appear). Handle `0 * log(0/m) = 0`, track cells where $\tilde m_x \approx 0$ separately, and explicitly detect disconnected/degenerate tables after blanking cell $a$ in $\mathcal{M}_1$ or during sequential peeling (returning finite diagnostics and adjusted degrees of freedom rather than `NaN`).
2. **Exact Haberman leverage ($1 - h_a$) for `T2b` on non-uniform tables:** Do **not** assume $1 - h_a = (3/4)^r$ on real genomes (GC skew, CpG depletion, and codon bias invalidate uniformity). Compute the exact leverage:
   $$1 - h_a = \tilde m_a^{-1} \bigl[B (B^\top W^{-1} B)^{-1} B^\top\bigr]_{aa},$$
   where $B = C^{\otimes r}$ is the $4^r \times 3^r$ orthonormal zero-sum contrast basis ($C \in \mathbb{R}^{4\times 3}$, $C^\top C = I_3$, $C^\top \mathbf{1} = 0$) and $W = \operatorname{diag}(\tilde m)$. Because $3^r \le 243$ for $r \le 5$, Cholesky factorization of $B^\top W^{-1} B$ takes $< 1\text{ ms}$ per mask. When zero/blanked cells exist, restrict the design/null-space to positive support (SVD/QR fallback) so $1 - h_a$ remains exact. The same inverse Fisher matrix $(B^\top W^{-1} B)^{-1}$ yields the exact residual covariance needed for Rao–Scott scaling!
3. **E3 Markov prior via transfer-matrix contraction:** Never materialize the $4^{\mathrm{span}}$ joint distribution. Compute exact marginal $q_S$ for a mask $S$ under an order-$m$ contiguous Markov chain ($m = \min(r-1,\ \mathrm{span}(S)-2)$) by contracting transition tensors across unobserved gap positions in $O(\mathrm{span} \cdot 4^{m+1})$ time. Document pseudocount/boundary handling clearly and expose an option to compare stationary $\pi_m$ vs. empirical initial $m$-mer distribution for short sequences. Note that $\mathrm{span}(S) = r$ (contiguous) gives $m = r - 2$ (strictly lower order; non-vacuous); for $r=2$, contiguous has $m=0$ (independence).
4. **C1 / C3 cell-indicator blanking in $4^r \times K$ tables:** Because the pooled $4^r$ margin $n_\cdot(x)$ is fixed in $\mathcal{M}_0$, adding a free word-by-label parameter for word $a$ blanks the **entire label fibre** `mask[a, :] = False` ($\mathrm{df} = K - 1$; 1 df for $K = 2$), **not** a single cell `(a, fg)`. Verify this equivalence by unit test against an explicit IRLS / Newton–Raphson log-linear MLE on small tables.
5. **Exact 1D fibre ($2^r$ and $2^r \times 2$) numerical stability & large-$N$ efficiency:** Evaluate $\log w(t) = -\sum_T \log \Gamma(n_T(t) + 1)$ using `lgamma` and log-sum-exp normalization. Exploit strict unimodality/log-concavity of the hypergeometric-type fibre over its feasible integer interval $[t_{\min}, t_{\max}]$: enumerate exhaustively for small/moderate widths and use mode-centered truncation with rigorous geometric tail bounds (plus exact boundary checks for Tarone $p_{\min}$) when $t_{\max} - t_{\min}$ is huge.
6. **Double-strand canonicalization & self-conjugate variance correction:** Anchor every mask at $s_1 = 0$ ($\binom{w-1}{r-1}$ masks of order $r$). When counting both strands, pair each asymmetric mask $S$ with its mirrored mask $\bar S = \{s_r - s_j : j=r,\dots,1\}$ and drop duplicate mirror masks; on palindromic masks $S = \bar S$ (necessarily even $r$ when $\bar S = S$ and all positions pair symmetrically, or any mask symmetric under reversal), canonicalise words $(a, \mathrm{rc}(a))$ to halve the hypothesis family. Self-conjugate words ($a = \mathrm{rc}(a)$) are counted twice per locus occurrence, inflating naive multinomial variance by a factor of 2; implement an explicit self-conjugate variance adjustment and validate it empirically in `S1`/`S6`.

---

## 2. Software Architecture & Parallel Swarm Ownership

### 2.1 Technology Stack
- **Package & Build:** Python $\ge 3.10$, `pyproject.toml` with `scikit-build-core` + `nanobind` (matching neighbor `HGSSE` conventions), `numpy`, `scipy`, `pytest`; optional `pyarrow` for Parquet export.
- **Reference-First + Compiled Hot Kernels:**
  - Every mathematical module has a clean, readable **pure-NumPy/SciPy reference implementation** in `src/damask/`.
  - Performance-critical inner loops (**multi-mask + block counting**, **batched IPF**, and **exact 1D fibre enumeration**) are accelerated in **C++20 + OpenMP** under `src/cpp/`, parity-tested against the Python references (`|cpp - numpy| < 1e-10`).
  - Hardware available locally: 24 CPU cores, ~15 GB visible WSL RAM, `gcc`/`g++`, `nvcc` (RTX 4070 12 GB — optional CUDA backend deferred until profiling justifies it).

### 2.2 Repository Layout & Exclusive Ownership Map
```text
Damask/
├── source_data/                  # Original proposal & claim-check script (immutable reference)
├── docs/                         # GOVERNANCE, IMPLEMENTATION_PLAN, DEV_DATA_CATALOG, REVIEW_LOG, audit/, templates/
├── src/
│   ├── damask/
│   │   ├── __init__.py
│   │   ├── types.py              # Phase 0 (frozen data contracts & config dataclasses)
│   │   ├── masks.py              # Phase 0 (mask enumeration, anchoring, strand canonicalization)
│   │   ├── io.py                 # Phase 1 [io-counter] (FASTA/plain loader, 2-bit encoding, N-handling)
│   │   ├── counting.py           # Phase 1 [io-counter] (single/double-strand, block & E4 gap-stratified counts)
│   │   ├── ipf.py                # Phase 1 [ipf-priors] (general d-dim IPF, prior q, blanking, face-zero checks)
│   │   ├── priors.py             # Phase 1 [ipf-priors] (E2 uniform, E3 transfer-matrix Markov, C2 reference)
│   │   ├── stats.py              # Phase 1 [stats-peel] (T1, T2a, T2b exact leverage, T2c, peeling)
│   │   ├── fibre.py              # Phase 1 [fibre-exact] (2^r & 2^r x 2 collapse, Wald, exact 1D fibre, Tarone p_min)
│   │   ├── synth.py              # Phase 1 [synth-gen] (nulls, planted words, CpG/codon, GC mix, repeats, S9 contrast)
│   │   ├── calibration.py        # Phase 2 [calibration] (block jackknife, Rao-Scott, self-conj, GC/E4 CMH, min-effect)
│   │   ├── multiplicity.py       # Phase 2 [multiplicity] (Holm, BH, Tarone, Meinshausen, Westfall-Young max-T)
│   │   ├── contrasts.py          # Phase 2 [contrasts-core] (C1, C2, 3-rung ladder, sequence-label perm max-T)
│   │   ├── pipeline.py           # Phase 3 (end-to-end background & contrast scan orchestrator)
│   │   └── cli.py                # Phase 5 (CLI & Arrow/Parquet/TSV export)
│   └── cpp/                      # Phase 2 [cpp-kernels] (C++20 + OpenMP via nanobind)
│       ├── CMakeLists.txt
│       ├── count_kernels.cpp
│       ├── ipf_kernels.cpp
│       ├── fibre_kernels.cpp
│       └── bindings.cpp
├── tests/                        # Unit, parity, edge-case, and oracle-fail pytest suite
└── sandbox/                      # Phase 3 validation experiments S1–S11 + summary report generator
```

### 2.3 Frozen Phase-0 Data Contracts (`src/damask/types.py`)
All parallel workers build strictly against these immutable dataclasses/contracts:
- **Alphabet encoding:** `uint8` with `A=0, C=1, G=2, T=3` and `255` (or `>=4`) for ambiguous/`N` masked bases. Reverse complement map `rc(b) = 3 - b`.
- **`Mask`:** frozen tuple `positions: tuple[int, ...]` with `positions[0] == 0`, strictly increasing; properties `order` ($r$), `span` ($s_r + 1$), `gaps`, `mirror()`, `is_palindromic()`.
- **`CanonicalMaskMap`:** canonical masks plus reverse-complement pairing metadata (`self_conjugate_words` flag/indices for palindromic masks).
- **`Corpus`:** list/array of encoded sequences, `seq_ids`, `lengths`, optional `labels` (int array), `covariates` (float array), `strata` (int array), `strand_mode` (`"single" | "both"`).
- **`MaskCountTable`:** `mask: Mask`, `counts: np.ndarray` shape `(4,)*r` (float64/int64), `n_windows: int`, optional `label_levels: tuple[str, ...] | None` (when contrast table has shape `(4,)*r + (K,)`).
- **`BlockCountTables`:** `mask: Mask`, `block_counts: np.ndarray` shape `(B,) + (4,)*r`, `block_windows: np.ndarray` shape `(B,)`, `block_unit: str` (`"chunk" | "sequence"`).
- **`IPFResult`:** `expected: np.ndarray`, `converged: bool`, `n_iter: int`, `max_margin_err: float`, `max_rel_change: float`, `has_boundary_zeros: bool`, `disconnected: bool`, `effective_df: int`, `top_u_diff: float | None`.
- **`MaskTestResult`:** `mask: Mask`, `g2: float`, `df: int`, `p_value: float`, `rs_scale: float | None`, `df_eff: float | None`, `ipf: IPFResult`.
- **`WordTestResult`:** `mask: Mask`, `word: tuple[int, ...]`, `obs: float`, `exp: float`, `delta_hat: float`, `se_delta: float | None`, `z_score: float`, `g2_1: float | None`, `deviance_bound: float`, `leverage_1_minus_h: float`, `p_value: float`, `p_min_tarone: float | None`, `peel_step: int`, `is_self_conjugate: bool`, `test_kind: str`.
- **`ContrastResult`:** `mask: Mask`, `word: tuple[int, ...]`, `rung1_p: float`, `rung2_p: float`, `rung3_p: float`, `delta_fg: float`, `delta_bg: float`, `delta_diff: float`, `se_diff: float`, `g2_contrast: float`, `df: int`, `irreducible_rung: int`.
- **`ScanConfig`:** `max_span: int` ($w$), `orders: tuple[int, ...]` ($r$), `explainer: Literal["E1","E2","E3","E4"]`, `strand_mode`, `block_size`, `ipf_tol`, `ipf_max_iter`, `peel_alpha`, `min_effect_delta0`, `seed: int`.

---

## 3. Detailed Phased Roadmap (Early Phases 0–3)

### Phase 0 — Project Scaffold & Frozen Contracts *(Sequential Gate, 1 worker + fresh review)*
- **Deliverables:** `pyproject.toml`, Damask `.venv` (or pinned dependency manifest verified against existing wheel cache), `src/damask/__init__.py`, `src/damask/types.py`, `src/damask/masks.py`, `tests/test_masks.py`, `tests/test_claim_checks_parity.py` (locking Appendix A Checks A–D as automated pytest regressions).
- **Key checks:** Exact mask count $\binom{w-1}{r-1}$; anchoring at 0; mirror/palindromic invariants; family sizes `(12, 5) -> 383,856` and `(13, 5) -> 567,616` (proposal §6 table); Claim Checks A–D exact parity.
- **Review gate:** Fresh-context reviewer checks `types.py` contract completeness and `masks.py` canonicalization edge cases (`docs/REVIEW_LOG.md`).

### Phase 1 — Core Statistical Engine *(5 Parallel Swarm Workers + Fresh-Context Verifier)*

| Swarm Worker | Exclusive Files | Scope & Core Responsibilities |
|---|---|---|
| `io-counter` | `src/damask/io.py`, `src/damask/counting.py`, `tests/test_io_and_counting.py` | FASTA/multi-FASTA/plain-text loader, 2-bit encoding (`A=0,C=1,G=2,T=3`), `N`/ambiguous window skipping, contiguous & arbitrary gapped mask counting, block-partitioned counts (fixed bp chunks or per-sequence), `E4` gap-stratified counts, single- & double-strand counting (with reverse-complement canonicalization checks), edge-effect-free table margins. |
| `ipf-priors` | `src/damask/ipf.py`, `src/damask/priors.py`, `tests/test_ipf.py`, `tests/test_priors.py` | General $d$-dim IPF with arbitrary prior $q$, boolean structural-zero mask, convergence tolerance & max-iter guards, boundary/face-zero & disconnected-margin detection, `0 log(0/m) = 0`; `E2` uniform prior, `E3` exact transfer-matrix Markov contraction ($m = \min(r-1, \mathrm{span}-2)$) with configurable pseudocounts and stationary vs. empirical initial $m$-mer distribution, `C2` reference-corpus prior. |
| `stats-peel` | `src/damask/stats.py`, `tests/test_stats_and_peeling.py` | `T1` mask-level $G^2$ ($\mathrm{df}=(|\Sigma|-1)^r$); `T2a` cell-indicator LR $G^2_1$ (signed by $n_a - \tilde m_a$) + $\hat\delta_a$ via blanked $\mathcal{M}_1$; `T2b` exact Haberman leverage $1-h_a$ via contrast basis $B = C^{\otimes r}$ with positive-support restriction + adjusted residual $z_a$; `T2c` deviance lower-bound screen $d(a)$; sequential peeling loop refitting after each rejected cell and recording `peel_step`. |
| `fibre-exact` | `src/damask/fibre.py`, `tests/test_fibre.py` | $2^r$ match/mismatch collapse (direct and inclusion–exclusion) and $2^r \times 2$ contrast collapse; closed-form Wald $\hat u / \sqrt{\widehat{\mathrm{Var}}}$; exact log-space `-lgamma` 1D unimodal fibre PMF, two-sided / one-sided / mid-$p$ values, mode-centered truncation with rigorous tail bounds for large $N$; exact Tarone minimum attainable $p_{\min}$ from fixed $(r-1)$-margins. |
| `synth-gen` | `src/damask/synth.py`, `tests/test_synth.py` | Deterministic RNG generators for: i.i.d. (arbitrary base probs), contiguous Markov order $m=1..5$, empirical Markov-preserving sequence shuffle, planted contiguous/gapped single words with exact log-fold excess $\lambda$ (preserving lower margins or adding excess), CpG-depleted & codon-structured corpora, multi-component GC mixtures, tandem & interspersed repeat families, and equal-frequency differential-interaction contrast corpora (`S9`). |

- **Phase 1 Gate:** Fresh-context verifier (`verifier-p1`) independently audits math, edge cases, **IRLS / Newton–Raphson log-linear MLE parity on small tables** (confirming `ipf` + `stats` + `C1` blanking agree to machine precision), `E3` transfer-matrix parity against brute-force $4^{\mathrm{span}}$ enumeration for small spans, and fibre exactness against brute-force table enumeration. Logged in `docs/REVIEW_LOG.md`. Commit & push.

### Phase 2 — Calibration, Multiplicity, Core Contrasts (`C1`–`C2`) & C++20 Hot Kernels *(4 Parallel Swarm Workers + Fresh-Context Verifier)*

| Swarm Worker | Exclusive Files | Scope & Core Responsibilities |
|---|---|---|
| `calibration` | `src/damask/calibration.py`, `tests/test_calibration.py` | Block jackknife / sandwich per-word variance estimator on `BlockCountTables`; Rao–Scott 1st- and 2nd-order mask $G^2$ design-effect scaling (reusing $(B^\top W^{-1} B)^{-1}$ from `stats`); self-conjugate doubled-count variance factor (`2x` check vs empirical); GC/composition-stratified CMH score combination; `E4` gap-stratified CMH score combination; minimum-effect null $H_0: |\delta| \le \delta_0$ ($z = (|\hat\delta| - \delta_0)/\mathrm{SE}$); parametric bootstrap from $\tilde m$. |
| `multiplicity` | `src/damask/multiplicity.py`, `tests/test_multiplicity.py` | Global Holm FWER & order-budgeted Holm ($\alpha = \sum_r \alpha_r$); Benjamini–Hochberg FDR; Tarone FWER pruning (strictly exact mode + clearly flagged asymptotic mode); Meinshausen mask-then-word hierarchical testing (explicitly forbidding order-$r$ gating on order-$(r-1)$); Westfall–Young max-T aggregator from bootstrap/permutation nulls. |
| `contrasts-core` | `src/damask/contrasts.py`, `tests/test_contrasts.py` | `C1` binary contrast ($4^r \times 2$ lattice with full label-fibre blanking `mask[a, :] = False` and exact $2^r \times 2$ fibre test); `C2` background-corpus-as-prior one-sample test; quick estimator $\hat\Delta = \hat\delta_{\mathrm{fg}} - \hat\delta_{\mathrm{bg}}$; 3-rung contrast ladder (Rung 1 word Fisher → Rung 2 composition-adjusted → Rung 3 full lattice) reporting `irreducible_rung`; sequence-label permutation max-T (preserving overlap, repeats, within-sequence correlation). |
| `cpp-kernels` | `src/cpp/*`, `tests/test_cpp_parity.py`, `bench/bench_kernels.py` | C++20 + OpenMP kernels exposed via `nanobind`: (1) bit-packed multi-mask + block counting, (2) batched IPF (uniform, prior, and structural-zero masked), (3) exact log-space 1D fibre PMF & Tarone $p_{\min}$. Strict `< 1e-10` parity against NumPy/SciPy references on edge cases (zeros, extreme counts, skewed priors). Benchmark target: $(w=12, k=5)$ on a 5 Mb genome in seconds (single-thread & OpenMP thread-invariance verified). |

- **Phase 2 Gate:** Fresh-context verifier (`verifier-p2`) audits calibration, multiplicity, contrast-ladder, and C++ memory/UB/parity safety + runs **`tests/test_oracle_fail.py`**, proving naive/broken estimators actually fail:
  - Uncalibrated naive variance fails on overlapping/repeat-rich nulls (`S6` oracle-fail).
  - `E2` uniform prior rejects gapped Markov nulls (`S2` oracle-fail).
  - Unpeeled testing flags Hamming-neighbour false positives around a strong planted word (`S8` oracle-fail).
  - Rung-1 Fisher misses an equal-frequency differential interaction (`S9` oracle-fail).
  - Naive $1 - h_a = (3/4)^r$ miscalibrates skewed tables vs exact Haberman leverage.
  - Logged in `docs/REVIEW_LOG.md`. Commit & push.

### Phase 3 — Pipeline Integration & Sandbox Validation Suite (`S1`–`S11`)
- Wire `src/damask/pipeline.py` (clean API for single-corpus background scan and two-corpus `C1`/`C2` contrast scan, returning structured results & diagnostics) + unit/integration tests.
- Run all 11 proposal §8 validation experiments (`sandbox/run_s01_*.py` … `sandbox/run_s11_*.py`) in parallel across swarm workers (using real local datasets selected from [`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) for `S4`, `S5`, `S6`, `S10`, `S11`).
- Generate `sandbox/VALIDATION_SUMMARY.md` (with 1–2 concise diagnostic plots per milestone) settling the proposal's **`[open]`** design questions:

| Experiment | Real/Synth Input | Pass Criterion (Proposal §8) | `[open]` Design Choice Settled |
|---|---|---|---|
| **S1** | i.i.d. & Markov orders 1–5 nulls | QQ plots on diagonal per order; empirical FWER $\le$ nominal | Baseline calibration; self-conjugate variance factor; exact vs approx leverage |
| **S2** | Gapped masks on Markov nulls (`E2` vs `E3` vs `E4`) | `E2` rejects (gap shadows); `E3` and `E4` do not | `E3` vs `E4` default; estimated Markov-prior variance correction |
| **S3** | Planted contiguous & gapped words ($\lambda, E, r$) | Power tracks $\lambda^2 E (3/4)^r$; lowest irreducible order recovered | Power/sample-size guidance & reporting threshold |
| **S4** | CpG-depleted, codon-structured & real genome (`2^r` vs `4^r`) | Quantifies real-genome alphabet-collapse leak vs $N$ | Role of §4.4 exact $2^r$ test vs primary $4^r$ table |
| **S5** | GC mixtures (synthetic & multi-genome/chromosomal) | Stratification or $\delta_0$ restores calibration | Default GC-stratification bin width & $\delta_0$ recommendation |
| **S6** | Self-overlapping words, tandem & planted repeat families | Design-effect / block-jackknife scaling restores calibration | Default block size; Rao–Scott vs block jackknife vs repeat masking |
| **S7** | Tarone on vs off across $r$ | Reports effective family size & power gain | Exact vs asymptotic Tarone validity & default status |
| **S8** | Peeling on vs off around strong planted word | Hamming-neighbour false positives removed | Stopping alpha & max-peel-depth defaults |
| **S9** | Planted differential interaction at equal word frequency | Detected by `C1`, missed by Rung-1 Fisher | Confirms core contrast value proposition |
| **S10** | Label permutation with composition mismatch | Calibrated after matching/stratification | Default matching/stratification policy for contrasts |
| **S11** | Real genome sanity check (from `DEV_DATA_CATALOG.md`) | Recovers known over-/under-represented words (e.g., CpG, restriction motifs, Chi/DUS/etc.) | Real-data biological sanity & runtime profile |

- **Phase 3 Gate:** Fresh-context review agent audits `pipeline.py` and `sandbox/` scripts for zero hard-coded outputs, leakage, or misconfigured null generators. Commit & push.

---

## 4. Adaptive Later Phases (Phases 4–6 — Intentionally Less Detailed)

> Exact priorities, defaults, and engineering details in Phases 4–6 will be locked **after** Phase 3 (`S1`–`S11`) resolves the `[open]` questions above and `docs/DEV_DATA_CATALOG.md` identifies the best real datasets.

### Phase 4 — Statistical Design Lock & Extended Contrasts (`C3`–`C10`)
- Lock default statistical policy (`E3` vs `E4`, variance scaling, peeling, Tarone mode, `2^r` role, self-conjugate fix) based on `S1`–`S11` evidence.
- Prioritize and implement remaining contrast contexts from proposal §7.2 based on real datasets available in `docs/DEV_DATA_CATALOG.md`:
  - `C3`: $K$-class homogeneity ($\mathrm{df} = K-1$ per word + pairwise follow-up).
  - `C4`: Matched/stratified pairs (CMH score + exact convolved fibres).
  - `C5`: Quantitative covariate score ($\delta_a + \beta y_j$ with label-permutation variance).
  - `C6`: Ordered position bins relative to a landmark (trend test).
  - `C7`: Strand/orientation paired contrast (word vs reverse complement paired by locus).
  - `C8`: Multi-genome random-effects meta-analysis (+ phylogenetic correlation correction, currently `[open]`).
  - `C9`: Ordered selection rounds / sorted bins (e.g., SELEX rounds from `/home/oliver/data/selex`).
  - `C10`: Corpus vs generative-model samples (reveals higher-order structure missed by generative models).
- Optionally add CUDA acceleration only if profiling shows CPU OpenMP bottlenecks on target workloads.
- **Review gate:** Fresh-context review agent pass on every newly added contrast context (`docs/REVIEW_LOG.md`).

### Phase 5 — Production CLI, Packaging, Incumbent Benchmarks & Full External Model Audit
- Build `src/damask/cli.py` (clean commands for background scan, contrast scan, calibration diagnostics, and TSV/Arrow/Parquet export) and polish packaging/docs (`README.md`, API reference).
- Run fair matched-input benchmarks against locally available incumbents identified in [`docs/DEV_DATA_CATALOG.md`](DEV_DATA_CATALOG.md) (e.g., `STREME`/`DREME`, `HOMER`, `gkm-SVM`) plus background comparators (`R'MES`, `RSAT dyad-analysis`, `YMF`) where available or feasible.
- Complete literature novelty check on open claims `O1`–`O7` (proposal §10) and cache key full texts in gitignored `scratch/literature/` + `docs/LITERATURE_INDEX.md`.
- Freeze tagged release candidate, write `docs/audit/HANDOFF_FEATURE_COMPLETE_AUDIT.md`, and run the **Full External Model Audit** (`docs/GOVERNANCE.md` §2.2) focused on technical accuracy and statistical correctness. Resolve and re-verify all `[BLOCKING]` steers in `docs/audit/AUDIT_LOG.md` before Phase 6.

### Phase 6 — Manuscript Creation & Release (`M0`–`M7`)
Execute [`docs/GOVERNANCE.md`](GOVERNANCE.md) §4 verbatim:
- **`M0`** Purpose reflection & narrative rescoping (`manuscript/M0_RESCOPE.md`, challenged by Claude Fable-B, signed off by O.J.R.).
- **`M1`** Remind O.J.R. to use `/swarm` → `M1a` fresh Strategic-PI `Gemini Neon` (`OUTLINE.md`, `FIGURE_SPEC.md` §1, `REFERENCES_SEED.md`) → `M1b` `Gemini 4 Carbon` swarm calibration audit.
- **`M2`** `Claude Opus 5.5` publication composites + baked-in `weft-phase` legends + visual audit.
- **`M3`** `Gemini Neon` standalone process-free scientific draft (`Oliver J. Rimington`, British English, Sentence case, de-peppered prose, Main + Supplementary Tables, plain-prose `Supplementary Note 1` if needed, closing exact-version AI declaration).
- **`M4`** Fresh `Gemini Neon` big-picture sense & de-peppering review.
- **`M5`** `Claude Fable 5.2 / Opus 5.5 ↔ Gemini Neon` editorial/visual loop (with Salt-Grain filter).
- **`M6`** Dual independent reference checks (Opus + Neon) with paywall triage.
- **`M6.5`** `Claude Opus 5.5` deterministic single-PDF compilation via `tectonic`/XeLaTeX + [`docs/templates/MANUSCRIPT_PREAMBLE.tex`](templates/MANUSCRIPT_PREAMBLE.tex) + automated lint gate + page-by-page visual audit.
- **`M7`** O.J.R. deep read, Zenodo DOI minting, and release.
