# Damask v1.0 Guide (`damask.signature.v3`)

> **Important statement on pooled composition:** The readouts describe the pooled sequences supplied. If one dataset mixes sequences of different composition, the mixture itself creates top-order signal, and the core reports it. That is a true property of the data and not necessarily shared biology. In simulation, a mixture in one group gave a signal in **400 of 400** runs although no gene had one.

All examples below use **synthetic sequences only**.

---

## 1. Core: Excess Signature, Independent Reproducibility, and Projection

Every core readout applies the same control engine (`DMK-S39`) to signatures, split-half reproducibility, permuted-source decoys, independent-replicate cosine limits, and projections. Excess (`raw - control`) is the default everywhere.

```python
import numpy as np
from damask import io, build_signature, reproducibility_cosine, project_signature
from damask.types import Mask

def make_genes(n_genes, length, seed, tag_copies=0):
    rng = np.random.default_rng(seed)
    seqs = []
    for _ in range(n_genes):
        s = rng.integers(0, 4, size=length, dtype=np.uint8)
        for _ in range(tag_copies):
            p = int(rng.integers(0, length - 3))
            s[p : p + 3] = [3, 0, 2]  # TAG
        seqs.append(s)
    return io.corpus_from_sequences(seqs, strand_mode="single"), [f"g{i}" for i in range(n_genes)]

m3 = Mask((0, 1, 2))
corp_a, units_a = make_genes(60, 2000, seed=1, tag_copies=15)
corp_b, units_b = make_genes(60, 2000, seed=2, tag_copies=15)
corp_t, units_t = make_genes(60, 2000, seed=3, tag_copies=15)

sig_a = build_signature(corp_a, [m3], name="repA", kind="strand", unit_ids=units_a, n_decoys=19, seed=10)
sig_b = build_signature(corp_b, [m3], name="repB", kind="strand", unit_ids=units_b, n_decoys=19, seed=11)

rep = reproducibility_cosine(sig_a, sig_b)[0]
print(f"excess cos={rep.cosine:.3f}, LCL={rep.lower_ci:.3f}, raw cos={rep.raw_cosine:.3f}, label={rep.calibration_label}")

proj = project_signature(sig_a, corp_t, target_kind="strand", unit_ids=units_t, n_random_decoys=200, seed=12)[0]
print(f"theta_excess={proj.theta_excess:.4f} (raw={proj.theta_raw:.4f}, ctrl={proj.theta_composition:.4f}), "
      f"p={proj.p_value:.3g}, dir={proj.direction}, label={proj.calibration_label}")
```

---

## 2. Strand Detector (`detect_strand`)

Tests `sense - rc` inside calibrated scope (`3`/`4`-letter masks, built-in control with `composition_window_bp=100` and `n_composition_shuffles >= 5`, `min_observed_cell >= 15`, family labels supplied, `n_units >= 30`, `effective_n_units >= 20`, `max_unit_share <= 0.20`, `n_omnibus_boot >= 999` in omnibus mode, and `n_strand_flips >= 1000` in detectors) with an automatic 1,000-flip strand-flip self-check (`> 8%` rejection marks the row `"failed self-check"`). In omnibus mode the strand-flip check detects only mislabelled families (labelled copies not grouped by unit/family ID); neither form (omnibus nor frozen-signature) detects unlabelled copies or composition bias. Published exam power is for a frozen signature matching the planted pattern exactly, with ungated omnibus power reported alongside.

Strand mode supports contiguous patterns and **symmetric** gaps only (e.g., `0,2,4` or `0,1,5,6`); asymmetric gaps (e.g., `0,1,3`) return `untested` with reason `asymmetric_gap_not_supported_in_strand_mode`. **Known limit:** very strong local GC strand skew in 300-bp islands can elevate false positives; Damask emits a `UserWarning` (`"strong_local_strand_skew"`) when `>= 15%` of sequences contain a 300-bp window with `G+C >= 165` and `|G-C|/(G+C) >= 0.25`.

```python
from damask import detect_strand

det_omni = detect_strand(corp_t, [m3], unit_ids=units_t, seed=20)[0]
print(f"omnibus p={det_omni.p_value:.3g}, label={det_omni.calibration_label}, "
      f"flip_rate={det_omni.strand_flip_check.reject_rate:.3f}")

det_sig = detect_strand(corp_t, [m3], signature=sig_a, unit_ids=units_t, seed=21)[0]
print(f"signature p={det_sig.p_value:.3g}, dir={det_sig.direction}, label={det_sig.calibration_label}")
```

---

## 3. Activity Detector (`detect_activity`)

Tests `(sense - rc)_X - (sense - rc)_Y` between two groups (e.g., active vs inactive genes). Uses strand differences so composition islands in one group stay controlled. Resamples units independently within each group, or deletes shared units from both groups when `unit_ids` overlap completely. As in `detect_strand`, the omnibus strand-flip self-check detects only mislabelled families, and neither form detects unlabelled copies or composition bias; published exam power is for a frozen signature matching the planted pattern exactly.

```python
from damask import detect_activity

rng = np.random.default_rng(30)
seqs, labels, units = [], [], []
for g in range(60):  # class 1 (active): planted TAG
    s = rng.integers(0, 4, size=2000, dtype=np.uint8)
    for _ in range(15):
        p = int(rng.integers(0, 1997))
        s[p : p + 3] = [3, 0, 2]
    seqs.append(s); labels.append(1); units.append(f"active_{g}")
for g in range(60):  # class 0 (inactive): background
    seqs.append(rng.integers(0, 4, size=2000, dtype=np.uint8))
    labels.append(0); units.append(f"inactive_{g}")

act_corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=np.array(labels, dtype=np.int32))
act_res = detect_activity(act_corp, [m3], unit_ids=units, seed=31)[0]
print(f"activity p={act_res.p_value:.3g}, label={act_res.calibration_label}, "
      f"flip_rate={act_res.strand_flip_check.reject_rate:.3f}")
```

---

## 4. User-Supplied Controls (`matched`, `unmatched`, `none`)

Damask reports target minus control and checks base/dinucleotide composition match (warning if far off). Custom controls always label the result `"outside calibrated scope"` (or `"no control"` for `none`).

```python
from damask import ControlSpec

# Example A: a matched control that CONTAINS the same signal removes it.
ctrl_sig, _ = make_genes(60, 2000, seed=99, tag_copies=15)
sig_same = build_signature(
    corp_t, [m3], name="ctrl_has_signal", kind="strand", unit_ids=units_t,
    control=ControlSpec(kind="matched", corpus=ctrl_sig, unit_ids=units_t), n_decoys=0,
)
print("Control contains signal -> ||raw||:", round(sig_same.entries[0].raw_norm, 4),
      "||excess||:", round(sig_same.entries[0].norm, 4),
      "label:", sig_same.calibration_label)

# Example B: an unmatched control that LACKS a strong nuisance leaves it in.
rng = np.random.default_rng(40)
# Target has a GC-skewed island in every sequence (nuisance); control is uniform.
t_seqs = []
for _ in range(50):
    s = rng.choice(4, size=2000, p=[0.25, 0.25, 0.25, 0.25]).astype(np.uint8)
    s[:500] = rng.choice(4, size=500, p=[0.10, 0.30, 0.50, 0.10]).astype(np.uint8)
    t_seqs.append(s)
c_seqs = [rng.choice(4, size=2000, p=[0.25, 0.25, 0.25, 0.25]).astype(np.uint8) for _ in range(50)]
t_nuis = io.corpus_from_sequences(t_seqs, strand_mode="single")
c_flat = io.corpus_from_sequences(c_seqs, strand_mode="single")

sig_miss = build_signature(
    t_nuis, [m3], name="ctrl_lacks_nuisance", kind="strand",
    unit_ids=[f"t{i}" for i in range(50)],
    control=ControlSpec(kind="unmatched", corpus=c_flat, unit_ids=[f"c{i}" for i in range(50)]),
    n_decoys=0,
)
cm = sig_miss.entries[0].composition_match
print("Control lacks nuisance -> ||excess||:", round(sig_miss.entries[0].norm, 4),
      "far_off:", cm.far_off, "dinuc_l1:", round(cm.dinuc_l1_diff, 4))
```

---

## 5. Exploration View, Attempt Ledger, and Batch Table

```python
from damask import explore_signature, ExplorationLedger, TargetSpec, batch_project

exp = explore_signature(sig_a, top_k_per_mask=5)
print(exp.caution)
for ld in exp.ranked_leads[:3]:
    print(ld.words, "group=", ld.is_group, "eff=", round(ld.effect_size, 4), "p=", f"{ld.p_value:.3g}")

ledger = ExplorationLedger()
ledger.record(exp, dataset_name="repA")
print("Ledger BH rows:", len(ledger.fdr_table(alpha=0.05)["rows"]))

batch = batch_project(
    [sig_a, sig_b],
    [TargetSpec(name="t1", corpus=corp_t, target_kind="strand", unit_ids=units_t)],
    mode="confirm",
)
print("Batch family_size:", batch.family_size, "p_adj_holm:", batch.rows[0]["p_adj_holm"])
```

---

## 6. Final Exam Results (`v1.0`, `d974e70`)

Single-shot run on `signature-mode` (`69b13c6`, code `22afdaf`, `git_dirty=false`, `sandbox/results/v1_final_exam.json`): **`PASS`**, `0` final failures. Covered **four patterns** (`0,1,2`; `0,2,4`; `0,1,2,3`; `0,1,5,6`), both detectors (`strand`, `activity`), `2,000` runs/setting (`2,000` batch trials × `200` comparisons: `real=0: avg_fdr=0.0460`, `real=20: avg_fdr=0.0373`), and a single automatic `10,000`-run retry.

**Reproducibility lower limit is cautious:** the 95% lower confidence limit held in **`99.95%` to `100.0%`** of runs (`1999/2000` at `true=0.608`, `2000/2000` at `0.715`, `2000/2000` at `0.873`, and `2000/2000` at `1.0` with `copies=30`), so it understates agreement.

### False-Positive Rates by Group (initial `n=2,000`)

| Group | Rows | Pooled `p <= 0.05` | Worst `p <= 0.05` | Pooled `p <= 0.01` | Worst `p <= 0.01` |
|---|---:|---:|---|---:|---|
| Ordinary | 144 | 13,779/287,984 (`4.78%`) | `127/2000` (`6.35%`, `activity omnibus uneven_gene_lengths [0,1,2]`) | 2,541/287,984 (`0.88%`) | `31/2000` (`1.55%`, `strand signature constant_skew [0,2,4]`) |
| Stress | 120 | 11,538/239,997 (`4.81%`) | `125/2000` (`6.25%`, `strand signature_comp_aligned unbal_islands_200_both [0,1,2]`) | 2,182/239,997 (`0.91%`) | `30/2000` (`1.50%`, `activity signature unbal_islands_200_both [0,1,5,6]`) |
| Combined | 48 | 4,287/96,000 (`4.47%`) | `116/2000` (`5.80%`, `activity signature comb_same_planted_both_groups [0,1,2]`) | 716/96,000 (`0.75%`) | `25/2000` (`1.25%`, `strand signature comb_short_masked_repeats [0,2,4]`) |

### Known-Limit Curve (300-bp Unbalanced Islands, Ungated)

| GC Skew | Pooled `p <= 0.05` | Range `p <= 0.05` | Pooled `p <= 0.01` | `strand comp_aligned [0,1,2]` (corr vs uncorr) | `strand comp_aligned [0,2,4]` (corr vs uncorr) |
|---:|---:|---:|---:|---|---|
| 0.20 | 2,417/48,000 (`5.04%`) | `82–125/2000` (`4.10%–6.25%`) | 435/48,000 (`0.91%`) | `96/2000` (`4.80%`) vs `1994/2000` (`99.70%`) | `120/2000` (`6.00%`) vs `874/2000` (`43.70%`) |
| 0.30 | 2,501/48,000 (`5.21%`) | `79–143/2000` (`3.95%–7.15%`) | 484/48,000 (`1.01%`) | `143/2000` (`7.15%`) vs `2000/2000` (`100.0%`) | `130/2000` (`6.50%`) vs `1618/2000` (`80.90%`) |

### Power Curve (Exact-Match Frozen Signature `SG` / Ungated Omnibus `OM`)

| Detector | Copies/2 kb | `[0,1,2]` (`SG`/`OM`) | `[0,2,4]` (`SG`/`OM`) | `[0,1,2,3]` (`SG`/`OM`) | `[0,1,5,6]` (`SG`/`OM`) |
|---|---:|---|---|---|---|
| `strand` | 5 | `99.2%` / `100.0%` | `85.3%` / `31.4%` | `100.0%` / `99.8%` | `100.0%` / `99.9%` |
| `strand` | 10 | `100.0%` / `100.0%` | `99.95%` / `92.1%` | `100.0%` / `100.0%` | `100.0%` / `100.0%` |
| `strand` | 15 | `100.0%` / `100.0%` | `100.0%` / `100.0%` | `100.0%` / `100.0%` | `100.0%` / `100.0%` |
| `strand` | 20 | `100.0%` / `100.0%` | `100.0%` / `100.0%` | `100.0%` / `100.0%` | `100.0%` / `100.0%` |
| `activity` | 5 | `85.7%` / `99.0%` | `54.7%` / `15.0%` | `99.4%` / `80.8%` | `99.9%` / `87.2%` |
| `activity` | 10 | `99.95%` / `100.0%` | `96.8%` / `53.5%` | `100.0%` / `98.5%` | `100.0%` / `99.6%` |
| `activity` | 15 | `100.0%` / `100.0%` | `99.95%` / `91.8%` | `100.0%` / `99.9%` | `100.0%` / `100.0%` |
| `activity` | 20 | `100.0%` / `100.0%` | `100.0%` / `98.9%` | `100.0%` / `99.9%` | `100.0%` / `100.0%` |

### All 8 Rows That Needed the `10,000`-Run Retry (All Passed)

| Row | Initial (`n=2,000`) | Retry (`n=10,000`) | Final |
|---|---|---|---|
| `core_accuracy` `state:matched` `[0,1,2]` | `1882/2000` (`0.9410`, CI-lo `0.9298`) | `9513/10000` (`0.9513`, CI-lo `0.9469`) | `PASS` |
| `strand omnibus no_comp_change [0,1,2,3]` | `r05=92/1999`, `r01=28/1999` (hi `0.0202`) | `r05=439/10000`, `r01=81/10000` (hi `0.0101`) | `PASS` |
| `strand signature constant_skew [0,2,4]` | `r05=101/2000`, `r01=31/2000` (hi `0.0219`) | `r05=490/10000`, `r01=97/10000` (hi `0.0118`) | `PASS` |
| `strand signature strong_unrelated_pattern [0,2,4]` | `r05=118/2000` (hi `0.0702`), `r01=25/2000` | `r05=509/10000` (hi `0.0554`), `r01=99/10000` | `PASS` |
| `strand signature strong_unrelated_pattern [0,1,5,6]` | `r05=122/2000` (hi `0.0724`), `r01=27/2000` | `r05=474/9992` (hi `0.0518`), `r01=79/9992` | `PASS` |
| `strand signature unequal_group_sizes [0,1,5,6]` | `r05=103/2000`, `r01=29/2000` (hi `0.0208`) | `r05=449/10000`, `r01=76/10000` (hi `0.0095`) | `PASS` |
| `activity signature balanced_islands [0,2,4]` | `r05=118/2000` (hi `0.0702`), `r01=21/2000` | `r05=445/10000` (hi `0.0487`), `r01=93/10000` | `PASS` |
| `activity omnibus uneven_gene_lengths [0,1,2]` | `r05=127/2000` (hi `0.0751`), `r01=16/2000` | `r05=499/10000` (hi `0.0544`), `r01=86/10000` | `PASS` |
