"""Damask v1.0 real-data control gate. Rules: docs/SIGNATURE_TRANSFER_PLAN.md section 11.4.

Practice run on made-up data (never opens a real file, never writes the gate result):
    PYTHONPATH=src .venv/bin/python sandbox/run_v1_control_gate.py --practice
One-time real run:
    PYTHONPATH=src .venv/bin/python sandbox/run_v1_control_gate.py --confirm-single-shot
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import damask
from damask import io, pipeline, signature
from damask.masks import enumerate_masks
from damask.types import Mask, ScanConfig

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bench_incumbents import _kmer_spectrum_chi2_p  # noqa: E402
from val_common import current_kernel_sha256  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "sandbox" / "results" / "v1_control_gate.json"
E5_UNITS = Path("/home/oliver/data/e5/units")
PF = Path("/home/oliver/data/e5/raw/ncbi_dataset/data/GCF_000002765.6")
PF_FNA, PF_GFF = PF / "GCF_000002765.6_GCA_000002765_genomic.fna", PF / "genomic.gff"
MAX_DIR = Path("/home/oliver/data/hgsse_pub_data/selex_ctcf_max_jolma2013")
MAX_FG = MAX_DIR / "MAX_TGACCT20NGA_Y_4_ERR195308.fastq.gz"
MAX_BG = MAX_DIR / "ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz"
SELEX = Path("/home/oliver/data/selex")
APA = Path("/home/oliver/data/damask_gate/GSE113849/GSE113849_data_isoforms.csv.gz")
APA_SHA = "97a3717ea9f49f513b8a3db224831297f6962aa03667e09315f5eaa6e8bebcfa"

SEED = 20261225
M4 = Mask((0, 1, 2, 3))
TGTA = 3 * 64 + 2 * 16 + 3 * 4 + 0

# Sources of the known-answer transfer test (plan 11.2): never opened here.
RESERVED = {
    "E2F1", "E2F4", "ELF1", "ELK1", "ELK4", "ESRRA", "GABPA", "HNF4A", "HSF1", "IRF4", "MNT",
    "NFE2", "NFIL3", "NR2F1", "NRF1", "PAX5", "SP1", "TEAD1", "THRB", "USF1", "YY1", "ZNF143",
}
# Proteins that bind E-boxes, as MAX does: not "unrelated".
EBOX = {
    "BHLHE22", "BHLHE23", "CLOCK", "FIGLA", "HES7", "HEY2", "MAX", "MGA", "MSC", "NHLH1",
    "OLIG1", "OLIG2", "TCF4", "TFAP4", "TFE3", "TFEB",
}
N_DECOY_CANDIDATES, N_UNRELATED_MIN, N_PERMUTED, MIN_REPRO = 60, 19, 99, 0.70
READ_CAP, READ_BLOCKS, N_SPLITS, SPLIT_LIMIT, N_REGIONS = 20_000, 200, 200, 17, 1_000

_CODE = np.full(256, 4, dtype=np.uint8)
for _b, _c in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    _CODE[_b] = _c


def _enc(s: str) -> np.ndarray:
    return _CODE[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]


def _dedupe(seqs):
    seen, out = set(), []
    for s in seqs:
        k = s.tobytes()
        if k not in seen:
            seen.add(k)
            out.append(s)
    return out


def _cap(seqs, n, rng):
    if len(seqs) <= n:
        return seqs
    return [seqs[int(i)] for i in np.sort(rng.choice(len(seqs), size=n, replace=False))]


def _fasta(p):
    c = io.load_corpus(p, strand_mode="both")
    return [c.seq_view(i).copy() for i in range(c.n_seqs)]


def _fastq(p):
    out = []
    with gzip.open(p, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                s = _enc(line.strip())
                if s.size and np.all(s < 4):
                    out.append(s)
    return out


def _two_class(x, y, strand):
    lab = np.array([1] * len(x) + [0] * len(y), dtype=np.int32)
    return io.corpus_from_sequences(list(x) + list(y), strand_mode=strand, labels=lab)


# ---------------------------------------------------------------- Arm A1
def _a1_unit(args):
    name, practice, idx = args
    warnings.simplefilter("ignore", UserWarning)
    rng = np.random.default_rng(SEED + 1000 + idx)
    if practice:
        n = (25, 50, 100, 200)[idx % 4]
        gc = rng.beta(4, 26, size=n + 600)
        s = [rng.choice(4, size=540, p=[(1 - g) / 2, g / 2, g / 2, (1 - g) / 2]).astype(np.uint8) for g in gc]
        fg, bg = s[:n], s[n:]
    else:
        fg, bg = _dedupe(_fasta(E5_UNITS / name / "fg.fa")), _dedupe(_fasta(E5_UNITS / name / "bg.fa"))
        fk = {s.tobytes() for s in fg}
        bg = [s for s in bg if s.tobytes() not in fk]
    bg = _cap(bg, 500, rng)
    corp = _two_class(fg, bg, "both")
    res = pipeline.scan_contrast(
        corp, ScanConfig(max_span=6, orders=(3, 4), strand_mode="both", seed=SEED + 2000 + idx),
        masks=enumerate_masks(6, (3, 4)), n_perm=999, stratified=True,
    )
    _, p_chi, _ = _kmer_spectrum_chi2_p(corp, order=3)
    fin = res.p_adj[np.isfinite(res.p_adj)]
    return {"unit": name, "n_fg": len(fg), "n_bg": len(bg), "n_words": int(len(res.p_adj)),
            "n_words_tested": int(fin.size), "min_p_adj": float(fin.min()) if fin.size else None,
            "rejected": bool(np.any(res.rejected)), "naive_p": p_chi, "naive_rejected": bool(p_chi <= 0.05)}


def arm_a1(practice, ex):
    names = [f"practice{i}" for i in range(80)] if practice else sorted(p.name for p in E5_UNITS.iterdir() if p.is_dir())
    rows = list(ex.map(_a1_unit, [(n, practice, i) for i, n in enumerate(names)]))
    k, kn = sum(r["rejected"] for r in rows), sum(r["naive_rejected"] for r in rows)
    ok = len(rows) == 80 and all(r["n_words_tested"] > 0 for r in rows)
    return {"n_units": len(rows), "k_rejected": k, "limit": 6, "k_naive": kn, "naive_min": 32,
            "complete": ok, "passed": bool(ok and k <= 6 and kn >= 32), "rows": rows}


# ---------------------------------------------------------------- Arm A2
def _regions():
    genome, name, buf = {}, None, []
    for line in open(PF_FNA, encoding="ascii"):
        if line[0] == ">":
            if name:
                genome[name] = _enc("".join(buf))
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    genome[name] = _enc("".join(buf))
    genome = {k: v for k, v in genome.items() if k.startswith("NC_") and v.size > 500_000}
    genes, cds, family = [], {}, set()
    for line in open(PF_GFF, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[0] not in genome:
            continue
        att = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        tag = att.get("locus_tag")
        if f[2] in ("gene", "pseudogene"):
            genes.append((f[0], int(f[3]) - 1, int(f[4]), tag))
        elif f[2] == "CDS":
            cds.setdefault(tag, {}).setdefault(att["ID"], []).append((f[0], int(f[3]) - 1, int(f[4]), f[6]))
            prod = att.get("product", "").lower()
            if any(w in prod for w in ("pfemp1", "rifin", "stevor")):
                family.add(tag)
    coding = []
    for tag in sorted(cds):
        if tag in family:
            continue
        parts = sorted(cds[tag][sorted(cds[tag])[0]])
        s = np.concatenate([genome[c][a:b] for c, a, b, _ in parts])
        if parts[0][3] == "-":
            s = np.where(s < 4, 3 - s, s)[::-1].astype(np.uint8)
        if s.size >= 300:
            coding.append(s[:3000].copy())
    between = []
    for c in sorted(genome):
        end = None
        for _, a, b, _ in sorted(g for g in genes if g[0] == c):
            if end is not None and a - end >= 300:
                between.append(genome[c][end:a][:3000].copy())
            end = b if end is None else max(end, b)
    return _dedupe(coding), _dedupe(between)


def _source_reads(name, practice, k):
    rng = np.random.default_rng(SEED + 5000 + k)
    if practice:
        w = np.random.default_rng(91_000 + k).integers(0, 4, size=6)
        bg = [rng.integers(0, 4, size=20).astype(np.uint8) for _ in range(3000)]
        fg = [rng.integers(0, 4, size=20).astype(np.uint8) for _ in range(3000)]
        for s in fg:
            p = int(rng.integers(0, 15))
            s[p : p + 6] = w
    elif name == "MAX":
        fg, bg = _fastq(MAX_FG), _fastq(MAX_BG)
    else:
        fg, bg = _fasta(SELEX / name / "fg.fa"), _fasta(SELEX / name / "bg.fa")
    return _cap(_dedupe(fg), READ_CAP, rng), _cap(_dedupe(bg), READ_CAP, rng), rng


def _source(args):
    """Freeze one source, with its reproducibility on two disjoint halves."""
    name, practice, k = args
    warnings.simplefilter("ignore", UserWarning)
    fg, bg, rng = _source_reads(name, practice, k)
    kw = dict(kind="contrast", n_omnibus_boot=99)
    pf, pb = rng.permutation(len(fg)), rng.permutation(len(bg))
    # Reads are independent, so 200 random blocks per class serve as the resampling units.
    fg, bg = [fg[i] for i in pf], [bg[i] for i in pb]

    def blocks(a, b):
        return [f"f{i % READ_BLOCKS}" for i in range(len(a))] + [f"b{i % READ_BLOCKS}" for i in range(len(b))]

    halves = [
        signature.build_signature(
            _two_class(fg[h::2], bg[h::2], "both"), [M4], unit_ids=blocks(fg[h::2], bg[h::2]),
            name=f"{name}_h{h}", n_decoys=0, seed=SEED + 6000 + 2 * k + h, **kw)
        for h in (0, 1)
    ]
    info = {"name": name, "n_fg": len(fg), "n_bg": len(bg), "repro_lower": None, "eligible": False}
    if any(h.entries[0].status != "tested" for h in halves):
        info["reason"] = "half untested"
        return None, info
    rep = signature.reproducibility_cosine(halves[0], halves[1])[0]
    info["repro_lower"], info["repro_cos"] = float(rep.lower_ci), float(rep.cosine)
    if not (rep.status == "tested" and rep.lower_ci >= MIN_REPRO):
        info["reason"] = "reproducibility below 0.70"
        return None, info
    sig = signature.build_signature(_two_class(fg, bg, "both"), [M4], name=name, unit_ids=blocks(fg, bg),
                                    n_decoys=N_PERMUTED if name == "MAX" else 0,
                                    aligned=name == "MAX", seed=SEED + 7000 + k, **kw)
    info["eligible"] = sig.entries[0].status == "tested"
    return (sig if info["eligible"] else None), info


_G: dict = {}


def _split_init(genes, sig):
    _G["genes"], _G["sig"] = genes, sig


def _split(i):
    warnings.simplefilter("ignore", UserWarning)
    genes, sig = _G["genes"], _G["sig"]
    o = np.random.default_rng(SEED + 8000 + i).permutation(len(genes))
    x, y = [genes[j] for j in o[::2]], [genes[j] for j in o[1::2]]
    units = [f"g{j}" for j in np.concatenate([o[::2], o[1::2]])]
    pr = signature.project_signature(sig, _two_class(x, y, "both"), target_kind="contrast", unit_ids=units,
                                     n_random_decoys=0, n_omnibus_boot=99, seed=SEED + 9000 + i)[0]
    det = signature.detect_activity(_two_class(x, y, "single"), [M4], unit_ids=units, seed=SEED + 9500 + i)[0]
    return pr.status, float(pr.p_value), det.calibration_label, float(det.p_value)


def arm_a2(practice, ex, workers):
    rng = np.random.default_rng(SEED + 3000)
    if practice:
        g1, g2 = rng.beta(8, 24, size=1000), rng.beta(5, 30, size=1000)
        mk = lambda g: rng.choice(4, size=1500, p=[(1 - g) / 2, g / 2, g / 2, (1 - g) / 2]).astype(np.uint8)
        coding, between = [mk(g) for g in g1], [mk(g) for g in g2]
        cands = [f"P{i}" for i in range(24)]
    else:
        coding, between = _regions()
        first = {}
        for d in sorted(p.name for p in SELEX.iterdir() if p.is_dir() and (p / "fg.fa").exists()
                        and (p / "bg.fa").exists()):  # exists() is False for a broken link
            first.setdefault(d.split("_")[0], d)
        cands = [first[t] for t in sorted(first) if t not in RESERVED and t not in EBOX][:N_DECOY_CANDIDATES]
    n_all = (len(coding), len(between))
    coding, between = _cap(coding, N_REGIONS, rng), _cap(between, N_REGIONS, rng)
    got = list(ex.map(_source, [("MAX", practice, 0)] + [(c, practice, i + 1) for i, c in enumerate(cands)]))
    src, src_info = got[0]
    decoys = [s for s, _ in got[1:] if s is not None]
    out = {"n_coding_available": n_all[0], "n_between_available": n_all[1], "n_coding": len(coding),
           "n_between": len(between), "source": src_info, "decoy_candidates": [i for _, i in got[1:]],
           "n_unrelated": len(decoys)}
    if src is None or len(decoys) < N_UNRELATED_MIN:
        return {**out, "passed": False, "reason": "source ineligible or too few unrelated decoys"}
    units = [f"c{i}" for i in range(len(coding))] + [f"b{i}" for i in range(len(between))]
    r = signature.project_signature(
        src, _two_class(coding, between, "both"), target_kind="contrast", unit_ids=units,
        unrelated_decoys=decoys, required_n_permuted_decoys=N_PERMUTED,
        required_n_unrelated_decoys=N_UNRELATED_MIN, seed=SEED + 3500)[0]
    ranks = {k: {"n": v.n_decoys, "rank_p": float(v.rank_p), "refused": v.refused_reason} for k, v in r.decoy_ranks.items()}
    need = [ranks.get("permuted_source"), ranks.get("unrelated_assays")]
    ran = r.status == "tested" and all(x and x["refused"] is None and math.isfinite(x["rank_p"]) for x in need)
    clears = bool(ran and r.p_value <= 0.05 and all(x["rank_p"] <= 0.05 for x in need))
    out["projection"] = {"status": r.status, "theta_excess": r.theta_excess, "theta_raw": r.theta_raw,
                         "cos": r.alignment_cos, "p_value": r.p_value, "direction": r.direction,
                         "ranks": ranks, "claims_transfer": clears}
    with ProcessPoolExecutor(workers, initializer=_split_init, initargs=(coding, src)) as ex2:
        sp = list(ex2.map(_split, range(N_SPLITS)))
    kp = sum(p <= 0.05 for _, p, _, _ in sp)
    kd = sum(p <= 0.05 for _, _, _, p in sp)
    tested = all(s == "tested" and math.isfinite(q) for s, _, _, q in sp)
    out["splits"] = {"n": len(sp), "k_projection": kp, "k_activity_omnibus": kd, "limit": SPLIT_LIMIT,
                     "all_tested": tested, "activity_labels": {x: sum(1 for s in sp if s[2] == x) for x in {s[2] for s in sp}}}
    out["passed"] = bool(ran and not clears and tested and kp <= SPLIT_LIMIT and kd <= SPLIT_LIMIT)
    return out


# ---------------------------------------------------------------- Arm B
def _apa_rows(practice):
    if practice:
        rng = np.random.default_rng(SEED + 4000)
        out = []
        for _ in range(60_000):
            s = rng.integers(0, 4, size=20).astype(np.uint8)
            t = "TGTA" in "".join("ACGT"[b] for b in s)
            n = int(rng.integers(20, 80))
            out.append((s, int(rng.binomial(n, 0.62 if t else 0.4)), n))
        return out
    if hashlib.sha256(APA.read_bytes()).hexdigest() != APA_SHA:
        raise RuntimeError("Reporter file does not match its recorded checksum")
    out = []
    with gzip.open(APA, "rt") as fh:
        r = csv.reader(fh)
        h = next(r)
        cs, cp, ct, cl = (h.index(c) for c in ("seq", "proximal_count", "total_count_vs_distal", "library_name"))
        for x in r:
            if x[cl] != "TOMM5_UPN20WT20_DN_WT20" or len(x[cs]) != 186 or float(x[ct]) < 20:
                continue
            w = x[cs][5:25]
            if set(w) <= set("ACGT") and "AATAAA" not in w and "ATTAAA" not in w:
                out.append((_enc(w), int(float(x[cp])), int(float(x[ct]))))
    return out


def _b_scan(args):
    tag, fg, bg, seed = args
    warnings.simplefilter("ignore", UserWarning)
    masks = enumerate_masks(5, (4,))
    res = pipeline.scan_contrast(_two_class(fg, bg, "single"),
                                 ScanConfig(max_span=5, orders=(4,), strand_mode="single", seed=seed),
                                 masks=masks, n_perm=999, stratified=True)
    t = res.contrasts
    z = np.abs(np.divide(t.quick_delta_diff, t.se_diff, out=np.zeros_like(t.se_diff), where=t.se_diff > 0))
    hit = np.flatnonzero((t.word_code == TGTA) & (t.mask_idx == [m.positions for m in res.masks].index(M4.positions)))
    i = int(hit[0])
    top = [{"mask": list(res.masks[int(t.mask_idx[j])].positions),
            "word": "".join("ACGT"[(int(t.word_code[j]) >> (2 * (3 - q))) & 3] for q in range(4)),
            "z": float(t.quick_delta_diff[j] / t.se_diff[j]), "p_adj": float(res.p_adj[j])} for j in np.argsort(-z)[:5]]
    return {"set": tag, "n_fg": len(fg), "n_bg": len(bg), "n_words": len(t), "n_rejected": int(np.sum(res.rejected)),
            "tgta_rank": int(np.sum(z >= z[i])), "tgta_diff": float(t.quick_delta_diff[i]),
            "tgta_p_adj": float(res.p_adj[i]), "top5": top}


def arm_b(practice, ex):
    rng = np.random.default_rng(SEED + 4500)
    rows, seen = [], set()
    for s, p, t in _apa_rows(practice):
        if s.tobytes() not in seen:
            seen.add(s.tobytes())
            rows.append((math.log((p + 0.5) / (t - p + 0.5)), s))
    order = rng.permutation(len(rows))  # random order, so ties at the cut are broken at random
    rows = sorted((rows[int(i)] for i in order), key=lambda x: x[0])
    n = len(rows) // 3
    lo, hi = [s for _, s in rows[:n]], [s for _, s in rows[-n:]]
    pl, ph = rng.permutation(n), rng.permutation(n)

    def colperm(ss):
        a = np.array(ss)
        return [r.copy() for r in np.stack([rng.permutation(a[:, j]) for j in range(a.shape[1])], axis=1)]

    jobs = [(f"half{h + 1}", [hi[i] for i in ph[h::2]], [lo[i] for i in pl[h::2]], SEED + 4600 + h) for h in (0, 1)]
    jobs.append(("column_permuted", colperm(hi), colperm(lo), SEED + 4610))
    r = list(ex.map(_b_scan, jobs))
    ok = [x["n_words"] == 1024 and x["tgta_rank"] == 1 and x["tgta_p_adj"] <= 0.01 and x["tgta_diff"] > 0 for x in r[:2]]
    return {"n_rows": len(rows), "n_per_class": n, "scans": r, "halves_ok": ok,
            "control_ok": r[2]["n_rejected"] == 0, "passed": bool(all(ok) and r[2]["n_rejected"] == 0)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--practice", action="store_true")
    ap.add_argument("--confirm-single-shot", action="store_true")
    ap.add_argument("--workers", type=int, default=20)
    a = ap.parse_args()
    if a.practice == a.confirm_single_shot:
        print("Choose exactly one of --practice and --confirm-single-shot.", file=sys.stderr)
        return 2
    git = lambda *x: subprocess.run(["git", "-C", str(ROOT), *x], capture_output=True, text=True, check=True).stdout.strip()
    dirty = bool(git("status", "--porcelain"))
    if a.confirm_single_shot and (dirty or OUT.exists()):
        print("REFUSED: the tree is not clean, or a gate result already exists.", file=sys.stderr)
        return 2
    t0, res = time.perf_counter(), {}
    with ProcessPoolExecutor(a.workers) as ex:
        for name, fn in (("A1", lambda: arm_a1(a.practice, ex)), ("B", lambda: arm_b(a.practice, ex)),
                         ("A2", lambda: arm_a2(a.practice, ex, a.workers))):
            res[name] = fn()
            print(f"{name}: passed={res[name]['passed']} ({time.perf_counter() - t0:.0f}s)", flush=True)
    out = {"mode": "practice" if a.practice else "gate", "passed": all(r["passed"] for r in res.values()),
           "git_commit": git("rev-parse", "HEAD"), "git_dirty": dirty, "kernel_sha256": current_kernel_sha256(),
           "damask_version": damask.__version__, "seed": SEED, "elapsed_s": time.perf_counter() - t0, "arms": res}
    txt = json.dumps(signature._sanitize_json(out), indent=1, allow_nan=False)
    if a.practice:
        print(json.dumps({k: {q: v for q, v in r.items() if q not in ("rows", "decoy_candidates")} for k, r in res.items()}, default=str, indent=1))
    else:
        OUT.write_text(txt, encoding="utf-8")
    print("GATE", "PASS" if out["passed"] else "FAIL")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
