"""CS4: Focal / Hybrid / Diffuse Triad + Semi-Synthetic Spike-In Recovery (P4R-1, Plan §4.2).

- Focal: E. coli CTAG, H. influenzae USS, N. meningitidis DUS, MAX HT-SELEX CACGTG
- Hybrid/Diffuse check: oriented RegulonDB promoters vs real intergenic; E. coli 5'->3' CDS vs intergenic
- Semi-synthetic spike-in recovery (default n_seqs=pool//2, P4R-1) across graded epsilon
"""

from __future__ import annotations

import time
import warnings
from pathlib import Path

import numpy as np

from damask import io, pipeline, surrogates
from damask.masks import str_to_word_code
from damask.types import DecompositionConfig, Mask, ScanConfig
from val_common import save_result_json

ECOLI_FNA = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
ECOLI_GFF = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.gff")
HINF_FNA = Path("/home/oliver/data/tmap/controls/Haemophilus_influenzae/GCA_000197875.1/genome.fna")
NMEN_FNA = Path("/home/oliver/data/tmap/controls/Neisseria_meningitidis/GCA_000026965.1/genome.fna")
REGULON_GFF = Path("/home/oliver/data/regulondb/raw/PromoterSet.gff3")
SELEX_DIR = Path("/home/oliver/data/hgsse_pub_data/selex_ctcf_max_jolma2013")


def _extract_gff_windows(genome: np.ndarray, gff_path: Path, feature: str, *, up: int = 0, down: int = 0, max_n: int = 500) -> list[np.ndarray]:
    out: list[np.ndarray] = []
    if not gff_path.exists():
        return out
    with open(gff_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7 or parts[2] != feature:
                continue
            s0 = int(parts[3]) - 1
            e0 = int(parts[4])
            st = parts[6]
            if up > 0 or down > 0:
                anchor = s0 if st == "+" else (e0 - 1)
                a, b = (anchor - up, anchor + down) if st == "+" else (anchor - down + 1, anchor + up + 1)
            else:
                a, b = s0, e0
            if a < 0 or b > genome.size or b - a < 80:
                continue
            seg = genome[a:b]
            if st == "-":
                seg = np.where(seg < 4, 3 - seg, seg)[::-1]
            if np.all(seg < 4):
                out.append(seg.astype(np.uint8))
            if len(out) >= max_n:
                break
    return out


def _extract_intergenic(genome: np.ndarray, gff_path: Path, *, max_n: int = 500, win_len: int = 120) -> list[np.ndarray]:
    covered = np.zeros(genome.size, dtype=bool)
    with open(gff_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5 or parts[2] not in ("CDS", "gene", "tRNA", "rRNA"):
                continue
            s0 = max(0, int(parts[3]) - 1)
            e0 = min(genome.size, int(parts[4]))
            covered[s0:e0] = True
    out: list[np.ndarray] = []
    pos = 0
    while pos + win_len <= genome.size and len(out) < max_n:
        if not np.any(covered[pos : pos + win_len]) and np.all(genome[pos : pos + win_len] < 4):
            out.append(genome[pos : pos + win_len].astype(np.uint8))
            pos += win_len * 2
        else:
            pos += 50
    return out


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    m4 = Mask((0, 1, 2, 3))
    m3 = Mask((0, 1, 2))
    triad: dict = {}
    findings: list[str] = []

    # 1. Focal genomes (E. coli, H. influenzae, N. meningitidis)
    for label, path in (("ecoli", ECOLI_FNA), ("hinf", HINF_FNA), ("nmen", NMEN_FNA)):
        if not path.exists():
            triad[label] = {"status": "SKIPPED"}
            continue
        corp = io.load_corpus(path, strand_mode="both")
        res = pipeline.scan_background(
            corp,
            ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both"),
            masks=[m4],
            decomposition=dcfg,
        )
        c = res.decomposition_cards[0] if res.decomposition_cards else None
        triad[label] = {
            "n_rejected": int(res.rejected.sum()),
            "regime": c.regime if c else "none",
            "f1": float(c.f_peel_star_1) if c else 0.0,
            "k_peeled": int(c.k_peeled) if c else 0,
        }
        findings.append(f"CS4 genome {label}: regime={triad[label]['regime']}, f1={triad[label]['f1']:.3f}, rej={triad[label]['n_rejected']}")

    # 2. RegulonDB oriented promoters vs intergenic & E. coli CDS vs intergenic
    if ECOLI_FNA.exists() and ECOLI_GFF.exists():
        g = io.load_corpus(ECOLI_FNA, strand_mode="single").seq_view(0)
        inter = _extract_intergenic(g, ECOLI_GFF, max_n=600, win_len=120)
        cds = [s[:120] for s in _extract_gff_windows(g, ECOLI_GFF, "CDS", max_n=600) if s.size >= 120]
        if len(cds) >= 100 and len(inter) >= 100:
            n_m = min(len(cds), len(inter))
            corp_cds = io.corpus_from_sequences(
                inter[:n_m] + cds[:n_m], strand_mode="single", labels=np.array([0] * n_m + [1] * n_m, dtype=np.int32)
            )
            r_cds = pipeline.scan_contrast(corp_cds, ScanConfig(strand_mode="single", seed=404), masks=[m3, m4], n_perm=199, decomposition=dcfg)
            triad["ecoli_cds_vs_intergenic"] = {
                "n_per_group": n_m,
                "n_rejected": int(r_cds.rejected.sum()),
                "regimes": {str(list(c.mask.positions)): c.regime for c in (r_cds.decomposition_cards or ())},
            }
            findings.append(f"CS4 CDS vs intergenic: rej={int(r_cds.rejected.sum())}, regimes={triad['ecoli_cds_vs_intergenic']['regimes']}")
        if REGULON_GFF.exists():
            promos = _extract_gff_windows(g, REGULON_GFF, "transcription_start_site", up=80, down=40, max_n=600)
            if len(promos) >= 100 and len(inter) >= 100:
                n_p = min(len(promos), len(inter))
                corp_p = io.corpus_from_sequences(
                    inter[:n_p] + promos[:n_p], strand_mode="single", labels=np.array([0] * n_p + [1] * n_p, dtype=np.int32)
                )
                r_p = pipeline.scan_contrast(corp_p, ScanConfig(strand_mode="single", seed=405), masks=[m3, m4], n_perm=199, decomposition=dcfg)
                triad["regulondb_promoters_vs_intergenic"] = {
                    "n_per_group": n_p,
                    "n_rejected": int(r_p.rejected.sum()),
                    "regimes": {str(list(c.mask.positions)): c.regime for c in (r_p.decomposition_cards or ())},
                }
                findings.append(f"CS4 RegulonDB promoters vs intergenic: rej={int(r_p.rejected.sum())}, regimes={triad['regulondb_promoters_vs_intergenic']['regimes']}")

    # 3. Spike-in recovery curve using DEFAULT n_seqs=None (verifies P4R-1 in real background!)
    spike_curve = []
    if ECOLI_FNA.exists():
        ec = io.load_corpus(ECOLI_FNA, strand_mode="single")
        chunks, _ = ec.chunk(250)
        rng = np.random.default_rng(406)
        pick = rng.choice(chunks.n_seqs, size=min(800, chunks.n_seqs), replace=False)
        bg_pool = chunks.take(pick, keep_strata=False)
        acg = str_to_word_code("ACG")
        sc_fn = lambda w: ((w[:, 0] == 0) & (w[:, 1] == 1) & (w[:, 2] == 2)).astype(np.float64)
        for eps in (0.0, 20.0, 60.0, 150.0):
            sp = surrogates.generate_importance_resampled_spike_in(bg_pool, m3, sc_fn, eps, seed=406)
            rc = pipeline.scan_contrast(sp.combined_corpus(), ScanConfig(strand_mode="single", seed=406), masks=[m3], n_perm=99)
            spike_curve.append({
                "epsilon": float(eps),
                "realised_epsilon": float(sp.realised_epsilon),
                "acg_p_adj": float(rc.p_adj[acg]),
                "detected": bool(rc.rejected[acg]),
            })
        findings.append(f"CS4 spike-in recovery (default n_seqs=None): {[(x['epsilon'], x['realised_epsilon'], x['detected']) for x in spike_curve]}")

    mono_ok = True
    if spike_curve:
        real_eps = [x["realised_epsilon"] for x in spike_curve]
        mono_ok = (
            all(real_eps[i] <= real_eps[i + 1] for i in range(len(real_eps) - 1))
            and real_eps[-1] > real_eps[0]
            and (not spike_curve[0]["detected"])
            and spike_curve[-1]["detected"]
        )

    out = {
        "experiment": "CS4_triad_and_spikein",
        "status": "PASS" if mono_ok else "FAIL",
        "triad": triad,
        "spike_in_recovery": spike_curve,
        "key_findings": findings,
    }
    p = save_result_json("cs04_triad_and_spikein.json", out, time.perf_counter() - t0)
    print(f"Wrote {p} ({out['status']})")


if __name__ == "__main__":
    main()
