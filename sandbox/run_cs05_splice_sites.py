"""CS5: Junction-cropped human 5'/3' splice sites (data files only — never open maxent.py!).

Prep: deduplicate exact cropped sequences, crop tightly to junction (5ss [-3..+6] => 17:26; 3ss [-12..+3] => 8:23),
strand_mode="single", gene-disjoint split + GC-stratified permutation max-T, split-sample confirmation,
plus cluster-split lsgkm_two_sample_test baseline (P4R-4).
"""

from __future__ import annotations

import gzip
import time
import warnings
from pathlib import Path

import numpy as np

from damask import calibration, io, pipeline, surrogates
from damask.masks import word_code_to_str
from damask.types import DecompositionConfig, Mask, ScanConfig
from val_common import save_result_json

S5_PATH = Path("/home/oliver/code/WEFT/data/spliceai_bench/chr7_chr9_5ss_L40.tsv.gz")
S3_PATH = Path("/home/oliver/code/WEFT/data/spliceai_bench/chr7_chr9_3ss_L40.tsv.gz")
GKM_DIR = "/home/oliver/micromamba/envs/gkm/bin"


def _run_splice_site(path: Path, crop: tuple[int, int], score_col: str, seed: int) -> dict:
    if not path.exists():
        return {"status": "SKIPPED", "reason": str(path)}
    c0, c1 = crop
    seen: dict[str, tuple[int, str, float]] = {}
    conflicts = 0
    with gzip.open(path, "rt", encoding="ascii") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ix_seq = header.index("seq40")
        ix_y = header.index("y")
        ix_gene = header.index("gene")
        ix_sc = header.index(score_col)
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            seq = parts[ix_seq][c0:c1].upper()
            if len(seq) != (c1 - c0) or any(ch not in "ACGT" for ch in seq):
                continue
            y = int(parts[ix_y])
            prev = seen.get(seq)
            if prev is not None:
                if prev[0] != y:
                    conflicts += 1
                    seen[seq] = (-1, prev[1], prev[2])
                continue
            seen[seq] = (y, parts[ix_gene], float(parts[ix_sc]))
    items = [(s, v[0], v[1], v[2]) for s, v in seen.items() if v[0] in (0, 1)]
    rng = np.random.default_rng(seed)
    idx0 = [i for i, it in enumerate(items) if it[1] == 0]
    idx1 = [i for i, it in enumerate(items) if it[1] == 1]
    n_cap = min(5_000, len(idx0), len(idx1))
    sel0 = rng.choice(idx0, size=n_cap, replace=False)
    sel1 = rng.choice(idx1, size=n_cap, replace=False)
    sel = np.concatenate([sel0, sel1])
    seqs = [items[i][0] for i in sel]
    labels = np.array([items[i][1] for i in sel], dtype=np.int32)
    scores = np.array([items[i][3] for i in sel], dtype=np.float64)
    # Stratify by gene-group hash bucket (keeps genes intact) combined with GC bins?
    # Use GC bins for split-sample & gene-stratified perm? Build corpus with gene strata for split.
    genes = [items[i][2] for i in sel]
    uniq_genes, g_ids = np.unique(np.array(genes, dtype=object), return_inverse=True)
    corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=labels, covariates=scores, strata=g_ids.astype(np.int32))
    # Explicit gene-disjoint 50/50 split so zero genes leak between disc and conf (Pass 8 [IMPORTANT-5]).
    g_perm = rng.permutation(len(uniq_genes))
    half_g = len(uniq_genes) // 2
    disc_gset = set(g_perm[:half_g].tolist())
    conf_gset = set(g_perm[half_g:].tolist())
    assert len(disc_gset & conf_gset) == 0
    disc_idx = np.array([i for i, gid in enumerate(g_ids.tolist()) if gid in disc_gset], dtype=np.int64)
    conf_idx = np.array([i for i, gid in enumerate(g_ids.tolist()) if gid in conf_gset], dtype=np.int64)
    disc = corp.take(disc_idx, keep_strata=True)
    conf = corp.take(conf_idx, keep_strata=True)
    n_shared_genes = len(set(g_ids[disc_idx].tolist()) & set(g_ids[conf_idx].tolist()))
    # For GC-stratified permutation max-T inside disc/conf, assign GC bins on each gene-disjoint half.
    masks = [Mask((0, 1)), Mask((0, 2)), Mask((0, 3)), Mask((0, 1, 2)), Mask((0, 1, 3))]
    cfg = ScanConfig(max_span=4, orders=(2, 3), strand_mode="single", seed=seed)
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)

    def _with_gc_strata(c_in: io.Corpus) -> io.Corpus:
        gc = calibration._sequence_gc_fractions(c_in)
        st = calibration._equal_width_gc_bins(gc, 6)
        return io.Corpus(
            concat_bases=c_in.concat_bases,
            offsets=c_in.offsets,
            seq_ids=c_in.seq_ids,
            strand_mode=c_in.strand_mode,
            labels=c_in.labels,
            covariates=c_in.covariates,
            strata=st,
        )

    rd = pipeline.scan_contrast(_with_gc_strata(disc), cfg, masks=masks, n_perm=199, decomposition=dcfg)
    rc = pipeline.scan_contrast(_with_gc_strata(conf), cfg, masks=masks, n_perm=199, decomposition=dcfg)
    # C5 trend on MaxEnt score (for positive sites only? No, across balanced sites!).
    r_c5 = pipeline.scan_trend(_with_gc_strata(corp.take(np.concatenate([rng.choice(n_cap, min(2000, n_cap), replace=False), n_cap + rng.choice(n_cap, min(2000, n_cap), replace=False)]), keep_strata=False)), cfg, masks=masks, n_perm=199)
    # lsgkm cluster-split baseline on 1000/1000 subset (adapt l=min(8, crop_len-1)).
    n_gkm = min(1_000, n_cap)
    gkm_idx = np.concatenate([rng.choice(n_cap, n_gkm, replace=False), n_cap + rng.choice(n_cap, n_gkm, replace=False)])
    l_gkm = min(8, (c1 - c0) - 1)
    gkm_res = surrogates.lsgkm_two_sample_test(corp.take(gkm_idx, keep_strata=False), l=l_gkm, k=min(5, l_gkm - 1), seed=seed, gkm_bin_dir=GKM_DIR)

    return {
        "status": "PASS",
        "crop": list(crop),
        "n_unique": len(items),
        "n_conflicts_dropped": conflicts,
        "n_per_group": n_cap,
        "n_genes_disc": len(disc_gset),
        "n_genes_conf": len(conf_gset),
        "n_shared_genes": n_shared_genes,
        "disc_n_rejected": int(rd.rejected.sum()),
        "conf_n_rejected": int(rc.rejected.sum()),
        "c5_n_sig_masks": int(np.sum(r_c5.mask_p_adj <= 0.05)),
        "cards": [
            {"mask": list(cd.mask.positions), "disc_regime": cd.regime, "conf_regime": cc.regime, "disc_p": float(cd.p_mask_adj), "conf_p": float(cc.p_mask_adj)}
            for cd, cc in zip(rd.decomposition_cards or (), rc.decomposition_cards or ())
        ],
        "lsgkm": gkm_res,
    }


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    r5 = _run_splice_site(S5_PATH, (17, 26), "maxent5", seed=501)
    r3 = _run_splice_site(S3_PATH, (8, 23), "maxent3", seed=502)
    ok = all(r.get("status") in ("PASS", "SKIPPED") for r in (r5, r3))
    out = {
        "experiment": "CS5_splice_sites",
        "status": "PASS" if ok else "FAIL",
        "ss5": r5,
        "ss3": r3,
        "key_findings": [
            f"5'SS cropped [17:26]: disc rej={r5.get('disc_n_rejected')}, conf rej={r5.get('conf_n_rejected')}, lsgkm auc={r5.get('lsgkm', {}).get('auc')}",
            f"3'SS cropped [8:23]: disc rej={r3.get('disc_n_rejected')}, conf rej={r3.get('conf_n_rejected')}, lsgkm auc={r3.get('lsgkm', {}).get('auc')}",
        ],
    }
    p = save_result_json("cs05_splice_sites.json", out, time.perf_counter() - t0)
    print(f"Wrote {p} ({out['status']})")


if __name__ == "__main__":
    main()
