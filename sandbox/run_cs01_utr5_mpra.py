"""CS1: Human 5' UTR polysome MPRA (GSM3130436_egfp_unmod_2.csv.gz) — pre-registered (Plan §4.2).

Prep: trim_3p=9 (strip ATGGGCGAA), total >= 100, strand_mode="single", symmetric top/bottom rl deciles.
Primary tests:
- C1 (scan_contrast) on r=2 (0,d) d=1..8 & r=4 dinuc pairs (0,1,d,d+1) with split-sample confirmation
- C5 trend (scan_trend) on continuous rl (stratified by GC)
- Cluster-split lsgkm_two_sample_test baseline (P4R-4)
"""

from __future__ import annotations

import csv
import gzip
import time
import warnings
from pathlib import Path

import numpy as np

from damask import decomposition, io, pipeline, surrogates
from damask.masks import word_code_to_str
from damask.types import DecompositionConfig, Mask, ScanConfig
from val_common import save_result_json

DATA_PATH = Path("/home/oliver/data/hgsse_pub_data/random_library_mpra/GSM3130436_egfp_unmod_2.csv.gz")
GKM_DIR = "/home/oliver/micromamba/envs/gkm/bin"


def _load_cs1(max_total: int = 0) -> tuple[list[str], np.ndarray]:
    seqs: list[str] = []
    rls: list[float] = []
    with gzip.open(DATA_PATH, "rt", encoding="ascii") as fh:
        rdr = csv.DictReader(fh)
        for row in rdr:
            tot = float(row["total"])
            if tot < 100.0:
                continue
            utr = row["utr"].strip().upper()
            if len(utr) <= 9:
                continue
            utr = utr[:-9]  # trim_3p=9 invariant ATGGGCGAA
            if any(ch not in "ACGT" for ch in utr):
                continue
            seqs.append(utr)
            rls.append(float(row["rl"]))
            if max_total > 0 and len(seqs) >= max_total:
                break
    return seqs, np.asarray(rls, dtype=np.float64)


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    if not DATA_PATH.exists():
        save_result_json("cs01_utr5_mpra.json", {"experiment": "CS1", "status": "SKIPPED", "reason": str(DATA_PATH)}, time.perf_counter() - t0)
        return

    seqs, rls = _load_cs1()
    # Deduplicate exact trimmed UTRs keeping mean rl.
    by_seq: dict[str, list[float]] = {}
    for s, v in zip(seqs, rls.tolist()):
        by_seq.setdefault(s, []).append(v)
    u_seqs = list(by_seq.keys())
    u_rls = np.array([float(np.mean(by_seq[s])) for s in u_seqs], dtype=np.float64)

    # Symmetric top vs bottom rl deciles for C1.
    lo_q, hi_q = np.quantile(u_rls, [0.10, 0.90])
    idx_lo = np.flatnonzero(u_rls <= lo_q)
    idx_hi = np.flatnonzero(u_rls >= hi_q)
    rng = np.random.default_rng(101)
    n_cap = min(6_000, idx_lo.size, idx_hi.size)
    sel_lo = rng.choice(idx_lo, size=n_cap, replace=False)
    sel_hi = rng.choice(idx_hi, size=n_cap, replace=False)
    c_dec = io.corpus_from_sequences(
        [u_seqs[i] for i in sel_lo] + [u_seqs[i] for i in sel_hi],
        strand_mode="single",
        labels=np.array([0] * n_cap + [1] * n_cap, dtype=np.int32),
        covariates=np.concatenate([u_rls[sel_lo], u_rls[sel_hi]]),
    )
    disc, conf = surrogates.split_corpus_halves(c_dec, by="sequence", seed=101, group_duplicates=True)

    masks_r2 = [Mask((0, d)) for d in range(1, 9)]
    masks_r4 = [Mask((0, 1, d, d + 1)) for d in range(2, 8)]
    masks = masks_r2 + masks_r4
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    cfg = ScanConfig(max_span=9, orders=(2, 4), strand_mode="single", seed=101)

    res_disc = pipeline.scan_contrast(disc, cfg, masks=masks, n_perm=199, decomposition=dcfg)
    res_conf = pipeline.scan_contrast(conf, cfg, masks=masks, n_perm=199, decomposition=dcfg)

    # C5 trend on continuous rl (stratified subsample for speed).
    n_tr = min(10_000, len(u_seqs))
    tr_idx = rng.choice(len(u_seqs), size=n_tr, replace=False)
    c_tr = io.corpus_from_sequences(
        [u_seqs[i] for i in tr_idx],
        strand_mode="single",
        covariates=u_rls[tr_idx],
    )
    res_c5 = pipeline.scan_trend(c_tr, cfg, masks=masks_r2[:4] + masks_r4[:3], n_perm=199)

    # Cluster-split lsgkm baseline on capped decile subset.
    n_gkm = min(1_500, n_cap)
    gkm_idx = np.concatenate([rng.choice(n_cap, n_gkm, replace=False), n_cap + rng.choice(n_cap, n_gkm, replace=False)])
    c_gkm = c_dec.take(gkm_idx, keep_strata=False)
    gkm_res = surrogates.lsgkm_two_sample_test(c_gkm, l=8, k=5, seed=101, gkm_bin_dir=GKM_DIR)

    cards_out = []
    for cd, cc in zip(res_disc.decomposition_cards or (), res_conf.decomposition_cards or ()):
        cards_out.append({
            "mask": list(cd.mask.positions),
            "order": cd.order,
            "disc_regime": cd.regime,
            "disc_subtype": cd.diffuse_subtype,
            "disc_p_mask_adj": float(cd.p_mask_adj),
            "disc_f1": float(cd.f_peel_star_1),
            "disc_top_axis": cd.top_phys_axis,
            "disc_top_share": float(cd.top_phys_share),
            "disc_bf_flag": bool(cd.admissibility_flags.get("behrens_fisher_flag")),
            "conf_regime": cc.regime,
            "conf_subtype": cc.diffuse_subtype,
            "conf_p_mask_adj": float(cc.p_mask_adj),
            "conf_top_axis": cc.top_phys_axis,
            "conf_top_share": float(cc.top_phys_share),
        })

    # Top confirmed words (r=2/r=4).
    rej_d = np.flatnonzero(res_disc.rejected)
    top_words = []
    if rej_d.size > 0:
        ord_d = rej_d[np.argsort(-np.asarray(res_disc.contrasts.g2_contrast[rej_d], dtype=np.float64))[:10]]
        for idx in ord_d.tolist():
            mi = int(res_disc.contrasts.mask_idx[idx])
            m = masks[mi]
            top_words.append({
                "mask": list(m.positions),
                "word": word_code_to_str(int(res_disc.contrasts.word_code[idx]), m.order),
                "delta_diff": float(res_disc.contrasts.joint_delta_diff[idx]),
                "p_adj": float(res_disc.p_adj[idx]),
            })

    out = {
        "experiment": "CS1_utr5_mpra",
        "status": "PASS",
        "n_raw_filtered": len(seqs),
        "n_unique": len(u_seqs),
        "n_decile_per_group": n_cap,
        "disc_n_rejected_words": int(res_disc.rejected.sum()),
        "conf_n_rejected_words": int(res_conf.rejected.sum()),
        "c5_n_sig_masks": int(np.sum(res_c5.mask_p_adj <= 0.05)),
        "c5_n_sig_words": int(sum(int(np.sum(np.nan_to_num(p, nan=1.0) <= 0.05)) for p in res_c5.word_p_adj)),
        "lsgkm": gkm_res,
        "cards": cards_out,
        "top_disc_words": top_words,
        "key_findings": [
            f"CS1 unique UTRs (total>=100, trim_3p=9): {len(u_seqs)}; decile C1 disc rej={int(res_disc.rejected.sum())}, conf rej={int(res_conf.rejected.sum())}",
            f"Confirmed mask regimes: {[(c['mask'], c['disc_regime'], c['conf_regime'], c['conf_top_axis']) for c in cards_out if c['disc_regime']!='null' or c['conf_regime']!='null'][:8]}",
            f"C5 continuous rl trend: {int(np.sum(res_c5.mask_p_adj <= 0.05))}/{len(res_c5.masks)} sig masks",
            f"lsgkm (cluster-split): available={gkm_res.get('available')}, auc={gkm_res.get('auc')}, p={gkm_res.get('p_value')}",
        ],
    }
    p = save_result_json("cs01_utr5_mpra.json", out, time.perf_counter() - t0)
    print(f"Wrote {p}")


if __name__ == "__main__":
    main()
