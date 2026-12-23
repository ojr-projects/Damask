"""CS2: Vaishnav yeast random promoters MPRA — pre-registered (Plan §4.2).

Prep: trim_5p=17, trim_3p=13 (80 bp), strand_mode="single", symmetric top/bottom expression deciles.
Primary tests:
- C1 (scan_contrast) on orders=(2,3,4), max_span=6 with split-sample confirmation & Amari order KL
- C5 trend (scan_trend) on continuous expression
- Cluster-split lsgkm_two_sample_test baseline (P4R-4)
"""

from __future__ import annotations

import time
import warnings
from pathlib import Path

import numpy as np

from damask import io, masks as masks_mod, pipeline, surrogates
from damask.masks import word_code_to_str
from damask.types import DecompositionConfig, Mask, ScanConfig
from val_common import save_result_json

DATA_PATH = Path("/home/oliver/data/hgsse_pub_data/random_library_mpra/dream2022_vaishnav_filtered_test_data_with_MAUDE_expression.txt")
GKM_DIR = "/home/oliver/micromamba/envs/gkm/bin"


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    if not DATA_PATH.exists():
        save_result_json("cs02_vaishnav_mpra.json", {"experiment": "CS2", "status": "SKIPPED", "reason": str(DATA_PATH)}, time.perf_counter() - t0)
        return

    by_seq: dict[str, list[float]] = {}
    with open(DATA_PATH, "rt", encoding="ascii") as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 2:
                continue
            s = parts[0].strip().upper()
            if len(s) <= 30:
                continue
            s = s[17:-13]  # trim_5p=17, trim_3p=13
            if any(ch not in "ACGT" for ch in s):
                continue
            by_seq.setdefault(s, []).append(float(parts[1]))

    u_seqs = list(by_seq.keys())
    u_expr = np.array([float(np.mean(by_seq[s])) for s in u_seqs], dtype=np.float64)
    lo_q, hi_q = np.quantile(u_expr, [0.10, 0.90])
    idx_lo = np.flatnonzero(u_expr <= lo_q)
    idx_hi = np.flatnonzero(u_expr >= hi_q)
    rng = np.random.default_rng(202)
    n_cap = min(5_000, idx_lo.size, idx_hi.size)
    sel_lo = rng.choice(idx_lo, size=n_cap, replace=False)
    sel_hi = rng.choice(idx_hi, size=n_cap, replace=False)
    c_dec = io.corpus_from_sequences(
        [u_seqs[i] for i in sel_lo] + [u_seqs[i] for i in sel_hi],
        strand_mode="single",
        labels=np.array([0] * n_cap + [1] * n_cap, dtype=np.int32),
        covariates=np.concatenate([u_expr[sel_lo], u_expr[sel_hi]]),
    )
    disc, conf = surrogates.split_corpus_halves(c_dec, by="sequence", seed=202, group_duplicates=True)

    # Focused pre-registered mask panel spanning r=2,3,4 up to span 6.
    masks = [
        Mask((0, 1)), Mask((0, 2)), Mask((0, 3)), Mask((0, 5)),
        Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 2, 4)),
        Mask((0, 1, 2, 3)), Mask((0, 1, 3, 4)), Mask((0, 1, 4, 5)),
    ]
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    cfg = ScanConfig(max_span=6, orders=(2, 3, 4), strand_mode="single", seed=202)
    res_disc = pipeline.scan_contrast(disc, cfg, masks=masks, n_perm=199, compute_rungs=True, decomposition=dcfg)
    res_conf = pipeline.scan_contrast(conf, cfg, masks=masks, n_perm=199, decomposition=dcfg)

    # DMK-S5: within-sequence base-shuffled control on disc.
    disc_shuf = surrogates.generate_within_seq_base_shuffle_surrogate(disc, seed=211)
    res_disc_shuf = pipeline.scan_contrast(disc_shuf, cfg, masks=masks, n_perm=199, decomposition=dcfg)

    # DMK-D11: quantify 1-base-neighbour family structure and run one-per-family check.
    cl_all = surrogates._cluster_similar_sequences(c_dec, jaccard_threshold=0.20)
    fam_reps = [cl[0] for cl in cl_all if len({int(c_dec.labels[i]) for i in cl}) == 1]
    frac_in_multi = float(sum(len(cl) for cl in cl_all if len(cl) > 1)) / float(max(c_dec.n_seqs, 1))
    fam_rej = -1
    if len(fam_reps) >= 40:
        c_fam = c_dec.take(fam_reps, keep_strata=False)
        r_fam = pipeline.scan_contrast(c_fam, cfg, masks=masks, n_perm=199)
        fam_rej = int(r_fam.rejected.sum())

    n_tr = min(8_000, len(u_seqs))
    tr_idx = rng.choice(len(u_seqs), size=n_tr, replace=False)
    c_tr = io.corpus_from_sequences([u_seqs[i] for i in tr_idx], strand_mode="single", covariates=u_expr[tr_idx])
    res_c5 = pipeline.scan_trend(c_tr, cfg, masks=masks[:7], n_perm=199)

    n_gkm = min(1_500, n_cap)
    gkm_idx = np.concatenate([rng.choice(n_cap, n_gkm, replace=False), n_cap + rng.choice(n_cap, n_gkm, replace=False)])
    gkm_res = surrogates.lsgkm_two_sample_test(c_dec.take(gkm_idx, keep_strata=False), l=8, k=5, seed=202, gkm_bin_dir=GKM_DIR)

    cards_out = []
    for cd, cc in zip(res_disc.decomposition_cards or (), res_conf.decomposition_cards or ()):
        cards_out.append({
            "mask": list(cd.mask.positions),
            "order": cd.order,
            "disc_regime": cd.regime,
            "disc_subtype": cd.diffuse_subtype,
            "disc_p_mask_adj": float(cd.p_mask_adj),
            "disc_eps_rms": float(cd.epsilon_rms),
            "disc_f1": float(cd.f_peel_star_1),
            "disc_amari_kl": [float(x) for x in cd.amari_order_kl],
            "conf_regime": cc.regime,
            "conf_subtype": cc.diffuse_subtype,
            "conf_p_mask_adj": float(cc.p_mask_adj),
            "conf_top_axis": cc.top_phys_axis,
            "disc_bf_flag": bool(cd.admissibility_flags.get("behrens_fisher_flag")),
        })

    # Rung breakdown on rejected words.
    r_counts = {1: 0, 2: 0, 3: 0}
    for idx in np.flatnonzero(res_disc.rejected).tolist():
        ir = int(res_disc.contrasts.irreducible_rung[idx])
        if ir in r_counts:
            r_counts[ir] += 1

    out = {
        "experiment": "CS2_vaishnav_mpra",
        "status": "COMPLETED",
        "n_unique": len(u_seqs),
        "n_decile_per_group": n_cap,
        "disc_n_rejected_words": int(res_disc.rejected.sum()),
        "conf_n_rejected_words": int(res_conf.rejected.sum()),
        "disc_base_shuffled_n_rejected_words": int(res_disc_shuf.rejected.sum()),
        "disc_base_shuffled_sig_masks": int(sum(1 for c in (res_disc_shuf.decomposition_cards or ()) if c.regime not in ("null", "untested"))),
        "n_families_pure": len(fam_reps),
        "frac_reads_in_multi_seq_families": frac_in_multi,
        "one_per_family_n_rejected_words": fam_rej,
        "disc_rung_counts": {str(k): v for k, v in r_counts.items()},
        "c5_n_sig_masks": int(np.sum(np.isfinite(res_c5.mask_p_adj) & (res_c5.mask_p_adj <= 0.05))),
        "lsgkm": gkm_res,
        "cards": cards_out,
        "key_findings": [
            f"CS2 unique 80-bp promoters: {len(u_seqs)}; decile C1 (r>=3) disc rej={int(res_disc.rejected.sum())}, conf rej={int(res_conf.rejected.sum())}, base-shuffled ctrl rej={int(res_disc_shuf.rejected.sum())}",
            f"CS2 family structure (DMK-D11): {100*frac_in_multi:.1f}% reads in multi-seq clusters; one-per-family (n={len(fam_reps)}) rej={fam_rej}",
            f"C5 continuous expression trend (r>=3): {int(np.sum(np.isfinite(res_c5.mask_p_adj) & (res_c5.mask_p_adj <= 0.05)))}/{int(np.sum(np.isfinite(res_c5.mask_p_adj)))} testable masks",
            f"lsgkm (cluster-split): available={gkm_res.get('available')}, auc={gkm_res.get('auc')}, p={gkm_res.get('p_value')}",
        ],
    }
    p = save_result_json("cs02_vaishnav_mpra.json", out, time.perf_counter() - t0)
    print(f"Wrote {p}")


if __name__ == "__main__":
    main()
