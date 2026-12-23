"""Consolidated real-data validation & committed max_span=12 benchmark (P4-X10, P4-W3).

Checks:
- E. coli K-12 MG1655: CTAG/CAAG alias class under E3 (P3-C2) + matched Markov-2 neg ctrl
- H. influenzae: USS (AAGTGCGGT) enrichment
- N. meningitidis: DUS (GCCGTCTGAA) enrichment
- MAX HT-SELEX: CACGTG E-box contrast vs cycle 0 (if data present)
- Committed max_span=12 timed benchmark on E. coli (closes P4-W3)
"""

from __future__ import annotations

import time
import warnings
from pathlib import Path

import numpy as np

from damask import counting, io, masks as masks_mod, pipeline, surrogates
from damask.types import Mask, ScanConfig
from val_common import save_result_json

ECOLI_PATH = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
HINF_PATH = Path("/home/oliver/data/tmap/controls/Haemophilus_influenzae/GCA_000197875.1/genome.fna")
NMEN_PATH = Path("/home/oliver/data/tmap/controls/Neisseria_meningitidis/GCA_000026965.1/genome.fna")
SELEX_DIR = Path("/home/oliver/data/hgsse_pub_data/selex_ctcf_max_jolma2013")


def _count_motif(corpus: io.Corpus, motif: str) -> int:
    m = Mask(tuple(range(len(motif))))
    tbl = counting.count_mask(corpus, m)
    code = masks_mod.str_to_word_code(motif)
    return int(round(float(tbl.counts.ravel()[code])))


def _find_max_selex_pair() -> tuple[Path, Path] | None:
    if not SELEX_DIR.exists():
        return None
    cands = sorted(SELEX_DIR.rglob("*"))
    fg = [p for p in cands if p.is_file() and "MAX" in p.name.upper() and ("4" in p.name or "3" in p.name) and p.suffix.lower() in (".fa", ".fasta", ".fastq", ".fq", ".gz", ".txt")]
    # DMK-S10: use the library-matched MAX cycle-0 control (TGACCT20NGA).
    bg_matched = SELEX_DIR / "ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz"
    if fg and bg_matched.exists():
        assert "TGACCT20NGA" in bg_matched.name and "CTCF" not in bg_matched.name.upper()
        return bg_matched, fg[0]
    return None


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    checks: dict[str, dict] = {}
    findings: list[str] = []

    # 1. E. coli K-12 CTAG/CAAG alias class + Markov-2 neg ctrl
    if ECOLI_PATH.exists():
        ecoli = io.load_corpus(ECOLI_PATH, strand_mode="both")
        m4 = Mask((0, 1, 2, 3))
        res_ec = pipeline.run_background_scan(
            ecoli,
            ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both", peel_alpha=1e-3),
            masks=[m4],
            calibration_mode="none",
            max_peel=16,
        )
        w = res_ec.words
        r_caag = int(np.flatnonzero(w.word_code == masks_mod.str_to_word_code("CAAG"))[0])
        r_ctag = int(np.flatnonzero(w.word_code == masks_mod.str_to_word_code("CTAG"))[0])
        # DMK-S1 / DMK-D5: report exact post-DMK-S1 E. coli behavior honestly (no default-scan advantage claim).
        r_ccag = int(np.flatnonzero(w.word_code == masks_mod.str_to_word_code("CCAG"))[0])
        alias_ok = bool(
            w.test_kind[r_caag] in ("T2a_aliased", "T2a_alias_group")
            and w.test_kind[r_ctag] in ("T2a_aliased", "T2a_alias_group")
            and w.alias_group is not None
            and w.alias_group[r_caag] >= 0
            and w.alias_group[r_caag] == w.alias_group[r_ctag]
            and np.isfinite(w.p_value[r_caag])
            and w.unpeeled_z_score is not None
            and np.isfinite(w.unpeeled_z_score[r_ccag])
        )
        checks["ecoli_ctag_caag_alias"] = {
            "status": "PASS" if alias_ok else "FAIL",
            "passed": alias_ok,
            "caag_kind": str(w.test_kind[r_caag]),
            "ctag_kind": str(w.test_kind[r_ctag]),
            "ccag_unpeeled_z": float(w.unpeeled_z_score[r_ccag]) if w.unpeeled_z_score is not None else float("nan"),
        }
        findings.append(
            f"E. coli CTAG/CAAG alias group ({w.test_kind[r_caag]})={alias_ok}; "
            f"CCAG unpeeled_z={float(w.unpeeled_z_score[r_ccag]):+.2f}"
        )

        # Matched pooled Markov-2 negative control on E3-matched masks (0,1,3) & (0,1,2,3)
        mk2_neg = surrogates.generate_local_block_markov_surrogate(ecoli, order=2, block_bp=None, seed=42)
        res_neg = pipeline.scan_background(
            mk2_neg,
            ScanConfig(max_span=4, orders=(3, 4), explainer="E3", strand_mode="both"),
            masks=[Mask((0, 1, 3)), Mask((0, 1, 2, 3))],
        )
        n_neg_rej = int(res_neg.rejected.sum())
        checks["ecoli_markov2_neg_ctrl"] = {"status": "PASS" if n_neg_rej == 0 else "FAIL", "n_rejected": n_neg_rej, "passed": bool(n_neg_rej == 0)}
        findings.append(f"E. coli pooled Markov-2 neg ctrl [(0,1,3),(0,1,2,3)] rejected={n_neg_rej}")

        # 4. Committed max_span=12 timed benchmark (P4-W3)
        tb0 = time.perf_counter()
        res_bench = pipeline.scan_background(
            ecoli,
            ScanConfig(max_span=12, orders=(3, 4), explainer="E3", strand_mode="both"),
        )
        bench_sec = float(time.perf_counter() - tb0)
        bench_ok = bool(bench_sec < 180.0 and len(res_bench.masks) > 0)
        checks["ecoli_max_span12_bench"] = {
            "status": "PASS" if bench_ok else "FAIL",
            "elapsed_sec": bench_sec,
            "n_masks": len(res_bench.masks),
            "n_words": len(res_bench.words),
            "n_rejected": int(res_bench.rejected.sum()),
            "passed": bench_ok,
        }
        findings.append(f"E. coli max_span=12 orders=(3,4) timed benchmark: {bench_sec:.2f} s, {len(res_bench.masks)} masks, {int(res_bench.rejected.sum())} rejections")
    else:
        checks["ecoli_ctag_caag_alias"] = {"status": "SKIPPED", "passed": None, "skipped": True}

    # 2. H. influenzae USS (AAGTGCGGT) — count enrichment + scan_background core 4-mers
    if HINF_PATH.exists():
        hinf = io.load_corpus(HINF_PATH, strand_mode="both")
        uss_obs = _count_motif(hinf, "AAGTGCGGT")
        mk2_h = surrogates.generate_local_block_markov_surrogate(hinf, order=2, block_bp=5_000, seed=1)
        uss_exp = max(1, _count_motif(mk2_h, "AAGTGCGGT"))
        fold_uss = uss_obs / uss_exp
        res_h = pipeline.scan_background(
            hinf,
            ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both"),
            masks=[Mask((0, 1, 2, 3))],
        )
        h_rej = np.flatnonzero(res_h.rejected)
        h_pos = h_rej[np.asarray(res_h.words.delta_hat[h_rej], dtype=np.float64) > 0.0]
        h_top10_idx = h_pos[np.argsort(-np.abs(np.asarray(res_h.words.z_score[h_pos], dtype=np.float64)))[:10]]
        h_top10 = [masks_mod.word_code_to_str(int(c), 4) for c in res_h.words.word_code[h_top10_idx]]
        uss_cores = ("AAGT", "GTGC", "GCGG", "TGCG", "ACTT", "GCAC", "CCGC", "CGCA")
        has_uss_core = any(w in h_top10 for w in uss_cores)
        uss_ok = bool(fold_uss > 10.0 and has_uss_core)
        checks["hinf_uss_enrichment"] = {
            "status": "PASS" if uss_ok else "FAIL",
            "obs": uss_obs,
            "mk2_exp": uss_exp,
            "fold": fold_uss,
            "scan_n_rejected": int(h_rej.size),
            "top10_enriched": h_top10,
            "scan_has_uss_core": has_uss_core,
            "top10_chance_rate_note": "DMK-D10: random top-10 of 136 canonical 4-mers hits a core motif with ~27-42% probability by chance.",
            "passed": uss_ok,
        }
        findings.append(f"H. influenzae USS AAGTGCGGT (raw count ratio vs Markov-2 surrogate): obs={uss_obs}, mk2={uss_exp}, ratio={fold_uss:.1f}x, scan_rej={int(h_rej.size)}, core_top10={has_uss_core} (top-10 chance pass rate ~27-42%)")
    else:
        checks["hinf_uss_enrichment"] = {"status": "SKIPPED", "passed": None, "skipped": True}

    # 3. N. meningitidis DUS (GCCGTCTGAA) — count enrichment + scan_background core 4-mers
    if NMEN_PATH.exists():
        nmen = io.load_corpus(NMEN_PATH, strand_mode="both")
        dus_obs = _count_motif(nmen, "GCCGTCTGAA")
        mk2_n = surrogates.generate_local_block_markov_surrogate(nmen, order=2, block_bp=5_000, seed=2)
        dus_exp = max(1, _count_motif(mk2_n, "GCCGTCTGAA"))
        fold_dus = dus_obs / dus_exp
        res_n = pipeline.scan_background(
            nmen,
            ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both"),
            masks=[Mask((0, 1, 2, 3))],
        )
        n_rej = np.flatnonzero(res_n.rejected)
        n_pos = n_rej[np.asarray(res_n.words.delta_hat[n_rej], dtype=np.float64) > 0.0]
        n_top10_idx = n_pos[np.argsort(-np.abs(np.asarray(res_n.words.z_score[n_pos], dtype=np.float64)))[:10]]
        n_top10 = [masks_mod.word_code_to_str(int(c), 4) for c in res_n.words.word_code[n_top10_idx]]
        dus_cores = ("GCCG", "CCGT", "CGTC", "GTCT", "TCTG", "CTGA", "TGAA", "CGGC", "ACGG", "GACG", "AGAC", "CAGA", "TCAG", "TTCA")
        has_dus_core = any(w in n_top10 for w in dus_cores)
        dus_ok = bool(fold_dus > 10.0 and has_dus_core)
        checks["nmen_dus_enrichment"] = {
            "status": "PASS" if dus_ok else "FAIL",
            "obs": dus_obs,
            "mk2_exp": dus_exp,
            "fold": fold_dus,
            "scan_n_rejected": int(n_rej.size),
            "top10_enriched": n_top10,
            "scan_has_dus_core": has_dus_core,
            "top10_chance_rate_note": "DMK-D10: random top-10 of 136 canonical 4-mers hits a core motif with ~27-42% probability by chance.",
            "passed": dus_ok,
        }
        findings.append(f"N. meningitidis DUS GCCGTCTGAA (raw count ratio vs Markov-2 surrogate): obs={dus_obs}, mk2={dus_exp}, ratio={fold_dus:.1f}x, scan_rej={int(n_rej.size)}, core_top10={has_dus_core} (top-10 chance pass rate ~27-42%)")
    else:
        checks["nmen_dus_enrichment"] = {"status": "SKIPPED", "passed": None, "skipped": True}

    # 4. MAX HT-SELEX CACGTG contrast (if present)
    pair = _find_max_selex_pair()
    if pair is not None:
        bg_p, fg_p = pair
        try:
            c_bg = io.load_corpus(bg_p, strand_mode="both")
            c_fg = io.load_corpus(fg_p, strand_mode="both")
            if c_bg.n_seqs > 4_000:
                c_bg = c_bg.take(range(4_000), keep_strata=False)
            if c_fg.n_seqs > 4_000:
                c_fg = c_fg.take(range(4_000), keep_strata=False)
            corp_max = io.corpus_from_sequences(
                [c_bg.seq_view(i) for i in range(c_bg.n_seqs)] + [c_fg.seq_view(i) for i in range(c_fg.n_seqs)],
                strand_mode="both",
                labels=np.array([0] * c_bg.n_seqs + [1] * c_fg.n_seqs, dtype=np.int32),
            )
            m4 = Mask((0, 1, 2, 3))
            r_max = pipeline.scan_contrast(corp_max, ScanConfig(max_span=4, orders=(4,), strand_mode="both", seed=7), masks=[m4], n_perm=99)
            rej_idx = np.flatnonzero(r_max.rejected)
            rej_sorted = rej_idx[np.argsort(-np.asarray(r_max.contrasts.g2_contrast[rej_idx], dtype=np.float64))]
            hits = [masks_mod.word_code_to_str(int(r_max.contrasts.word_code[i]), 4) for i in rej_sorted]
            has_core = any(w in hits for w in ("CACG", "ACGT", "CGTG"))
            max_ok = bool(len(hits) > 0 and has_core)
            checks["max_selex_cacgtg"] = {
                "status": "PASS" if max_ok else "FAIL",
                "bg_file": bg_p.name,
                "fg_file": fg_p.name,
                "max_selex_cycle": 3 if "_3_" in fg_p.name else (4 if "_4_" in fg_p.name else None),
                "n_rejected": len(hits),
                "has_cacg_or_acgt": has_core,
                "top_hits": hits[:6],
                "passed": max_ok,
            }
            findings.append(f"MAX HT-SELEX r=4 contrast (cycle {checks['max_selex_cacgtg']['max_selex_cycle']}, fg={fg_p.name}, bg={bg_p.name}): {len(hits)} rejections (top: {hits[:6]})")
        except Exception as exc:
            checks["max_selex_cacgtg"] = {"status": "ERROR", "passed": False, "error": str(exc)}
    else:
        checks["max_selex_cacgtg"] = {"status": "SKIPPED", "passed": None, "skipped": True}

    any_fail = any(v.get("status") in ("FAIL", "ERROR") or v.get("passed") is False for v in checks.values())
    any_pass = any(v.get("status") == "PASS" for v in checks.values())
    top_status = "FAIL" if any_fail else ("PASS" if any_pass else "SKIPPED")
    out_path = save_result_json(
        "validate_real_data.json",
        {
            "experiment": "validate_real_data",
            "status": top_status,
            "seed": "1,2,7,42",
            "checks": checks,
            "key_findings": findings,
        },
        elapsed_sec=time.perf_counter() - t0,
    )
    print(f"Wrote {out_path} ({top_status})")


if __name__ == "__main__":
    main()
