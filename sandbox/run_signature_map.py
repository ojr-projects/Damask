"""CLI & end-to-end synthetic rehearsal for the Damask v1.0.0 signature map.

Modes:
  --mode rehearse
      Builds a complete synthetic dataset (including forbidden chromosomes, broken
      links, truth.json mismatch, low-repro signature, repeat sets, planted 3-mer
      signal in known 500-kb windows, and forward vs RC reporter sign-flip check)
      and runs the EXACT real entry points (run_build_library, run_part_a, run_part_b)
      including the real ledger writer into a temporary directory. Writes:
        sandbox/results/signature_map/rehearsal_summary.json

  --mode build-library --confirm-single-shot
      Builds/reuses all SELEX, ChIP (chr1, chr3 ONLY), and single-strand reporter
      signatures. Freeze & commit BEFORE starting Part B!

  --mode part-a --confirm-single-shot
      Runs all 5 Part A comparisons on the frozen library.

  --mode part-b --confirm-single-shot
      Computes 500 kb & 1 Mb window vectors (chr17, chr20, chr21, chr22 ONLY), runs
      the ONE-SHOT made-up-sequence null check (NO tuning/rerun), builds all tracks,
      decoys, plain explanations, binding test, and appends ledger rows.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import map_core as mc  # noqa: E402
from damask import io, masks, signature  # noqa: E402


def _write_fa(path: Path, seqs: list[str], prefix: str = "r") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wt", encoding="ascii") as fh:
        for i, s in enumerate(seqs):
            fh.write(f">{prefix}{i}\n{s}\n")


def _arr_to_str(a: np.ndarray) -> str:
    return "".join("ACGT"[int(x)] for x in a)


def _rc_str(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _plant_motif(seq: np.ndarray, motif: np.ndarray, copies: int, rng: np.random.Generator, both_strands: bool = True) -> np.ndarray:
    out = seq.copy()
    ml = motif.size
    rc_m = np.array([3, 2, 1, 0], dtype=np.uint8)[motif][::-1]
    for _ in range(copies):
        pos = int(rng.integers(0, out.size - ml + 1))
        m_use = motif if (not both_strands or rng.integers(0, 2) == 0) else rc_m
        out[pos : pos + ml] = m_use
    return out


def run_rehearsal(workers: int = 8) -> int:
    t0 = time.perf_counter()
    print("Signature map rehearsal: building synthetic end-to-end dataset...", flush=True)
    checks: dict[str, Any] = {}
    with tempfile.TemporaryDirectory(prefix="damask_map_rehearse_") as td:
        tp = Path(td)
        selex_root = tp / "selex"
        chip_dir = tp / "chip"
        out_dir = tp / "out"
        ledger_p = tp / "safari_ledger.tsv"
        selex_root.mkdir()
        chip_dir.mkdir()

        rng = np.random.default_rng(20261227)
        # Motifs for 3 synthetic proteins + 1 low-repro protein + 1 repeat set
        m_alpha = np.array([0, 1, 2, 3, 0, 2], dtype=np.uint8)   # ACGTAG
        m_beta = np.array([1, 1, 0, 3, 2, 2], dtype=np.uint8)    # CCATGG
        m_gamma = np.array([3, 0, 3, 0, 1, 2], dtype=np.uint8)   # TATACG
        m_rep = np.array([3, 2, 3, 0], dtype=np.uint8)           # TGTA (sense-only!)

        def _mk_selex(folder: str, tf: str, motif: np.ndarray | None, n_fg: int = 3000, n_bg: int = 3000, insert: int = 20, broken: bool = False, wrong_tf: str | None = None) -> None:
            d = selex_root / folder
            d.mkdir(parents=True)
            if broken:
                (d / "fg.fa").symlink_to(tp / "nonexistent.fa")
                _write_fa(d / "bg.fa", [_arr_to_str(rng.integers(0, 4, insert)) for _ in range(100)])
                return
            bg_s = [_arr_to_str(rng.integers(0, 4, insert)) for _ in range(n_bg)]
            fg_arrs = [rng.integers(0, 4, insert, dtype=np.uint8) for _ in range(n_fg)]
            if motif is not None:
                fg_arrs = [_plant_motif(a, motif, 1, rng, both_strands=True) for a in fg_arrs]
            _write_fa(d / "fg.fa", [_arr_to_str(a) for a in fg_arrs])
            _write_fa(d / "bg.fa", bg_s)
            (d / "truth.json").write_text(
                json.dumps({"dataset": folder, "tf": tf if wrong_tf is None else wrong_tf, "cycle": 4}),
                encoding="utf-8",
            )

        _mk_selex("ALPHA_20N_AA", "ALPHA", m_alpha, n_fg=3500, n_bg=3500)
        _mk_selex("ALPHA_20N_BB", "ALPHA", m_alpha, n_fg=2500, n_bg=2500)  # repeat set!
        _mk_selex("BETA_20N_AA", "BETA", m_beta, n_fg=3500, n_bg=3500)
        _mk_selex("GAMMA_20N_BB", "GAMMA", m_gamma, n_fg=3500, n_bg=3500)
        _mk_selex("NOISE_20N_AA", "NOISE", None, n_fg=2000, n_bg=2000)      # fails 0.70!
        _mk_selex("BRK_20N_AA", "BRK", None, broken=True)                   # broken link!
        _mk_selex("BAD_20N_AA", "BAD", m_alpha, wrong_tf="OTHER")           # truth mismatch!

        # Synthetic hg38 FASTA with chr1, chr3 (ChIP), chr17, chr20, chr21, chr22 (Map), AND forbidden chr2, chr6, chrX
        # Use 2 Mb per map chr (4 windows of 500 kb each -> 16 total 500 kb windows), plant ALPHA strongly in chr20 w1 & chr22 w2!
        chr_len_chip = 1_500_000
        chr_len_map = 2_000_000
        genome_seqs: dict[str, np.ndarray] = {}
        for ch in ("chr1", "chr3"):
            genome_seqs[ch] = rng.integers(0, 4, size=chr_len_chip, dtype=np.uint8)
        for ch in ("chr17", "chr20", "chr21", "chr22"):
            genome_seqs[ch] = rng.integers(0, 4, size=chr_len_map, dtype=np.uint8)
        # Plant strong ALPHA motif in chr20 [500k, 1M) and chr22 [1M, 1.5M)
        planted_locs = [("chr20", 500_000, 1_000_000), ("chr22", 1_000_000, 1_500_000)]
        for ch, ws, we in planted_locs:
            seg = genome_seqs[ch][ws:we]
            for pos in range(0, seg.size - 6, 40):
                seg[pos : pos + 6] = m_alpha if ((pos // 40) % 2 == 0) else np.array([3, 2, 1, 0])[m_alpha][::-1]

        # Plant ALPHA peaks on chr1 (400 peaks) + forbidden chr2/chr6/chrX peaks
        bed_alpha = chip_dir / "ALPHA_ENCFF000001.bed.gz"
        with gzip.open(bed_alpha, "wt", encoding="ascii") as fh:
            # Forbidden chroms (must NEVER appear anywhere)
            for fc in ("chr2", "chr6", "chrX"):
                fh.write(f"{fc}\t1000\t1200\t.\t1000\t.\t999.0\t.\t.\t100\n")
            for k in range(380):
                p0 = 1000 + k * 3000
                fh.write(f"chr1\t{p0}\t{p0 + 200}\t.\t1000\t.\t50.0\t.\t.\t100\n")
                genome_seqs["chr1"][p0 : p0 + 201] = _plant_motif(genome_seqs["chr1"][p0 : p0 + 201], m_alpha, 6, rng, True)
            # Peaks on chr20 planted window for binding check
            for k in range(40):
                p0 = 500_500 + k * 10_000
                fh.write(f"chr20\t{p0}\t{p0 + 200}\t.\t1000\t.\t80.0\t.\t.\t100\n")

        # BETA peaks on chr3 (380 peaks)
        bed_beta = chip_dir / "BETA_ENCFF000002.bed.gz"
        with gzip.open(bed_beta, "wt", encoding="ascii") as fh:
            for k in range(380):
                p0 = 1000 + k * 3000
                fh.write(f"chr3\t{p0}\t{p0 + 200}\t.\t1000\t.\t50.0\t.\t.\t100\n")
                genome_seqs["chr3"][p0 : p0 + 201] = _plant_motif(genome_seqs["chr3"][p0 : p0 + 201], m_beta, 6, rng, True)
            for k in range(20):
                p0 = 10_000 + k * 10_000
                fh.write(f"chr17\t{p0}\t{p0 + 200}\t.\t1000\t.\t60.0\t.\t.\t100\n")

        # Too-few-peaks ChIP protein (should drop cleanly as untested)
        bed_tiny = chip_dir / "TINY_ENCFF000003.bed.gz"
        with gzip.open(bed_tiny, "wt", encoding="ascii") as fh:
            for k in range(50):
                p0 = 1000 + k * 3000
                fh.write(f"chr1\t{p0}\t{p0 + 200}\t.\t1000\t.\t50.0\t.\t.\t100\n")

        # Excluded RBFOX2 broken file (must be ignored!)
        bed_excl = chip_dir / "RBFOX2_ENCFF002DHC.bed.gz"
        with gzip.open(bed_excl, "wt", encoding="ascii") as fh:
            fh.write("chr1\t1000\t1200\t.\t1000\t.\t99.0\t.\t.\t100\n")

        # Write synthetic genome FASTA.gz incl. forbidden chroms and a small lowercase repeat patch
        hg_p = tp / "hg38.fa.gz"
        with gzip.open(hg_p, "wt", encoding="ascii") as fh:
            for fc in ("chr2", "chr6", "chrX"):
                fh.write(f">{fc}\n" + ("G" * 5000) + "\n")
            for ch, arr in genome_seqs.items():
                s = _arr_to_str(arr)
                # Lowercase first 50 kb of each map chr (still >= 100 kb upper)
                if ch in ("chr17", "chr20", "chr21", "chr22"):
                    s = s[:50_000].lower() + s[50_000:]
                fh.write(f">{ch}\n")
                for i in range(0, len(s), 1000):
                    fh.write(s[i : i + 1000] + "\n")

        # Synthetic GENCODE GTF.gz incl. forbidden chroms
        gtf_p = tp / "gencode.gtf.gz"
        with gzip.open(gtf_p, "wt", encoding="utf-8") as fh:
            fh.write('chr2\tHAVANA\tgene\t1\t5000\t.\t+\t.\tgene_type "protein_coding"; gene_name "BAD";\n')
            fh.write('chr17\tHAVANA\tgene\t100000\t400000\t.\t+\t.\tgene_type "protein_coding"; gene_name "G1";\n')
            fh.write('chr20\tHAVANA\tgene\t500000\t900000\t.\t-\t.\tgene_type "protein_coding"; gene_name "G2";\n')

        # Synthetic APARENT upstream CSV (sense TGTA enriched in high class)
        apa_p = tp / "aparent.csv.gz"
        with gzip.open(apa_p, "wt", encoding="ascii", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["seq", "proximal_count", "total_count_vs_distal", "library_name"])
            for _ in range(9000):
                ins = rng.integers(0, 4, size=20, dtype=np.uint8)
                has_m = bool(rng.integers(0, 2))
                if has_m:
                    ins = _plant_motif(ins, m_rep, 1, rng, both_strands=False)
                ins_s = _arr_to_str(ins)
                if "AATAAA" in ins_s or "ATTAAA" in ins_s:
                    continue
                full = "CCCCC" + ins_s + ("G" * (186 - 25))
                p_cnt = 40 if has_m else 10
                w.writerow([full, p_cnt, 50, "TOMM5_UPN20WT20_DN_WT20"])

        # Synthetic UTR5 main (GSM3130435) and repeat (GSM3130436 with ATGGGCGAA anchor)
        u1_p = tp / "GSM3130435.csv.gz"
        with gzip.open(u1_p, "wt", encoding="ascii", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["utr", "total_reads", "rl"])
            for _ in range(4000):
                ins = rng.integers(0, 4, size=50, dtype=np.uint8)
                has_m = bool(rng.integers(0, 2))
                if has_m:
                    ins = _plant_motif(ins, m_rep, 2, rng, both_strands=False)
                w.writerow([_arr_to_str(ins), 150, 5.0 if has_m else 1.5])

        u2_p = tp / "GSM3130436.csv.gz"
        with gzip.open(u2_p, "wt", encoding="ascii", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["utr", "total", "rl"])
            for _ in range(4000):
                ins = rng.integers(0, 4, size=50, dtype=np.uint8)
                has_m = bool(rng.integers(0, 2))
                if has_m:
                    ins = _plant_motif(ins, m_rep, 2, rng, both_strands=False)
                w.writerow([_arr_to_str(ins) + "ATGGGCGAA", 150, 5.0 if has_m else 1.5])

        # ---- Run EXACT real entry points end to end ----
        lib_sum = mc.run_build_library(
            selex_root=selex_root, chip_dir=chip_dir, hg38_fasta=hg_p,
            aparent_csv=apa_p, aparent_sha=None,
            utr_main_csv=u1_p, utr_rep_csv=u2_p,
            t22_manifest_path=None, out_dir=out_dir, ledger_path=ledger_p,
            workers=workers, confirm=True, is_real=False,
        )
        part_a_sum = mc.run_part_a(
            out_dir=out_dir, ledger_path=ledger_p,
            confirm=True, is_real=False, n_perm_assay=999, n_perm_batch=999,
        )
        part_b_sum = mc.run_part_b(
            hg38_fasta=hg_p, gtf_path=gtf_p, chip_dir=chip_dir,
            out_dir=out_dir, ledger_path=ledger_p,
            map_chroms=("chr17", "chr20", "chr21", "chr22"),
            workers=workers, confirm=True, is_real=False,
            n_null_windows=20, n_null_sigs=3, n_perm_binding=999,
        )

        # ---- Verify rehearsal assertions ----
        # 1) Broken link, mismatch, failed signature, TINY ChIP, and ENCFF002DHC handled
        checks["broken_link_skipped"] = lib_sum["selex_broken"] == ["BRK_20N_AA"]
        checks["truth_mismatch_excluded"] = any(x["folder"] == "BAD_20N_AA" for x in lib_sum["selex_excluded"])
        checks["failed_sig_kept_labelled"] = lib_sum["counts"]["SELEX"]["failed_m4"] >= 1
        checks["tiny_chip_dropped_untested"] = any(
            s["id"] == "CHIP:TINY" and s["label_m4"] == "untested" for s in lib_sum["signatures"]
        )
        checks["rbfox2_excluded"] = not any("RBFOX2" in s["id"] for s in lib_sum["signatures"])
        checks["repeat_set_recorded"] = any(s["id"] == "SELEX:ALPHA_20N_BB" and not s["is_main"] for s in lib_sum["signatures"])

        # 2) Zero forbidden chromosomes anywhere in outputs or ledger
        all_text = (
            (out_dir / "library_summary.json").read_text(encoding="utf-8")
            + (out_dir / "part_a_summary.json").read_text(encoding="utf-8")
            + (out_dir / "part_b_summary.json").read_text(encoding="utf-8")
            + ledger_p.read_text(encoding="utf-8")
        )
        checks["no_forbidden_chroms_in_outputs"] = all(tok not in all_text for tok in ('"chr2"', '"chr6"', '"chrX"'))

        # 3) Planted ALPHA signature recovered strictly in chr20 [500k,1M) and chr22 [1M,1.5M)
        tr_dat = np.load(out_dir / "part_b_tracks.npz", allow_pickle=False)
        t_ids = tr_dat["track_ids"].tolist()
        alpha_i = t_ids.index("SELEX:ALPHA_20N_AA")
        alpha_vals = tr_dat["values"][alpha_i]
        w_meta = part_b_sum["windows_500kb"]
        planted_mask = np.array([(m["chrom"], m["start"], m["end"]) in planted_locs for m in w_meta], dtype=bool)
        top2 = set(np.argsort(-alpha_vals)[:2].tolist())
        planted_idx = set(np.flatnonzero(planted_mask).tolist())
        checks["planted_windows_recovered_top2"] = (top2 == planted_idx)

        # 4) Reporter sign flips under reverse complementation
        #    Check exact (<1e-10) antisymmetry on raw_vector and sign flip + <10% rel diff on excess_vector
        #    (excess draws independent random dinucleotide shuffles on fwd vs rc).
        rep_sig_recs = mc.read_json_gz(out_dir / "library_reporters.json.gz")["records"]
        ap_rec = [r for r in rep_sig_recs if r["name"] == "APARENT_upstream"][0]
        w_rep = np.asarray(ap_rec["entries"]["M3"]["excess_vector"], dtype=np.float64)
        rc3 = masks.build_rc_word_perm(3)
        w_rep_a = 0.5 * (w_rep - w_rep[rc3])
        w_rep_a /= np.linalg.norm(w_rep_a)
        fwd_arr = rng.integers(0, 4, size=100_000, dtype=np.uint8)
        fwd_arr = _plant_motif(fwd_arr, m_rep, 2000, rng, both_strands=False)
        rc_arr = np.array([3, 2, 1, 0], dtype=np.uint8)[fwd_arr][::-1]
        fs_f = signature.build_signature(
            io.corpus_from_sequences([fwd_arr], strand_mode="single"),
            [mc.M3], name="rc_f", kind="strand", control="builtin",
            unit_mode="block", block_size=mc.BLOCK_SIZE, n_decoys=0, n_omnibus_boot=99, seed=77,
        )
        fs_r = signature.build_signature(
            io.corpus_from_sequences([rc_arr], strand_mode="single"),
            [mc.M3], name="rc_r", kind="strand", control="builtin",
            unit_mode="block", block_size=mc.BLOCK_SIZE, n_decoys=0, n_omnibus_boot=99, seed=77,
        )
        raw_f = float(np.dot(fs_f.entries[0].raw_vector, w_rep_a))
        raw_r = float(np.dot(fs_r.entries[0].raw_vector, w_rep_a))
        val_f = float(np.dot(fs_f.entries[0].excess_vector, w_rep_a))
        val_r = float(np.dot(fs_r.entries[0].excess_vector, w_rep_a))
        raw_ok = raw_f * raw_r < 0.0 and abs(raw_f + raw_r) < 1e-10
        exc_ok = val_f * val_r < 0.0 and abs(val_f + val_r) / max(abs(val_f), abs(val_r)) < 0.10
        checks["reporter_rc_sign_flip"] = bool(raw_ok and exc_ok)

        # 5) Ledger rows written cleanly for library, part A, null check, tracks, binding
        ledger_lines = ledger_p.read_text(encoding="utf-8").splitlines()
        checks["ledger_populated"] = len(ledger_lines) > 10 and "map_library" in all_text and "map_part_a" in all_text and "map_track" in all_text and "map_binding" in all_text

        all_ok = all(checks.values())
        report = {
            "mode": "rehearse",
            "all_checks_passed": all_ok,
            "checks": checks,
            "planted_alpha_values": {
                "planted_min": float(alpha_vals[planted_mask].min()),
                "other_max": float(alpha_vals[~planted_mask].max()),
            },
            "reporter_rc_test": {"raw_fwd": raw_f, "raw_rc": raw_r, "excess_fwd": val_f, "excess_rc": val_r},
            "timings_s": {
                "build_library": lib_sum["timings_s"],
                "part_a": part_a_sum["elapsed_s"],
                "part_b": part_b_sum["timings_s"],
            },
            "lib_counts": lib_sum["counts"],
            "part_a_pr": {k: v["combined"]["pr"] for k, v in part_a_sum["participation_ratio"].items()},
            "part_b_tracks": len(part_b_sum["tracks"]),
            "part_b_windows_500kb": part_b_sum["n_windows_500kb"],
            "ledger_lines": len(ledger_lines),
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }
        mc.write_json(mc.RESULTS_DIR / "rehearsal_summary.json", report)
        print(f"REHEARSAL {'PASS' if all_ok else 'FAIL'} ({report['elapsed_s']}s): {checks}", flush=True)
        return 0 if all_ok else 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("rehearse", "build-library", "part-a", "part-b"), required=True)
    ap.add_argument("--confirm-single-shot", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    if args.mode == "rehearse":
        return run_rehearsal(workers=min(args.workers, 8))
    if args.mode == "build-library":
        s = mc.run_build_library(workers=min(args.workers, 10), confirm=args.confirm_single_shot, is_real=True)
        print(f"LIBRARY BUILT: {s['counts']} ({s['timings_s']['total']}s)")
        return 0
    if args.mode == "part-a":
        s = mc.run_part_a(confirm=args.confirm_single_shot, is_real=True)
        print(f"PART A DONE: n_m4={s['n_main_m4']}, n_m3={s['n_main_m3']} ({s['elapsed_s']}s)")
        return 0
    s = mc.run_part_b(workers=min(args.workers, 10), confirm=args.confirm_single_shot, is_real=True)
    print(f"PART B DONE: n_win={s['n_windows_500kb']}, tracks={s['n_tracks_total']} (shown={s['n_tracks_shown']}), p_allowed={s['p_values_allowed']} ({s['timings_s']['total']}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
