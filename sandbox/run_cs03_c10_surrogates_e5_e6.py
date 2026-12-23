"""CS3: C10 local-block surrogate audits + e5 (80/80) & e6 (200) null screens (Plan §4.2).

- E. coli K-12 MG1655 genome & CDS vs local-block Markov-2/3 (block_bp=5_000), dinuc shuffle,
  and synonymous-codon shuffle (free vs junction-dinucleotide-preserving)
- All 80 deduped e5 AT-rich P. falciparum null units & 200 module-diverse e6 E. coli null units
  under C1 max_t (n_perm=199 for speed; Wilson 95% CI reported honestly)
"""

from __future__ import annotations

import time
import warnings
from pathlib import Path

import numpy as np

from damask import io, pipeline, surrogates
from damask.types import DecompositionConfig, Mask, ScanConfig
from val_common import rate_record, save_result_json

ECOLI_FNA = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
ECOLI_GFF = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.gff")
E5_DIR = Path("/home/oliver/data/e5/units")
E6_DIR = Path("/home/oliver/data/e6/units")


def _extract_ecoli_cds(genome: np.ndarray, max_cds: int = 300) -> list[np.ndarray]:
    if not ECOLI_GFF.exists():
        return []
    out: list[np.ndarray] = []
    with open(ECOLI_GFF, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8 or parts[2] != "CDS":
                continue
            start = int(parts[3]) - 1
            end = int(parts[4])
            strand = parts[6]
            phase = int(parts[7]) if parts[7].isdigit() else 0
            if end - start < 300 or end > genome.size:
                continue
            seg = genome[start:end]
            if strand == "-":
                seg = np.where(seg < 4, 3 - seg, seg)[::-1]
            seg = seg[phase:]
            trim_len = (seg.size // 3) * 3
            if trim_len >= 300 and np.all(seg[:trim_len] < 4):
                out.append(seg[:trim_len].astype(np.uint8))
            if len(out) >= max_cds:
                break
    return out


def _run_null_panel(unit_dirs: list[Path], *, seed: int, n_perm: int = 199) -> dict:
    masks = [Mask((0, 1, 2)), Mask((0, 1, 3))]
    k_word = 0
    k_mask = 0
    n_run = 0
    for u_i, ud in enumerate(unit_dirs):
        fg_p, bg_p = ud / "fg.fa", ud / "bg.fa"
        if not fg_p.exists() or not bg_p.exists():
            continue
        c_fg = io.load_corpus(fg_p, strand_mode="both")
        c_bg = io.load_corpus(bg_p, strand_mode="both")
        # Deduplicate exact sequences within each class to mirror G0 hygiene.
        seen_f: set[bytes] = set()
        seqs_f = []
        for i in range(c_fg.n_seqs):
            sv = c_fg.seq_view(i)
            b = sv.tobytes()
            if b not in seen_f:
                seen_f.add(b)
                seqs_f.append(sv.copy())
        seen_b: set[bytes] = set()
        seqs_b = []
        for i in range(c_bg.n_seqs):
            sv = c_bg.seq_view(i)
            b = sv.tobytes()
            if b not in seen_b and b not in seen_f:
                seen_b.add(b)
                seqs_b.append(sv.copy())
        if len(seqs_f) < 5 or len(seqs_b) < 5:
            continue
        if len(seqs_b) > 500:
            rng = np.random.default_rng(seed + u_i)
            pick = rng.choice(len(seqs_b), size=500, replace=False)
            seqs_b = [seqs_b[int(k)] for k in pick]
        corp = io.corpus_from_sequences(
            seqs_b + seqs_f,
            strand_mode="both",
            labels=np.array([0] * len(seqs_b) + [1] * len(seqs_f), dtype=np.int32),
        )
        res = pipeline.scan_contrast(
            corp,
            ScanConfig(max_span=4, orders=(3,), strand_mode="both", seed=seed + u_i),
            masks=masks,
            n_perm=n_perm,
            stratified=True,
        )
        k_word += int(np.any(res.rejected))
        n_run += 1
    rec = rate_record(k_word, n_run, nominal=0.05, upper_tol=0.10)
    rec["n_units_scanned"] = n_run
    return rec


def main() -> None:
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    findings: list[str] = []
    out: dict = {"experiment": "CS3_c10_surrogates_e5_e6"}

    # 1. C10: E. coli CDS vs dinuc shuffle & synonymous-codon shuffle (± junction dinucs)
    if ECOLI_FNA.exists() and ECOLI_GFF.exists():
        ec = io.load_corpus(ECOLI_FNA, strand_mode="single")
        cds_seqs = _extract_ecoli_cds(ec.seq_view(0), max_cds=250)
        c_cds = io.corpus_from_sequences(cds_seqs, strand_mode="single")
        masks_c10 = [Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 1, 2, 3))]
        cfg_c10 = ScanConfig(max_span=4, orders=(3, 4), strand_mode="single", seed=303)
        dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)

        c10_results = {}
        surr_map = {
            "within_seq_base_shuffle": surrogates.generate_within_seq_base_shuffle_surrogate(c_cds, seed=302),
            "markov2_5kb": surrogates.generate_local_block_markov_surrogate(c_cds, order=2, block_bp=5_000, seed=303),
            "markov3_5kb": surrogates.generate_local_block_markov_surrogate(c_cds, order=3, block_bp=5_000, seed=304),
            "dinuc_shuffle": surrogates.generate_dinucleotide_shuffle(c_cds, seed=305),
            "codon_free": surrogates.generate_synonymous_codon_shuffle(c_cds, preserve_junction_dinuc=False, seed=306),
            "codon_junc": surrogates.generate_synonymous_codon_shuffle(c_cds, preserve_junction_dinuc=True, n_mcmc_steps=10_000, seed=307),
        }
        for name, surr in surr_map.items():
            comb = io.corpus_from_sequences(
                [surr.seq_view(i) for i in range(surr.n_seqs)] + [c_cds.seq_view(i) for i in range(c_cds.n_seqs)],
                strand_mode="single",
                labels=np.array([0] * surr.n_seqs + [1] * c_cds.n_seqs, dtype=np.int32),
            )
            r = pipeline.scan_contrast(comb, cfg_c10, masks=masks_c10, n_perm=99, decomposition=dcfg)
            c10_results[name] = {
                "n_rejected_words": int(r.rejected.sum()),
                "regimes": {str(list(c.mask.positions)): c.regime for c in (r.decomposition_cards or ())},
                "bf_flags": {str(list(c.mask.positions)): bool(c.admissibility_flags.get("behrens_fisher_flag")) for c in (r.decomposition_cards or ())},
            }
            findings.append(f"C10 CDS vs {name}: rej={int(r.rejected.sum())}, regimes={c10_results[name]['regimes']}")
        out["c10_ecoli_cds"] = c10_results
    else:
        out["c10_ecoli_cds"] = {"status": "SKIPPED"}

    # 2. e5 null panel (all 80 deduped units)
    if E5_DIR.exists():
        e5_dirs = sorted(p for p in E5_DIR.iterdir() if p.is_dir())
        out["e5_null_screen"] = _run_null_panel(e5_dirs, seed=3100, n_perm=199)
        findings.append(f"e5 null screen: {out['e5_null_screen']['k']}/{out['e5_null_screen']['n']} = {out['e5_null_screen']['fwer']:.3f}")
    else:
        out["e5_null_screen"] = {"status": "SKIPPED", "passed": None}

    # 3. e6 null panel (200 module-diverse units, stride across sorted dir)
    if E6_DIR.exists():
        all_e6 = sorted(p for p in E6_DIR.iterdir() if p.is_dir())
        # Group by module prefix (before __) to sample across modules.
        by_mod: dict[str, list[Path]] = {}
        for p in all_e6:
            mod = p.name.split("__")[0]
            by_mod.setdefault(mod, []).append(p)
        picked: list[Path] = []
        round_i = 0
        mod_keys = sorted(by_mod.keys())
        while len(picked) < 200 and mod_keys:
            added = False
            for mk in mod_keys:
                if round_i < len(by_mod[mk]):
                    picked.append(by_mod[mk][round_i])
                    added = True
                    if len(picked) >= 200:
                        break
            if not added:
                break
            round_i += 1
        out["e6_null_screen"] = _run_null_panel(picked, seed=3500, n_perm=199)
        out["e6_n_modules"] = len({p.name.split("__")[0] for p in picked})
        findings.append(f"e6 null screen ({out['e6_n_modules']} modules): {out['e6_null_screen']['k']}/{out['e6_null_screen']['n']} = {out['e6_null_screen']['fwer']:.3f}")
    else:
        out["e6_null_screen"] = {"status": "SKIPPED", "passed": None}

    e5_ok = out["e5_null_screen"].get("status") == "SKIPPED" or bool(out["e5_null_screen"].get("passed"))
    e6_ok = out["e6_null_screen"].get("status") == "SKIPPED" or bool(out["e6_null_screen"].get("passed"))
    out["status"] = "PASS" if (e5_ok and e6_ok) else "FAIL"
    out["key_findings"] = findings
    p = save_result_json("cs03_c10_surrogates_e5_e6.json", out, time.perf_counter() - t0)
    print(f"Wrote {p} ({out['status']})")


if __name__ == "__main__":
    main()
