"""Damask v1.0.0 — 22-protein SELEX-to-ChIP transfer test (Job 1 & Job 2).

Specification:
  docs/audit/HANDOFF_NEON_TRANSFER22.md
  docs/SIGNATURE_TRANSFER_PLAN.md §11.2

Modes:
  --mode rehearse
      Runs all §6 synthetic rehearsal checks (never opens any of the 22 proteins' files),
      tests the real-file readers on CTCF peaks (not in the 22) + hg38.fa.gz (6 allowed
      chromosomes only) and on the MAX control-gate reads, and checks filename/link
      existence (NO file reads) for the 22 proteins. Writes:
        sandbox/results/transfer22_rehearsal.json

  --mode sources --confirm-single-shot
      (Job 2, Stage 1 ONLY — do not run until Job 1 is cleared.)
      Freezes source signatures, reproducibility checks, and manifest. Refuses if tree
      is dirty, src/ differs from v1.0.0, kernel SHA-256 mismatches, or manifest exists.

  --mode targets-and-score --confirm-single-shot
      (Job 2, Stage 2 ONLY — requires committed sources_manifest.json.)
      Opens targets (6 allowed chromosomes only), applies support rule, scores once,
      writes region coordinates (< 50 MB each), transfer22_result.json, and appends
      to safari_ledger.tsv.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import datetime as dt
import gzip
import hashlib
import itertools
import json
import math
import os
import re
import subprocess
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Callable, Sequence

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import numpy as np

import damask
from damask import _core as _damask_core  # type: ignore[attr-defined]
from damask import io, ipf, signature
from damask.types import Mask

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "sandbox" / "results"
SOURCES_DIR = RESULTS_DIR / "transfer22_sources"
SOURCES_MANIFEST = SOURCES_DIR / "sources_manifest.json"
REGIONS_DIR = RESULTS_DIR / "transfer22_regions"
FINAL_RESULT = RESULTS_DIR / "transfer22_result.json"
REHEARSAL_RESULT = RESULTS_DIR / "transfer22_rehearsal.json"
LEDGER_PATH = ROOT / "safari_ledger.tsv"

SELEX_ROOT = Path("/home/oliver/data/selex")
CHIP_DOWNLOADS = Path("/home/oliver/data/chip/_downloads")
HG38_FASTA_GZ = CHIP_DOWNLOADS / "hg38.fa.gz"
CTCF_BED_GZ = CHIP_DOWNLOADS / "CTCF_ENCFF769AUF.bed.gz"
MAX_DIR = Path("/home/oliver/data/hgsse_pub_data/selex_ctcf_max_jolma2013")
MAX_FG_FQ = MAX_DIR / "MAX_TGACCT20NGA_Y_4_ERR195308.fastq.gz"
MAX_BG_FQ = MAX_DIR / "ZeroCycle_TGACCT20NGA_0_0_ERR196017.fastq.gz"

PROTEINS: tuple[str, ...] = (
    "E2F1", "E2F4", "ELF1", "ELK1", "ELK4", "ESRRA", "GABPA", "HNF4A",
    "HSF1", "IRF4", "MNT", "NFE2", "NFIL3", "NR2F1", "NRF1", "PAX5",
    "SP1", "TEAD1", "THRB", "USF1", "YY1", "ZNF143",
)
PROTEIN_SET = frozenset(PROTEINS)

FAMILIES: dict[str, tuple[str, ...]] = {
    "ETS": ("ELF1", "ELK1", "ELK4", "GABPA"),
    "E2F": ("E2F1", "E2F4"),
    "Nuclear_receptors": ("ESRRA", "HNF4A", "NR2F1", "THRB"),
    "E_box": ("MNT", "USF1"),
    "bZIP": ("NFE2", "NFIL3"),
}
PROTEIN_TO_FAMILY: dict[str, str] = {}
for _fam, _members in FAMILIES.items():
    for _p in _members:
        PROTEIN_TO_FAMILY[_p] = _fam
for _p in PROTEINS:
    PROTEIN_TO_FAMILY.setdefault(_p, _p)

# HARD LIMIT: chromosomes 1, 3, 17, 20, 21, and 22 only.
ALLOWED_CHROMS: tuple[str, ...] = ("chr1", "chr3", "chr17", "chr20", "chr21", "chr22")
ALLOWED_CHROM_SET = frozenset(ALLOWED_CHROMS)
CHROM_TO_IDX: dict[str, int] = {c: i for i, c in enumerate(ALLOWED_CHROMS)}

EXPECTED_KERNEL_SHA256 = "8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0"
EXPECTED_TAG = "v1.0.0"
EXPECTED_VENV_PREFIX = Path("/home/oliver/code/Damask/.venv")

M4 = Mask((0, 1, 2, 3))
M3 = Mask((0, 1, 2))
MASK_BY_ORDER = {4: M4, 3: M3}

SEED_BASE = 20261226
MIN_REPRO = 0.70
MIN_PEAKS = 300
MAX_PEAKS = 5000
BG_PER_PEAK = 5
REGION_LEN = 201
HALF_LEFT = 100
HALF_RIGHT = 101
READ_BLOCKS = 200
MIN_PROTEINS = 12
MIN_CELL_COUNT = 15
N_PERM = 99_999
N_FLIPS = 99_999
TIE_TOL = 1e-12
DEFAULT_OMNIBUS_BOOT = 999
MAX_FILE_BYTES = 50 * 1024 * 1024

COMPARATOR_NAMES: tuple[str, ...] = (
    "lower_order_only",
    "short_script",
    "markov_corrected",
    "plain_counts",
)

# Byte lookup tables (preserving case for repeat fraction).
_CODE = np.full(256, 4, dtype=np.uint8)
for _b, _c in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    _CODE[_b] = _c

_IS_ACGT = np.zeros(256, dtype=bool)
for _b in b"ACGTacgt":
    _IS_ACGT[_b] = True

_IS_GC = np.zeros(256, dtype=bool)
for _b in b"CGcg":
    _IS_GC[_b] = True

_IS_LOWER = np.zeros(256, dtype=bool)
for _b in b"acgt":
    _IS_LOWER[_b] = True

_RC_CODE = np.array([3, 2, 1, 0, 4], dtype=np.uint8)

_INSERT_RE = re.compile(r"(\d+)N")

LEDGER_COLUMNS: tuple[str, ...] = (
    "run_id", "timestamp_utc", "git_commit", "git_dirty", "kernel_hash",
    "stage", "branch", "role", "source_id", "source_sha256",
    "target_id", "target_sha256", "split_scope", "shuffle_window_nt",
    "orders", "mask_set", "n_units", "n_units_eff", "max_unit_share",
    "repro_split_desc", "repro_indep_lcb95", "min_cell_ok",
    "theta_raw", "theta_comp", "theta_excess", "theta_excess_ci95",
    "p_proj_adj", "direction", "cos_align",
    "decoy_perm_N_req", "decoy_perm_N_surv", "decoy_perm_rank_p",
    "decoy_unrelated_N_req", "decoy_unrelated_N_surv", "decoy_unrelated_rank_p",
    "decoy_rand_N", "decoy_rand_rank_p", "omnibus_p_adj",
    "plan_transfer_verdict", "outcome_label", "notes",
)


# ---------------------------------------------------------------------------
# Determinism, provenance & guards
# ---------------------------------------------------------------------------
def derive_seed(*parts: Any) -> int:
    """Deterministic order-independent 31-bit seed from SEED_BASE and parts."""
    h = hashlib.sha256()
    h.update(f"{SEED_BASE}".encode("ascii"))
    for p in parts:
        h.update(b"\x1f")
        h.update(str(p).encode("utf-8"))
    return int.from_bytes(h.digest()[:4], "big") & 0x7FFFFFFF


def kernel_sha256() -> str:
    return hashlib.sha256(Path(_damask_core.__file__).read_bytes()).hexdigest()


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git(*args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(ROOT), *args],
        capture_output=True, text=True, check=True,
    ).stdout.strip()


def check_single_shot_guards(output_to_create: Path, *, confirm: bool) -> list[str]:
    """Return list of refusal reasons for Job 2 single-shot execution."""
    reasons: list[str] = []
    if not confirm:
        reasons.append("missing_confirm_single_shot_flag")
    dirty = _git("status", "--porcelain")
    if dirty:
        reasons.append("git_tree_dirty")
    src_diff = _git("diff", EXPECTED_TAG, "--", "src/")
    if src_diff:
        reasons.append(f"src_differs_from_{EXPECTED_TAG}")
    ksha = kernel_sha256()
    if ksha != EXPECTED_KERNEL_SHA256:
        reasons.append(f"kernel_sha256_mismatch:{ksha}")
    expected_dir = (ROOT / "src" / "damask").resolve()
    actual_mod = Path(damask.__file__).resolve()
    if not actual_mod.is_relative_to(expected_dir):
        reasons.append(f"damask_imported_from_wrong_path:{actual_mod}")
    actual_prefix = Path(sys.prefix).resolve()
    if actual_prefix != EXPECTED_VENV_PREFIX.resolve():
        reasons.append(f"wrong_python_venv:{actual_prefix}")
    if output_to_create.exists():
        reasons.append(f"output_already_exists:{output_to_create}")
    return reasons


def append_ledger_row(row: dict[str, Any], path: Path = LEDGER_PATH) -> None:
    """Append one immutable record to safari_ledger.tsv (Job 2 only)."""
    write_header = not path.exists() or path.stat().st_size == 0
    with open(path, "a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=LEDGER_COLUMNS, delimiter="\t", extrasaction="ignore")
        if write_header:
            w.writeheader()
        w.writerow({col: row.get(col, "") for col in LEDGER_COLUMNS})


# ---------------------------------------------------------------------------
# Sequence encoding, deduplication & corpus helpers
# ---------------------------------------------------------------------------
def encode_ascii_dna(raw_bytes: bytes) -> np.ndarray:
    """Encode ASCII DNA bytes to uint8 (A/a=0, C/c=1, G/g=2, T/t=3, other=4)."""
    return _CODE[np.frombuffer(raw_bytes, dtype=np.uint8)].copy()


def encode_str_dna(seq: str) -> np.ndarray:
    return encode_ascii_dna(seq.encode("ascii"))


def dedupe_seqs(seqs: Sequence[np.ndarray]) -> list[np.ndarray]:
    seen: set[bytes] = set()
    out: list[np.ndarray] = []
    for s in seqs:
        key = s.tobytes()
        if key not in seen:
            seen.add(key)
            out.append(s)
    return out


def make_two_class_corpus(
    fg_seqs: Sequence[np.ndarray],
    bg_seqs: Sequence[np.ndarray],
    strand_mode: str = "both",
) -> io.Corpus:
    labels = np.array([1] * len(fg_seqs) + [0] * len(bg_seqs), dtype=np.int32)
    return io.corpus_from_sequences(list(fg_seqs) + list(bg_seqs), strand_mode=strand_mode, labels=labels)


# ---------------------------------------------------------------------------
# Exact k-mer counting (both strands) & 4 comparator formulas
# ---------------------------------------------------------------------------
def _build_rc_table(order: int) -> np.ndarray:
    n = 4 ** order
    codes = np.arange(n, dtype=np.int64)
    rc = np.zeros(n, dtype=np.int64)
    for _ in range(order):
        base = codes & 3
        rc = (rc << 2) | (3 - base)
        codes >>= 2
    return rc


_RC_TABLES: dict[int, np.ndarray] = {k: _build_rc_table(k) for k in (1, 2, 3, 4)}


def count_kmers_both_strands(seqs: Sequence[np.ndarray], order: int) -> np.ndarray:
    """Exact case-insensitive contiguous k-mer counts in strand_mode='both'.

    Skips any k-mer containing a base >= 4. Counts both forward and reverse-complement
    (palindromes receive +2 per occurrence, matching damask.counts strand_mode='both').
    """
    n_words = 4 ** order
    counts = np.zeros(n_words, dtype=np.int64)
    if order < 1 or order > 4:
        raise ValueError(f"Unsupported k-mer order: {order}")
    for seq in seqs:
        arr = np.asarray(seq, dtype=np.uint8)
        m = arr.size
        if m < order:
            continue
        valid = arr < 4
        if order == 1:
            idx = arr[valid]
            if idx.size:
                counts += np.bincount(idx, minlength=n_words)
            continue
        # Rolling validity & base-4 code using vectorized slice shifts.
        n_win = m - order + 1
        win_ok = valid[:n_win].copy()
        code = arr[:n_win].astype(np.int64)
        for j in range(1, order):
            sl = arr[j : j + n_win]
            win_ok &= valid[j : j + n_win]
            code = (code << 2) | sl.astype(np.int64)
        if np.any(win_ok):
            counts += np.bincount(code[win_ok], minlength=n_words)
    rc = _RC_TABLES[order]
    return (counts + counts[rc]).astype(np.float64)


def _mean_center(v: np.ndarray) -> np.ndarray:
    return v - float(np.mean(v))


def _class_comparator_vectors(seqs: Sequence[np.ndarray], order: int) -> dict[str, np.ndarray]:
    """Compute per-class comparator profiles on 4^order words (strand_mode='both')."""
    n_r = count_kmers_both_strands(seqs, order)
    n_words = 4 ** order
    nan_vec = np.full(n_words, np.nan, dtype=np.float64)
    if np.any(n_r <= 0.0):
        return {name: nan_vec.copy() for name in COMPARATOR_NAMES}

    p_r = n_r / float(np.sum(n_r))
    log_p_r = np.log(p_r)

    # 1) Plain counts: log(p_X) minus mean over the 4^r words.
    v_plain = _mean_center(log_p_r)

    # 2) Short script: P_r log(p_X), top-order interaction, no control & no error bars.
    v_short = ipf.top_interaction(log_p_r.reshape((4,) * order)).reshape(-1)

    # 3) Markov-corrected: log(N(w) / E(w)), E(abcd) = N(abc)*N(bcd)/N(bc) for r=4
    #    (and E(abc) = N(ab)*N(bc)/N(b) for r=3), minus mean over the 4^r words.
    t_r = n_r.reshape((4,) * order)
    if order == 4:
        n_left = t_r.sum(axis=3, keepdims=True)
        n_right = t_r.sum(axis=0, keepdims=True)
        n_mid = t_r.sum(axis=(0, 3), keepdims=True)
        if np.any(n_mid <= 0.0) or np.any(n_left <= 0.0) or np.any(n_right <= 0.0):
            v_markov = nan_vec.copy()
        else:
            exp_r = (n_left * n_right) / n_mid
            v_markov = _mean_center(np.log(t_r / exp_r).reshape(-1))
    elif order == 3:
        n_left = t_r.sum(axis=2, keepdims=True)
        n_right = t_r.sum(axis=0, keepdims=True)
        n_mid = t_r.sum(axis=(0, 2), keepdims=True)
        if np.any(n_mid <= 0.0) or np.any(n_left <= 0.0) or np.any(n_right <= 0.0):
            v_markov = nan_vec.copy()
        else:
            exp_r = (n_left * n_right) / n_mid
            v_markov = _mean_center(np.log(t_r / exp_r).reshape(-1))
    else:
        raise ValueError(f"Unsupported order for markov_corrected: {order}")

    # 4) Lower-order only: log word probability predicted from 1-mer and 2-mer
    #    frequencies (order-1 Markov chain), minus mean over the 4^r words.
    n1 = count_kmers_both_strands(seqs, 1)
    n2 = count_kmers_both_strands(seqs, 2)
    if np.any(n1 <= 0.0) or np.any(n2 <= 0.0):
        v_lower = nan_vec.copy()
    else:
        lp1 = np.log(n1 / float(np.sum(n1)))
        lp2 = np.log(n2 / float(np.sum(n2))).reshape(4, 4)
        if order == 4:
            lp_pred = (
                lp2[:, :, None, None]
                + lp2[None, :, :, None]
                + lp2[None, None, :, :]
                - lp1[None, :, None, None]
                - lp1[None, None, :, None]
            )
        elif order == 3:
            lp_pred = lp2[:, :, None] + lp2[None, :, :] - lp1[None, :, None]
        else:
            raise ValueError(f"Unsupported order for lower_order_only: {order}")
        v_lower = _mean_center(lp_pred.reshape(-1))

    return {
        "lower_order_only": v_lower,
        "short_script": v_short,
        "markov_corrected": v_markov,
        "plain_counts": v_plain,
    }


def compute_comparator_vectors(
    fg_seqs: Sequence[np.ndarray],
    bg_seqs: Sequence[np.ndarray],
    order: int = 4,
) -> dict[str, np.ndarray]:
    """Compute all 4 comparator vectors (bound minus unbound) on identical sequences."""
    fx = _class_comparator_vectors(fg_seqs, order)
    fy = _class_comparator_vectors(bg_seqs, order)
    out: dict[str, np.ndarray] = {}
    for name in COMPARATOR_NAMES:
        diff = fx[name] - fy[name]
        if not np.all(np.isfinite(diff)):
            raise ValueError(f"Comparator {name!r} (order={order}) produced non-finite entries (zero count).")
        out[name] = diff
    return out


# ---------------------------------------------------------------------------
# SELEX source selection & loading (§3)
# ---------------------------------------------------------------------------
def _count_fasta_records_and_first_len(path: Path) -> tuple[int, int]:
    n_rec = 0
    first_len = 0
    in_first = False
    first_parts: list[str] = []
    with open(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                n_rec += 1
                if n_rec == 1:
                    in_first = True
                elif in_first:
                    in_first = False
                    first_len = sum(len(x) for x in first_parts)
            elif in_first:
                first_parts.append(s)
    if in_first:
        first_len = sum(len(x) for x in first_parts)
    return n_rec, first_len


def select_selex_set(protein: str, selex_root: Path = SELEX_ROOT) -> dict[str, Any]:
    """Select one SELEX set per §3 rules; verify truth.json matches folder & protein."""
    cand_dirs = sorted(p for p in selex_root.glob(f"{protein}_*") if p.is_dir())
    skipped_broken: list[str] = []
    valid: list[tuple[int, int, str, Path]] = []
    for d in cand_dirs:
        fg_p = d / "fg.fa"
        bg_p = d / "bg.fa"
        if not (fg_p.exists() and bg_p.exists()):
            skipped_broken.append(d.name)
            continue
        n_fg, first_len = _count_fasta_records_and_first_len(fg_p)
        if first_len <= 0:
            m = _INSERT_RE.search(d.name)
            first_len = int(m.group(1)) if m else 0
        valid.append((n_fg, first_len, d.name, d))

    if not valid:
        return {
            "protein": protein,
            "selected": None,
            "skipped_broken": skipped_broken,
            "n_candidates": len(cand_dirs),
            "drop_reason": "no_valid_selex_set",
        }

    # Most fg records, then longest insert, then first by name.
    valid.sort(key=lambda t: (-t[0], -t[1], t[2]))
    n_fg, insert_len, folder_name, sel_dir = valid[0]
    truth_path = sel_dir / "truth.json"
    if not truth_path.exists():
        return {
            "protein": protein,
            "selected": folder_name,
            "n_fg_records": n_fg,
            "insert_len": insert_len,
            "skipped_broken": skipped_broken,
            "n_candidates": len(cand_dirs),
            "drop_reason": "truth_json_missing",
        }
    try:
        truth = json.loads(truth_path.read_text(encoding="utf-8"))
    except Exception as exc:
        return {
            "protein": protein,
            "selected": folder_name,
            "n_fg_records": n_fg,
            "insert_len": insert_len,
            "skipped_broken": skipped_broken,
            "n_candidates": len(cand_dirs),
            "drop_reason": f"truth_json_parse_error:{exc}",
        }
    tf_val = truth.get("tf")
    ds_val = truth.get("dataset")
    if tf_val != protein or (ds_val is not None and ds_val != folder_name):
        return {
            "protein": protein,
            "selected": folder_name,
            "n_fg_records": n_fg,
            "insert_len": insert_len,
            "truth_tf": tf_val,
            "truth_dataset": ds_val,
            "skipped_broken": skipped_broken,
            "n_candidates": len(cand_dirs),
            "drop_reason": "truth_json_mismatch",
        }
    return {
        "protein": protein,
        "selected": folder_name,
        "selected_path": str(sel_dir),
        "n_fg_records": n_fg,
        "insert_len": insert_len,
        "truth_tf": tf_val,
        "truth_dataset": ds_val,
        "truth_cycle": truth.get("cycle"),
        "skipped_broken": skipped_broken,
        "n_candidates": len(cand_dirs),
        "candidates_considered": [
            {"name": name, "n_fg_records": nf, "insert_len": il}
            for nf, il, name, _ in valid
        ],
        "drop_reason": None,
    }


def load_fasta_seqs(path: Path) -> list[np.ndarray]:
    seqs: list[np.ndarray] = []
    parts: list[bytes] = []
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(b">"):
                if parts:
                    seqs.append(encode_ascii_dna(b"".join(parts)))
                    parts = []
            else:
                parts.append(s)
        if parts:
            seqs.append(encode_ascii_dna(b"".join(parts)))
    return seqs


def load_fastq_gz_seqs(path: Path) -> list[np.ndarray]:
    seqs: list[np.ndarray] = []
    with gzip.open(path, "rb") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                s = encode_ascii_dna(line.strip())
                if s.size and np.all(s < 4):
                    seqs.append(s)
    return seqs


def load_selex_reads(fg_path: Path, bg_path: Path) -> tuple[list[np.ndarray], list[np.ndarray], dict[str, int]]:
    is_fq = fg_path.name.endswith(".fastq.gz") or fg_path.name.endswith(".fq.gz")
    raw_fg = load_fastq_gz_seqs(fg_path) if is_fq else load_fasta_seqs(fg_path)
    raw_bg = load_fastq_gz_seqs(bg_path) if is_fq else load_fasta_seqs(bg_path)
    fg = dedupe_seqs(raw_fg)
    bg = dedupe_seqs(raw_bg)
    return fg, bg, {
        "n_fg_raw": len(raw_fg),
        "n_bg_raw": len(raw_bg),
        "n_fg_dedup": len(fg),
        "n_bg_dedup": len(bg),
    }


def _block_units(n_fg: int, n_bg: int, n_blocks: int = READ_BLOCKS) -> list[str]:
    return [f"f{i % n_blocks}" for i in range(n_fg)] + [f"b{i % n_blocks}" for i in range(n_bg)]


def build_source_for_protein(
    protein: str,
    fg_reads: Sequence[np.ndarray],
    bg_reads: Sequence[np.ndarray],
    *,
    n_omnibus_boot: int = DEFAULT_OMNIBUS_BOOT,
) -> tuple[signature.FrozenSignature | None, dict[str, Any]]:
    """Build source signature with two-half 0.70 reproducibility gate (§3)."""
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    rng = np.random.default_rng(derive_seed("source_split", protein))
    pf = rng.permutation(len(fg_reads))
    pb = rng.permutation(len(bg_reads))
    fg = [fg_reads[int(i)] for i in pf]
    bg = [bg_reads[int(i)] for i in pb]

    info: dict[str, Any] = {
        "protein": protein,
        "family": PROTEIN_TO_FAMILY.get(protein, protein),
        "n_fg": len(fg),
        "n_bg": len(bg),
        "repro_cos": None,
        "repro_lower": None,
        "repro_status": None,
        "eligible": False,
        "drop_reason": None,
        "source_m4_status": None,
        "source_m3_status": None,
        "calibration_label": None,
        "scope_reasons": None,
    }

    if len(fg) < 2 or len(bg) < 2:
        info["drop_reason"] = "too_few_reads"
        info["elapsed_s"] = time.perf_counter() - t0
        return None, info

    halves: list[signature.FrozenSignature] = []
    for h in (0, 1):
        fgh = fg[h::2]
        bgh = bg[h::2]
        hsig = signature.build_signature(
            make_two_class_corpus(fgh, bgh, "both"),
            [M4],
            name=f"{protein}_src_h{h}",
            kind="contrast",
            control="builtin",
            unit_ids=_block_units(len(fgh), len(bgh)),
            min_cell_count=MIN_CELL_COUNT,
            n_decoys=0,
            n_omnibus_boot=n_omnibus_boot,
            seed=derive_seed(f"source_h{h}", protein),
        )
        halves.append(hsig)

    if any(hs.entries[0].status != "tested" for hs in halves):
        info["drop_reason"] = "half_untested"
        info["half_statuses"] = [hs.entries[0].status for hs in halves]
        info["half_reasons"] = [hs.entries[0].untested_reason for hs in halves]
        info["elapsed_s"] = time.perf_counter() - t0
        return None, info

    rep = signature.reproducibility_cosine(halves[0], halves[1])[0]
    info["repro_status"] = rep.status
    info["repro_cos"] = float(rep.cosine) if math.isfinite(rep.cosine) else None
    info["repro_lower"] = float(rep.lower_ci) if math.isfinite(rep.lower_ci) else None
    if not (rep.status == "tested" and math.isfinite(rep.lower_ci) and rep.lower_ci >= MIN_REPRO):
        info["drop_reason"] = "reproducibility_below_0.70"
        info["elapsed_s"] = time.perf_counter() - t0
        return None, info

    full_sig = signature.build_signature(
        make_two_class_corpus(fg, bg, "both"),
        [M4, M3],
        name=f"{protein}_source",
        kind="contrast",
        control="builtin",
        unit_ids=_block_units(len(fg), len(bg)),
        min_cell_count=MIN_CELL_COUNT,
        n_decoys=0,
        n_omnibus_boot=n_omnibus_boot,
        seed=derive_seed("source_full", protein),
    )
    e4, e3 = full_sig.entries[0], full_sig.entries[1]
    info["source_m4_status"] = e4.status
    info["source_m3_status"] = e3.status
    info["source_m4_min_obs_cell"] = int(e4.min_observed_cell)
    info["source_m3_min_obs_cell"] = int(e3.min_observed_cell)
    info["n_units"] = int(e4.n_units)
    info["effective_n_units"] = float(e4.effective_n_units)
    info["max_unit_share"] = float(e4.max_unit_share)
    info["calibration_label"] = full_sig.calibration_label
    info["scope_reasons"] = list(full_sig.scope_reasons)
    info["short_sequence_used_whole"] = bool(e4.short_sequence_used_whole)
    info["n_short_sequences"] = int(e4.n_short_sequences)
    info["content_hash"] = full_sig.content_hash

    if e4.status != "tested":
        info["drop_reason"] = "full_m4_untested"
        info["elapsed_s"] = time.perf_counter() - t0
        return None, info

    comps_m4 = compute_comparator_vectors(fg, bg, order=4)
    comps_m3 = compute_comparator_vectors(fg, bg, order=3) if e3.status == "tested" else None
    info["comparators_m4"] = {k: v.tolist() for k, v in comps_m4.items()}
    info["comparators_m3"] = None if comps_m3 is None else {k: v.tolist() for k, v in comps_m3.items()}
    info["eligible"] = True
    info["elapsed_s"] = time.perf_counter() - t0
    return full_sig, info


# ---------------------------------------------------------------------------
# Target genome, narrowPeak, matched background & target vector (§4)
# ---------------------------------------------------------------------------
def load_allowed_genome(fasta_path: Path) -> dict[str, np.ndarray]:
    """Stream FASTA(.gz), keeping ONLY ALLOWED_CHROMS as raw ASCII uint8 arrays.

    Nothing about any other chromosome is counted, printed, or stored.
    """
    genome: dict[str, np.ndarray] = {}
    cur_chrom: str | None = None
    buf: list[bytes] = []
    opener = gzip.open if fasta_path.suffix == ".gz" else open
    with opener(fasta_path, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if cur_chrom is not None:
                    genome[cur_chrom] = np.frombuffer(b"".join(buf), dtype=np.uint8).copy()
                    buf = []
                header = line[1:].split(None, 1)[0].decode("ascii")
                cur_chrom = header if header in ALLOWED_CHROM_SET else None
            elif cur_chrom is not None:
                buf.append(line.rstrip(b"\r\n"))
        if cur_chrom is not None:
            genome[cur_chrom] = np.frombuffer(b"".join(buf), dtype=np.uint8).copy()
    return genome


def read_narrowpeak_allowed(bed_path: Path) -> tuple[dict[str, list[tuple[int, int]]], list[tuple[str, int, int, float, int]]]:
    """Stream narrowPeak(.gz), keeping ONLY lines on ALLOWED_CHROMS.

    Nothing about any other chromosome is counted, printed, or saved.
    """
    full_intervals: dict[str, list[tuple[int, int]]] = {c: [] for c in ALLOWED_CHROMS}
    candidates: list[tuple[str, int, int, float, int]] = []
    opener = gzip.open if bed_path.suffix == ".gz" else open
    with opener(bed_path, "rt", encoding="ascii") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            if line.startswith("track") or line.startswith("browser"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 10 or f[0] not in ALLOWED_CHROM_SET:
                continue
            chrom = f[0]
            start = int(f[1])
            end = int(f[2])
            signal = float(f[6])
            peak_off = int(f[9])
            full_intervals[chrom].append((start, end))
            candidates.append((chrom, start, end, signal, peak_off))
    return full_intervals, candidates


def _gc_and_rep_bins(gc_count: int, n_lower: int, length: int = REGION_LEN) -> tuple[int, int]:
    # 2 percentage-point GC bins (0..49)
    gc_bin = min((gc_count * 50) // length, 49)
    # Repeat fraction bins: 0; (0, 0.25]; (0.25, 0.50]; (0.50, 0.75]; (0.75, 1.0]
    if n_lower == 0:
        rep_bin = 0
    else:
        rf = n_lower / float(length)
        if rf <= 0.25:
            rep_bin = 1
        elif rf <= 0.50:
            rep_bin = 2
        elif rf <= 0.75:
            rep_bin = 3
        else:
            rep_bin = 4
    return gc_bin, rep_bin


def select_peak_regions(
    candidates: Sequence[tuple[str, int, int, float, int]],
    genome_ascii: dict[str, np.ndarray],
    *,
    max_peaks: int = MAX_PEAKS,
) -> tuple[list[dict[str, Any]], list[np.ndarray], dict[str, int]]:
    """Build 201-bp summit-centred non-overlapping ACGT-only top peaks (§4)."""
    n_missing_summit = 0
    n_out_of_bounds = 0
    projected: list[tuple[float, int, int, int, str, int, int]] = []
    for chrom, start, end, signal, peak_off in candidates:
        if peak_off < 0:
            n_missing_summit += 1
            continue
        if chrom not in genome_ascii:
            continue
        summit = start + peak_off
        r_start = summit - HALF_LEFT
        r_end = summit + HALF_RIGHT
        if r_start < 0 or r_end > int(genome_ascii[chrom].size):
            n_out_of_bounds += 1
            continue
        projected.append((-signal, CHROM_TO_IDX[chrom], r_start, r_end, chrom, start, end))

    # Higher signal first, then first by position (chromosome order, start).
    projected.sort(key=lambda t: (t[0], t[1], t[2]))

    kept_starts: dict[str, list[int]] = {c: [] for c in ALLOWED_CHROMS}
    peaks: list[dict[str, Any]] = []
    peak_seqs: list[np.ndarray] = []
    n_overlap_dropped = 0
    n_non_acgt_dropped = 0

    for neg_sig, c_idx, r_start, r_end, chrom, orig_s, orig_e in projected:
        arr = genome_ascii[chrom][r_start:r_end]
        if not bool(np.all(_IS_ACGT[arr])):
            n_non_acgt_dropped += 1
            continue
        ks = kept_starts[chrom]
        pos = bisect.bisect_left(ks, r_start)
        if (pos > 0 and r_start - ks[pos - 1] < REGION_LEN) or (
            pos < len(ks) and ks[pos] - r_start < REGION_LEN
        ):
            n_overlap_dropped += 1
            continue
        ks.insert(pos, r_start)
        gc_cnt = int(np.count_nonzero(_IS_GC[arr]))
        low_cnt = int(np.count_nonzero(_IS_LOWER[arr]))
        gc_bin, rep_bin = _gc_and_rep_bins(gc_cnt, low_cnt)
        peaks.append({
            "chrom": chrom,
            "start": r_start,
            "end": r_end,
            "signal": float(-neg_sig),
            "gc_count": gc_cnt,
            "gc_frac": gc_cnt / float(REGION_LEN),
            "gc_bin": gc_bin,
            "rep_count": low_cnt,
            "rep_frac": low_cnt / float(REGION_LEN),
            "rep_bin": rep_bin,
        })
        peak_seqs.append(_CODE[arr].copy())
        if len(peaks) >= max_peaks:
            break

    stats = {
        "n_candidates_allowed_chrs": len(candidates),
        "n_missing_summit": n_missing_summit,
        "n_out_of_bounds": n_out_of_bounds,
        "n_overlap_dropped": n_overlap_dropped,
        "n_non_acgt_dropped": n_non_acgt_dropped,
        "n_peaks_kept": len(peaks),
    }
    return peaks, peak_seqs, stats


def _merge_intervals(intervals: Sequence[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    if not intervals:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    srt = sorted(intervals)
    ms = [srt[0][0]]
    me = [srt[0][1]]
    for s, e in srt[1:]:
        if s <= me[-1]:
            if e > me[-1]:
                me[-1] = e
        else:
            ms.append(s)
            me.append(e)
    return np.asarray(ms, dtype=np.int64), np.asarray(me, dtype=np.int64)


def build_bg_pool(
    genome_ascii: dict[str, np.ndarray],
    union_intervals: dict[str, Sequence[tuple[int, int]]],
) -> dict[tuple[int, int], tuple[np.ndarray, np.ndarray]]:
    """Build non-overlapping 201-bp ACGT-only background windows avoiding ALL peak intervals."""
    raw_c: dict[tuple[int, int], list[np.ndarray]] = {}
    raw_s: dict[tuple[int, int], list[np.ndarray]] = {}
    for chrom in ALLOWED_CHROMS:
        if chrom not in genome_ascii:
            continue
        seq = genome_ascii[chrom]
        n_win = int(seq.size) // REGION_LEN
        if n_win == 0:
            continue
        mat = seq[: n_win * REGION_LEN].reshape(n_win, REGION_LEN)
        w_starts = np.arange(n_win, dtype=np.int64) * REGION_LEN
        w_ends = w_starts + REGION_LEN

        # Exclude windows overlapping ANY merged full peak interval.
        p_starts, p_ends = _merge_intervals(union_intervals.get(chrom, ()))
        if p_starts.size > 0:
            idx = np.searchsorted(p_ends, w_starts, side="right")
            safe_idx = np.minimum(idx, p_starts.size - 1)
            overlaps = (idx < p_starts.size) & (p_starts[safe_idx] < w_ends)
            keep = ~overlaps
        else:
            keep = np.ones(n_win, dtype=bool)

        # Keep ACGT-only windows (upper or lower case).
        keep &= np.all(_IS_ACGT[mat], axis=1)
        if not np.any(keep):
            continue
        k_idx = np.flatnonzero(keep)
        k_mat = mat[k_idx]
        k_starts = w_starts[k_idx]
        gc_cnt = _IS_GC[k_mat].sum(axis=1)
        low_cnt = _IS_LOWER[k_mat].sum(axis=1)
        gc_bin = np.minimum((gc_cnt * 50) // REGION_LEN, 49)
        rf = low_cnt / float(REGION_LEN)
        rep_bin = np.where(
            low_cnt == 0, 0,
            np.where(rf <= 0.25, 1, np.where(rf <= 0.50, 2, np.where(rf <= 0.75, 3, 4))),
        )
        c_idx = np.int8(CHROM_TO_IDX[chrom])
        code = gc_bin * 5 + rep_bin
        for u in np.unique(code):
            gb, rb = int(u) // 5, int(u) % 5
            mask = code == u
            n_m = int(np.count_nonzero(mask))
            raw_c.setdefault((gb, rb), []).append(np.full(n_m, c_idx, dtype=np.int8))
            raw_s.setdefault((gb, rb), []).append(k_starts[mask].astype(np.int32))

    pool: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] = {}
    for key in raw_c:
        pool[key] = (np.concatenate(raw_c[key]), np.concatenate(raw_s[key]))
    return pool


def sample_matched_background(
    peaks: Sequence[dict[str, Any]],
    bg_pool: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]],
    genome_ascii: dict[str, np.ndarray],
    *,
    seed: int,
    bg_per_peak: int = BG_PER_PEAK,
) -> tuple[list[dict[str, Any]], list[np.ndarray], dict[str, Any]]:
    """Draw bg_per_peak non-overlapping regions per peak matched on (gc_bin, rep_bin)."""
    rng = np.random.default_rng(seed)
    # Per-protein shuffled index permutations (never mutate shared bg_pool).
    perms: dict[tuple[int, int], np.ndarray] = {}
    cursors: dict[tuple[int, int], int] = {}

    def _take_from(key: tuple[int, int]) -> tuple[str, int] | None:
        if key not in bg_pool:
            return None
        c_arr, s_arr = bg_pool[key]
        if key not in perms:
            perms[key] = rng.permutation(c_arr.size)
            cursors[key] = 0
        cur = cursors[key]
        if cur >= c_arr.size:
            return None
        idx = int(perms[key][cur])
        cursors[key] = cur + 1
        return ALLOWED_CHROMS[int(c_arr[idx])], int(s_arr[idx])

    bg_rows: list[dict[str, Any]] = []
    bg_seqs: list[np.ndarray] = []
    n_exact = 0
    n_gc_fallback = 0
    n_rep_fallback = 0
    max_gc_dist = 0
    max_rep_dist = 0

    for p in peaks:
        gb0 = int(p["gc_bin"])
        rb0 = int(p["rep_bin"])
        for _ in range(bg_per_peak):
            picked = _take_from((gb0, rb0))
            if picked is not None:
                n_exact += 1
                used_gb, used_rb = gb0, rb0
            else:
                # Move to nearest GC bin within the same repeat bin first.
                found = False
                for d in range(1, 50):
                    for gb in (gb0 - d, gb0 + d):
                        if 0 <= gb < 50:
                            picked = _take_from((gb, rb0))
                            if picked is not None:
                                n_gc_fallback += 1
                                if d > max_gc_dist:
                                    max_gc_dist = d
                                used_gb, used_rb = gb, rb0
                                found = True
                                break
                    if found:
                        break
                if not found:
                    for rd in range(1, 5):
                        for rb in (rb0 - rd, rb0 + rd):
                            if 0 <= rb < 5:
                                for d in range(0, 50):
                                    gbs = (gb0,) if d == 0 else (gb0 - d, gb0 + d)
                                    for gb in gbs:
                                        if 0 <= gb < 50:
                                            picked = _take_from((gb, rb))
                                            if picked is not None:
                                                n_rep_fallback += 1
                                                if rd > max_rep_dist:
                                                    max_rep_dist = rd
                                                if d > max_gc_dist:
                                                    max_gc_dist = d
                                                used_gb, used_rb = gb, rb
                                                found = True
                                                break
                                    if found:
                                        break
                            if found:
                                break
                        if found:
                            break
                if not found or picked is None:
                    raise RuntimeError("Background pool exhausted across all (gc_bin, rep_bin) bins.")
            chrom, r_start = picked
            arr = genome_ascii[chrom][r_start : r_start + REGION_LEN]
            gc_cnt = int(np.count_nonzero(_IS_GC[arr]))
            low_cnt = int(np.count_nonzero(_IS_LOWER[arr]))
            bg_rows.append({
                "chrom": chrom,
                "start": r_start,
                "end": r_start + REGION_LEN,
                "target_gc_bin": gb0,
                "target_rep_bin": rb0,
                "used_gc_bin": used_gb,
                "used_rep_bin": used_rb,
                "gc_frac": gc_cnt / float(REGION_LEN),
                "rep_frac": low_cnt / float(REGION_LEN),
            })
            bg_seqs.append(_CODE[arr].copy())

    stats = {
        "n_bg_drawn": len(bg_rows),
        "n_exact_bin": n_exact,
        "n_gc_fallback": n_gc_fallback,
        "n_rep_fallback": n_rep_fallback,
        "max_gc_fallback_dist": max_gc_dist,
        "max_rep_fallback_dist": max_rep_dist,
    }
    return bg_rows, bg_seqs, stats


def build_target_for_protein(
    protein: str,
    peak_seqs: Sequence[np.ndarray],
    bg_seqs: Sequence[np.ndarray],
    *,
    n_omnibus_boot: int = DEFAULT_OMNIBUS_BOOT,
) -> tuple[signature.FrozenSignature | None, dict[str, Any]]:
    """Apply support rules (before any score) and build target excess vectors (§4)."""
    t0 = time.perf_counter()
    warnings.simplefilter("ignore", UserWarning)
    info: dict[str, Any] = {
        "protein": protein,
        "family": PROTEIN_TO_FAMILY.get(protein, protein),
        "n_peaks": len(peak_seqs),
        "n_bg": len(bg_seqs),
        "eligible": False,
        "drop_reason": None,
        "target_m4_status": None,
        "target_m3_status": None,
    }
    if len(peak_seqs) < MIN_PEAKS:
        info["drop_reason"] = "fewer_than_300_peaks"
        info["elapsed_s"] = time.perf_counter() - t0
        return None, info

    units = [f"p{i}" for i in range(len(peak_seqs))] + [f"b{i}" for i in range(len(bg_seqs))]
    corp = make_two_class_corpus(peak_seqs, bg_seqs, "both")
    sig = signature.build_signature(
        corp,
        [M4, M3],
        name=f"{protein}_target",
        kind="contrast",
        control="builtin",
        unit_ids=units,
        min_cell_count=MIN_CELL_COUNT,
        n_decoys=0,
        n_omnibus_boot=n_omnibus_boot,
        seed=derive_seed("target_sig", protein),
    )
    e4, e3 = sig.entries[0], sig.entries[1]
    info["target_m4_status"] = e4.status
    info["target_m4_untested_reason"] = e4.untested_reason
    info["target_m3_status"] = e3.status
    info["target_m4_min_obs_cell"] = int(e4.min_observed_cell)
    info["target_m3_min_obs_cell"] = int(e3.min_observed_cell)
    info["n_units"] = int(e4.n_units)
    info["n_units_x"] = int(e4.n_units_x)
    info["n_units_y"] = int(e4.n_units_y)
    info["effective_n_units_x"] = float(e4.effective_n_units_x)
    info["effective_n_units_y"] = float(e4.effective_n_units_y)
    info["calibration_label"] = sig.calibration_label
    info["scope_reasons"] = list(sig.scope_reasons)
    info["short_sequence_used_whole"] = bool(e4.short_sequence_used_whole)
    info["n_short_sequences"] = int(e4.n_short_sequences)
    info["content_hash"] = sig.content_hash

    if e4.status != "tested":
        info["drop_reason"] = "target_m4_untested"
        info["elapsed_s"] = time.perf_counter() - t0
        return None, info

    comps_m4 = compute_comparator_vectors(peak_seqs, bg_seqs, order=4)
    comps_m3 = compute_comparator_vectors(peak_seqs, bg_seqs, order=3) if e3.status == "tested" else None
    info["comparators_m4"] = {k: v.tolist() for k, v in comps_m4.items()}
    info["comparators_m3"] = None if comps_m3 is None else {k: v.tolist() for k, v in comps_m3.items()}
    info["eligible"] = True
    info["elapsed_s"] = time.perf_counter() - t0
    return sig, info


def save_region_coords(
    protein: str,
    peaks: Sequence[dict[str, Any]],
    bg_rows: Sequence[dict[str, Any]],
    out_dir: Path = REGIONS_DIR,
) -> Path:
    """Write every peak and background coordinate (strictly allowed chromosomes)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{protein}_regions.tsv.gz"
    with gzip.open(out_path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["class", "chrom", "start", "end", "signal", "gc_bin", "rep_bin", "gc_frac", "rep_frac", "target_gc_bin", "target_rep_bin"])
        for p in peaks:
            assert p["chrom"] in ALLOWED_CHROM_SET
            w.writerow([
                "peak", p["chrom"], p["start"], p["end"], f"{p['signal']:.5f}",
                p["gc_bin"], p["rep_bin"], f"{p['gc_frac']:.4f}", f"{p['rep_frac']:.4f}",
                p["gc_bin"], p["rep_bin"],
            ])
        for b in bg_rows:
            assert b["chrom"] in ALLOWED_CHROM_SET
            w.writerow([
                "bg", b["chrom"], b["start"], b["end"], "",
                b["used_gc_bin"], b["used_rep_bin"], f"{b['gc_frac']:.4f}", f"{b['rep_frac']:.4f}",
                b["target_gc_bin"], b["target_rep_bin"],
            ])
    if out_path.stat().st_size >= MAX_FILE_BYTES:
        raise RuntimeError(f"Region file exceeds 50 MB limit: {out_path}")
    return out_path


# ---------------------------------------------------------------------------
# Scoring, double centering, permutation, family shuffle & paired test (§5)
# ---------------------------------------------------------------------------
def cosine_matrix(src_vecs: np.ndarray, tgt_vecs: np.ndarray) -> np.ndarray:
    """Pairwise cosine similarity: rows = sources, cols = targets."""
    s = np.asarray(src_vecs, dtype=np.float64)
    t = np.asarray(tgt_vecs, dtype=np.float64)
    sn = np.linalg.norm(s, axis=1, keepdims=True)
    tn = np.linalg.norm(t, axis=1, keepdims=True)
    su = np.divide(s, sn, out=np.zeros_like(s), where=sn > 0.0)
    tu = np.divide(t, tn, out=np.zeros_like(t), where=tn > 0.0)
    return su @ tu.T


def double_center(mat: np.ndarray) -> np.ndarray:
    m = np.asarray(mat, dtype=np.float64)
    return m - m.mean(axis=1, keepdims=True) - m.mean(axis=0, keepdims=True) + float(m.mean())


def row_rank_matrix(mat: np.ndarray, *, tie_tol: float = TIE_TOL) -> np.ndarray:
    """Highest first; ties count against (1 + strictly better + tied other)."""
    m = np.asarray(mat, dtype=np.float64)
    # R[i, j] = #{k : m[i, k] >= m[i, j] - tie_tol}
    return np.sum(m[:, None, :] >= m[:, :, None] - tie_tol, axis=2, dtype=np.int64)


def _perm_pvalue_from_ranks(
    rank_mat: np.ndarray,
    *,
    n_perm: int = N_PERM,
    seed: int = 0,
    batch_size: int = 10_000,
) -> tuple[float, int]:
    n = rank_mat.shape[0]
    obs_sum = int(np.sum(np.diag(rank_mat)))
    rng = np.random.default_rng(seed)
    row_idx = np.arange(n)[None, :]
    base = np.arange(n, dtype=np.int64)
    n_ge = 0
    done = 0
    while done < n_perm:
        b = min(batch_size, n_perm - done)
        perms = rng.permuted(np.broadcast_to(base, (b, n)).copy(), axis=1)
        perm_sums = np.sum(rank_mat[row_idx, perms], axis=1)
        n_ge += int(np.count_nonzero(perm_sums <= obs_sum))
        done += b
    return (1 + n_ge) / float(n_perm + 1), n_ge


def _within_family_perm_stats(
    rank_mat: np.ndarray,
    proteins: Sequence[str],
    *,
    n_perm: int = N_PERM,
    seed: int = 0,
) -> dict[str, Any]:
    """Descriptive within-family shuffle (both exact enumeration and 99,999 MC)."""
    n = len(proteins)
    obs_sum = int(np.sum(np.diag(rank_mat)))
    fam_groups: dict[str, list[int]] = {}
    for i, p in enumerate(proteins):
        fam_groups.setdefault(PROTEIN_TO_FAMILY.get(p, p), []).append(i)
    nontrivial = [idxs for idxs in fam_groups.values() if len(idxs) > 1]
    total_exact = 1
    for idxs in nontrivial:
        total_exact *= math.factorial(len(idxs))

    exact_p: float | None = None
    exact_n_le: int | None = None
    if total_exact <= 100_000:
        # Exact enumeration over Cartesian product of within-family permutations.
        singleton_sum = sum(
            int(rank_mat[i, i]) for idxs in fam_groups.values() if len(idxs) == 1 for i in idxs
        )
        group_sums_list: list[np.ndarray] = []
        for idxs in nontrivial:
            gs = [sum(int(rank_mat[a, b]) for a, b in zip(idxs, perm)) for perm in itertools.permutations(idxs)]
            group_sums_list.append(np.asarray(gs, dtype=np.int64))
        if not group_sums_list:
            exact_n_le = 1
            exact_p = 1.0
        else:
            dist = np.array([singleton_sum], dtype=np.int64)
            for gs in group_sums_list:
                dist = (dist[:, None] + gs[None, :]).ravel()
            exact_n_le = int(np.count_nonzero(dist <= obs_sum))
            exact_p = exact_n_le / float(total_exact)

    # Also compute MC within-family shuffle (99,999) for consistency.
    rng = np.random.default_rng(seed)
    n_ge_mc = 0
    if not nontrivial:
        n_ge_mc = n_perm
        mc_p = 1.0
    else:
        batch_size = 10_000
        done = 0
        row_idx = np.arange(n)[None, :]
        base = np.arange(n, dtype=np.int64)
        while done < n_perm:
            b = min(batch_size, n_perm - done)
            perms = np.broadcast_to(base, (b, n)).copy()
            for idxs in nontrivial:
                arr_idx = np.asarray(idxs, dtype=np.int64)
                perms[:, arr_idx] = rng.permuted(np.broadcast_to(arr_idx, (b, len(idxs))).copy(), axis=1)
            perm_sums = np.sum(rank_mat[row_idx, perms], axis=1)
            n_ge_mc += int(np.count_nonzero(perm_sums <= obs_sum))
            done += b
        mc_p = (1 + n_ge_mc) / float(n_perm + 1)

    return {
        "n_families_total": len(fam_groups),
        "n_nontrivial_families": len(nontrivial),
        "families": {fam: [proteins[i] for i in idxs] for fam, idxs in sorted(fam_groups.items()) if len(idxs) > 1},
        "total_exact_permutations": int(total_exact),
        "exact_p": exact_p,
        "exact_n_as_good_or_better": exact_n_le,
        "mc_n_perm": int(n_perm),
        "mc_p": float(mc_p),
        "mc_n_as_good_or_better": int(n_ge_mc),
    }


def _extract_confusions(
    mat_scores: np.ndarray,
    rank_mat: np.ndarray,
    proteins: Sequence[str],
) -> list[dict[str, Any]]:
    confusions: list[dict[str, Any]] = []
    n = len(proteins)
    for i in range(n):
        r_own = int(rank_mat[i, i])
        if r_own <= 1:
            continue
        own_score = float(mat_scores[i, i])
        own_fam = PROTEIN_TO_FAMILY.get(proteins[i], proteins[i])
        above = [
            {
                "target": proteins[j],
                "score": float(mat_scores[i, j]),
                "family": PROTEIN_TO_FAMILY.get(proteins[j], proteins[j]),
                "same_family": PROTEIN_TO_FAMILY.get(proteins[j], proteins[j]) == own_fam,
                "tied": abs(float(mat_scores[i, j]) - own_score) <= TIE_TOL,
            }
            for j in range(n)
            if j != i and mat_scores[i, j] >= own_score - TIE_TOL
        ]
        above.sort(key=lambda d: (-d["score"], d["target"]))
        confusions.append({
            "source": proteins[i],
            "family": own_fam,
            "own_rank": r_own,
            "own_score": own_score,
            "n_above_or_tied": len(above),
            "higher_or_tied_targets": above,
        })
    return confusions


def score_transfer_matrix(
    src_vecs: np.ndarray,
    tgt_vecs: np.ndarray,
    proteins: Sequence[str],
    *,
    n_perm: int = N_PERM,
    seed: int = 0,
    include_extras: bool = True,
) -> dict[str, Any]:
    """Score an n x n source-vs-target matrix with double centring and label shuffles."""
    n = len(proteins)
    raw_mat = cosine_matrix(src_vecs, tgt_vecs)
    cen_mat = double_center(raw_mat)
    r_cen = row_rank_matrix(cen_mat)
    diag_ranks = np.diag(r_cen).astype(np.int64)
    mean_rank = float(np.mean(diag_ranks))
    top1 = int(np.sum(diag_ranks == 1))
    top3 = int(np.sum(diag_ranks <= 3))

    p_cen, n_ge_cen = _perm_pvalue_from_ranks(r_cen, n_perm=n_perm, seed=seed)
    if n < MIN_PROTEINS:
        verdict = "Inconclusive"
    elif p_cen <= 0.01 and 2 * top3 >= n:
        verdict = "Pass"
    else:
        verdict = "Fail"

    out: dict[str, Any] = {
        "n_proteins": n,
        "proteins": list(proteins),
        "verdict": verdict,
        "mean_rank": mean_rank,
        "top1_count": top1,
        "top3_count": top3,
        "p_value": float(p_cen),
        "n_perm": int(n_perm),
        "n_as_good_or_better": int(n_ge_cen),
        "ranks": diag_ranks.tolist(),
    }
    if include_extras:
        r_raw = row_rank_matrix(raw_mat)
        diag_raw = np.diag(r_raw).astype(np.int64)
        p_raw, n_ge_raw = _perm_pvalue_from_ranks(r_raw, n_perm=n_perm, seed=seed + 1)
        out["uncentered"] = {
            "mean_rank": float(np.mean(diag_raw)),
            "top1_count": int(np.sum(diag_raw == 1)),
            "top3_count": int(np.sum(diag_raw <= 3)),
            "p_value": float(p_raw),
            "n_as_good_or_better": int(n_ge_raw),
            "ranks": diag_raw.tolist(),
        }
        out["matrix_uncentered"] = raw_mat.tolist()
        out["matrix_centered"] = cen_mat.tolist()
        out["confusions"] = _extract_confusions(cen_mat, r_cen, proteins)
        out["within_family_shuffle"] = _within_family_perm_stats(r_cen, proteins, n_perm=n_perm, seed=seed + 2)
    return out


def paired_sign_flip_test(
    ranks_damask: Sequence[int],
    ranks_comp: Sequence[int],
    *,
    n_flips: int = N_FLIPS,
    seed: int = 0,
    batch_size: int = 10_000,
) -> dict[str, Any]:
    """Two-sided paired sign-flip test on (rank_damask - rank_comp) over proteins."""
    d = np.asarray(ranks_damask, dtype=np.float64) - np.asarray(ranks_comp, dtype=np.float64)
    n = d.size
    mean_diff = float(np.mean(d))
    obs_abs_sum = abs(float(np.sum(d)))
    rng = np.random.default_rng(seed)
    n_ge = 0
    done = 0
    while done < n_flips:
        b = min(batch_size, n_flips - done)
        signs = np.where(rng.integers(0, 2, size=(b, n), dtype=np.int8) == 0, -1.0, 1.0)
        flip_abs_sums = np.abs(signs @ d)
        n_ge += int(np.count_nonzero(flip_abs_sums >= obs_abs_sum - TIE_TOL))
        done += b
    p_val = (1 + n_ge) / float(n_flips + 1)
    return {
        "n_proteins": int(n),
        "mean_rank_diff_damask_minus_comp": mean_diff,
        "median_rank_diff": float(np.median(d)),
        "per_protein_diff": d.astype(int).tolist(),
        "n_damask_better": int(np.sum(d < 0)),
        "n_tied": int(np.sum(d == 0)),
        "n_comp_better": int(np.sum(d > 0)),
        "p_value_two_sided": float(p_val),
        "n_flips": int(n_flips),
        "n_as_extreme_or_more": int(n_ge),
        "damask_better_p_le_005": bool(mean_diff < 0.0 and p_val <= 0.05),
    }


def score_full_transfer(
    proteins: Sequence[str],
    src_m4: np.ndarray,
    tgt_m4: np.ndarray,
    src_m3: np.ndarray | None,
    tgt_m3: np.ndarray | None,
    src_comps_m4: dict[str, np.ndarray],
    tgt_comps_m4: dict[str, np.ndarray],
    *,
    n_perm: int = N_PERM,
    n_flips: int = N_FLIPS,
) -> dict[str, Any]:
    """Score primary M4 Damask, secondary M3 Damask, and all 4 M4 comparators."""
    if len(proteins) < MIN_PROTEINS:
        return {
            "n_proteins": len(proteins),
            "proteins": list(proteins),
            "verdict": "Inconclusive",
            "reason": f"fewer_than_{MIN_PROTEINS}_proteins",
        }
    primary = score_transfer_matrix(
        src_m4, tgt_m4, proteins,
        n_perm=n_perm, seed=derive_seed("perm_m4"), include_extras=True,
    )
    secondary_m3 = None
    if src_m3 is not None and tgt_m3 is not None:
        secondary_m3 = score_transfer_matrix(
            src_m3, tgt_m3, proteins,
            n_perm=n_perm, seed=derive_seed("perm_m3"), include_extras=True,
        )
    comparators: dict[str, Any] = {}
    for cname in COMPARATOR_NAMES:
        cs = score_transfer_matrix(
            src_comps_m4[cname], tgt_comps_m4[cname], proteins,
            n_perm=n_perm, seed=derive_seed("perm_comp", cname), include_extras=True,
        )
        cs["paired_vs_damask"] = paired_sign_flip_test(
            primary["ranks"], cs["ranks"],
            n_flips=n_flips, seed=derive_seed("flip_comp", cname),
        )
        comparators[cname] = cs

    return {
        "n_proteins": len(proteins),
        "proteins": list(proteins),
        "verdict": primary["verdict"],
        "primary_m4": primary,
        "secondary_m3": secondary_m3,
        "comparators_m4": comparators,
        "claim_gates": {
            "top_order_transfers": bool(comparators["lower_order_only"]["paired_vs_damask"]["damask_better_p_le_005"]),
            "damask_beats": {
                cname: bool(comparators[cname]["paired_vs_damask"]["damask_better_p_le_005"])
                for cname in COMPARATOR_NAMES
            },
        },
    }


# ---------------------------------------------------------------------------
# Synthetic rehearsal generator & §6 checks (Job 1)
# ---------------------------------------------------------------------------
def _make_planted_protein_data(
    protein: str,
    motif_src: np.ndarray,
    motif_tgt: np.ndarray,
    *,
    seed: int,
    n_fg_reads: int = 8000,
    n_bg_reads: int = 8000,
    n_peaks: int = 600,
    bg_per_peak: int = 5,
    peak_gc: float = 0.50,
    read_len: int = 20,
    peak_copies: int = 4,
    read_copies: int = 1,
) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    """Generate synthetic SELEX (20 bp) and ChIP-like (201 bp) sequences with differing GC."""
    rng = np.random.default_rng(seed)
    p_read = np.array([0.25, 0.25, 0.25, 0.25])
    p_peak = np.array([(1.0 - peak_gc) / 2.0, peak_gc / 2.0, peak_gc / 2.0, (1.0 - peak_gc) / 2.0])

    def _plant(seqs: list[np.ndarray], motif: np.ndarray, copies: int) -> None:
        ml = motif.size
        rc_m = _RC_CODE[motif][::-1]
        for s in seqs:
            for _ in range(copies):
                pos = int(rng.integers(0, s.size - ml + 1))
                m_use = motif if rng.integers(0, 2) == 0 else rc_m
                s[pos : pos + ml] = m_use

    bg_reads = [rng.choice(4, size=read_len, p=p_read).astype(np.uint8) for _ in range(n_bg_reads)]
    fg_reads = [rng.choice(4, size=read_len, p=p_read).astype(np.uint8) for _ in range(n_fg_reads)]
    _plant(fg_reads, motif_src, read_copies)
    fg_reads = dedupe_seqs(fg_reads)
    bg_reads = dedupe_seqs(bg_reads)

    bg_seqs = [rng.choice(4, size=REGION_LEN, p=p_peak).astype(np.uint8) for _ in range(n_peaks * bg_per_peak)]
    peak_seqs = [rng.choice(4, size=REGION_LEN, p=p_peak).astype(np.uint8) for _ in range(n_peaks)]
    _plant(peak_seqs, motif_tgt, peak_copies)
    return fg_reads, bg_reads, peak_seqs, bg_seqs


def _distinct_6mers(n: int, seed: int) -> list[np.ndarray]:
    """Generate n distinct non-RC-equivalent 6-mers."""
    rng = np.random.default_rng(seed)
    seen: set[bytes] = set()
    out: list[np.ndarray] = []
    while len(out) < n:
        w = rng.integers(0, 4, size=6, dtype=np.uint8)
        rc = _RC_CODE[w][::-1]
        key = min(w.tobytes(), rc.tobytes())
        if key in seen:
            continue
        # Avoid trivial homopolymers.
        if len(set(w.tolist())) < 3:
            continue
        seen.add(key)
        out.append(w)
    return out


def _rehearse_one_protein(args: tuple[Any, ...]) -> tuple[str, np.ndarray | None, np.ndarray | None, np.ndarray | None, np.ndarray | None, dict[str, np.ndarray] | None, dict[str, np.ndarray] | None, dict[str, Any], dict[str, Any]]:
    protein, ms, mt, seed, peak_gc, n_boot, n_fg_r, n_bg_r, n_pk = args
    fg, bg, peaks, bg_reg = _make_planted_protein_data(
        protein, ms, mt, seed=seed, peak_gc=peak_gc,
        n_fg_reads=n_fg_r, n_bg_reads=n_bg_r, n_peaks=n_pk,
    )
    ssig, sinfo = build_source_for_protein(protein, fg, bg, n_omnibus_boot=n_boot)
    if ssig is None:
        return protein, None, None, None, None, None, None, sinfo, {"protein": protein, "skipped": True}
    tsig, tinfo = build_target_for_protein(protein, peaks, bg_reg, n_omnibus_boot=n_boot)
    if tsig is None:
        return protein, None, None, None, None, None, None, sinfo, tinfo
    sm4 = ssig.entries[0].excess_vector
    tm4 = tsig.entries[0].excess_vector
    sm3 = ssig.entries[1].excess_vector if ssig.entries[1].status == "tested" else None
    tm3 = tsig.entries[1].excess_vector if tsig.entries[1].status == "tested" else None
    sc = {k: np.asarray(v, dtype=np.float64) for k, v in sinfo["comparators_m4"].items()}
    tc = {k: np.asarray(v, dtype=np.float64) for k, v in tinfo["comparators_m4"].items()}
    return protein, sm4, tm4, sm3, tm3, sc, tc, sinfo, tinfo


def _rehearse_null_run(args: tuple[Any, ...]) -> dict[str, Any]:
    run_idx, n_boot = args
    warnings.simplefilter("ignore", UserWarning)
    motifs_s = _distinct_6mers(len(PROTEINS), seed=710_000 + 2 * run_idx)
    motifs_t = _distinct_6mers(len(PROTEINS), seed=710_000 + 2 * run_idx + 1)
    # Ensure no target motif equals its own source motif.
    for i in range(len(PROTEINS)):
        if np.array_equal(motifs_s[i], motifs_t[i]):
            motifs_t[i] = motifs_t[(i + 1) % len(PROTEINS)]
    kept: list[str] = []
    sm4s, tm4s = [], []
    sc_map: dict[str, list[np.ndarray]] = {k: [] for k in COMPARATOR_NAMES}
    tc_map: dict[str, list[np.ndarray]] = {k: [] for k in COMPARATOR_NAMES}
    rng_gc = np.random.default_rng(720_000 + run_idx)
    gcs = rng_gc.uniform(0.32, 0.68, size=len(PROTEINS))
    for i, p in enumerate(PROTEINS):
        _, sm4, tm4, _, _, sc, tc, sinfo, tinfo = _rehearse_one_protein(
            (p, motifs_s[i], motifs_t[i], 730_000 + run_idx * 100 + i, float(gcs[i]), n_boot, 8000, 8000, 600)
        )
        if sm4 is not None and tm4 is not None and sc is not None and tc is not None:
            kept.append(p)
            sm4s.append(sm4)
            tm4s.append(tm4)
            for k in COMPARATOR_NAMES:
                sc_map[k].append(sc[k])
                tc_map[k].append(tc[k])
    if len(kept) < MIN_PROTEINS:
        return {"run": run_idx, "n_kept": len(kept), "verdict": "Inconclusive", "p_value": None, "top3": None, "mean_rank": None}
    res = score_transfer_matrix(
        np.vstack(sm4s), np.vstack(tm4s), kept,
        n_perm=N_PERM, seed=740_000 + run_idx, include_extras=False,
    )
    return {
        "run": run_idx,
        "n_kept": len(kept),
        "verdict": res["verdict"],
        "p_value": res["p_value"],
        "top3_count": res["top3_count"],
        "top1_count": res["top1_count"],
        "mean_rank": res["mean_rank"],
    }


def _rehearse_scoring_null_batch(args: tuple[Any, ...]) -> tuple[int, int]:
    """Run scoring-step-alone null tables with added column effect."""
    n, start_idx, count, n_perm = args
    n_p01 = 0
    for j in range(count):
        rng = np.random.default_rng(800_000 + n * 10_000 + start_idx + j)
        col_eff = rng.normal(0.0, 2.0, size=(1, n))
        mat = rng.normal(0.0, 1.0, size=(n, n)) + col_eff
        cen = double_center(mat)
        rm = row_rank_matrix(cen)
        p, _ = _perm_pvalue_from_ranks(rm, n_perm=n_perm, seed=900_000 + n * 10_000 + start_idx + j)
        if p <= 0.01:
            n_p01 += 1
    return n_p01, count


def _check_22_protein_existence_only() -> dict[str, Any]:
    """Check existence by name/symlink ONLY. NEVER opens any file of the 22 proteins."""
    rows = []
    all_ok = True
    for p in PROTEINS:
        s_dirs = sorted(d for d in SELEX_ROOT.glob(f"{p}_*") if d.is_dir())
        valid_s = [d.name for d in s_dirs if (d / "fg.fa").exists() and (d / "bg.fa").exists()]
        broken_s = [d.name for d in s_dirs if d.name not in valid_s]
        beds = [b.name for b in sorted(CHIP_DOWNLOADS.glob(f"{p}_*.bed.gz"))]
        ok = len(valid_s) >= 1 and len(beds) == 1
        if not ok:
            all_ok = False
        rows.append({
            "protein": p,
            "n_valid_selex_sets": len(valid_s),
            "valid_selex_sets": valid_s,
            "broken_selex_sets": broken_s,
            "chip_bed_files": beds,
            "ok": ok,
        })
    return {"all_22_ok": all_ok, "hg38_exists": HG38_FASTA_GZ.exists(), "rows": rows}


def _rehearse_real_readers() -> dict[str, Any]:
    """Test real-file readers on CTCF peaks + hg38 (6 chrs) and MAX reads (NOT in the 22)."""
    out: dict[str, Any] = {}
    # 1) CTCF + hg38.fa.gz (6 allowed chromosomes only)
    t0 = time.perf_counter()
    genome = load_allowed_genome(HG38_FASTA_GZ)
    t_genome = time.perf_counter() - t0
    t0 = time.perf_counter()
    full_iv, cands = read_narrowpeak_allowed(CTCF_BED_GZ)
    t_bed = time.perf_counter() - t0
    t0 = time.perf_counter()
    peaks, peak_seqs, pk_stats = select_peak_regions(cands, genome, max_peaks=MAX_PEAKS)
    t_peaks = time.perf_counter() - t0
    t0 = time.perf_counter()
    bg_pool = build_bg_pool(genome, full_iv)
    t_pool = time.perf_counter() - t0
    t0 = time.perf_counter()
    bg_rows, bg_seqs, bg_stats = sample_matched_background(peaks, bg_pool, genome, seed=derive_seed("ctcf_bg"))
    t_sample = time.perf_counter() - t0

    # Time CTCF target vector with n_omnibus_boot=999 (default) and n_omnibus_boot=99
    t0 = time.perf_counter()
    ctcf_sig_999, ctcf_info_999 = build_target_for_protein("CTCF", peak_seqs, bg_seqs, n_omnibus_boot=999)
    t_sig_999 = time.perf_counter() - t0
    t0 = time.perf_counter()
    _, ctcf_info_99 = build_target_for_protein("CTCF", peak_seqs, bg_seqs, n_omnibus_boot=99)
    t_sig_99 = time.perf_counter() - t0

    # Quantify 201-bp summit-at-100 window cut vs unwindowed 201-bp short_script.
    cos_raw_vs_short_201 = None
    if ctcf_sig_999 is not None and ctcf_info_999.get("comparators_m4"):
        raw_w = ctcf_sig_999.entries[0].raw_vector
        ss_201 = np.asarray(ctcf_info_999["comparators_m4"]["short_script"], dtype=np.float64)
        cos_raw_vs_short_201 = float(cosine_matrix(raw_w[None, :], ss_201[None, :])[0, 0])

    # Check peak GC distribution and fallback rate.
    out["ctcf"] = {
        "allowed_chroms_loaded": sorted(genome.keys()),
        "chrom_lengths": {c: int(genome[c].size) for c in ALLOWED_CHROMS if c in genome},
        "peak_stats": pk_stats,
        "bg_pool_n_bins": len(bg_pool),
        "bg_pool_total_windows": int(sum(v[0].size for v in bg_pool.values())),
        "bg_stats": bg_stats,
        "target_m4_status": ctcf_info_999.get("target_m4_status"),
        "target_m3_status": ctcf_info_999.get("target_m3_status"),
        "target_m4_min_obs_cell": ctcf_info_999.get("target_m4_min_obs_cell"),
        "calibration_label": ctcf_info_999.get("calibration_label"),
        "scope_reasons": ctcf_info_999.get("scope_reasons"),
        "short_sequence_used_whole": ctcf_info_999.get("short_sequence_used_whole"),
        "n_short_sequences": ctcf_info_999.get("n_short_sequences"),
        "cos_windowed_raw_vs_unwindowed_short_script_201": cos_raw_vs_short_201,
        "timings_s": {
            "load_hg38_6chrs": round(t_genome, 2),
            "read_ctcf_bed": round(t_bed, 2),
            "select_top5000_peaks": round(t_peaks, 2),
            "build_bg_pool": round(t_pool, 2),
            "sample_5x_matched_bg": round(t_sample, 2),
            "build_target_boot999": round(t_sig_999, 2),
            "build_target_boot99": round(t_sig_99, 2),
        },
    }

    # 2) MAX reads (uncapped after exact dedup)
    t0 = time.perf_counter()
    fg_m, bg_m, read_stats = load_selex_reads(MAX_FG_FQ, MAX_BG_FQ)
    t_read = time.perf_counter() - t0
    t0 = time.perf_counter()
    max_sig_999, max_info_999 = build_source_for_protein("MAX", fg_m, bg_m, n_omnibus_boot=999)
    t_msig_999 = time.perf_counter() - t0
    out["max_reads"] = {
        "read_stats": read_stats,
        "repro_cos": max_info_999.get("repro_cos"),
        "repro_lower": max_info_999.get("repro_lower"),
        "eligible": max_info_999.get("eligible"),
        "source_m4_status": max_info_999.get("source_m4_status"),
        "source_m3_status": max_info_999.get("source_m3_status"),
        "source_m4_min_obs_cell": max_info_999.get("source_m4_min_obs_cell"),
        "calibration_label": max_info_999.get("calibration_label"),
        "scope_reasons": max_info_999.get("scope_reasons"),
        "short_sequence_used_whole": max_info_999.get("short_sequence_used_whole"),
        "timings_s": {
            "read_and_dedup": round(t_read, 2),
            "build_source_full_plus_halves_boot999": round(t_msig_999, 2),
        },
    }
    return out


def _rehearse_edge_cases() -> dict[str, Any]:
    import tempfile

    checks: dict[str, Any] = {}
    with tempfile.TemporaryDirectory() as td:
        tp = Path(td)
        # 1) Peak file with entries on other chromosomes
        g_ascii = {c: np.full(1000, ord("A"), dtype=np.uint8) for c in ALLOWED_CHROMS}
        bed_p = tp / "mixed.bed"
        bed_p.write_text(
            "chr2\t100\t300\t.\t1000\t.\t99.0\t.\t.\t100\n"
            "chr6\t100\t300\t.\t1000\t.\t99.0\t.\t.\t100\n"
            "chrX\t100\t300\t.\t1000\t.\t99.0\t.\t.\t100\n"
            "chr22\t200\t400\t.\t1000\t.\t10.0\t.\t.\t100\n",
            encoding="utf-8",
        )
        full_iv, cands = read_narrowpeak_allowed(bed_p)
        pks, _, _ = select_peak_regions(cands, g_ascii)
        checks["chr_filter"] = {
            "passed": len(cands) == 1 and cands[0][0] == "chr22" and all(k in ALLOWED_CHROM_SET for k in full_iv) and sum(len(v) for v in full_iv.values()) == 1 and len(pks) == 1,
            "n_candidates": len(cands),
            "chroms_seen": [c[0] for c in cands],
        }

        # 2) Broken symlink skipped + valid set selected
        sroot = tp / "selex"
        sroot.mkdir()
        d_broken = sroot / "FOO_20N_A"
        d_broken.mkdir()
        (d_broken / "fg.fa").symlink_to(tp / "does_not_exist.fa")
        (d_broken / "bg.fa").write_text(">r0\n" + "A" * 20 + "\n", encoding="utf-8")
        d_good = sroot / "FOO_20N_B"
        d_good.mkdir()
        (d_good / "fg.fa").write_text(">r0\n" + "ACGT" * 5 + "\n>r1\n" + "TGCA" * 5 + "\n", encoding="utf-8")
        (d_good / "bg.fa").write_text(">r0\n" + "ACGT" * 5 + "\n", encoding="utf-8")
        (d_good / "truth.json").write_text(json.dumps({"dataset": "FOO_20N_B", "tf": "FOO"}), encoding="utf-8")
        sel_ok = select_selex_set("FOO", sroot)
        checks["broken_link_skipped"] = {
            "passed": sel_ok["selected"] == "FOO_20N_B" and sel_ok["drop_reason"] is None and sel_ok["skipped_broken"] == ["FOO_20N_A"],
            "result": sel_ok,
        }

        # 3) truth.json mismatch drops protein
        d_bad = sroot / "BAR_20N_A"
        d_bad.mkdir()
        (d_bad / "fg.fa").write_text(">r0\n" + "ACGT" * 5 + "\n", encoding="utf-8")
        (d_bad / "bg.fa").write_text(">r0\n" + "ACGT" * 5 + "\n", encoding="utf-8")
        (d_bad / "truth.json").write_text(json.dumps({"dataset": "BAR_20N_A", "tf": "WRONG"}), encoding="utf-8")
        sel_bad = select_selex_set("BAR", sroot)
        checks["truth_mismatch_drops"] = {
            "passed": sel_bad["drop_reason"] == "truth_json_mismatch",
            "result": sel_bad,
        }

    # 4) Tied ranks count against diagonal (including post-double-centering ties)
    tie_mat = np.ones((4, 4), dtype=np.float64) * 0.5
    tie_r = row_rank_matrix(double_center(tie_mat))
    checks["tied_ranks_against"] = {
        "passed": bool(np.all(np.diag(tie_r) == 4)),
        "diag_ranks": np.diag(tie_r).tolist(),
    }

    # 5) Too few peaks (< 300) dropped pre-score
    tiny_seqs = [np.zeros(REGION_LEN, dtype=np.uint8) for _ in range(299)]
    t_sig, t_info = build_target_for_protein("TINY", tiny_seqs, tiny_seqs)
    checks["too_few_peaks_dropped"] = {
        "passed": t_sig is None and t_info["drop_reason"] == "fewer_than_300_peaks",
        "result": t_info,
    }

    return checks


def run_rehearsal(workers: int = 16) -> int:
    t_all = time.perf_counter()
    print("Rehearsal 1/7: Checking 22-protein filenames/existence only (NO file reads)...", flush=True)
    exist_check = _check_22_protein_existence_only()

    print("Rehearsal 2/7: Edge cases (chr filter, broken link, truth mismatch, ties, <300 peaks)...", flush=True)
    edge_checks = _rehearse_edge_cases()

    print("Rehearsal 3/7: Planted match (22 made-up proteins, 6-mers, 20 bp reads, 201 bp regions, varying GC)...", flush=True)
    t0 = time.perf_counter()
    motifs_p = _distinct_6mers(len(PROTEINS), seed=700_001)
    gcs_p = np.linspace(0.32, 0.68, len(PROTEINS))
    plant_args = [
        (p, motifs_p[i], motifs_p[i], 701_000 + i, float(gcs_p[i]), DEFAULT_OMNIBUS_BOOT, 8000, 8000, 600)
        for i, p in enumerate(PROTEINS)
    ]
    with ProcessPoolExecutor(workers) as ex:
        plant_out = list(ex.map(_rehearse_one_protein, plant_args))
    kept_p = [x for x in plant_out if x[1] is not None and x[2] is not None]
    p_names = [x[0] for x in kept_p]
    p_sm4 = np.vstack([x[1] for x in kept_p])
    p_tm4 = np.vstack([x[2] for x in kept_p])
    p_sm3 = np.vstack([x[3] for x in kept_p]) if all(x[3] is not None for x in kept_p) else None
    p_tm3 = np.vstack([x[4] for x in kept_p]) if all(x[4] is not None for x in kept_p) else None
    p_sc = {k: np.vstack([x[5][k] for x in kept_p]) for k in COMPARATOR_NAMES}
    p_tc = {k: np.vstack([x[6][k] for x in kept_p]) for k in COMPARATOR_NAMES}
    planted_score = score_full_transfer(p_names, p_sm4, p_tm4, p_sm3, p_tm3, p_sc, p_tc)
    t_planted = time.perf_counter() - t0
    print(f"  Planted: n={len(p_names)}, verdict={planted_score['verdict']}, "
          f"mean_rank={planted_score['primary_m4']['mean_rank']:.2f}, "
          f"top3={planted_score['primary_m4']['top3_count']}/{len(p_names)}, "
          f"p={planted_score['primary_m4']['p_value']:.5g} ({t_planted:.1f}s)", flush=True)

    # 4) Drop-outs: 11 left (Inconclusive) and 12 left (normal verdict)
    print("Rehearsal 4/7: Drop-outs (n=11 Inconclusive, n=12 normal verdict)...", flush=True)
    drop_11 = score_full_transfer(
        p_names[:11], p_sm4[:11], p_tm4[:11], None, None,
        {k: v[:11] for k, v in p_sc.items()}, {k: v[:11] for k, v in p_tc.items()},
    )
    drop_12 = score_full_transfer(
        p_names[:12], p_sm4[:12], p_tm4[:12], None, None,
        {k: v[:12] for k, v in p_sc.items()}, {k: v[:12] for k, v in p_tc.items()},
    )
    drop_ok = drop_11["verdict"] == "Inconclusive" and drop_12["verdict"] in ("Pass", "Fail")

    # 5) No match: 20 full 22-protein runs (target motifs unrelated to source motifs)
    print("Rehearsal 5/7: No match (20 full 22-protein runs)...", flush=True)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(workers) as ex:
        null_runs = list(ex.map(_rehearse_null_run, [(i, 99) for i in range(20)]))
    n_null_pass = sum(1 for r in null_runs if r["verdict"] == "Pass")
    n_null_incon = sum(1 for r in null_runs if r["verdict"] == "Inconclusive")
    t_null = time.perf_counter() - t0
    print(f"  No match: {n_null_pass}/20 Pass, {n_null_incon}/20 Inconclusive ({t_null:.1f}s)", flush=True)

    # 6) Scoring step alone: 2,000 random tables with added column effect, n=12 and n=22
    print("Rehearsal 6/7: Scoring step alone (2,000 tables x 99,999 perms for n=12 and n=22)...", flush=True)
    t0 = time.perf_counter()
    scoring_null: dict[str, Any] = {}
    for n_sz in (12, 22):
        chunk = 100
        tasks = [(n_sz, s, min(chunk, 2000 - s), N_PERM) for s in range(0, 2000, chunk)]
        with ProcessPoolExecutor(workers) as ex:
            parts = list(ex.map(_rehearse_scoring_null_batch, tasks))
        k_hit = sum(a for a, _ in parts)
        n_tot = sum(b for _, b in parts)
        rate = k_hit / float(n_tot)
        scoring_null[f"n_{n_sz}"] = {
            "n_tables": n_tot,
            "n_p_le_001": k_hit,
            "rate": rate,
            "limit": 0.016,
            "passed": rate <= 0.016,
        }
        print(f"  Scoring null n={n_sz}: {k_hit}/{n_tot} ({100.0 * rate:.2f}%) <= 1.60% -> {rate <= 0.016}", flush=True)
    t_scoring = time.perf_counter() - t0

    # 7) Real-file readers: CTCF peaks + hg38 (6 chrs only) and MAX reads
    print("Rehearsal 7/7: Real-file readers (CTCF + hg38 6 chrs, MAX reads — NOT in the 22)...", flush=True)
    real_readers = _rehearse_real_readers()
    print(f"  CTCF timings: {real_readers['ctcf']['timings_s']}", flush=True)
    print(f"  MAX timings:  {real_readers['max_reads']['timings_s']}", flush=True)

    # Compact planted summary (full matrices stay in JSON).
    planted_compact = {
        "n_kept": len(p_names),
        "verdict": planted_score["verdict"],
        "primary_m4": {
            k: v for k, v in planted_score["primary_m4"].items()
            if k not in ("matrix_uncentered", "matrix_centered", "confusions")
        },
        "secondary_m3": None if planted_score["secondary_m3"] is None else {
            k: v for k, v in planted_score["secondary_m3"].items()
            if k not in ("matrix_uncentered", "matrix_centered", "confusions")
        },
        "comparators_m4": {
            cname: {
                k: v for k, v in cobj.items()
                if k not in ("matrix_uncentered", "matrix_centered", "confusions")
            }
            for cname, cobj in planted_score["comparators_m4"].items()
        },
        "claim_gates": planted_score["claim_gates"],
    }

    checks_passed = bool(
        planted_score["verdict"] == "Pass"
        and n_null_pass <= 1
        and n_null_incon == 0
        and scoring_null["n_12"]["passed"]
        and scoring_null["n_22"]["passed"]
        and drop_ok
        and all(v["passed"] for v in edge_checks.values())
        and exist_check["all_22_ok"]
        and exist_check["hg38_exists"]
    )

    report = {
        "mode": "rehearse",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "git_commit": _git("rev-parse", "HEAD"),
        "git_dirty": bool(_git("status", "--porcelain")),
        "src_diff_v1_0_0_lines": len(_git("diff", EXPECTED_TAG, "--", "src/").splitlines()),
        "damask_version": damask.__version__,
        "damask_file": str(Path(damask.__file__).resolve()),
        "python_executable": sys.executable,
        "python_prefix": str(Path(sys.prefix).resolve()),
        "kernel_sha256": kernel_sha256(),
        "seed_base": SEED_BASE,
        "all_checks_passed": checks_passed,
        "elapsed_total_s": round(time.perf_counter() - t_all, 2),
        "timings_s": {
            "planted_22": round(t_planted, 2),
            "no_match_20x22": round(t_null, 2),
            "scoring_null_2x2000": round(t_scoring, 2),
        },
        "file_existence_only_22": exist_check,
        "edge_checks": edge_checks,
        "planted_match": planted_compact,
        "drop_outs": {
            "n_11": {"verdict": drop_11["verdict"], "n_proteins": drop_11["n_proteins"]},
            "n_12": {
                "verdict": drop_12["verdict"],
                "n_proteins": drop_12["n_proteins"],
                "p_value": drop_12["primary_m4"]["p_value"],
                "top3_count": drop_12["primary_m4"]["top3_count"],
                "mean_rank": drop_12["primary_m4"]["mean_rank"],
            },
            "passed": drop_ok,
        },
        "no_match_20_runs": {
            "n_runs": len(null_runs),
            "n_pass": n_null_pass,
            "n_inconclusive": n_null_incon,
            "limit_max_pass": 1,
            "passed": n_null_pass <= 1 and n_null_incon == 0,
            "runs": null_runs,
        },
        "scoring_step_null": scoring_null,
        "real_file_readers": real_readers,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    REHEARSAL_RESULT.write_text(
        json.dumps(signature._sanitize_json(report), indent=2, allow_nan=False),
        encoding="utf-8",
    )
    print(f"REHEARSAL {'PASS' if checks_passed else 'FAIL'} -> {REHEARSAL_RESULT} ({report['elapsed_total_s']:.1f}s)", flush=True)
    return 0 if checks_passed else 1


# ---------------------------------------------------------------------------
# Job 2 entry points (guarded; NEVER executed during Job 1)
# ---------------------------------------------------------------------------
def _source_worker_job2(protein: str) -> tuple[str, dict[str, Any]]:
    sel = select_selex_set(protein, SELEX_ROOT)
    if sel["drop_reason"] is not None:
        return protein, {**sel, "eligible": False}
    sel_dir = Path(sel["selected_path"])
    fg, bg, rstats = load_selex_reads(sel_dir / "fg.fa", sel_dir / "bg.fa")
    sig, info = build_source_for_protein(protein, fg, bg, n_omnibus_boot=DEFAULT_OMNIBUS_BOOT)
    info = {**sel, **info}
    info["read_stats"] = rstats
    info["fg_sha256"] = file_sha256(sel_dir / "fg.fa")
    info["bg_sha256"] = file_sha256(sel_dir / "bg.fa")
    if sig is not None:
        sig_path = SOURCES_DIR / f"{protein}.sig.json"
        signature.save_signature(sig, sig_path)
        info["signature_file"] = str(sig_path.relative_to(ROOT))
        info["signature_file_sha256"] = file_sha256(sig_path)
    return protein, info


def run_sources_job2(*, confirm: bool, workers: int) -> int:
    refusals = check_single_shot_guards(SOURCES_MANIFEST, confirm=confirm)
    if refusals:
        print(f"REFUSED (--mode sources): {refusals}", file=sys.stderr)
        return 2
    SOURCES_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(workers) as ex:
        results = dict(ex.map(_source_worker_job2, PROTEINS))
    kept = [p for p in PROTEINS if results[p].get("eligible")]
    dropped = [p for p in PROTEINS if not results[p].get("eligible")]
    manifest = {
        "stage": "sources",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "git_commit": _git("rev-parse", "HEAD"),
        "git_dirty": bool(_git("status", "--porcelain")),
        "python_executable": sys.executable,
        "python_prefix": str(Path(sys.prefix).resolve()),
        "kernel_sha256": kernel_sha256(),
        "damask_version": damask.__version__,
        "seed_base": SEED_BASE,
        "n_kept": len(kept),
        "n_dropped": len(dropped),
        "kept_proteins": kept,
        "dropped_proteins": dropped,
        "stopped_inconclusive": len(kept) < MIN_PROTEINS,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "proteins": results,
    }
    SOURCES_MANIFEST.write_text(
        json.dumps(signature._sanitize_json(manifest), indent=2, allow_nan=False),
        encoding="utf-8",
    )
    print(f"SOURCES frozen: kept={len(kept)}, dropped={len(dropped)}, stopped_inconclusive={manifest['stopped_inconclusive']}")
    return 0


def _append_transfer22_ledger(
    *,
    timestamp_utc: str,
    git_commit: str,
    git_dirty: bool,
    kernel_hash: str,
    manifest: dict[str, Any],
    target_infos: dict[str, Any],
    kept_sources: Sequence[str],
    n_final_proteins: int,
    verdict: str,
    score_notes: dict[str, Any],
    ledger_path: Path = LEDGER_PATH,
) -> None:
    """Append immutable rows for every source, evaluated target, and score (including drops)."""
    dirty_str = "true" if git_dirty else "false"
    for p in PROTEINS:
        si = manifest["proteins"][p]
        append_ledger_row({
            "run_id": f"transfer22_src_{p}", "timestamp_utc": timestamp_utc, "git_commit": git_commit,
            "git_dirty": dirty_str, "kernel_hash": kernel_hash, "stage": "transfer22_source",
            "branch": "transfer-22", "role": "source",
            "source_id": si.get("selected") or p, "source_sha256": si.get("signature_file_sha256", ""),
            "orders": "3,4", "mask_set": "0,1,2,3;0,1,2", "n_units": si.get("n_units", ""),
            "n_units_eff": si.get("effective_n_units", ""), "max_unit_share": si.get("max_unit_share", ""),
            "repro_indep_lcb95": si.get("repro_lower", ""),
            "outcome_label": "kept" if si.get("eligible") else f"dropped:{si.get('drop_reason')}",
        }, path=ledger_path)
    for p in kept_sources:
        if p not in target_infos:
            continue
        ti = target_infos[p]
        append_ledger_row({
            "run_id": f"transfer22_tgt_{p}", "timestamp_utc": timestamp_utc, "git_commit": git_commit,
            "git_dirty": dirty_str, "kernel_hash": kernel_hash, "stage": "transfer22_target",
            "branch": "transfer-22", "role": "target",
            "target_id": ti.get("bed_file", p), "target_sha256": ti.get("regions_file_sha256", ""),
            "split_scope": ",".join(ALLOWED_CHROMS), "shuffle_window_nt": 100,
            "orders": "3,4", "mask_set": "0,1,2,3;0,1,2", "n_units": ti.get("n_units", ""),
            "n_units_eff": json.dumps({
                "x": ti.get("effective_n_units_x"),
                "y": ti.get("effective_n_units_y"),
            }),
            "outcome_label": "kept" if ti.get("eligible") else f"dropped:{ti.get('drop_reason')}",
        }, path=ledger_path)
    append_ledger_row({
        "run_id": "transfer22_score", "timestamp_utc": timestamp_utc, "git_commit": git_commit,
        "git_dirty": dirty_str, "kernel_hash": kernel_hash, "stage": "transfer22_score",
        "branch": "transfer-22", "role": "score",
        "split_scope": ",".join(ALLOWED_CHROMS), "shuffle_window_nt": 100,
        "orders": "4", "mask_set": "0,1,2,3", "n_units": n_final_proteins,
        "plan_transfer_verdict": verdict,
        "outcome_label": verdict,
        "notes": json.dumps(score_notes),
    }, path=ledger_path)


def run_targets_and_score_job2(*, confirm: bool, workers: int) -> int:
    refusals = check_single_shot_guards(FINAL_RESULT, confirm=confirm)
    if not SOURCES_MANIFEST.exists():
        refusals.append(f"missing_sources_manifest:{SOURCES_MANIFEST}")
    if refusals:
        print(f"REFUSED (--mode targets-and-score): {refusals}", file=sys.stderr)
        return 2
    t0 = time.perf_counter()
    manifest = json.loads(SOURCES_MANIFEST.read_text(encoding="utf-8"))
    kept_sources: list[str] = manifest["kept_proteins"]
    if len(kept_sources) < MIN_PROTEINS:
        out = {
            "stage": "targets_and_score",
            "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "git_commit": _git("rev-parse", "HEAD"),
            "git_dirty": bool(_git("status", "--porcelain")),
            "python_executable": sys.executable,
            "python_prefix": str(Path(sys.prefix).resolve()),
            "sources_manifest_sha256": file_sha256(SOURCES_MANIFEST),
            "kernel_sha256": kernel_sha256(),
            "damask_version": damask.__version__,
            "verdict": "Inconclusive",
            "stopped_at": "sources",
            "n_kept_sources": len(kept_sources),
            "targets_opened": False,
        }
        FINAL_RESULT.write_text(json.dumps(out, indent=2), encoding="utf-8")
        _append_transfer22_ledger(
            timestamp_utc=out["timestamp_utc"],
            git_commit=out["git_commit"],
            git_dirty=out["git_dirty"],
            kernel_hash=out["kernel_sha256"],
            manifest=manifest,
            target_infos={},
            kept_sources=kept_sources,
            n_final_proteins=len(kept_sources),
            verdict="Inconclusive",
            score_notes={"stopped_at": "sources", "targets_opened": False},
        )
        print("VERDICT: Inconclusive (stopped at sources; no target file opened).")
        return 0

    # Read ALL 22 peak files (strictly filtered to ALLOWED_CHROMS) to form union exclusion intervals.
    union_iv: dict[str, list[tuple[int, int]]] = {c: [] for c in ALLOWED_CHROMS}
    cands_by_protein: dict[str, list[tuple[str, int, int, float, int]]] = {}
    bed_paths: dict[str, Path] = {}
    for p in PROTEINS:
        matches = sorted(CHIP_DOWNLOADS.glob(f"{p}_*.bed.gz"))
        if len(matches) != 1:
            raise RuntimeError(f"Expected exactly 1 ChIP bed.gz for {p}, got {matches}")
        bed_paths[p] = matches[0]
        fiv, cands = read_narrowpeak_allowed(matches[0])
        for c in ALLOWED_CHROMS:
            union_iv[c].extend(fiv[c])
        if p in kept_sources:
            cands_by_protein[p] = cands

    genome = load_allowed_genome(HG38_FASTA_GZ)
    bg_pool = build_bg_pool(genome, union_iv)

    target_infos: dict[str, Any] = {}
    final_kept: list[str] = []
    sm4_list, tm4_list, sm3_list, tm3_list = [], [], [], []
    sc_map: dict[str, list[np.ndarray]] = {k: [] for k in COMPARATOR_NAMES}
    tc_map: dict[str, list[np.ndarray]] = {k: [] for k in COMPARATOR_NAMES}

    # Process targets deterministically; save coordinates for every region.
    for p in kept_sources:
        peaks, peak_seqs, pk_stats = select_peak_regions(cands_by_protein[p], genome, max_peaks=MAX_PEAKS)
        bg_rows, bg_seqs, bg_stats = sample_matched_background(
            peaks, bg_pool, genome, seed=derive_seed("target_bg", p),
        )
        coord_path = save_region_coords(p, peaks, bg_rows, REGIONS_DIR)
        tsig, tinfo = build_target_for_protein(p, peak_seqs, bg_seqs, n_omnibus_boot=DEFAULT_OMNIBUS_BOOT)
        tinfo["bed_file"] = bed_paths[p].name
        tinfo["peak_stats"] = pk_stats
        tinfo["bg_stats"] = bg_stats
        tinfo["regions_file"] = str(coord_path.relative_to(ROOT))
        tinfo["regions_file_sha256"] = file_sha256(coord_path)
        target_infos[p] = tinfo
        if tsig is not None:
            sig_path = ROOT / manifest["proteins"][p]["signature_file"]
            exp_sha = manifest["proteins"][p]["signature_file_sha256"]
            got_sha = file_sha256(sig_path)
            if got_sha != exp_sha:
                raise RuntimeError(f"Frozen signature SHA-256 mismatch for {p}: {got_sha} != {exp_sha}")
            ssig = signature.load_signature(sig_path)
            final_kept.append(p)
            sm4_list.append(ssig.entries[0].excess_vector)
            tm4_list.append(tsig.entries[0].excess_vector)
            sm3_list.append(ssig.entries[1].excess_vector)
            tm3_list.append(tsig.entries[1].excess_vector)
            for k in COMPARATOR_NAMES:
                sc_map[k].append(np.asarray(manifest["proteins"][p]["comparators_m4"][k], dtype=np.float64))
                tc_map[k].append(np.asarray(tinfo["comparators_m4"][k], dtype=np.float64))

    src_m3 = np.vstack(sm3_list) if final_kept and all(np.all(np.isfinite(v)) for v in sm3_list) else None
    tgt_m3 = np.vstack(tm3_list) if final_kept and all(np.all(np.isfinite(v)) for v in tm3_list) else None
    scored = score_full_transfer(
        final_kept,
        np.vstack(sm4_list) if final_kept else np.empty((0, 256)),
        np.vstack(tm4_list) if final_kept else np.empty((0, 256)),
        src_m3,
        tgt_m3,
        {k: np.vstack(v) if final_kept else np.empty((0, 256)) for k, v in sc_map.items()},
        {k: np.vstack(v) if final_kept else np.empty((0, 256)) for k, v in tc_map.items()},
    )
    out = {
        "stage": "targets_and_score",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "git_commit": _git("rev-parse", "HEAD"),
        "git_dirty": bool(_git("status", "--porcelain")),
        "python_executable": sys.executable,
        "python_prefix": str(Path(sys.prefix).resolve()),
        "sources_manifest_sha256": file_sha256(SOURCES_MANIFEST),
        "kernel_sha256": kernel_sha256(),
        "damask_version": damask.__version__,
        "seed_base": SEED_BASE,
        "allowed_chroms": list(ALLOWED_CHROMS),
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "n_kept_sources": len(kept_sources),
        "n_final_proteins": len(final_kept),
        "verdict": scored["verdict"],
        "scored": scored,
        "targets": {p: {k: v for k, v in ti.items() if k not in ("comparators_m4", "comparators_m3")} for p, ti in target_infos.items()},
    }
    FINAL_RESULT.write_text(
        json.dumps(signature._sanitize_json(out), indent=2, allow_nan=False),
        encoding="utf-8",
    )

    _append_transfer22_ledger(
        timestamp_utc=out["timestamp_utc"],
        git_commit=out["git_commit"],
        git_dirty=out["git_dirty"],
        kernel_hash=out["kernel_sha256"],
        manifest=manifest,
        target_infos=target_infos,
        kept_sources=kept_sources,
        n_final_proteins=len(final_kept),
        verdict=scored["verdict"],
        score_notes={
            "mean_rank": scored.get("primary_m4", {}).get("mean_rank"),
            "p_value": scored.get("primary_m4", {}).get("p_value"),
            "top3_count": scored.get("primary_m4", {}).get("top3_count"),
        },
    )
    print(f"VERDICT: {scored['verdict']} (n={len(final_kept)}) -> {FINAL_RESULT}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=("rehearse", "sources", "targets-and-score"), required=True)
    ap.add_argument("--confirm-single-shot", action="store_true")
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()
    if args.mode == "rehearse":
        return run_rehearsal(workers=args.workers)
    if args.mode == "sources":
        return run_sources_job2(confirm=args.confirm_single_shot, workers=args.workers)
    return run_targets_and_score_job2(confirm=args.confirm_single_shot, workers=args.workers)


if __name__ == "__main__":
    raise SystemExit(main())
