"""Core logic for the Damask v1.0.0 signature map (Parts A & B).

Specification:
  docs/audit/HANDOFF_NEON_MAP.md
  docs/SIGNATURE_V1_SPEC.md §4.1

Hard boundaries enforced in code:
  - ChIP signatures: human chromosomes chr1 and chr3 ONLY.
  - Map tracks, covariates, and peak counts: chr17, chr20, chr21, and chr22 ONLY.
  - Filter files while reading; never count, print, or save anything about other chromosomes.
  - src/ must match tag v1.0.0; compiled _core SHA-256 must match EXPECTED_KERNEL_SHA256.
  - Never open /home/oliver/data/chip/{fg,bg,bg1x}.fa, APARENT downstream, mutation, or ENCFF002DHC.
"""

from __future__ import annotations

import bisect
import csv
import datetime as dt
import gc
import gzip
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Sequence

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import numpy as np
from scipy import stats as sp_stats
from scipy.cluster import hierarchy as sp_hier
from scipy.spatial import distance as sp_dist

import damask
from damask import _core as _damask_core  # type: ignore[attr-defined]
from damask import io, masks, signature
from damask.types import Mask

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "sandbox" / "results" / "signature_map"
LEDGER_PATH = ROOT / "safari_ledger.tsv"
TRANSFER22_SOURCES_DIR = ROOT / "sandbox" / "results" / "transfer22_sources"
TRANSFER22_MANIFEST = TRANSFER22_SOURCES_DIR / "sources_manifest.json"

SELEX_ROOT = Path("/home/oliver/data/selex")
CHIP_DOWNLOADS = Path("/home/oliver/data/chip/_downloads")
HG38_FASTA_GZ = CHIP_DOWNLOADS / "hg38.fa.gz"
GENCODE_GTF_GZ = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
APARENT_CSV_GZ = Path("/home/oliver/data/damask_gate/GSE113849/GSE113849_data_isoforms.csv.gz")
APARENT_SHA256 = "97a3717ea9f49f513b8a3db224831297f6962aa03667e09315f5eaa6e8bebcfa"
UTR_DIR = Path("/home/oliver/data/hgsse_pub_data/random_library_mpra")
UTR_MAIN_CSV_GZ = UTR_DIR / "GSM3130435_egfp_unmod_1.csv.gz"
UTR_REP_CSV_GZ = UTR_DIR / "GSM3130436_egfp_unmod_2.csv.gz"

# HARD CHROMOSOME BOUNDARIES
CHIP_CHROMS: tuple[str, ...] = ("chr1", "chr3")
CHIP_CHROM_SET = frozenset(CHIP_CHROMS)
CHIP_CHROM_TO_IDX = {c: i for i, c in enumerate(CHIP_CHROMS)}

MAP_CHROMS: tuple[str, ...] = ("chr17", "chr20", "chr21", "chr22")
MAP_CHROM_SET = frozenset(MAP_CHROMS)

EXPECTED_KERNEL_SHA256 = "8891277026155362cef16d54d750916c12b5c8afdd024cd93cb0b2401eb97fc0"
EXPECTED_TAG = "v1.0.0"
EXPECTED_VENV_PREFIX = Path("/home/oliver/code/Damask/.venv")
EXCLUDED_CHIP_TOKENS = ("ENCFF002DHC",)

M4 = Mask((0, 1, 2, 3))
M3 = Mask((0, 1, 2))

SEED_BASE = 20261227
T22_SEED_BASE = 20261226
MIN_REPRO = 0.70
MIN_PEAKS = 300
MAX_PEAKS = 5000
BG_PER_PEAK = 5
REGION_LEN = 201
HALF_LEFT = 100
HALF_RIGHT = 101
READ_BLOCKS = 200
MIN_CELL_COUNT = 15
DEFAULT_OMNIBUS_BOOT = 99
WIN_500K = 500_000
WIN_1M = 1_000_000
MIN_UPPER_BP = 100_000
BLOCK_SIZE = 5_000
TIE_TOL = 1e-12
MAX_FILE_BYTES = 50 * 1024 * 1024

TRANSFER22_PROTEINS: tuple[str, ...] = (
    "E2F1", "E2F4", "ELF1", "ELK1", "ELK4", "ESRRA", "GABPA", "HNF4A",
    "HSF1", "IRF4", "MNT", "NFE2", "NFIL3", "NR2F1", "NRF1", "PAX5",
    "SP1", "TEAD1", "THRB", "USF1", "YY1", "ZNF143",
)
TRANSFER22_SET = frozenset(TRANSFER22_PROTEINS)
TRANSFER22_FAMILIES: dict[str, tuple[str, ...]] = {
    "ETS": ("ELF1", "ELK1", "ELK4", "GABPA"),
    "E2F": ("E2F1", "E2F4"),
    "Nuclear_receptors": ("ESRRA", "HNF4A", "NR2F1", "THRB"),
    "E_box": ("MNT", "USF1"),
    "bZIP": ("NFE2", "NFIL3"),
}
TRANSFER22_FAMILY_MEMBERS = frozenset(p for ms in TRANSFER22_FAMILIES.values() for p in ms)
PROTEIN_TO_T22_FAMILY: dict[str, str] = {
    p: fam for fam, ms in TRANSFER22_FAMILIES.items() for p in ms
}

# Byte lookup tables
_CODE = np.full(256, 4, dtype=np.uint8)
for _b, _c in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    _CODE[_b] = _c

_CODE_UPPER_ONLY = np.full(256, 4, dtype=np.uint8)
for _b, _c in zip(b"ACGT", (0, 1, 2, 3)):
    _CODE_UPPER_ONLY[_b] = _c

_IS_ACGT = np.zeros(256, dtype=bool)
for _b in b"ACGTacgt":
    _IS_ACGT[_b] = True

_IS_GC = np.zeros(256, dtype=bool)
for _b in b"CGcg":
    _IS_GC[_b] = True

_IS_LOWER = np.zeros(256, dtype=bool)
for _b in b"acgt":
    _IS_LOWER[_b] = True

_INSERT_RE = re.compile(r"(\d+)N")
_GENE_TYPE_RE = re.compile(r'gene_type\s+"([^"]+)"')
_GENE_NAME_RE = re.compile(r'gene_name\s+"([^"]+)"')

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
# Determinism, provenance, guards & ledger
# ---------------------------------------------------------------------------
def derive_seed(*parts: Any, base: int = SEED_BASE) -> int:
    h = hashlib.sha256()
    h.update(f"{base}".encode("ascii"))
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


def check_real_stage_guards(output_to_create: Path, *, confirm: bool) -> list[str]:
    reasons: list[str] = []
    if not confirm:
        reasons.append("missing_confirm_single_shot_flag")
    if _git("status", "--porcelain"):
        reasons.append("git_tree_dirty")
    if _git("diff", EXPECTED_TAG, "--", "src/"):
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


def append_ledger_rows(rows: Sequence[dict[str, Any]], path: Path = LEDGER_PATH) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    write_header = not path.exists() or path.stat().st_size == 0
    with open(path, "a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=LEDGER_COLUMNS, delimiter="\t", extrasaction="ignore")
        if write_header:
            w.writeheader()
        for row in rows:
            w.writerow({col: row.get(col, "") for col in LEDGER_COLUMNS})


def check_file_size(path: Path) -> int:
    sz = path.stat().st_size
    if sz >= MAX_FILE_BYTES:
        raise RuntimeError(f"Output exceeds 50 MB limit ({sz} bytes): {path}")
    return sz


def write_json_gz(path: Path, obj: Any) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    txt = json.dumps(signature._sanitize_json(obj), separators=(",", ":"), allow_nan=False)
    with gzip.open(path, "wt", encoding="utf-8", compresslevel=6) as fh:
        fh.write(txt)
    return check_file_size(path)


def read_json_gz(path: Path) -> Any:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def write_json(path: Path, obj: Any) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(signature._sanitize_json(obj), indent=2, allow_nan=False), encoding="utf-8")
    return check_file_size(path)


# ---------------------------------------------------------------------------
# Subspace geometry, cosines, participation ratio, clustering & BH FDR
# ---------------------------------------------------------------------------
def build_interaction_subspace_basis(order: int, parity: str) -> np.ndarray:
    """Return orthonormal basis matrix Q of shape (4**order, dim) for top-order subspace.

    parity:
      'sym'  -> strand-pooled RC-symmetric V_r^+ (dim 12 for r=3, dim 45 for r=4)
      'anti' -> strand-specific RC-antisymmetric V_r^- (dim 15 for r=3, dim 36 for r=4)
      'full' -> full top-order V_r (dim 27 for r=3, dim 81 for r=4)
    """
    n = 4 ** order
    c1 = np.eye(4, dtype=np.float64) - 0.25
    pr = c1
    for _ in range(order - 1):
        pr = np.kron(pr, c1)
    if parity == "full":
        proj = pr
    else:
        rc = masks.build_rc_word_perm(order)
        rmat = np.eye(n, dtype=np.float64)[rc]
        if parity == "sym":
            proj = 0.5 * (np.eye(n, dtype=np.float64) + rmat) @ pr
        elif parity == "anti":
            proj = 0.5 * (np.eye(n, dtype=np.float64) - rmat) @ pr
        else:
            raise ValueError(f"Unknown parity: {parity!r}")
    u, s, _ = np.linalg.svd(proj, full_matrices=False)
    keep = s > 1e-10
    return u[:, keep]


def unit_rows(mat: np.ndarray) -> np.ndarray:
    a = np.asarray(mat, dtype=np.float64)
    nrm = np.linalg.norm(a, axis=1, keepdims=True)
    return np.divide(a, nrm, out=np.zeros_like(a), where=nrm > 0.0)


def cosine_matrix(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return unit_rows(a) @ unit_rows(b).T


def double_center(mat: np.ndarray) -> np.ndarray:
    m = np.asarray(mat, dtype=np.float64)
    return m - m.mean(axis=1, keepdims=True) - m.mean(axis=0, keepdims=True) + float(m.mean())


def row_rank_matrix(mat: np.ndarray, tie_tol: float = TIE_TOL) -> np.ndarray:
    m = np.asarray(mat, dtype=np.float64)
    if not np.all(np.isfinite(m)):
        raise ValueError("row_rank_matrix received non-finite entries; drop invalid rows/columns before ranking.")
    return np.sum(m[:, None, :] >= m[:, :, None] - tie_tol, axis=2, dtype=np.int64)


def participation_ratio(vecs: np.ndarray) -> dict[str, Any]:
    a = np.asarray(vecs, dtype=np.float64)
    if a.ndim != 2 or a.shape[0] == 0:
        return {"n_sigs": 0, "pr": None, "singular_values": []}
    u = unit_rows(a)
    s = np.linalg.svd(u, compute_uv=False)
    s2 = s ** 2
    denom = float(np.sum(s2 ** 2))
    pr = float((np.sum(s2) ** 2) / denom) if denom > 0.0 else 0.0
    return {
        "n_sigs": int(a.shape[0]),
        "pr": pr,
        "singular_values": [float(x) for x in s],
    }


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    """Standard Benjamini-Hochberg adjusted q-values preserving shape."""
    p = np.asarray(pvals, dtype=np.float64)
    flat = p.ravel()
    out = np.full(flat.shape, np.nan, dtype=np.float64)
    fin = np.isfinite(flat)
    m = int(np.count_nonzero(fin))
    if m == 0:
        return out.reshape(p.shape)
    pf = flat[fin]
    order = np.argsort(pf)
    ranked = pf[order]
    q = ranked * (m / np.arange(1, m + 1, dtype=np.float64))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    res = np.empty_like(pf)
    res[order] = q
    out[fin] = res
    return out.reshape(p.shape)


def _ols_residuals_and_r2(y: np.ndarray, X: np.ndarray) -> tuple[np.ndarray, float]:
    """OLS with intercept. Returns (residuals, R^2)."""
    yv = np.asarray(y, dtype=np.float64)
    xm = np.asarray(X, dtype=np.float64)
    design = np.column_stack([np.ones(yv.size, dtype=np.float64), xm])
    beta, _, _, _ = np.linalg.lstsq(design, yv, rcond=None)
    pred = design @ beta
    resid = yv - pred
    ss_tot = float(np.sum((yv - np.mean(yv)) ** 2))
    ss_res = float(np.sum(resid ** 2))
    r2 = 0.0 if ss_tot <= 0.0 else max(0.0, min(1.0, 1.0 - ss_res / ss_tot))
    return resid, r2


def _safe_corr(x: np.ndarray, y: np.ndarray) -> float:
    a = np.asarray(x, dtype=np.float64)
    b = np.asarray(y, dtype=np.float64)
    ok = np.isfinite(a) & np.isfinite(b)
    if int(np.count_nonzero(ok)) < 3:
        return float("nan")
    aa = a[ok] - float(np.mean(a[ok]))
    bb = b[ok] - float(np.mean(b[ok]))
    da = float(np.linalg.norm(aa))
    db = float(np.linalg.norm(bb))
    if da <= 0.0 or db <= 0.0:
        return float("nan")
    return float(np.dot(aa, bb) / (da * db))


# ---------------------------------------------------------------------------
# Sequence encoding, dedup, FASTA/CSV loaders
# ---------------------------------------------------------------------------
def encode_ascii_dna(raw_bytes: bytes, *, upper_only: bool = False) -> np.ndarray:
    tbl = _CODE_UPPER_ONLY if upper_only else _CODE
    return tbl[np.frombuffer(raw_bytes, dtype=np.uint8)].copy()


def dedupe_seqs(seqs: Sequence[np.ndarray]) -> list[np.ndarray]:
    seen: set[bytes] = set()
    out: list[np.ndarray] = []
    for s in seqs:
        k = s.tobytes()
        if k not in seen:
            seen.add(k)
            out.append(s)
    return out


def make_two_class_corpus(
    fg_seqs: Sequence[np.ndarray],
    bg_seqs: Sequence[np.ndarray],
    strand_mode: str = "both",
) -> io.Corpus:
    labels = np.array([1] * len(fg_seqs) + [0] * len(bg_seqs), dtype=np.int32)
    return io.corpus_from_sequences(list(fg_seqs) + list(bg_seqs), strand_mode=strand_mode, labels=labels)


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


def load_allowed_genome(fasta_path: Path, allowed_chroms: Sequence[str]) -> dict[str, np.ndarray]:
    """Stream FASTA(.gz), keeping ONLY allowed_chroms as raw ASCII uint8 arrays."""
    allowed_set = frozenset(allowed_chroms)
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
                cur_chrom = header if header in allowed_set else None
            elif cur_chrom is not None:
                buf.append(line.rstrip(b"\r\n"))
        if cur_chrom is not None:
            genome[cur_chrom] = np.frombuffer(b"".join(buf), dtype=np.uint8).copy()
    return genome


def read_narrowpeak_allowed(
    bed_path: Path, allowed_chroms: Sequence[str]
) -> tuple[dict[str, list[tuple[int, int]]], list[tuple[str, int, int, float, int]]]:
    """Stream narrowPeak(.gz), keeping ONLY lines on allowed_chroms."""
    allowed_set = frozenset(allowed_chroms)
    full_iv: dict[str, list[tuple[int, int]]] = {c: [] for c in allowed_chroms}
    cands: list[tuple[str, int, int, float, int]] = []
    opener = gzip.open if bed_path.suffix == ".gz" else open
    with opener(bed_path, "rt", encoding="ascii") as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith("track") or line.startswith("browser"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 10 or f[0] not in allowed_set:
                continue
            chrom = f[0]
            start, end = int(f[1]), int(f[2])
            signal, peak_off = float(f[6]), int(f[9])
            full_iv[chrom].append((start, end))
            cands.append((chrom, start, end, signal, peak_off))
    return full_iv, cands


# ---------------------------------------------------------------------------
# Compact signature entry extraction
# ---------------------------------------------------------------------------
def _extract_entry_compact(entry: signature.SignatureMaskEntry) -> dict[str, Any]:
    cov = entry.covariance
    se = np.sqrt(np.maximum(np.diag(cov), 0.0)).tolist() if cov is not None else None
    return {
        "mask": list(entry.mask.positions),
        "order": int(entry.order),
        "status": entry.status,
        "untested_reason": entry.untested_reason,
        "raw_vector": entry.raw_vector.tolist(),
        "control_vector": entry.control_vector.tolist(),
        "excess_vector": entry.excess_vector.tolist(),
        "se": se,
        "norm": float(entry.norm),
        "raw_norm": float(entry.raw_norm),
        "control_norm": float(entry.control_norm),
        "omnibus_stat": float(entry.omnibus_stat),
        "omnibus_p": float(entry.omnibus_p),
        "n_units": int(entry.n_units),
        "n_units_x": int(entry.n_units_x),
        "n_units_y": int(entry.n_units_y),
        "effective_n_units": float(entry.effective_n_units),
        "effective_n_units_x": float(entry.effective_n_units_x),
        "effective_n_units_y": float(entry.effective_n_units_y),
        "df_units": float(entry.df_units),
        "max_unit_share": float(entry.max_unit_share),
        "min_observed_cell": int(entry.min_observed_cell),
        "short_sequence_used_whole": bool(entry.short_sequence_used_whole),
        "n_short_sequences": int(entry.n_short_sequences),
        "calibration_label": entry.calibration_label,
        "scope_reasons": list(entry.scope_reasons),
    }


def _block_units(n_fg: int, n_bg: int, n_blocks: int = READ_BLOCKS) -> list[str]:
    return [f"f{i % n_blocks}" for i in range(n_fg)] + [f"b{i % n_blocks}" for i in range(n_bg)]


def _build_contrast_with_halves(
    *,
    sig_id: str,
    fg_seqs: Sequence[np.ndarray],
    bg_seqs: Sequence[np.ndarray],
    strand_mode: str,
    split_seed: int,
    h0_seed: int,
    h1_seed: int,
    full_seed: int,
    unit_mode_paired_peaks: bool = False,
    n_omnibus_boot: int = DEFAULT_OMNIBUS_BOOT,
) -> dict[str, Any]:
    """Build [M4, M3] full signature plus disjoint two-half reproducibility for M4 & M3."""
    warnings.simplefilter("ignore", UserWarning)
    rng = np.random.default_rng(split_seed)
    if unit_mode_paired_peaks:
        n_pk = len(fg_seqs)
        perm = rng.permutation(n_pk)
        h_fg = [[fg_seqs[int(i)] for i in perm[h::2]] for h in (0, 1)]
        h_bg = [
            [bg_seqs[int(i) * BG_PER_PEAK + k] for i in perm[h::2] for k in range(BG_PER_PEAK)]
            for h in (0, 1)
        ]
        all_fg, all_bg = list(fg_seqs), list(bg_seqs)
        unit_fn = lambda nf, nb: [f"p{i}" for i in range(nf)] + [f"b{i}" for i in range(nb)]
    else:
        pf = rng.permutation(len(fg_seqs))
        pb = rng.permutation(len(bg_seqs))
        all_fg = [fg_seqs[int(i)] for i in pf]
        all_bg = [bg_seqs[int(i)] for i in pb]
        h_fg = [all_fg[0::2], all_fg[1::2]]
        h_bg = [all_bg[0::2], all_bg[1::2]]
        unit_fn = _block_units

    if any(len(h_fg[h]) < 2 or len(h_bg[h]) < 2 for h in (0, 1)):
        return {
            "id": sig_id,
            "status_m4": "untested",
            "status_m3": "untested",
            "repro_m4_ok": False,
            "repro_m3_ok": False,
            "repro_m4_anti_ok": False,
            "repro_m3_anti_ok": False,
            "label_m4": "untested",
            "label_m3": "untested",
            "reason": "too_few_sequences",
        }

    halves = [
        signature.build_signature(
            make_two_class_corpus(h_fg[h], h_bg[h], strand_mode),
            [M4, M3],
            name=f"{sig_id}_h{h}",
            kind="contrast",
            control="builtin",
            unit_ids=unit_fn(len(h_fg[h]), len(h_bg[h])),
            min_cell_count=MIN_CELL_COUNT,
            n_decoys=0,
            n_omnibus_boot=n_omnibus_boot,
            seed=(h0_seed if h == 0 else h1_seed),
        )
        for h in (0, 1)
    ]
    reps = signature.reproducibility_cosine(halves[0], halves[1], masks=[M4, M3])
    rep4, rep3 = reps[0], reps[1]

    def _rep_dict(rr: signature.ReproducibilityResult) -> dict[str, Any]:
        return {
            "status": rr.status,
            "untested_reason": rr.untested_reason,
            "cosine": float(rr.cosine) if math.isfinite(rr.cosine) else None,
            "lower_ci": float(rr.lower_ci) if math.isfinite(rr.lower_ci) else None,
            "antisymmetric_cosine": (
                float(rr.antisymmetric_cosine)
                if rr.antisymmetric_cosine is not None and math.isfinite(rr.antisymmetric_cosine)
                else None
            ),
            "antisymmetric_lower_ci": (
                float(rr.antisymmetric_lower_ci)
                if rr.antisymmetric_lower_ci is not None and math.isfinite(rr.antisymmetric_lower_ci)
                else None
            ),
        }

    full_sig = signature.build_signature(
        make_two_class_corpus(all_fg, all_bg, strand_mode),
        [M4, M3],
        name=sig_id,
        kind="contrast",
        control="builtin",
        unit_ids=unit_fn(len(all_fg), len(all_bg)),
        min_cell_count=MIN_CELL_COUNT,
        n_decoys=0,
        n_omnibus_boot=n_omnibus_boot,
        seed=full_seed,
    )
    e4, e3 = full_sig.entries[0], full_sig.entries[1]
    r4_ok = bool(
        e4.status == "tested" and rep4.status == "tested"
        and math.isfinite(rep4.lower_ci) and rep4.lower_ci >= MIN_REPRO
    )
    r3_ok = bool(
        e3.status == "tested" and rep3.status == "tested"
        and math.isfinite(rep3.lower_ci) and rep3.lower_ci >= MIN_REPRO
    )
    r4_anti_ok = bool(
        e4.status == "tested" and rep4.status == "tested"
        and rep4.antisymmetric_lower_ci is not None
        and math.isfinite(rep4.antisymmetric_lower_ci)
        and rep4.antisymmetric_lower_ci >= MIN_REPRO
    )
    r3_anti_ok = bool(
        e3.status == "tested" and rep3.status == "tested"
        and rep3.antisymmetric_lower_ci is not None
        and math.isfinite(rep3.antisymmetric_lower_ci)
        and rep3.antisymmetric_lower_ci >= MIN_REPRO
    )
    return {
        "id": sig_id,
        "strand_mode": strand_mode,
        "content_hash": full_sig.content_hash,
        "input_hash": full_sig.input_hash,
        "status_m4": e4.status,
        "status_m3": e3.status,
        "repro_m4": _rep_dict(rep4),
        "repro_m3": _rep_dict(rep3),
        "repro_m4_ok": r4_ok,
        "repro_m3_ok": r3_ok,
        "repro_m4_anti_ok": r4_anti_ok,
        "repro_m3_anti_ok": r3_anti_ok,
        "label_m4": "reproducible" if r4_ok else ("untested" if e4.status != "tested" else "not reproducible enough"),
        "label_m3": "reproducible" if r3_ok else ("untested" if e3.status != "tested" else "not reproducible enough"),
        "entries": {
            "M4": _extract_entry_compact(e4),
            "M3": _extract_entry_compact(e3),
        },
        "n_fg": len(all_fg),
        "n_bg": len(all_bg),
    }


# ---------------------------------------------------------------------------
# SELEX, ChIP, and reporter library builders (§3)
# ---------------------------------------------------------------------------
def discover_selex_sets(selex_root: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[str]]:
    """Discover all SELEX folders, verify truth.json, group by truth['tf'], mark main set."""
    broken: list[str] = []
    excluded: list[dict[str, Any]] = []
    by_tf: dict[str, list[dict[str, Any]]] = {}

    for d in sorted(selex_root.iterdir()):
        if not d.is_dir() or d.name.startswith("_"):
            continue
        fg_p, bg_p = d / "fg.fa", d / "bg.fa"
        if not (fg_p.exists() and bg_p.exists()):
            broken.append(d.name)
            continue
        tp = d / "truth.json"
        if not tp.exists():
            excluded.append({"folder": d.name, "reason": "truth_json_missing"})
            continue
        try:
            truth = json.loads(tp.read_text(encoding="utf-8"))
        except Exception as exc:
            excluded.append({"folder": d.name, "reason": f"truth_json_parse_error:{exc}"})
            continue
        tf_val = truth.get("tf")
        ds_val = truth.get("dataset")
        prefix = d.name.split("_")[0]
        if not tf_val or tf_val != prefix or (ds_val is not None and ds_val != d.name):
            excluded.append({
                "folder": d.name,
                "truth_tf": tf_val,
                "truth_dataset": ds_val,
                "folder_prefix": prefix,
                "reason": "truth_json_mismatch",
            })
            continue
        n_fg, first_len = _count_fasta_records_and_first_len(fg_p)
        if first_len <= 0:
            m = _INSERT_RE.search(d.name)
            first_len = int(m.group(1)) if m else 0
        batch = d.name.split("_")[-1]
        by_tf.setdefault(str(tf_val), []).append({
            "folder": d.name,
            "path": str(d),
            "protein": str(tf_val),
            "batch": batch,
            "n_fg_records": n_fg,
            "insert_len": first_len,
            "cycle": truth.get("cycle"),
        })

    items: list[dict[str, Any]] = []
    for tf in sorted(by_tf):
        cands = sorted(by_tf[tf], key=lambda x: (-x["n_fg_records"], -x["insert_len"], x["folder"]))
        for idx, c in enumerate(cands):
            c["is_main"] = (idx == 0)
            items.append(c)
    return items, excluded, broken


def _selex_worker(args: tuple[dict[str, Any], dict[str, Any] | None]) -> dict[str, Any]:
    meta, frozen_ref = args
    folder = meta["folder"]
    protein = meta["protein"]
    sel_dir = Path(meta["path"])
    fg_raw = load_fasta_seqs(sel_dir / "fg.fa")
    bg_raw = load_fasta_seqs(sel_dir / "bg.fa")
    fg = dedupe_seqs(fg_raw)
    bg = dedupe_seqs(bg_raw)
    t0 = time.perf_counter()

    if frozen_ref is not None:
        # Reuse transfer-22 frozen signature unchanged; compute M3 two-half repro separately.
        sig_path = ROOT / frozen_ref["signature_file"]
        got_sha = file_sha256(sig_path)
        if got_sha != frozen_ref["signature_file_sha256"]:
            raise RuntimeError(f"Frozen signature SHA-256 mismatch for {folder}: {got_sha}")
        full_sig = signature.load_signature(sig_path)
        # Same split seed as run_transfer22.py.
        rng = np.random.default_rng(derive_seed("source_split", protein, base=T22_SEED_BASE))
        pf = rng.permutation(len(fg))
        pb = rng.permutation(len(bg))
        fg_s = [fg[int(i)] for i in pf]
        bg_s = [bg[int(i)] for i in pb]
        warnings.simplefilter("ignore", UserWarning)
        halves = [
            signature.build_signature(
                make_two_class_corpus(fg_s[h::2], bg_s[h::2], "both"),
                [M4, M3],
                name=f"{protein}_t22_h{h}",
                kind="contrast",
                control="builtin",
                unit_ids=_block_units(len(fg_s[h::2]), len(bg_s[h::2])),
                min_cell_count=MIN_CELL_COUNT,
                n_decoys=0,
                n_omnibus_boot=DEFAULT_OMNIBUS_BOOT,
                seed=derive_seed(f"source_h{h}", protein, base=T22_SEED_BASE),
            )
            for h in (0, 1)
        ]
        reps = signature.reproducibility_cosine(halves[0], halves[1], masks=[M4, M3])
        rep4, rep3 = reps[0], reps[1]
        e4, e3 = full_sig.entries[0], full_sig.entries[1]
        r4_ok = bool(e4.status == "tested" and rep4.status == "tested" and math.isfinite(rep4.lower_ci) and rep4.lower_ci >= MIN_REPRO)
        r3_ok = bool(e3.status == "tested" and rep3.status == "tested" and math.isfinite(rep3.lower_ci) and rep3.lower_ci >= MIN_REPRO)
        return {
            **meta,
            "id": f"SELEX:{folder}",
            "group": "SELEX",
            "reused_from_transfer22": True,
            "frozen_sig_file": frozen_ref["signature_file"],
            "frozen_sig_sha256": frozen_ref["signature_file_sha256"],
            "content_hash": full_sig.content_hash,
            "input_hash": full_sig.input_hash,
            "strand_mode": "both",
            "status_m4": e4.status,
            "status_m3": e3.status,
            "repro_m4": {
                "status": rep4.status,
                "cosine": float(rep4.cosine) if math.isfinite(rep4.cosine) else None,
                "lower_ci": float(rep4.lower_ci) if math.isfinite(rep4.lower_ci) else None,
                "transfer22_recorded_lower_ci": frozen_ref.get("repro_lower"),
            },
            "repro_m3": {
                "status": rep3.status,
                "cosine": float(rep3.cosine) if math.isfinite(rep3.cosine) else None,
                "lower_ci": float(rep3.lower_ci) if math.isfinite(rep3.lower_ci) else None,
            },
            "repro_m4_ok": r4_ok,
            "repro_m3_ok": r3_ok,
            "repro_m4_anti_ok": False,
            "repro_m3_anti_ok": False,
            "label_m4": "reproducible" if r4_ok else ("untested" if e4.status != "tested" else "not reproducible enough"),
            "label_m3": "reproducible" if r3_ok else ("untested" if e3.status != "tested" else "not reproducible enough"),
            "entries": {"M4": _extract_entry_compact(e4), "M3": _extract_entry_compact(e3)},
            "n_fg": len(fg),
            "n_bg": len(bg),
            "elapsed_s": round(time.perf_counter() - t0, 2),
        }

    rec = _build_contrast_with_halves(
        sig_id=f"SELEX:{folder}",
        fg_seqs=fg,
        bg_seqs=bg,
        strand_mode="both",
        split_seed=derive_seed("selex_split", folder),
        h0_seed=derive_seed("selex_h0", folder),
        h1_seed=derive_seed("selex_h1", folder),
        full_seed=derive_seed("selex_full", folder),
    )
    rec.update(meta)
    rec["group"] = "SELEX"
    rec["reused_from_transfer22"] = False
    rec["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return rec


def _gc_and_rep_bins(gc_count: int, n_lower: int, length: int = REGION_LEN) -> tuple[int, int]:
    gc_bin = min((gc_count * 50) // length, 49)
    if n_lower == 0:
        rep_bin = 0
    else:
        rf = n_lower / float(length)
        rep_bin = 1 if rf <= 0.25 else (2 if rf <= 0.50 else (3 if rf <= 0.75 else 4))
    return gc_bin, rep_bin


def _merge_intervals(intervals: Sequence[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
    if not intervals:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    srt = sorted(intervals)
    ms, me = [srt[0][0]], [srt[0][1]]
    for s, e in srt[1:]:
        if s <= me[-1]:
            if e > me[-1]:
                me[-1] = e
        else:
            ms.append(s)
            me.append(e)
    return np.asarray(ms, dtype=np.int64), np.asarray(me, dtype=np.int64)


def _select_chip_peaks(
    candidates: Sequence[tuple[str, int, int, float, int]],
    genome_ascii: dict[str, np.ndarray],
    allowed_chroms: Sequence[str],
    max_peaks: int = MAX_PEAKS,
) -> tuple[list[tuple[int, int]], list[np.ndarray], dict[str, int]]:
    c_to_idx = {c: i for i, c in enumerate(allowed_chroms)}
    projected: list[tuple[float, int, int, int, str]] = []
    n_missing = n_oob = 0
    for chrom, start, end, signal, peak_off in candidates:
        if peak_off < 0:
            n_missing += 1
            continue
        if chrom not in genome_ascii:
            continue
        summit = start + peak_off
        rs, re_ = summit - HALF_LEFT, summit + HALF_RIGHT
        if rs < 0 or re_ > int(genome_ascii[chrom].size):
            n_oob += 1
            continue
        projected.append((-signal, c_to_idx[chrom], rs, re_, chrom))
    projected.sort(key=lambda t: (t[0], t[1], t[2]))
    kept_starts: dict[str, list[int]] = {c: [] for c in allowed_chroms}
    bins: list[tuple[int, int]] = []
    seqs: list[np.ndarray] = []
    n_ov = n_non_acgt = 0
    for _, _, rs, re_, chrom in projected:
        arr = genome_ascii[chrom][rs:re_]
        if not bool(np.all(_IS_ACGT[arr])):
            n_non_acgt += 1
            continue
        ks = kept_starts[chrom]
        pos = bisect.bisect_left(ks, rs)
        if (pos > 0 and rs - ks[pos - 1] < REGION_LEN) or (pos < len(ks) and ks[pos] - rs < REGION_LEN):
            n_ov += 1
            continue
        ks.insert(pos, rs)
        gb, rb = _gc_and_rep_bins(int(np.count_nonzero(_IS_GC[arr])), int(np.count_nonzero(_IS_LOWER[arr])))
        bins.append((gb, rb))
        seqs.append(_CODE[arr].copy())
        if len(seqs) >= max_peaks:
            break
    return bins, seqs, {
        "n_candidates": len(candidates),
        "n_missing_summit": n_missing,
        "n_out_of_bounds": n_oob,
        "n_overlap_dropped": n_ov,
        "n_non_acgt_dropped": n_non_acgt,
        "n_peaks_kept": len(seqs),
    }


def _build_chip_bg_pool(
    genome_ascii: dict[str, np.ndarray],
    union_intervals: dict[str, Sequence[tuple[int, int]]],
    allowed_chroms: Sequence[str],
) -> dict[tuple[int, int], tuple[np.ndarray, np.ndarray]]:
    raw_c: dict[tuple[int, int], list[np.ndarray]] = {}
    raw_s: dict[tuple[int, int], list[np.ndarray]] = {}
    for c_idx, chrom in enumerate(allowed_chroms):
        if chrom not in genome_ascii:
            continue
        seq = genome_ascii[chrom]
        n_win = int(seq.size) // REGION_LEN
        if n_win == 0:
            continue
        mat = seq[: n_win * REGION_LEN].reshape(n_win, REGION_LEN)
        ws = np.arange(n_win, dtype=np.int64) * REGION_LEN
        we = ws + REGION_LEN
        ps, pe = _merge_intervals(union_intervals.get(chrom, ()))
        if ps.size > 0:
            idx = np.searchsorted(pe, ws, side="right")
            safe = np.minimum(idx, ps.size - 1)
            keep = ~((idx < ps.size) & (ps[safe] < we))
        else:
            keep = np.ones(n_win, dtype=bool)
        keep &= np.all(_IS_ACGT[mat], axis=1)
        if not np.any(keep):
            continue
        k_idx = np.flatnonzero(keep)
        k_mat = mat[k_idx]
        gc_cnt = _IS_GC[k_mat].sum(axis=1)
        low_cnt = _IS_LOWER[k_mat].sum(axis=1)
        gb = np.minimum((gc_cnt * 50) // REGION_LEN, 49)
        rf = low_cnt / float(REGION_LEN)
        rb = np.where(low_cnt == 0, 0, np.where(rf <= 0.25, 1, np.where(rf <= 0.50, 2, np.where(rf <= 0.75, 3, 4))))
        code = gb * 5 + rb
        for u in np.unique(code):
            mask = code == u
            n_m = int(np.count_nonzero(mask))
            raw_c.setdefault((int(u) // 5, int(u) % 5), []).append(np.full(n_m, np.int8(c_idx), dtype=np.int8))
            raw_s.setdefault((int(u) // 5, int(u) % 5), []).append(ws[k_idx][mask].astype(np.int32))
    return {k: (np.concatenate(raw_c[k]), np.concatenate(raw_s[k])) for k in raw_c}


def _sample_chip_bg(
    peak_bins: Sequence[tuple[int, int]],
    bg_pool: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]],
    genome_ascii: dict[str, np.ndarray],
    allowed_chroms: Sequence[str],
    seed: int,
) -> tuple[list[np.ndarray], dict[str, int]]:
    rng = np.random.default_rng(seed)
    perms: dict[tuple[int, int], np.ndarray] = {}
    cursors: dict[tuple[int, int], int] = {}

    def _take(key: tuple[int, int]) -> tuple[str, int] | None:
        if key not in bg_pool:
            return None
        ca, sa = bg_pool[key]
        if key not in perms:
            perms[key] = rng.permutation(ca.size)
            cursors[key] = 0
        cur = cursors[key]
        if cur >= ca.size:
            return None
        idx = int(perms[key][cur])
        cursors[key] = cur + 1
        return allowed_chroms[int(ca[idx])], int(sa[idx])

    seqs: list[np.ndarray] = []
    n_exact = n_gc_fb = n_rep_fb = max_gc_d = 0
    for gb0, rb0 in peak_bins:
        for _ in range(BG_PER_PEAK):
            picked = _take((gb0, rb0))
            if picked is not None:
                n_exact += 1
            else:
                found = False
                for d in range(1, 50):
                    for gb in (gb0 - d, gb0 + d):
                        if 0 <= gb < 50:
                            picked = _take((gb, rb0))
                            if picked is not None:
                                n_gc_fb += 1
                                max_gc_d = max(max_gc_d, d)
                                found = True
                                break
                    if found:
                        break
                if not found:
                    for rd in range(1, 5):
                        for rb in (rb0 - rd, rb0 + rd):
                            if 0 <= rb < 5:
                                for d in range(0, 50):
                                    for gb in ((gb0,) if d == 0 else (gb0 - d, gb0 + d)):
                                        if 0 <= gb < 50:
                                            picked = _take((gb, rb))
                                            if picked is not None:
                                                n_rep_fb += 1
                                                max_gc_d = max(max_gc_d, d)
                                                found = True
                                                break
                                    if found:
                                        break
                            if found:
                                break
                        if found:
                            break
                if not found or picked is None:
                    raise RuntimeError("ChIP background pool exhausted.")
            ch, rs = picked
            seqs.append(_CODE[genome_ascii[ch][rs : rs + REGION_LEN]].copy())
    return seqs, {
        "n_bg": len(seqs),
        "n_exact_bin": n_exact,
        "n_gc_fallback": n_gc_fb,
        "n_rep_fallback": n_rep_fb,
        "max_gc_fallback_dist": max_gc_d,
    }


def _chip_worker(args: tuple[str, str, dict[str, Any]]) -> dict[str, Any]:
    protein, bed_name, meta = args
    npz_path = Path(meta["npz_path"])
    t0 = time.perf_counter()
    dat = np.load(npz_path)
    peaks = [row.copy() for row in dat["peaks"]]
    bgs = [row.copy() for row in dat["bgs"]]
    rec = _build_contrast_with_halves(
        sig_id=f"CHIP:{protein}",
        fg_seqs=peaks,
        bg_seqs=bgs,
        strand_mode="both",
        split_seed=derive_seed("chip_split", protein),
        h0_seed=derive_seed("chip_h0", protein),
        h1_seed=derive_seed("chip_h1", protein),
        full_seed=derive_seed("chip_full", protein),
        unit_mode_paired_peaks=True,
    )
    rec.update({
        "protein": protein,
        "bed_file": bed_name,
        "group": "CHIP",
        "is_main": True,
        "chroms_used": list(CHIP_CHROMS),
        "peak_stats": meta["peak_stats"],
        "bg_stats": meta["bg_stats"],
        "elapsed_s": round(time.perf_counter() - t0, 2),
    })
    return rec


def load_aparent_upstream(csv_gz: Path, expected_sha: str | None = APARENT_SHA256) -> tuple[list[np.ndarray], list[np.ndarray], dict[str, Any]]:
    if expected_sha is not None and file_sha256(csv_gz) != expected_sha:
        raise RuntimeError(f"APARENT file SHA-256 mismatch: {csv_gz}")
    rows: list[tuple[float, np.ndarray]] = []
    seen: set[bytes] = set()
    with gzip.open(csv_gz, "rt", encoding="ascii") as fh:
        r = csv.reader(fh)
        h = next(r)
        cs, cp, ct, cl = (h.index(c) for c in ("seq", "proximal_count", "total_count_vs_distal", "library_name"))
        for x in r:
            if x[cl] != "TOMM5_UPN20WT20_DN_WT20" or len(x[cs]) != 186 or float(x[ct]) < 20:
                continue
            w = x[cs][5:25].upper()
            if set(w) <= {"A", "C", "G", "T"} and "AATAAA" not in w and "ATTAAA" not in w:
                enc = encode_ascii_dna(w.encode("ascii"))
                k = enc.tobytes()
                if k in seen:
                    continue
                seen.add(k)
                p = float(x[cp])
                t = float(x[ct])
                rows.append((math.log((p + 0.5) / (t - p + 0.5)), enc))
    rng = np.random.default_rng(derive_seed("aparent_ties"))
    order = rng.permutation(len(rows))
    rows = sorted((rows[int(i)] for i in order), key=lambda z: z[0])
    n = len(rows) // 3
    lo = [s for _, s in rows[:n]]
    hi = [s for _, s in rows[-n:]]
    return hi, lo, {"n_rows_unique": len(rows), "n_per_class": n}


def load_utr5_csv(csv_gz: Path, *, min_reads: float = 100.0, strip_cds_anchor: bool = False) -> tuple[list[np.ndarray], list[np.ndarray], dict[str, Any]]:
    by_seq: dict[bytes, list[float]] = {}
    with gzip.open(csv_gz, "rt", encoding="ascii") as fh:
        r = csv.DictReader(fh)
        fields = r.fieldnames or []
        tot_col = "total_reads" if "total_reads" in fields else "total"
        for row in r:
            tot = float(row[tot_col])
            if tot < min_reads:
                continue
            utr = row["utr"].strip().upper()
            if strip_cds_anchor and len(utr) == 59 and utr.endswith("ATGGGCGAA"):
                utr = utr[:-9]
            if not utr or not (set(utr) <= {"A", "C", "G", "T"}):
                continue
            by_seq.setdefault(utr.encode("ascii"), []).append(float(row["rl"]))
    rows = [(float(np.mean(vs)), encode_ascii_dna(k)) for k, vs in by_seq.items()]
    rng = np.random.default_rng(derive_seed("utr_ties", csv_gz.name))
    order = rng.permutation(len(rows))
    rows = sorted((rows[int(i)] for i in order), key=lambda z: z[0])
    n = len(rows) // 3
    lo = [s for _, s in rows[:n]]
    hi = [s for _, s in rows[-n:]]
    return hi, lo, {"n_rows_unique": len(rows), "n_per_class": n, "total_col": tot_col}


def run_build_library(
    *,
    selex_root: Path = SELEX_ROOT,
    chip_dir: Path = CHIP_DOWNLOADS,
    hg38_fasta: Path = HG38_FASTA_GZ,
    aparent_csv: Path = APARENT_CSV_GZ,
    aparent_sha: str | None = APARENT_SHA256,
    utr_main_csv: Path = UTR_MAIN_CSV_GZ,
    utr_rep_csv: Path = UTR_REP_CSV_GZ,
    t22_manifest_path: Path | None = TRANSFER22_MANIFEST,
    out_dir: Path = RESULTS_DIR,
    ledger_path: Path = LEDGER_PATH,
    workers: int = 8,
    confirm: bool = True,
    is_real: bool = True,
) -> dict[str, Any]:
    """Stage 1: Build and freeze SELEX, ChIP (chr1+3 only), and single-strand reporter library."""
    t_all = time.perf_counter()
    summary_path = out_dir / "library_summary.json"
    if is_real:
        refusals = check_real_stage_guards(summary_path, confirm=confirm)
        if refusals:
            raise RuntimeError(f"REFUSED (build-library): {refusals}")
    workers = max(1, min(int(workers), 10))
    out_dir.mkdir(parents=True, exist_ok=True)

    git_commit = _git("rev-parse", "HEAD") if is_real else "rehearse"
    git_dirty = "false" if (is_real and not _git("status", "--porcelain")) else "true"
    ksha = kernel_sha256()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()

    # Load transfer-22 frozen manifest lookup (folder -> entry)
    t22_by_folder: dict[str, dict[str, Any]] = {}
    if t22_manifest_path is not None and t22_manifest_path.exists():
        tm = json.loads(t22_manifest_path.read_text(encoding="utf-8"))
        for p in tm.get("kept_proteins", []):
            ent = tm["proteins"][p]
            if ent.get("selected") and ent.get("signature_file"):
                t22_by_folder[ent["selected"]] = ent

    # 1) SELEX
    t0 = time.perf_counter()
    selex_items, selex_excluded, selex_broken = discover_selex_sets(selex_root)
    selex_tasks = [(meta, t22_by_folder.get(meta["folder"])) for meta in selex_items]
    with ProcessPoolExecutor(workers) as ex:
        selex_recs = list(ex.map(_selex_worker, selex_tasks))
    t_selex = time.perf_counter() - t0
    selex_path = out_dir / "library_selex.json.gz"
    write_json_gz(selex_path, {
        "group": "SELEX",
        "excluded_mismatch_or_missing_truth": selex_excluded,
        "skipped_broken_links": selex_broken,
        "records": selex_recs,
    })

    # 2) ChIP (chr1 & chr3 ONLY; drop genome before launching workers!)
    t0 = time.perf_counter()
    bed_paths = [
        p for p in sorted(chip_dir.glob("*.bed.gz"))
        if not any(tok in p.name for tok in EXCLUDED_CHIP_TOKENS)
    ]
    if not bed_paths:
        bed_paths = [
            p for p in sorted(chip_dir.glob("*.bed"))
            if not any(tok in p.name for tok in EXCLUDED_CHIP_TOKENS)
        ]
    genome_c = load_allowed_genome(hg38_fasta, CHIP_CHROMS)
    union_iv: dict[str, list[tuple[int, int]]] = {c: [] for c in CHIP_CHROMS}
    cands_by_prot: dict[str, tuple[str, list[tuple[str, int, int, float, int]]]] = {}
    for bp in bed_paths:
        prot = bp.name.split("_")[0]
        fiv, cands = read_narrowpeak_allowed(bp, CHIP_CHROMS)
        for c in CHIP_CHROMS:
            union_iv[c].extend(fiv[c])
        cands_by_prot[prot] = (bp.name, cands)

    bg_pool = _build_chip_bg_pool(genome_c, union_iv, CHIP_CHROMS)
    chip_recs: list[dict[str, Any]] = []
    chip_tasks: list[tuple[str, str, dict[str, Any]]] = []

    with tempfile.TemporaryDirectory(prefix="damask_map_chip_") as td:
        tp = Path(td)
        for prot in sorted(cands_by_prot):
            bed_name, cands = cands_by_prot[prot]
            pbins, pseqs, pstats = _select_chip_peaks(cands, genome_c, CHIP_CHROMS, max_peaks=MAX_PEAKS)
            if len(pseqs) < MIN_PEAKS:
                chip_recs.append({
                    "id": f"CHIP:{prot}",
                    "protein": prot,
                    "bed_file": bed_name,
                    "group": "CHIP",
                    "is_main": True,
                    "chroms_used": list(CHIP_CHROMS),
                    "status_m4": "untested",
                    "status_m3": "untested",
                    "repro_m4_ok": False,
                    "repro_m3_ok": False,
                    "label_m4": "untested",
                    "label_m3": "untested",
                    "reason": "fewer_than_300_peaks",
                    "peak_stats": pstats,
                })
                continue
            bseqs, bstats = _sample_chip_bg(pbins, bg_pool, genome_c, CHIP_CHROMS, seed=derive_seed("map_chip_bg", prot))
            npz_p = tp / f"{prot}.npz"
            np.savez(npz_p, peaks=np.stack(pseqs, axis=0), bgs=np.stack(bseqs, axis=0))
            chip_tasks.append((prot, bed_name, {"npz_path": str(npz_p), "peak_stats": pstats, "bg_stats": bstats}))

        # Drop genome & background pool BEFORE launching workers (15 GB RAM limit).
        del genome_c, bg_pool, union_iv, cands_by_prot
        gc.collect()

        if chip_tasks:
            with ProcessPoolExecutor(workers) as ex:
                chip_recs.extend(ex.map(_chip_worker, chip_tasks))
    chip_recs.sort(key=lambda r: r["protein"])
    t_chip = time.perf_counter() - t0
    chip_path = out_dir / "library_chip.json.gz"
    write_json_gz(chip_path, {"group": "CHIP", "chroms_used": list(CHIP_CHROMS), "records": chip_recs})

    # 3) Single-strand reporters
    t0 = time.perf_counter()
    rep_recs: list[dict[str, Any]] = []
    # APARENT upstream
    a_hi, a_lo, a_meta = load_aparent_upstream(aparent_csv, expected_sha=aparent_sha)
    a_rec = _build_contrast_with_halves(
        sig_id="REP:APARENT_upstream",
        fg_seqs=a_hi, bg_seqs=a_lo, strand_mode="single",
        split_seed=derive_seed("rep_split", "APARENT_upstream"),
        h0_seed=derive_seed("rep_h0", "APARENT_upstream"),
        h1_seed=derive_seed("rep_h1", "APARENT_upstream"),
        full_seed=derive_seed("rep_full", "APARENT_upstream"),
    )
    a_rec.update({"group": "REPORTER", "name": "APARENT_upstream", "is_main": True, "load_stats": a_meta})
    rep_recs.append(a_rec)

    # UTR5 main (GSM3130435)
    u1_hi, u1_lo, u1_meta = load_utr5_csv(utr_main_csv, min_reads=100.0, strip_cds_anchor=False)
    u1_rec = _build_contrast_with_halves(
        sig_id="REP:UTR5_GSM3130435",
        fg_seqs=u1_hi, bg_seqs=u1_lo, strand_mode="single",
        split_seed=derive_seed("rep_split", "UTR5_GSM3130435"),
        h0_seed=derive_seed("rep_h0", "UTR5_GSM3130435"),
        h1_seed=derive_seed("rep_h1", "UTR5_GSM3130435"),
        full_seed=derive_seed("rep_full", "UTR5_GSM3130435"),
    )
    u1_rec.update({"group": "REPORTER", "name": "UTR5_GSM3130435", "is_main": True, "load_stats": u1_meta})
    rep_recs.append(u1_rec)

    # UTR5 repeat (GSM3130436) — Part A only
    u2_hi, u2_lo, u2_meta = load_utr5_csv(utr_rep_csv, min_reads=100.0, strip_cds_anchor=True)
    u2_rec = _build_contrast_with_halves(
        sig_id="REP:UTR5_GSM3130436",
        fg_seqs=u2_hi, bg_seqs=u2_lo, strand_mode="single",
        split_seed=derive_seed("rep_split", "UTR5_GSM3130436"),
        h0_seed=derive_seed("rep_h0", "UTR5_GSM3130436"),
        h1_seed=derive_seed("rep_h1", "UTR5_GSM3130436"),
        full_seed=derive_seed("rep_full", "UTR5_GSM3130436"),
    )
    u2_rec.update({"group": "REPORTER", "name": "UTR5_GSM3130436", "is_main": False, "load_stats": u2_meta})
    rep_recs.append(u2_rec)
    t_rep = time.perf_counter() - t0
    rep_path = out_dir / "library_reporters.json.gz"
    write_json_gz(rep_path, {"group": "REPORTER", "records": rep_recs})

    # Summary & compact table
    def _counts(recs: Sequence[dict[str, Any]]) -> dict[str, int]:
        return {
            "total": len(recs),
            "main": sum(1 for r in recs if r.get("is_main")),
            "repro_m4": sum(1 for r in recs if r.get("repro_m4_ok")),
            "repro_m4_main": sum(1 for r in recs if r.get("is_main") and r.get("repro_m4_ok")),
            "repro_m3": sum(1 for r in recs if r.get("repro_m3_ok")),
            "repro_m3_main": sum(1 for r in recs if r.get("is_main") and r.get("repro_m3_ok")),
            "repro_m3_anti_main": sum(1 for r in recs if r.get("is_main") and r.get("repro_m3_anti_ok")),
            "failed_m4": sum(1 for r in recs if r.get("label_m4") == "not reproducible enough"),
            "untested_m4": sum(1 for r in recs if r.get("label_m4") == "untested"),
            "failed_m3": sum(1 for r in recs if r.get("label_m3") == "not reproducible enough"),
            "untested_m3": sum(1 for r in recs if r.get("label_m3") == "untested"),
        }

    table_rows = []
    for grp_recs in (selex_recs, chip_recs, rep_recs):
        for r in grp_recs:
            table_rows.append({
                "id": r["id"],
                "group": r["group"],
                "protein": r.get("protein", r.get("name")),
                "is_main": bool(r.get("is_main")),
                "reused_t22": bool(r.get("reused_from_transfer22", False)),
                "status_m4": r.get("status_m4"),
                "repro_m4_lcb": (r.get("repro_m4") or {}).get("lower_ci"),
                "label_m4": r.get("label_m4"),
                "status_m3": r.get("status_m3"),
                "repro_m3_lcb": (r.get("repro_m3") or {}).get("lower_ci"),
                "repro_m3_anti_lcb": (r.get("repro_m3") or {}).get("antisymmetric_lower_ci"),
                "label_m3": r.get("label_m3"),
                "reason": r.get("reason"),
                "content_hash": r.get("content_hash"),
            })

    summary = {
        "stage": "build_library",
        "timestamp_utc": ts,
        "git_commit": git_commit,
        "git_dirty": git_dirty,
        "python_executable": sys.executable,
        "kernel_sha256": ksha,
        "damask_version": damask.__version__,
        "seed_base": SEED_BASE,
        "chip_chroms": list(CHIP_CHROMS),
        "timings_s": {
            "selex": round(t_selex, 2),
            "chip": round(t_chip, 2),
            "reporters": round(t_rep, 2),
            "total": round(time.perf_counter() - t_all, 2),
        },
        "files": {
            "selex": {"name": selex_path.name, "sha256": file_sha256(selex_path), "bytes": selex_path.stat().st_size},
            "chip": {"name": chip_path.name, "sha256": file_sha256(chip_path), "bytes": chip_path.stat().st_size},
            "reporters": {"name": rep_path.name, "sha256": file_sha256(rep_path), "bytes": rep_path.stat().st_size},
        },
        "counts": {
            "SELEX": _counts(selex_recs),
            "SELEX_excluded_mismatch": len(selex_excluded),
            "SELEX_skipped_broken": len(selex_broken),
            "CHIP": _counts(chip_recs),
            "REPORTER": _counts(rep_recs),
        },
        "selex_excluded": selex_excluded,
        "selex_broken": selex_broken,
        "signatures": table_rows,
    }
    write_json(summary_path, summary)

    # Ledger rows for every signature (including failures & excluded)
    lrows: list[dict[str, Any]] = []
    for r in selex_recs + chip_recs + rep_recs:
        lrows.append({
            "run_id": f"map_lib_{r['id']}",
            "timestamp_utc": ts, "git_commit": git_commit, "git_dirty": git_dirty, "kernel_hash": ksha,
            "stage": "map_library", "branch": "signature-map", "role": r["group"].lower(),
            "source_id": r["id"], "source_sha256": r.get("content_hash", ""),
            "split_scope": ",".join(CHIP_CHROMS) if r["group"] == "CHIP" else "",
            "shuffle_window_nt": 100, "orders": "3,4", "mask_set": "0,1,2,3;0,1,2",
            "repro_indep_lcb95": (r.get("repro_m4") or {}).get("lower_ci", ""),
            "outcome_label": f"M4:{r.get('label_m4')}|M3:{r.get('label_m3')}",
            "notes": json.dumps({"is_main": bool(r.get("is_main")), "reason": r.get("reason")}),
        })
    for ex_item in selex_excluded:
        lrows.append({
            "run_id": f"map_lib_EXCLUDED:{ex_item['folder']}",
            "timestamp_utc": ts, "git_commit": git_commit, "git_dirty": git_dirty, "kernel_hash": ksha,
            "stage": "map_library", "branch": "signature-map", "role": "selex_excluded",
            "source_id": ex_item["folder"], "outcome_label": ex_item["reason"],
        })
    append_ledger_rows(lrows, ledger_path)
    return summary


# ---------------------------------------------------------------------------
# Part A: Signature comparisons (§4)
# ---------------------------------------------------------------------------
def _perm_pvalue_from_ranks(rank_mat: np.ndarray, n_perm: int = 99_999, seed: int = 0) -> float:
    n = rank_mat.shape[0]
    if n < 2:
        return 1.0
    obs = int(np.sum(np.diag(rank_mat)))
    rng = np.random.default_rng(seed)
    row_idx = np.arange(n)[None, :]
    base = np.arange(n, dtype=np.int64)
    n_le = done = 0
    while done < n_perm:
        b = min(10_000, n_perm - done)
        perms = rng.permuted(np.broadcast_to(base, (b, n)).copy(), axis=1)
        n_le += int(np.count_nonzero(np.sum(rank_mat[row_idx, perms], axis=1) <= obs))
        done += b
    return (1 + n_le) / float(n_perm + 1)


def _selex_batch_check(
    recs: Sequence[dict[str, Any]],
    *,
    label: str,
    n_perm: int = 9_999,
    seed: int = 0,
) -> dict[str, Any]:
    """Compare cosines between different proteins sharing vs not sharing SELEX batch."""
    n = len(recs)
    if n < 3:
        return {"label": label, "n_sigs": n, "status": "insufficient"}
    vecs = np.vstack([np.asarray(r["entries"]["M4"]["excess_vector"], dtype=np.float64) for r in recs])
    cmat = cosine_matrix(vecs, vecs)
    batches = [str(r["batch"]) for r in recs]
    prots = [str(r["protein"]) for r in recs]
    iu, ju = np.triu_indices(n, k=1)
    diff_prot = np.array([prots[i] != prots[j] for i, j in zip(iu, ju)], dtype=bool)
    iu, ju = iu[diff_prot], ju[diff_prot]
    vals = cmat[iu, ju]
    same = np.array([batches[i] == batches[j] for i, j in zip(iu, ju)], dtype=bool)
    n_same = int(np.count_nonzero(same))
    n_diff = int(np.count_nonzero(~same))
    if n_same == 0 or n_diff == 0:
        return {"label": label, "n_sigs": n, "n_same_pairs": n_same, "n_diff_pairs": n_diff, "status": "single_batch"}
    obs_same_med = float(np.median(vals[same]))
    obs_diff_med = float(np.median(vals[~same]))
    obs_same_mean = float(np.mean(vals[same]))
    obs_diff_mean = float(np.mean(vals[~same]))
    obs_diff = obs_same_mean - obs_diff_mean

    # Shuffle batch labels between proteins n_perm times.
    rng = np.random.default_rng(seed)
    b_arr = np.array(batches)
    n_ge_1s = n_ge_2s = 0
    for _ in range(n_perm):
        perm = rng.permutation(n)
        sm = b_arr[perm[iu]] == b_arr[perm[ju]]
        d = float(np.mean(vals[sm]) - np.mean(vals[~sm]))
        if d >= obs_diff - TIE_TOL:
            n_ge_1s += 1
        if abs(d) >= abs(obs_diff) - TIE_TOL:
            n_ge_2s += 1
    return {
        "label": label,
        "n_sigs": n,
        "n_batches": len(set(batches)),
        "n_same_pairs": n_same,
        "n_diff_pairs": n_diff,
        "same_batch_median": obs_same_med,
        "diff_batch_median": obs_diff_med,
        "same_batch_mean": obs_same_mean,
        "diff_batch_mean": obs_diff_mean,
        "mean_diff_same_minus_diff": obs_diff,
        "n_perm": n_perm,
        "p_one_sided_greater": (1 + n_ge_1s) / float(n_perm + 1),
        "p_two_sided": (1 + n_ge_2s) / float(n_perm + 1),
    }


def run_part_a(
    *,
    out_dir: Path = RESULTS_DIR,
    ledger_path: Path = LEDGER_PATH,
    confirm: bool = True,
    is_real: bool = True,
    n_perm_assay: int = 99_999,
    n_perm_batch: int = 9_999,
) -> dict[str, Any]:
    """Stage 2: Part A signature similarity, PR, two-assay ranks, batch check, repeats."""
    t0 = time.perf_counter()
    summary_path = out_dir / "part_a_summary.json"
    if is_real:
        refusals = check_real_stage_guards(summary_path, confirm=confirm)
        if refusals:
            raise RuntimeError(f"REFUSED (part-a): {refusals}")

    selex_recs = read_json_gz(out_dir / "library_selex.json.gz")["records"]
    chip_recs = read_json_gz(out_dir / "library_chip.json.gz")["records"]
    rep_recs = read_json_gz(out_dir / "library_reporters.json.gz")["records"]

    # Reproducible main M4 strand-pooled signatures (one per protein and assay).
    main_m4 = [r for r in selex_recs if r.get("is_main") and r.get("repro_m4_ok")] + [
        r for r in chip_recs if r.get("repro_m4_ok")
    ]
    main_m3 = [r for r in selex_recs if r.get("is_main") and r.get("repro_m3_ok")] + [
        r for r in chip_recs if r.get("repro_m3_ok")
    ]

    # 1) Full cosine matrix + average-linkage clustering on 1 - cos
    ids_m4 = [r["id"] for r in main_m4]
    vecs_m4 = np.vstack([np.asarray(r["entries"]["M4"]["excess_vector"], dtype=np.float64) for r in main_m4])
    cos_m4 = cosine_matrix(vecs_m4, vecs_m4)
    np.fill_diagonal(cos_m4, 1.0)
    dist_m4 = np.clip(1.0 - cos_m4, 0.0, 2.0)
    np.fill_diagonal(dist_m4, 0.0)
    if len(main_m4) >= 2:
        Z = sp_hier.linkage(sp_dist.squareform(dist_m4, checks=False), method="average")
        leaf_order = [int(i) for i in sp_hier.leaves_list(Z)]
        clusters_by_cut: dict[str, list[dict[str, Any]]] = {}
        for cut in (0.3, 0.5, 0.7):
            lbls = sp_hier.fcluster(Z, t=1.0 - cut, criterion="distance")
            grp: dict[int, list[str]] = {}
            for sid, cl in zip(ids_m4, lbls.tolist()):
                grp.setdefault(int(cl), []).append(sid)
            clusters_by_cut[f"cos_ge_{cut}"] = [
                {"name": "+".join(sorted(ms)) if len(ms) <= 4 else f"cluster_{ci}_n{len(ms)}", "members": sorted(ms)}
                for ci, ms in enumerate(sorted(grp.values(), key=lambda x: (-len(x), x[0])), start=1)
            ]
        linkage_list = Z.tolist()
    else:
        leaf_order = list(range(len(main_m4)))
        clusters_by_cut = {}
        linkage_list = []

    # Reporters compared ONLY with each other (single-stranded)
    rep_m4 = [r for r in rep_recs if r.get("repro_m4_ok")]
    rep_cos_m4 = None
    if rep_m4:
        rv = np.vstack([np.asarray(r["entries"]["M4"]["excess_vector"], dtype=np.float64) for r in rep_m4])
        rc = cosine_matrix(rv, rv)
        np.fill_diagonal(rc, 1.0)
        rep_cos_m4 = {"ids": [r["id"] for r in rep_m4], "matrix": rc.tolist()}
    rep_m3 = [r for r in rep_recs if r.get("repro_m3_ok")]
    rep_cos_m3 = None
    if rep_m3:
        rv3 = np.vstack([np.asarray(r["entries"]["M3"]["excess_vector"], dtype=np.float64) for r in rep_m3])
        rc3 = cosine_matrix(rv3, rv3)
        np.fill_diagonal(rc3, 1.0)
        rep_cos_m3 = {"ids": [r["id"] for r in rep_m3], "matrix": rc3.tolist()}

    # 2) Participation ratio vs exact max possible dimension for strand-pooled words
    dim_m4 = int(build_interaction_subspace_basis(4, "sym").shape[1])
    dim_m3 = int(build_interaction_subspace_basis(3, "sym").shape[1])
    selex_m4_main = [r for r in selex_recs if r.get("is_main") and r.get("repro_m4_ok")]
    chip_m4_rep = [r for r in chip_recs if r.get("repro_m4_ok")]
    selex_m3_main = [r for r in selex_recs if r.get("is_main") and r.get("repro_m3_ok")]
    chip_m3_rep = [r for r in chip_recs if r.get("repro_m3_ok")]

    def _pr_grp(recs: Sequence[dict[str, Any]], key: str) -> dict[str, Any]:
        if not recs:
            return {"n_sigs": 0, "pr": None, "singular_values": []}
        return participation_ratio(np.vstack([np.asarray(r["entries"][key]["excess_vector"], dtype=np.float64) for r in recs]))

    pr_results = {
        "M4": {"max_possible_dim": dim_m4, "combined": _pr_grp(main_m4, "M4"), "SELEX": _pr_grp(selex_m4_main, "M4"), "CHIP": _pr_grp(chip_m4_rep, "M4")},
        "M3": {"max_possible_dim": dim_m3, "combined": _pr_grp(main_m3, "M3"), "SELEX": _pr_grp(selex_m3_main, "M3"), "CHIP": _pr_grp(chip_m3_rep, "M3")},
    }

    # 3) Same protein, two assays (SELEX vs ChIP on chr1+3, M4 double-centered ranks)
    s_by_p = {r["protein"]: r for r in selex_m4_main}
    c_by_p = {r["protein"]: r for r in chip_m4_rep}
    shared_p = sorted(set(s_by_p) & set(c_by_p))
    two_assay: dict[str, Any] = {"n_shared": len(shared_p)}
    if len(shared_p) >= 2:
        sv = np.vstack([np.asarray(s_by_p[p]["entries"]["M4"]["excess_vector"], dtype=np.float64) for p in shared_p])
        cv = np.vstack([np.asarray(c_by_p[p]["entries"]["M4"]["excess_vector"], dtype=np.float64) for p in shared_p])
        cm = cosine_matrix(sv, cv)
        dcm = double_center(cm)
        rm = row_rank_matrix(dcm)
        diag_r = np.diag(rm).astype(int).tolist()
        p_all = _perm_pvalue_from_ranks(rm, n_perm=n_perm_assay, seed=derive_seed("part_a_two_assay"))
        rows_2a = [
            {
                "protein": p,
                "in_transfer22": p in TRANSFER22_SET,
                "rank_centered": diag_r[i],
                "cos_raw": float(cm[i, i]),
                "cos_centered": float(dcm[i, i]),
            }
            for i, p in enumerate(shared_p)
        ]
        t22_sub = [x for x in rows_2a if x["in_transfer22"]]
        new_sub = [x for x in rows_2a if not x["in_transfer22"]]
        two_assay.update({
            "overall": {
                "n": len(rows_2a),
                "mean_rank": float(np.mean(diag_r)),
                "top1": sum(1 for x in diag_r if x == 1),
                "top3": sum(1 for x in diag_r if x <= 3),
                "p_perm_descriptive": float(p_all),
            },
            "transfer22_subset": {
                "n": len(t22_sub),
                "mean_rank": float(np.mean([x["rank_centered"] for x in t22_sub])) if t22_sub else None,
                "top1": sum(1 for x in t22_sub if x["rank_centered"] == 1),
                "top3": sum(1 for x in t22_sub if x["rank_centered"] <= 3),
            },
            "new_proteins_subset": {
                "n": len(new_sub),
                "mean_rank": float(np.mean([x["rank_centered"] for x in new_sub])) if new_sub else None,
                "top1": sum(1 for x in new_sub if x["rank_centered"] == 1),
                "top3": sum(1 for x in new_sub if x["rank_centered"] <= 3),
            },
            "rows": rows_2a,
        })

    # 4) Batch check (SELEX main M4, different proteins)
    batch_all = _selex_batch_check(selex_m4_main, label="all_selex_main_m4", n_perm=n_perm_batch, seed=derive_seed("batch_all"))
    selex_no_t22_fam = [r for r in selex_m4_main if r["protein"] not in TRANSFER22_FAMILY_MEMBERS]
    batch_no_fam = _selex_batch_check(selex_no_t22_fam, label="t22_families_removed", n_perm=n_perm_batch, seed=derive_seed("batch_nofam"))
    selex_no_t22 = [r for r in selex_m4_main if r["protein"] not in TRANSFER22_SET]
    batch_no_t22 = _selex_batch_check(selex_no_t22, label="all_t22_removed", n_perm=n_perm_batch, seed=derive_seed("batch_not22"))

    # 5) Repeat SELEX sets of same protein vs different proteins
    all_rep_m4_selex = [r for r in selex_recs if r.get("repro_m4_ok")]
    same_vals: list[float] = []
    diff_vals: list[float] = []
    if len(all_rep_m4_selex) >= 2:
        av = np.vstack([np.asarray(r["entries"]["M4"]["excess_vector"], dtype=np.float64) for r in all_rep_m4_selex])
        ac = cosine_matrix(av, av)
        ap = [r["protein"] for r in all_rep_m4_selex]
        iu, ju = np.triu_indices(len(ap), k=1)
        for i, j in zip(iu.tolist(), ju.tolist()):
            if ap[i] == ap[j]:
                same_vals.append(float(ac[i, j]))
            else:
                diff_vals.append(float(ac[i, j]))

    def _dist_stats(xs: Sequence[float]) -> dict[str, Any]:
        if not xs:
            return {"n_pairs": 0, "median": None, "q25": None, "q75": None, "mean": None}
        a = np.asarray(xs, dtype=np.float64)
        q25, med, q75 = np.quantile(a, [0.25, 0.50, 0.75])
        return {"n_pairs": int(a.size), "median": float(med), "q25": float(q25), "q75": float(q75), "mean": float(np.mean(a))}

    repeats_stats = {
        "SELEX_M4_same_protein": _dist_stats(same_vals),
        "SELEX_M4_different_proteins": _dist_stats(diff_vals),
    }

    full_cos_path = out_dir / "part_a_cosine_m4.json.gz"
    write_json_gz(full_cos_path, {
        "ids": ids_m4,
        "leaf_order": leaf_order,
        "ordered_ids": [ids_m4[i] for i in leaf_order],
        "linkage": linkage_list,
        "cosine_matrix": cos_m4.tolist(),
    })

    git_commit = _git("rev-parse", "HEAD") if is_real else "rehearse"
    git_dirty = "false" if (is_real and not _git("status", "--porcelain")) else "true"
    ksha = kernel_sha256()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()

    summary = {
        "stage": "part_a",
        "timestamp_utc": ts,
        "git_commit": git_commit,
        "git_dirty": git_dirty,
        "kernel_sha256": ksha,
        "n_main_m4": len(main_m4),
        "n_main_m3": len(main_m3),
        "cosine_file": full_cos_path.name,
        "clusters_by_cut": clusters_by_cut,
        "reporters_m4": rep_cos_m4,
        "reporters_m3": rep_cos_m3,
        "participation_ratio": pr_results,
        "two_assay_selex_vs_chip_m4": two_assay,
        "selex_batch_check": {
            "all": batch_all,
            "t22_families_removed": batch_no_fam,
            "all_t22_removed": batch_no_t22,
        },
        "repeat_sets_selex_m4": repeats_stats,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    write_json(summary_path, summary)

    append_ledger_rows([{
        "run_id": "map_part_a",
        "timestamp_utc": ts, "git_commit": git_commit, "git_dirty": git_dirty, "kernel_hash": ksha,
        "stage": "map_part_a", "branch": "signature-map", "role": "analysis",
        "split_scope": "SELEX+CHIP(chr1,3)+REPORTERS", "orders": "3,4", "mask_set": "0,1,2,3;0,1,2",
        "n_units": len(main_m4), "outcome_label": "descriptive",
        "notes": json.dumps({
            "pr_m4": pr_results["M4"]["combined"]["pr"],
            "pr_m3": pr_results["M3"]["combined"]["pr"],
            "two_assay_n": two_assay.get("n_shared"),
            "batch_p_all": batch_all.get("p_two_sided"),
            "batch_p_nofam": batch_no_fam.get("p_two_sided"),
        }),
    }], ledger_path)
    return summary


# ---------------------------------------------------------------------------
# Part B: Window vectors, one-shot made-up check, tracks, decoys & binding (§5)
# ---------------------------------------------------------------------------
def _read_gencode_protein_coding_genes(gtf_path: Path, allowed_chroms: Sequence[str]) -> dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]:
    """Read protein_coding gene rows from GENCODE GTF(.gz) on allowed_chroms ONLY."""
    allowed_set = frozenset(allowed_chroms)
    iv_all: dict[str, list[tuple[int, int]]] = {c: [] for c in allowed_chroms}
    iv_plus: dict[str, list[tuple[int, int]]] = {c: [] for c in allowed_chroms}
    iv_minus: dict[str, list[tuple[int, int]]] = {c: [] for c in allowed_chroms}
    opener = gzip.open if gtf_path.suffix == ".gz" else open
    with opener(gtf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.split("\t")
            if len(f) < 9 or f[0] not in allowed_set or f[2] != "gene":
                continue
            m = _GENE_TYPE_RE.search(f[8])
            if m is None or m.group(1) != "protein_coding":
                continue
            c = f[0]
            s, e = int(f[3]) - 1, int(f[4])
            if e <= s:
                continue
            iv_all[c].append((s, e))
            if f[6] == "+":
                iv_plus[c].append((s, e))
            elif f[6] == "-":
                iv_minus[c].append((s, e))
    out: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]] = {}
    for c in allowed_chroms:
        out[c] = {
            "all": _merge_intervals(iv_all[c]),
            "plus": _merge_intervals(iv_plus[c]),
            "minus": _merge_intervals(iv_minus[c]),
        }
    return out


def _overlap_bp(starts: np.ndarray, ends: np.ndarray, ws: int, we: int) -> int:
    if starts.size == 0:
        return 0
    i = int(np.searchsorted(ends, ws, side="right"))
    tot = 0
    while i < starts.size and int(starts[i]) < we:
        tot += min(int(ends[i]), we) - max(int(starts[i]), ws)
        i += 1
    return tot


def _window_covariates(
    seq_code: np.ndarray,
    gene_iv: dict[str, tuple[np.ndarray, np.ndarray]],
    ws: int,
    we: int,
) -> dict[str, float]:
    n = int(seq_code.size)
    valid = seq_code < 4
    n_valid = int(np.count_nonzero(valid))
    masked_frac = 1.0 - (n_valid / float(n))
    n_c = int(np.count_nonzero(seq_code == 1))
    n_g = int(np.count_nonzero(seq_code == 2))
    gc_frac = (n_c + n_g) / float(n_valid) if n_valid > 0 else float("nan")
    # CpG observed/expected on unmasked adjacent pairs (both strands pooled).
    adj_ok = valid[:-1] & valid[1:]
    n_adj = int(np.count_nonzero(adj_ok))
    n_cg = int(np.count_nonzero(adj_ok & (seq_code[:-1] == 1) & (seq_code[1:] == 2)))
    if n_adj > 0 and (n_c + n_g) > 0:
        p_cg_sym = gc_frac / 2.0
        cpg_oe = (n_cg / float(n_adj)) / (p_cg_sym * p_cg_sym)
    else:
        cpg_oe = float("nan")
    all_bp = _overlap_bp(gene_iv["all"][0], gene_iv["all"][1], ws, we)
    plus_bp = _overlap_bp(gene_iv["plus"][0], gene_iv["plus"][1], ws, we)
    minus_bp = _overlap_bp(gene_iv["minus"][0], gene_iv["minus"][1], ws, we)
    return {
        "gc_frac": float(gc_frac),
        "cpg_oe": float(cpg_oe),
        "masked_frac": float(masked_frac),
        "gene_density": all_bp / float(n),
        "net_gene_strand": (plus_bp - minus_bp) / float(n),
        "n_upper_bp": n_valid,
    }


def _window_sig_worker(args: tuple[np.ndarray, str, int, bool]) -> dict[str, Any]:
    """Compute M3 state (both) or strand (single) vector+cov (and optional odd/even 5kb halves)."""
    seq_code, kind, seed, do_halves = args
    warnings.simplefilter("ignore", UserWarning)
    strand_mode = "both" if kind == "state" else "single"
    corp = io.corpus_from_sequences([seq_code], strand_mode=strand_mode)
    fsig = signature.build_signature(
        corp, [M3], name="w", kind=kind, control="builtin",
        unit_mode="block", block_size=BLOCK_SIZE, n_decoys=0,
        n_omnibus_boot=DEFAULT_OMNIBUS_BOOT, seed=seed,
    )
    e = fsig.entries[0]
    out: dict[str, Any] = {
        "status": e.status,
        "vec": e.excess_vector.astype(np.float64),
        "cov": e.covariance.astype(np.float64) if e.covariance is not None else np.full((64, 64), np.nan),
        "n_units": int(e.n_units),
    }
    if do_halves:
        n_blk = int(seq_code.size) // BLOCK_SIZE
        even_seqs = [seq_code[b * BLOCK_SIZE : (b + 1) * BLOCK_SIZE] for b in range(0, n_blk, 2)]
        odd_seqs = [seq_code[b * BLOCK_SIZE : (b + 1) * BLOCK_SIZE] for b in range(1, n_blk, 2)]
        for hname, hseqs, hseed in (("even", even_seqs, seed + 1), ("odd", odd_seqs, seed + 2)):
            if len(hseqs) < 2:
                out[f"status_{hname}"] = "untested"
                out[f"vec_{hname}"] = np.full(64, np.nan)
                continue
            hc = io.corpus_from_sequences(hseqs, strand_mode=strand_mode)
            hs = signature.build_signature(
                hc, [M3], name=f"w_{hname}", kind=kind, control="builtin",
                unit_ids=[f"b{i}" for i in range(len(hseqs))],
                n_decoys=0, n_omnibus_boot=DEFAULT_OMNIBUS_BOOT, seed=hseed,
            )
            he = hs.entries[0]
            out[f"status_{hname}"] = he.status
            out[f"vec_{hname}"] = he.excess_vector.astype(np.float64)
    return out


def _fit_markov1_chr(seq_code: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fit strand-symmetric 1st-order Markov transition matrix to unmasked bases."""
    valid = seq_code < 4
    pairs_ok = valid[:-1] & valid[1:]
    a = seq_code[:-1][pairs_ok].astype(np.int64)
    b = seq_code[1:][pairs_ok].astype(np.int64)
    counts = np.bincount(a * 4 + b, minlength=16).reshape(4, 4).astype(np.float64)
    # Pool forward and reverse complement transitions for strand symmetry.
    rc = np.array([3, 2, 1, 0])
    counts_rc = counts[rc][:, rc].T
    c_sym = np.maximum(counts + counts_rc, 1.0)
    trans = c_sym / c_sym.sum(axis=1, keepdims=True)
    # Stationary distribution
    w, v = np.linalg.eig(trans.T)
    idx = int(np.argmin(np.abs(w - 1.0)))
    pi = np.real(v[:, idx])
    if pi.sum() < 0:
        pi = -pi
    pi = np.maximum(pi, 1e-12)
    pi /= pi.sum()
    return pi, trans


def _markov1_gc_cpg(gc: float, cpg_oe: float = 0.25) -> tuple[np.ndarray, np.ndarray]:
    p = np.array([(1.0 - gc) / 2.0, gc / 2.0, gc / 2.0, (1.0 - gc) / 2.0], dtype=np.float64)
    m = np.tile(p, (4, 1))
    m[1, 2] *= cpg_oe
    m /= m.sum(axis=1, keepdims=True)
    return p, m


def _gen_markov_window(
    length: int,
    pi: np.ndarray,
    trans: np.ndarray,
    rng: np.random.Generator,
    mask_bool: np.ndarray,
) -> np.ndarray:
    cums = np.cumsum(trans, axis=1)
    cums[:, -1] = 1.0
    u = rng.random(length)
    out = np.empty(length, dtype=np.uint8)
    x = int(rng.choice(4, p=pi))
    out[0] = x
    for i in range(1, length):
        row = cums[x]
        ui = u[i]
        x = 0 if ui < row[0] else (1 if ui < row[1] else (2 if ui < row[2] else 3))
        out[i] = x
    if mask_bool.size == length:
        out[mask_bool] = 4
    return out


def _gen_mixed_window(length: int, rng: np.random.Generator, mask_bool: np.ndarray) -> np.ndarray:
    out = np.empty(length, dtype=np.uint8)
    pos = 0
    while pos < length:
        seg_len = int(rng.integers(2_000, 50_001))
        end = min(pos + seg_len, length)
        gc = float(rng.uniform(0.35, 0.65))
        pi, tr = _markov1_gc_cpg(gc, cpg_oe=0.25)
        cums = np.cumsum(tr, axis=1)
        cums[:, -1] = 1.0
        u = rng.random(end - pos)
        x = int(rng.choice(4, p=pi))
        out[pos] = x
        for i in range(1, end - pos):
            row = cums[x]
            ui = u[i]
            x = 0 if ui < row[0] else (1 if ui < row[1] else (2 if ui < row[2] else 3))
            out[pos + i] = x
        pos = end
    if mask_bool.size == length:
        out[mask_bool] = 4
    return out


def _project_loo_windows(
    vecs: np.ndarray,
    covs: np.ndarray,
    n_units: np.ndarray,
    w_unit: np.ndarray,
) -> dict[str, np.ndarray]:
    """Leave-other-windows-average-out projection and block-jackknife SE."""
    W = vecs.shape[0]
    w = np.asarray(w_unit, dtype=np.float64)
    ok = np.all(np.isfinite(vecs), axis=1) & np.all(np.isfinite(covs), axis=(1, 2))
    track = np.full(W, np.nan, dtype=np.float64)
    uncentered = np.full(W, np.nan, dtype=np.float64)
    se = np.full(W, np.nan, dtype=np.float64)
    pvals = np.full(W, np.nan, dtype=np.float64)

    ok_idx = np.flatnonzero(ok)
    m = ok_idx.size
    if m < 2:
        return {"track": track, "uncentered": uncentered, "se": se, "p_value": pvals}
    v_ok = vecs[ok_idx]
    c_ok = covs[ok_idx]
    nu_ok = n_units[ok_idx]

    proj = v_ok @ w
    q = np.einsum("a,mab,b->m", w, c_ok, w)
    sum_proj = float(np.sum(proj))
    sum_q = float(np.sum(q))
    mean_other = (sum_proj - proj) / float(m - 1)
    y = proj - mean_other
    var_y = np.maximum(q + (sum_q - q) / float((m - 1) ** 2), 0.0)
    se_y = np.sqrt(var_y)
    df = np.maximum(nu_ok - 1, 1).astype(np.float64)
    t_val = np.divide(y, se_y, out=np.full_like(y, np.nan), where=se_y > 0.0)
    pv = np.where(np.isfinite(t_val), 2.0 * sp_stats.t.sf(np.abs(t_val), df=df), np.nan)

    track[ok_idx] = y
    uncentered[ok_idx] = proj
    se[ok_idx] = se_y
    pvals[ok_idx] = pv
    return {"track": track, "uncentered": uncentered, "se": se, "p_value": pvals}


def _null_check_worker(args: tuple[str, int, np.ndarray, np.ndarray, np.ndarray, int]) -> dict[str, Any]:
    scenario, idx, pi, trans, mask_bool, seed = args
    rng = np.random.default_rng(seed)
    seq = _gen_markov_window(WIN_500K, pi, tr := trans, rng, mask_bool) if scenario == "plain" else _gen_mixed_window(WIN_500K, rng, mask_bool)
    return _window_sig_worker((seq, "state", seed + 1000, False))


def _run_part_b_null_check(
    chr20_code: np.ndarray,
    real_masks: Sequence[np.ndarray],
    sig_vecs: np.ndarray,
    *,
    n_windows: int = 430,
    workers: int = 8,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    pi, tr = _fit_markov1_chr(chr20_code)
    results: dict[str, Any] = {}
    for scenario in ("plain", "mixed"):
        tasks = [
            (
                scenario, i, pi, tr, real_masks[i % len(real_masks)],
                derive_seed("map_null", scenario, i),
            )
            for i in range(n_windows)
        ]
        with ProcessPoolExecutor(workers) as ex:
            outs = list(ex.map(_null_check_worker, tasks))
        vecs = np.vstack([o["vec"] for o in outs])
        covs = np.stack([o["cov"] for o in outs], axis=0)
        nu = np.asarray([o["n_units"] for o in outs], dtype=np.int64)
        n_tot = n_05 = n_01 = 0
        for s_i in range(sig_vecs.shape[0]):
            pr = _project_loo_windows(vecs, covs, nu, sig_vecs[s_i])
            pv = pr["p_value"]
            fin = np.isfinite(pv)
            n_tot += int(np.count_nonzero(fin))
            n_05 += int(np.count_nonzero(fin & (pv <= 0.05)))
            n_01 += int(np.count_nonzero(fin & (pv <= 0.01)))
        r05 = n_05 / float(n_tot) if n_tot > 0 else float("nan")
        r01 = n_01 / float(n_tot) if n_tot > 0 else float("nan")
        passed = bool(n_tot > 0 and r05 <= 0.065 and r01 <= 0.016)
        results[scenario] = {
            "n_windows": n_windows,
            "n_signatures": int(sig_vecs.shape[0]),
            "n_tests_finite": n_tot,
            "n_p_le_005": n_05,
            "rate_005": r05,
            "limit_005": 0.065,
            "n_p_le_001": n_01,
            "rate_001": r01,
            "limit_001": 0.016,
            "passed": passed,
        }
    return {
        "n_windows": n_windows,
        "n_signatures": int(sig_vecs.shape[0]),
        "plain": results["plain"],
        "mixed": results["mixed"],
        "p_values_allowed": bool(results["plain"]["passed"] and results["mixed"]["passed"]),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def _decoy_spread_ranks(
    vecs: np.ndarray,
    w_unit: np.ndarray,
    basis_q: np.ndarray,
    seed: int,
    n_random: int = 200,
    n_shuffled: int = 99,
) -> dict[str, Any]:
    """Rank track SD (ties against) against isotropic random and word-shuffled decoys."""
    ok = np.all(np.isfinite(vecs), axis=1)
    if int(np.count_nonzero(ok)) < 3:
        return {"track_sd": None, "rand_rank": None, "rand_n": n_random, "shuf_rank": None, "shuf_n": n_shuffled}
    v_ok = vecs[ok]
    v_cen = v_ok - v_ok.mean(axis=0, keepdims=True)
    own_sd = float(np.std(v_cen @ w_unit, ddof=1))

    rng = np.random.default_rng(seed)
    dim = basis_q.shape[1]
    z = rng.normal(0.0, 1.0, size=(n_random, dim))
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    w_rand = z @ basis_q.T
    rand_sds = np.std(v_cen @ w_rand.T, axis=0, ddof=1)
    rand_rank = 1 + int(np.count_nonzero(rand_sds >= own_sd - TIE_TOL))

    shuf_sds = []
    for _ in range(n_shuffled):
        wp = rng.permutation(w_unit)
        wp_proj = basis_q @ (basis_q.T @ wp)
        nrm = float(np.linalg.norm(wp_proj))
        if nrm > 0.0:
            wp_proj /= nrm
        shuf_sds.append(float(np.std(v_cen @ wp_proj, ddof=1)))
    shuf_arr = np.asarray(shuf_sds, dtype=np.float64)
    shuf_rank = 1 + int(np.count_nonzero(shuf_arr >= own_sd - TIE_TOL))
    return {
        "track_sd": own_sd,
        "rand_rank": rand_rank,
        "rand_n": n_random,
        "rand_rank_frac": rand_rank / float(n_random + 1),
        "rand_median_sd": float(np.median(rand_sds)),
        "shuf_rank": shuf_rank,
        "shuf_n": n_shuffled,
        "shuf_rank_frac": shuf_rank / float(n_shuffled + 1),
        "shuf_median_sd": float(np.median(shuf_arr)),
    }


def _count_peaks_in_windows(
    bed_path: Path,
    allowed_chroms: Sequence[str],
    win_meta: Sequence[dict[str, Any]],
    win_size: int = WIN_500K,
) -> np.ndarray:
    """Count peak summits per kept window (strictly on allowed_chroms)."""
    allowed_set = frozenset(allowed_chroms)
    idx_map = {(m["chrom"], m["start"] // win_size): i for i, m in enumerate(win_meta)}
    counts = np.zeros(len(win_meta), dtype=np.int64)
    opener = gzip.open if bed_path.suffix == ".gz" else open
    with opener(bed_path, "rt", encoding="ascii") as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith("track") or line.startswith("browser"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 10 or f[0] not in allowed_set:
                continue
            s, e = int(f[1]), int(f[2])
            po = int(f[9])
            summit = (s + po) if po >= 0 else ((s + e) // 2)
            key = (f[0], summit // win_size)
            wi = idx_map.get(key)
            if wi is not None:
                counts[wi] += 1
    return counts


def run_part_b(
    *,
    hg38_fasta: Path = HG38_FASTA_GZ,
    gtf_path: Path = GENCODE_GTF_GZ,
    chip_dir: Path = CHIP_DOWNLOADS,
    out_dir: Path = RESULTS_DIR,
    ledger_path: Path = LEDGER_PATH,
    map_chroms: Sequence[str] = MAP_CHROMS,
    workers: int = 8,
    confirm: bool = True,
    is_real: bool = True,
    n_null_windows: int = 430,
    n_null_sigs: int = 20,
    n_perm_binding: int = 99_999,
) -> dict[str, Any]:
    """Stage 3: Part B window vectors, one-shot made-up check, tracks, decoys & binding test."""
    t_all = time.perf_counter()
    summary_path = out_dir / "part_b_summary.json"
    if is_real:
        if not set(map_chroms) <= MAP_CHROM_SET:
            raise RuntimeError(f"REFUSED (part-b): disallowed map_chroms {list(map_chroms)}")
        refusals = check_real_stage_guards(summary_path, confirm=confirm)
        if refusals:
            raise RuntimeError(f"REFUSED (part-b): {refusals}")
    workers = max(1, min(int(workers), 10))

    # Load frozen library (must already exist!)
    selex_recs = read_json_gz(out_dir / "library_selex.json.gz")["records"]
    chip_recs = read_json_gz(out_dir / "library_chip.json.gz")["records"]
    rep_recs = read_json_gz(out_dir / "library_reporters.json.gz")["records"]

    # 1) Load map chromosomes ONLY + GENCODE protein_coding genes on map chromosomes ONLY
    t0 = time.perf_counter()
    genome_m = load_allowed_genome(hg38_fasta, map_chroms)
    genes_m = _read_gencode_protein_coding_genes(gtf_path, map_chroms)

    win_500_meta: list[dict[str, Any]] = []
    win_500_seqs: list[np.ndarray] = []
    win_1m_meta: list[dict[str, Any]] = []
    win_1m_seqs: list[np.ndarray] = []
    chr20_code = None

    for chrom in map_chroms:
        if chrom not in genome_m:
            continue
        code = _CODE_UPPER_ONLY[genome_m[chrom]]
        if chrom == "chr20":
            chr20_code = code.copy()
        n5 = int(code.size) // WIN_500K
        for wi in range(n5):
            ws, we = wi * WIN_500K, (wi + 1) * WIN_500K
            seg = code[ws:we]
            cov = _window_covariates(seg, genes_m[chrom], ws, we)
            if cov["n_upper_bp"] >= MIN_UPPER_BP:
                win_500_meta.append({"chrom": chrom, "start": ws, "end": we, **cov})
                win_500_seqs.append(seg.copy())
        n1m = int(code.size) // WIN_1M
        for wi in range(n1m):
            ws, we = wi * WIN_1M, (wi + 1) * WIN_1M
            seg = code[ws:we]
            cov = _window_covariates(seg, genes_m[chrom], ws, we)
            if cov["n_upper_bp"] >= MIN_UPPER_BP:
                win_1m_meta.append({"chrom": chrom, "start": ws, "end": we, **cov})
                win_1m_seqs.append(seg.copy())

    if chr20_code is None and win_500_seqs:
        chr20_code = win_500_seqs[0].copy()
    real_masks = [s >= 4 for s in win_500_seqs]

    # Drop genome BEFORE launching worker pools (15 GB RAM limit).
    del genome_m, genes_m
    gc.collect()
    t_load = time.perf_counter() - t0

    # 2) Build window vectors once (500 kb state+strand+halves, 1 Mb state+strand)
    t0 = time.perf_counter()
    with ProcessPoolExecutor(workers) as ex:
        st_500 = list(ex.map(
            _window_sig_worker,
            [(s, "state", derive_seed("w500_st", i), True) for i, s in enumerate(win_500_seqs)],
        ))
        sr_500 = list(ex.map(
            _window_sig_worker,
            [(s, "strand", derive_seed("w500_sr", i), True) for i, s in enumerate(win_500_seqs)],
        ))
        st_1m = list(ex.map(
            _window_sig_worker,
            [(s, "state", derive_seed("w1m_st", i), False) for i, s in enumerate(win_1m_seqs)],
        ))
        sr_1m = list(ex.map(
            _window_sig_worker,
            [(s, "strand", derive_seed("w1m_sr", i), False) for i, s in enumerate(win_1m_seqs)],
        ))

    def _pack(outs: Sequence[dict[str, Any]], with_halves: bool) -> dict[str, np.ndarray]:
        d = {
            "vecs": np.vstack([o["vec"] for o in outs]),
            "covs": np.stack([o["cov"] for o in outs], axis=0),
            "n_units": np.asarray([o["n_units"] for o in outs], dtype=np.int64),
        }
        if with_halves:
            d["vecs_even"] = np.vstack([o["vec_even"] for o in outs])
            d["vecs_odd"] = np.vstack([o["vec_odd"] for o in outs])
        return d

    p_st5 = _pack(st_500, True)
    p_sr5 = _pack(sr_500, True)
    p_st1 = _pack(st_1m, False)
    p_sr1 = _pack(sr_1m, False)
    del win_500_seqs, win_1m_seqs, st_500, sr_500, st_1m, sr_1m
    gc.collect()
    t_win = time.perf_counter() - t0

    wv5_path = out_dir / "window_vectors_500kb.npz"
    wv1_path = out_dir / "window_vectors_1mb.npz"
    np.savez_compressed(
        wv5_path,
        state_vecs=p_st5["vecs"], state_covs=p_st5["covs"], state_n_units=p_st5["n_units"],
        state_even=p_st5["vecs_even"], state_odd=p_st5["vecs_odd"],
        strand_vecs=p_sr5["vecs"], strand_covs=p_sr5["covs"], strand_n_units=p_sr5["n_units"],
        strand_even=p_sr5["vecs_even"], strand_odd=p_sr5["vecs_odd"],
    )
    np.savez_compressed(
        wv1_path,
        state_vecs=p_st1["vecs"], state_covs=p_st1["covs"], state_n_units=p_st1["n_units"],
        strand_vecs=p_sr1["vecs"], strand_covs=p_sr1["covs"], strand_n_units=p_sr1["n_units"],
    )
    check_file_size(wv5_path)
    check_file_size(wv1_path)

    # 3) One-shot made-up sequence check (NO TUNING, NO RERUN!)
    prot_m3_recs = [r for r in selex_recs if r.get("is_main") and r.get("repro_m3_ok")] + [
        r for r in chip_recs if r.get("repro_m3_ok")
    ]
    rep_m3_recs = [r for r in rep_recs if r.get("is_main") and r.get("repro_m3_anti_ok")]

    rng_pick = np.random.default_rng(derive_seed("null_check_pick_sigs"))
    k_pick = min(n_null_sigs, len(prot_m3_recs))
    pick_idx = sorted(int(i) for i in rng_pick.choice(len(prot_m3_recs), size=k_pick, replace=False)) if k_pick > 0 else []
    null_sig_vecs = unit_rows(np.vstack([
        np.asarray(prot_m3_recs[i]["entries"]["M3"]["excess_vector"], dtype=np.float64) for i in pick_idx
    ])) if pick_idx else np.empty((0, 64))
    null_check = _run_part_b_null_check(
        chr20_code, real_masks, null_sig_vecs, n_windows=n_null_windows, workers=workers,
    )
    null_check["picked_signature_ids"] = [prot_m3_recs[i]["id"] for i in pick_idx]
    p_allowed = bool(null_check["p_values_allowed"])

    # 4) Build all tracks + diagnostics
    t0 = time.perf_counter()
    basis_sym = build_interaction_subspace_basis(3, "sym")
    basis_anti = build_interaction_subspace_basis(3, "anti")
    rc3 = masks.build_rc_word_perm(3)

    cov_mat = np.column_stack([
        [m["gc_frac"] for m in win_500_meta],
        [m["cpg_oe"] for m in win_500_meta],
        [m["masked_frac"] for m in win_500_meta],
        [m["gene_density"] for m in win_500_meta],
    ]).astype(np.float64)
    net_strand = np.asarray([m["net_gene_strand"] for m in win_500_meta], dtype=np.float64)

    # Map 1 Mb window index for each 500 kb window
    m1_idx_map = {(m["chrom"], m["start"] // WIN_1M): i for i, m in enumerate(win_1m_meta)}
    w5_to_1m = np.asarray([m1_idx_map.get((m["chrom"], m["start"] // WIN_1M), -1) for m in win_500_meta], dtype=np.int64)

    track_specs: list[tuple[dict[str, Any], str, np.ndarray]] = []
    for r in prot_m3_recs:
        v = np.asarray(r["entries"]["M3"]["excess_vector"], dtype=np.float64)
        nrm = float(np.linalg.norm(v))
        if nrm > 0.0:
            track_specs.append((r, "protein", v / nrm))
    for r in rep_m3_recs:
        v = np.asarray(r["entries"]["M3"]["excess_vector"], dtype=np.float64)
        va = 0.5 * (v - v[rc3])
        nrm = float(np.linalg.norm(va))
        if nrm > 0.0:
            track_specs.append((r, "reporter", va / nrm))

    tracks_out: list[dict[str, Any]] = []
    track_vals_mat: list[np.ndarray] = []
    track_resid_mat: list[np.ndarray] = []
    track_uncent_mat: list[np.ndarray] = []
    track_se_mat: list[np.ndarray] = []
    track_p_mat: list[np.ndarray] = []

    for rec, ttype, w_u in track_specs:
        p5 = p_st5 if ttype == "protein" else p_sr5
        p1 = p_st1 if ttype == "protein" else p_sr1
        bq = basis_sym if ttype == "protein" else basis_anti

        proj = _project_loo_windows(p5["vecs"], p5["covs"], p5["n_units"], w_u)
        proj1 = _project_loo_windows(p1["vecs"], p1["covs"], p1["n_units"], w_u)
        y = proj["track"]
        track_vals_mat.append(y)
        track_uncent_mat.append(proj["uncentered"])
        track_se_mat.append(proj["se"])
        track_p_mat.append(proj["p_value"])

        # Odd vs even 5 kb agreement raised with Spearman-Brown 2r/(1+r)
        te = p5["vecs_even"] @ w_u
        to = p5["vecs_odd"] @ w_u
        r_oe = _safe_corr(te, to)
        r_sb = (2.0 * r_oe / (1.0 + r_oe)) if (math.isfinite(r_oe) and r_oe > -0.999999) else float("nan")
        shown = bool(math.isfinite(r_sb) and r_sb >= MIN_REPRO)

        # Correlation with 1 Mb track
        has1 = (w5_to_1m >= 0) & np.isfinite(y)
        y1_aligned = np.where(w5_to_1m >= 0, proj1["track"][np.maximum(w5_to_1m, 0)], np.nan)
        r_1mb = _safe_corr(y[has1], y1_aligned[has1]) if np.any(has1) else float("nan")

        # Decoy spread ranks
        decoys = _decoy_spread_ranks(p5["vecs"], w_u, bq, seed=derive_seed("track_decoy", rec["id"]))

        # Plain explanations OLS & correlations
        ok_cov = np.isfinite(y) & np.all(np.isfinite(cov_mat), axis=1)
        resid_full = np.full_like(y, np.nan)
        r2_plain = float("nan")
        if int(np.count_nonzero(ok_cov)) >= 6:
            res_ok, r2_plain = _ols_residuals_and_r2(y[ok_cov], cov_mat[ok_cov])
            resid_full[ok_cov] = res_ok
        track_resid_mat.append(resid_full)

        r_net_gene = _safe_corr(y, net_strand) if ttype == "reporter" else None
        tracks_out.append({
            "id": rec["id"],
            "group": rec["group"],
            "protein": rec.get("protein", rec.get("name")),
            "track_type": ttype,
            "shown_in_main_map": shown,
            "half_half_r": r_oe,
            "spearman_brown_r": r_sb,
            "corr_1mb": r_1mb,
            "decoys": decoys,
            "plain_corr": {
                "gc_frac": _safe_corr(y, cov_mat[:, 0]),
                "cpg_oe": _safe_corr(y, cov_mat[:, 1]),
                "masked_frac": _safe_corr(y, cov_mat[:, 2]),
                "gene_density": _safe_corr(y, cov_mat[:, 3]),
                "r2_joint": r2_plain,
            },
            "corr_net_gene_strand": r_net_gene,
        })

    bh_q_mat = bh_adjust(np.vstack(track_p_mat)) if (p_allowed and track_p_mat) else None

    # Save track matrices compactly
    tracks_npz = out_dir / "part_b_tracks.npz"
    save_kw: dict[str, Any] = {
        "track_ids": np.asarray([t["id"] for t in tracks_out]),
        "values": np.vstack(track_vals_mat) if track_vals_mat else np.empty((0, len(win_500_meta))),
        "uncentered": np.vstack(track_uncent_mat) if track_uncent_mat else np.empty((0, len(win_500_meta))),
        "se": np.vstack(track_se_mat) if track_se_mat else np.empty((0, len(win_500_meta))),
        "residualized": np.vstack(track_resid_mat) if track_resid_mat else np.empty((0, len(win_500_meta))),
    }
    if p_allowed and bh_q_mat is not None:
        save_kw["p_values"] = np.vstack(track_p_mat)
        save_kw["q_values_bh"] = bh_q_mat
    np.savez_compressed(tracks_npz, **save_kw)
    check_file_size(tracks_npz)

    # 5) Does a track follow real binding? (SELEX tracks with ChIP peak file on map_chroms)
    bed_by_prot = {
        p.name.split("_")[0]: p
        for p in sorted(chip_dir.glob("*.bed.gz"))
        if not any(tok in p.name for tok in EXCLUDED_CHIP_TOKENS)
    }
    if not bed_by_prot:
        bed_by_prot = {
            p.name.split("_")[0]: p
            for p in sorted(chip_dir.glob("*.bed"))
            if not any(tok in p.name for tok in EXCLUDED_CHIP_TOKENS)
        }
    matched_selex: list[tuple[int, str, Path]] = []
    for ti, tinfo in enumerate(tracks_out):
        if tinfo["group"] == "SELEX" and tinfo["protein"] in bed_by_prot:
            matched_selex.append((ti, tinfo["protein"], bed_by_prot[tinfo["protein"]]))

    binding: dict[str, Any] = {"n_matched": len(matched_selex)}
    if len(matched_selex) >= 2:
        ok_all_cov = np.all(np.isfinite(cov_mat), axis=1)
        t_res_list = []
        pk_res_list = []
        m_prots = []
        dropped_const_peaks: list[str] = []
        for ti, prot, bp in matched_selex:
            tr_r = track_resid_mat[ti]
            pk_cnt = _count_peaks_in_windows(bp, map_chroms, win_500_meta, WIN_500K)
            lp = np.log1p(pk_cnt.astype(np.float64))
            ok_pk = ok_all_cov & np.isfinite(lp) & np.isfinite(tr_r)
            if int(np.count_nonzero(ok_pk)) < 6 or float(np.std(lp[ok_pk])) <= 0.0:
                dropped_const_peaks.append(prot)
                continue
            pk_res_full = np.full_like(lp, np.nan)
            pk_res_ok, _ = _ols_residuals_and_r2(lp[ok_pk], cov_mat[ok_pk])
            if float(np.std(pk_res_ok)) <= 1e-12:
                dropped_const_peaks.append(prot)
                continue
            pk_res_full[ok_pk] = pk_res_ok
            t_res_list.append(tr_r)
            pk_res_list.append(pk_res_full)
            m_prots.append(prot)
        nb = len(m_prots)
        if nb >= 2:
            cmat_b = np.empty((nb, nb), dtype=np.float64)
            for i in range(nb):
                for j in range(nb):
                    cmat_b[i, j] = _safe_corr(pk_res_list[i], t_res_list[j])
            rm_b = row_rank_matrix(cmat_b)
            diag_b = np.diag(rm_b).astype(int).tolist()
            p_b = _perm_pvalue_from_ranks(rm_b, n_perm=n_perm_binding, seed=derive_seed("binding_perm"))
            verdict_text = (
                "tracks relate to binding"
                if p_b <= 0.05
                else "tracks show sequence texture, not where proteins bind"
            )
            binding = {
                "n_matched": nb,
                "dropped_constant_or_sparse": dropped_const_peaks,
                "proteins": m_prots,
                "mean_rank": float(np.mean(diag_b)),
                "top1_count": sum(1 for x in diag_b if x == 1),
                "top3_count": sum(1 for x in diag_b if x <= 3),
                "ranks": diag_b,
                "diag_corr": [float(cmat_b[i, i]) for i in range(nb)],
                "p_value_one_sided": float(p_b),
                "n_perm": n_perm_binding,
                "wording": verdict_text,
            }
    t_tracks = time.perf_counter() - t0

    git_commit = _git("rev-parse", "HEAD") if is_real else "rehearse"
    git_dirty = "false" if (is_real and not _git("status", "--porcelain")) else "true"
    ksha = kernel_sha256()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()

    summary = {
        "stage": "part_b",
        "timestamp_utc": ts,
        "git_commit": git_commit,
        "git_dirty": git_dirty,
        "kernel_sha256": ksha,
        "map_chroms": list(map_chroms),
        "n_windows_500kb": len(win_500_meta),
        "n_windows_1mb": len(win_1m_meta),
        "n_tracks_total": len(tracks_out),
        "n_tracks_shown": sum(1 for t in tracks_out if t["shown_in_main_map"]),
        "p_values_allowed": p_allowed,
        "null_check": null_check,
        "binding_test": binding,
        "timings_s": {
            "load_genome_and_gtf": round(t_load, 2),
            "window_vectors": round(t_win, 2),
            "null_check": round(null_check["elapsed_s"], 2),
            "tracks_and_binding": round(t_tracks, 2),
            "total": round(time.perf_counter() - t_all, 2),
        },
        "files": {
            "window_vectors_500kb": wv5_path.name,
            "window_vectors_1mb": wv1_path.name,
            "tracks": tracks_npz.name,
        },
        "windows_500kb": win_500_meta,
        "tracks": tracks_out,
    }
    write_json(summary_path, summary)

    # Ledger rows: null check + 1 row per track (not per window) + binding test
    lrows: list[dict[str, Any]] = [{
        "run_id": "map_part_b_null_check",
        "timestamp_utc": ts, "git_commit": git_commit, "git_dirty": git_dirty, "kernel_hash": ksha,
        "stage": "map_null_check", "branch": "signature-map", "role": "calibration",
        "split_scope": ",".join(map_chroms), "shuffle_window_nt": 100, "orders": "3", "mask_set": "0,1,2",
        "n_units": n_null_windows,
        "outcome_label": "pass_p_values_allowed" if p_allowed else "fail_no_p_values",
        "notes": json.dumps({"plain": null_check["plain"], "mixed": null_check["mixed"]}),
    }]
    for t in tracks_out:
        lrows.append({
            "run_id": f"map_track_{t['id']}",
            "timestamp_utc": ts, "git_commit": git_commit, "git_dirty": git_dirty, "kernel_hash": ksha,
            "stage": "map_track", "branch": "signature-map", "role": t["track_type"],
            "source_id": t["id"], "split_scope": ",".join(map_chroms), "shuffle_window_nt": 100,
            "orders": "3", "mask_set": "0,1,2", "n_units": len(win_500_meta),
            "repro_split_desc": t["spearman_brown_r"],
            "decoy_perm_N_surv": t["decoys"]["shuf_n"],
            "decoy_perm_rank_p": t["decoys"].get("shuf_rank_frac", ""),
            "decoy_rand_N": t["decoys"]["rand_n"],
            "decoy_rand_rank_p": t["decoys"].get("rand_rank_frac", ""),
            "outcome_label": "shown" if t["shown_in_main_map"] else "not_shown_low_half_agreement",
        })
    lrows.append({
        "run_id": "map_part_b_binding",
        "timestamp_utc": ts, "git_commit": git_commit, "git_dirty": git_dirty, "kernel_hash": ksha,
        "stage": "map_binding", "branch": "signature-map", "role": "analysis",
        "split_scope": ",".join(map_chroms), "orders": "3", "mask_set": "0,1,2",
        "n_units": binding.get("n_matched", 0),
        "p_proj_adj": binding.get("p_value_one_sided", ""),
        "outcome_label": binding.get("wording", "insufficient"),
    })
    append_ledger_rows(lrows, ledger_path)
    return summary
