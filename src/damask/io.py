"""Sequence encoding and corpus I/O for Damask.

Supports FASTA (``.fa``, ``.fna``, ``.fasta``), FASTQ (``.fq``, ``.fastq``),
and plain one-sequence-per-line text files, with transparent ``.gz``
decompression, ``\\r\\n`` stripping, RNA ``U/u -> T (3)`` translation,
soft-masking policy (``"upper"`` or ``"mask"``), optional sequence
deduplication, and 5'/3' adapter trimming into contiguous CSR ``Corpus``
containers.
"""

from __future__ import annotations

import gzip
import io
import os
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import TextIO

import numpy as np

from damask.types import (
    BASE_A,
    BASE_C,
    BASE_G,
    BASE_INVALID,
    BASE_T,
    Corpus,
    LowercasePolicy,
    StrandMode,
)


def _build_lut(lowercase_policy: LowercasePolicy) -> np.ndarray:
    lut = np.full(256, BASE_INVALID, dtype=np.uint8)
    lut[ord("A")] = BASE_A
    lut[ord("C")] = BASE_C
    lut[ord("G")] = BASE_G
    lut[ord("T")] = BASE_T
    lut[ord("U")] = BASE_T
    if lowercase_policy == "upper":
        lut[ord("a")] = BASE_A
        lut[ord("c")] = BASE_C
        lut[ord("g")] = BASE_G
        lut[ord("t")] = BASE_T
        lut[ord("u")] = BASE_T
    elif lowercase_policy != "mask":
        raise ValueError(f"Invalid lowercase_policy: {lowercase_policy!r}")
    lut.setflags(write=False)
    return lut


_LUT_UPPER: np.ndarray = _build_lut("upper")
_LUT_MASK: np.ndarray = _build_lut("mask")


def encode_sequence(
    seq: str,
    lowercase_policy: LowercasePolicy = "upper",
) -> np.ndarray:
    """Encode a DNA/RNA string into a contiguous ``uint8`` array.

    Encoding: ``A=0, C=1, G=2, T/U=3``, all other/ambiguous bases (and
    lowercase bases when ``lowercase_policy == "mask"``) map to ``255``.
    """
    if lowercase_policy == "upper":
        lut = _LUT_UPPER
    elif lowercase_policy == "mask":
        lut = _LUT_MASK
    else:
        raise ValueError(f"Invalid lowercase_policy: {lowercase_policy!r}")

    if not seq:
        return np.empty(0, dtype=np.uint8)

    # Non-ASCII code points become '?' (0x3F), which maps to BASE_INVALID (255).
    raw = seq.encode("ascii", errors="replace")
    arr = np.frombuffer(raw, dtype=np.uint8)
    return np.ascontiguousarray(lut[arr], dtype=np.uint8)


def _coerce_optional_1d(
    values: Sequence[int | float] | np.ndarray | None,
    name: str,
    n_expected: int,
    *,
    is_float: bool,
) -> np.ndarray | None:
    if values is None:
        return None
    if is_float:
        arr = np.asarray(values, dtype=np.float64)
    else:
        raw = np.asarray(values)
        if raw.dtype in (np.int32, np.int64):
            arr = np.ascontiguousarray(raw)
        elif np.issubdtype(raw.dtype, np.integer):
            arr = np.asarray(raw, dtype=np.int64)
        else:
            raise TypeError(f"Corpus.{name} must have an integer dtype, got {raw.dtype}")
    if arr.ndim != 1 or len(arr) != n_expected:
        raise ValueError(f"Corpus.{name} must be 1D with length {n_expected}, got shape {arr.shape}")
    return arr


def _validate_trim(val: int, name: str) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise TypeError(f"{name} must be an integer, got {val!r}")
    out = int(val)
    if out < 0:
        raise ValueError(f"{name} must be >= 0, got {out}")
    return out


def corpus_from_sequences(
    seqs: Iterable[str | np.ndarray],
    seq_ids: Sequence[str] | None = None,
    *,
    strand_mode: StrandMode = "both",
    lowercase_policy: LowercasePolicy = "upper",
    dedup_sequences: bool = False,
    trim_5p: int = 0,
    trim_3p: int = 0,
    labels: Sequence[int] | np.ndarray | None = None,
    covariates: Sequence[float] | np.ndarray | None = None,
    strata: Sequence[int] | np.ndarray | None = None,
) -> Corpus:
    """Pack an iterable of DNA/RNA strings or ``uint8`` arrays into a CSR ``Corpus``.

    Trimming (``trim_5p``, ``trim_3p``) is applied after encoding and before
    optional deduplication (``dedup_sequences=True``). On deduplication, the
    first occurrence of each unique encoded trimmed sequence is retained along
    with its matching ``seq_id``, ``labels``, ``covariates``, and ``strata``.
    """
    if strand_mode not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {strand_mode!r}")
    if lowercase_policy not in ("upper", "mask"):
        raise ValueError(f"Invalid lowercase_policy: {lowercase_policy!r}")
    t5 = _validate_trim(trim_5p, "trim_5p")
    t3 = _validate_trim(trim_3p, "trim_3p")

    seq_list = list(seqs)
    n_in = len(seq_list)

    if seq_ids is None:
        ids_in = [f"seq_{i}" for i in range(n_in)]
    else:
        ids_in = [str(s) for s in seq_ids]
        if len(ids_in) != n_in:
            raise ValueError(f"len(seq_ids)={len(ids_in)} must equal len(seqs)={n_in}")

    labels_arr = _coerce_optional_1d(labels, "labels", n_in, is_float=False)
    cov_arr = _coerce_optional_1d(covariates, "covariates", n_in, is_float=True)
    strata_arr = _coerce_optional_1d(strata, "strata", n_in, is_float=False)

    encoded: list[np.ndarray] = []
    kept_ids: list[str] = []
    kept_indices: list[int] = []
    seen: set[bytes] = set()

    for idx, item in enumerate(seq_list):
        if isinstance(item, str):
            enc = encode_sequence(item, lowercase_policy=lowercase_policy)
        elif isinstance(item, np.ndarray):
            if item.ndim != 1 or item.dtype != np.uint8:
                raise ValueError(
                    f"Encoded sequence at index {idx} must be 1D uint8, "
                    f"got shape={item.shape}, dtype={item.dtype}"
                )
            enc = np.ascontiguousarray(item, dtype=np.uint8)
        else:
            raise TypeError(
                f"Expected str or 1D uint8 ndarray at index {idx}, got {type(item).__name__}"
            )

        if t5 > 0 or t3 > 0:
            end = len(enc) - t3
            if end <= t5:
                enc = np.empty(0, dtype=np.uint8)
            else:
                enc = np.ascontiguousarray(enc[t5:end], dtype=np.uint8)

        if dedup_sequences:
            key = enc.tobytes()
            if key in seen:
                continue
            seen.add(key)

        encoded.append(enc)
        kept_ids.append(ids_in[idx])
        kept_indices.append(idx)

    n_out = len(encoded)
    offsets = np.empty(n_out + 1, dtype=np.int64)
    offsets[0] = 0
    if n_out > 0:
        lengths = np.fromiter((len(a) for a in encoded), dtype=np.int64, count=n_out)
        np.cumsum(lengths, dtype=np.int64, out=offsets[1:])
        total_bases = int(offsets[-1])
        concat_bases = np.empty(total_bases, dtype=np.uint8)
        for i, a in enumerate(encoded):
            if len(a) > 0:
                concat_bases[offsets[i] : offsets[i + 1]] = a
    else:
        concat_bases = np.empty(0, dtype=np.uint8)

    if dedup_sequences and n_out != n_in:
        idx_arr = np.asarray(kept_indices, dtype=np.intp)
        if labels_arr is not None:
            labels_arr = np.ascontiguousarray(labels_arr[idx_arr])
        if cov_arr is not None:
            cov_arr = np.ascontiguousarray(cov_arr[idx_arr])
        if strata_arr is not None:
            strata_arr = np.ascontiguousarray(strata_arr[idx_arr])

    return Corpus(
        concat_bases=concat_bases,
        offsets=offsets,
        seq_ids=tuple(kept_ids),
        strand_mode=strand_mode,
        labels=labels_arr,
        covariates=cov_arr,
        strata=strata_arr,
    )


def _is_gzip_file(path: Path) -> bool:
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return magic == b"\x1f\x8b"


def _open_text_maybe_gz(path: Path) -> TextIO:
    if _is_gzip_file(path):
        return gzip.open(path, mode="rt", encoding="ascii", errors="replace", newline="")
    return open(path, mode="rt", encoding="ascii", errors="replace", newline="")


def _detect_format(path: Path, first_line: str) -> str:
    if first_line.startswith(">"):
        return "fasta"
    if first_line.startswith("@"):
        return "fastq"
    # Fall back to filename suffixes (stripping trailing .gz if present).
    suffixes = [s.lower() for s in path.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    ext = suffixes[-1] if suffixes else ""
    if ext in (".fa", ".fna", ".fasta"):
        return "fasta"
    if ext in (".fq", ".fastq"):
        return "fastq"
    return "plain"


def _parse_fasta(fh: TextIO, first_line: str, stem: str) -> tuple[list[str], list[str]]:
    seqs: list[str] = []
    ids: list[str] = []
    cur_id: str | None = None
    chunks: list[str] = []

    def _flush() -> None:
        nonlocal cur_id, chunks
        if cur_id is not None:
            ids.append(cur_id)
            seqs.append("".join(chunks))
            chunks = []

    def _handle_line(raw_line: str) -> None:
        nonlocal cur_id
        line = raw_line.strip()
        if not line:
            return
        if line.startswith(">"):
            _flush()
            header = line[1:].strip()
            cur_id = header.split()[0] if header else f"{stem}_{len(ids)}"
        else:
            if cur_id is None:
                raise ValueError(f"FASTA sequence line encountered before '>' header: {line!r}")
            chunks.append(line)

    _handle_line(first_line)
    for line in fh:
        _handle_line(line)
    _flush()
    return seqs, ids


def _parse_fastq(fh: TextIO, first_line: str, stem: str) -> tuple[list[str], list[str]]:
    seqs: list[str] = []
    ids: list[str] = []

    def _next_nonempty(initial: str | None = None) -> str | None:
        if initial is not None:
            stripped = initial.rstrip("\r\n")
            if stripped:
                return stripped
        for raw in fh:
            stripped = raw.rstrip("\r\n")
            if stripped:
                return stripped
        return None

    header_line = _next_nonempty(first_line)
    while header_line is not None:
        if not header_line.startswith("@"):
            raise ValueError(f"Expected FASTQ '@' header line, got {header_line!r}")
        header = header_line[1:].strip()
        seq_id = header.split()[0] if header else f"{stem}_{len(ids)}"

        seq_raw = fh.readline()
        plus_raw = fh.readline()
        qual_raw = fh.readline()
        if seq_raw == "" or plus_raw == "" or qual_raw == "":
            raise ValueError(f"Truncated FASTQ record for {seq_id!r}")

        seq_line = seq_raw.rstrip("\r\n")
        plus_line = plus_raw.rstrip("\r\n")
        qual_line = qual_raw.rstrip("\r\n")
        if not plus_line.startswith("+"):
            raise ValueError(f"Expected FASTQ '+' separator line for {seq_id!r}, got {plus_line!r}")
        if len(seq_line) != len(qual_line):
            raise ValueError(
                f"FASTQ sequence length ({len(seq_line)}) != quality length "
                f"({len(qual_line)}) for {seq_id!r}"
            )
        ids.append(seq_id)
        seqs.append(seq_line)
        header_line = _next_nonempty()

    return seqs, ids


def _parse_plain(fh: TextIO, first_line: str, stem: str) -> tuple[list[str], list[str]]:
    seqs: list[str] = []
    ids: list[str] = []

    def _handle(raw_line: str) -> None:
        line = raw_line.strip()
        if not line:
            return
        ids.append(f"{stem}_{len(ids)}")
        seqs.append(line)

    _handle(first_line)
    for line in fh:
        _handle(line)
    return seqs, ids


def _read_single_file(path: Path) -> tuple[list[str], list[str]]:
    with _open_text_maybe_gz(path) as fh:
        first_line = ""
        for raw in fh:
            if raw.strip():
                first_line = raw
                break
        if not first_line:
            return [], []

        fmt = _detect_format(path, first_line.lstrip())
        stem = path.name
        if fmt == "fasta":
            return _parse_fasta(fh, first_line, stem)
        if fmt == "fastq":
            return _parse_fastq(fh, first_line, stem)
        return _parse_plain(fh, first_line, stem)


def load_corpus(
    paths: str | os.PathLike[str] | Sequence[str | os.PathLike[str]],
    *,
    strand_mode: StrandMode = "both",
    lowercase_policy: LowercasePolicy = "upper",
    dedup_sequences: bool = False,
    trim_5p: int = 0,
    trim_3p: int = 0,
    labels: Sequence[int] | np.ndarray | None = None,
    covariates: Sequence[float] | np.ndarray | None = None,
    strata: Sequence[int] | np.ndarray | None = None,
) -> Corpus:
    """Load one or more FASTA/FASTQ/plain-text (optionally ``.gz``) files into a ``Corpus``.

    Supports ``.fa/.fna/.fasta``, ``.fq/.fastq``, plain one-sequence-per-line
    text files, transparent gzip decompression, ``\\r\\n`` stripping, RNA
    ``U/u -> T``, soft-masking (``"upper"`` or ``"mask"``), optional sequence
    deduplication, and 5'/3' adapter trimming.
    """
    if isinstance(paths, (str, os.PathLike)):
        path_list = [Path(paths)]
    else:
        path_list = [Path(p) for p in paths]

    all_seqs: list[str] = []
    all_ids: list[str] = []
    for p in path_list:
        seqs, ids = _read_single_file(p)
        all_seqs.extend(seqs)
        all_ids.extend(ids)

    return corpus_from_sequences(
        all_seqs,
        seq_ids=all_ids,
        strand_mode=strand_mode,
        lowercase_policy=lowercase_policy,
        dedup_sequences=dedup_sequences,
        trim_5p=trim_5p,
        trim_3p=trim_3p,
        labels=labels,
        covariates=covariates,
        strata=strata,
    )


__all__ = [
    "corpus_from_sequences",
    "encode_sequence",
    "load_corpus",
]
