"""Annotation-guided genomic window extraction for Damask contrasts.

Turns a reference genome FASTA (plain or ``.gz``, streamed one chromosome at a
time) and a GFF3, GTF, or BED annotation file (plain or ``.gz``) into clean,
composition-matched, labelled equal-length sequence windows ready for
:func:`damask.pipeline.scan_contrast` or ``damask contrast``.

Cleaning pipeline (applied strictly in order):
  1. Drop any region/window where classes A and B overlap.
  2. Cut non-overlapping equal-length windows lying wholly inside each feature.
  3. Drop windows containing ``N``/ambiguous bases or soft-masked lowercase
     repeats (unless ``keep_repeats=True``).
  4. Orient to the gene's strand (reverse-complement ``-`` strand windows) when
     both classes are stranded (``strand_mode="single"``); otherwise leave on
     the reference strand with ``strand_mode="both"``.
  5. Keep at most ``per_gene`` windows per gene (or per intergenic gap) per
     class, chosen deterministically from ``seed`` (default ``1``; emits a
     ``UserWarning`` if ``per_gene > 1``).
  6. Drop near-copies: windows sharing any canonical 20-mer on either strand
     via an exact ``O(n * L)`` rolling-hash index.
  7. Match classes A and B 1:1 on joint ``(GC bin, CpG count bin)`` strata
     (separately within discovery and held-out splits), dropping unmatched
     strata cleanly and storing matched stratum IDs in ``Corpus.strata``.

Label convention:
  Class A (``--a``) is encoded as label ``1`` (foreground) and class B
  (``--b``) as label ``0`` (background), so positive ``joint_delta_diff`` in
  :func:`damask.pipeline.scan_contrast` indicates enrichment in class A
  relative to class B and negative indicates depletion in class A.
"""

from __future__ import annotations

import bisect
import gzip
import hashlib
import json
import math
import os
import re
import warnings
from collections import defaultdict
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, BinaryIO, Literal, TextIO
from urllib.parse import unquote

import numpy as np

from damask.io import _LUT_MASK, _LUT_UPPER, _is_gzip_file, corpus_from_sequences
from damask.types import ALPHABET_SIZE, Corpus, StrandMode

AnnotationFormat = Literal["gff3", "gtf", "bed"]

DERIVED_CLASSES: tuple[str, ...] = (
    "intron",
    "first_intron",
    "utr5",
    "utr3",
    "intergenic",
    "upstream:N",
)

_STATIC_DERIVED = frozenset({"intron", "first_intron", "utr5", "utr3", "intergenic"})
_UPSTREAM_RE = re.compile(r"^upstream:(\d+)$")
_BASE_ALPHA = np.array(["A", "C", "G", "T"], dtype="<U1")

# Feature types in GFF3/GTF that represent sub-transcript parts rather than
# standalone transcripts.
_SUB_TRANSCRIPT_TYPES = frozenset({
    "exon",
    "CDS",
    "UTR",
    "five_prime_UTR",
    "three_prime_UTR",
    "five_prime_utr",
    "three_prime_utr",
    "start_codon",
    "stop_codon",
    "intron",
    "Selenocysteine",
    "selenocysteine",
})

_GENE_LEVEL_TYPES = frozenset({
    "gene",
    "pseudogene",
    "ncRNA_gene",
    "lncRNA_gene",
    "rRNA_gene",
    "tRNA_gene",
    "snRNA_gene",
    "snoRNA_gene",
    "miRNA_gene",
    "C_gene_segment",
    "V_gene_segment",
    "D_gene_segment",
    "J_gene_segment",
})

_TRANSCRIPT_LEVEL_TYPES = frozenset({
    "transcript",
    "mRNA",
    "lnc_RNA",
    "ncRNA",
    "primary_transcript",
    "tRNA",
    "rRNA",
    "snoRNA",
    "snRNA",
    "miRNA",
    "scRNA",
    "SRP_RNA",
    "RNase_P_RNA",
    "RNase_MRP_RNA",
    "telomerase_RNA",
    "antisense_RNA",
    "pseudogenic_transcript",
})

_NEAR_COPY_K = 20


# ---------------------------------------------------------------------------
# Public dataclasses
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class WindowRecord:
    """Genomic provenance and assignment metadata for one kept window."""

    seq_id: str
    chrom: str
    start: int
    end: int
    strand: str
    feature_class: str
    label: int
    gene: str
    split: str
    stratum: int


@dataclass(frozen=True)
class WindowsResult:
    """Result returned by :func:`windows_from_annotation`."""

    discovery: Corpus
    held_out: Corpus | None
    records: tuple[WindowRecord, ...]
    report: dict[str, Any]
    strand_mode: StrandMode


# ---------------------------------------------------------------------------
# Internal lightweight containers
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class _Interval:
    start: int
    end: int
    strand: str
    gene: str


@dataclass
class _TranscriptData:
    tx_id: str
    gene_id: str
    chrom: str
    start: int
    end: int
    strand: str
    exons: list[tuple[int, int]]
    cds: list[tuple[int, int]]
    other_children: dict[str, list[tuple[int, int]]]


@dataclass
class _GeneData:
    gene_id: str
    chrom: str
    start: int
    end: int
    strand: str


@dataclass
class _CandidateWindow:
    chrom: str
    start: int
    end: int
    strand: str
    feature_class: str
    label: int
    gene: str
    split: str
    seq: np.ndarray  # 1D uint8 of length window_len in {0, 1, 2, 3}


# ---------------------------------------------------------------------------
# Streaming I/O helpers
# ---------------------------------------------------------------------------
def _open_text_maybe_gz(path: Path) -> TextIO:
    if _is_gzip_file(path):
        return gzip.open(path, mode="rt", encoding="utf-8", errors="replace", newline="")
    return open(path, mode="rt", encoding="utf-8", errors="replace", newline="")


def _open_binary_maybe_gz(path: Path) -> BinaryIO:
    if _is_gzip_file(path):
        return gzip.open(path, mode="rb")  # type: ignore[return-value]
    return open(path, mode="rb")


def _iter_fasta_chroms(
    path: Path,
    needed_chroms: set[str] | None = None,
) -> Iterator[tuple[str, bytearray | None, int]]:
    """Stream FASTA records one chromosome at a time with single-chrom RAM.

    Yields ``(chrom_name, seq_buf_or_none, seq_len)``. If ``needed_chroms`` is
    provided and a chromosome is not in ``needed_chroms``, its bases are counted
    without allocating a sequence buffer (``seq_buf_or_none is None``).
    """
    cur_name: str | None = None
    cur_buf: bytearray | None = None
    cur_len = 0
    keep_cur = False
    remaining = set(needed_chroms) if needed_chroms is not None else None

    with _open_binary_maybe_gz(path) as fh:
        for raw_line in fh:
            if not raw_line:
                continue
            if raw_line[0] == 62:  # '>'
                if cur_name is not None:
                    yield cur_name, cur_buf, cur_len
                    cur_buf = None
                    if remaining is not None:
                        remaining.discard(cur_name)
                        if not remaining:
                            return
                header = raw_line[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA header in {path}")
                cur_name = header.split(None, 1)[0].decode("ascii", errors="replace")
                keep_cur = needed_chroms is None or cur_name in needed_chroms
                cur_buf = bytearray() if keep_cur else None
                cur_len = 0
            else:
                stripped = raw_line.strip()
                if not stripped:
                    continue
                if cur_name is None:
                    raise ValueError(
                        f"FASTA sequence line encountered before '>' header in {path}"
                    )
                cur_len += len(stripped)
                if cur_buf is not None:
                    cur_buf.extend(stripped)

    if cur_name is not None:
        yield cur_name, cur_buf, cur_len


# ---------------------------------------------------------------------------
# Annotation format detection & parsing
# ---------------------------------------------------------------------------
def _parse_upstream_spec(class_name: str) -> int | None:
    if not class_name.startswith("upstream:"):
        return None
    m = _UPSTREAM_RE.match(class_name)
    if m is None:
        raise ValueError(
            f"Invalid upstream class specification {class_name!r}; "
            "expected 'upstream:N' with a positive integer N (e.g. 'upstream:500')."
        )
    n = int(m.group(1))
    if n < 1:
        raise ValueError(
            f"Invalid upstream length N={n} in {class_name!r}; N must be a positive integer >= 1."
        )
    return n


def _is_derived_class(class_name: str) -> bool:
    if class_name in _STATIC_DERIVED:
        return True
    if class_name.startswith("upstream:"):
        _parse_upstream_spec(class_name)
        return True
    return False


def _detect_annotation_format(path: Path) -> AnnotationFormat:
    suffixes = [s.lower() for s in path.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    ext = suffixes[-1] if suffixes else ""

    header_hint: AnnotationFormat | None = None
    first_data: list[str] | None = None
    with _open_text_maybe_gz(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("##"):
                low = line.lower()
                if re.match(r"^##\s*gff-version\s+3(?:\b|\.)", low):
                    header_hint = "gff3"
                elif re.match(r"^##\s*gff-version\s+2(?:\b|\.)", low) or "format: gtf" in low:
                    header_hint = "gtf"
                if line == "##FASTA":
                    break
                continue
            if line.startswith("#") or line.startswith("track ") or line.startswith("browser "):
                continue
            first_data = line.split("\t")
            break

    if header_hint is not None:
        return header_hint

    if first_data is not None:
        if ext == ".bed" and 3 <= len(first_data) <= 12:
            try:
                s0 = int(first_data[1])
                e0 = int(first_data[2])
                if s0 >= 0 and e0 > s0:
                    return "bed"
            except ValueError:
                pass
        if len(first_data) == 9:
            try:
                s1 = int(first_data[3])
                e1 = int(first_data[4])
                if (
                    s1 >= 1
                    and e1 >= s1
                    and first_data[6] in ("+", "-", ".")
                    and first_data[7] in ("0", "1", "2", ".")
                ):
                    attrs = first_data[8].strip()
                    # GFF3 attributes use key=value; GTF uses key "value" or key value.
                    tokens = [t.strip() for t in attrs.split(";") if t.strip()]
                    gff3_hits = sum(
                        1 for t in tokens if "=" in t and (" " not in t.split("=", 1)[0])
                    )
                    gtf_hits = sum(
                        1 for t in tokens if (' "' in t) or t.startswith(("gene_id ", "transcript_id "))
                    )
                    if gff3_hits > gtf_hits:
                        return "gff3"
                    if gtf_hits > gff3_hits:
                        return "gtf"
                    if ext in (".gff", ".gff3"):
                        return "gff3"
                    if ext == ".gtf":
                        return "gtf"
                    if gff3_hits > 0 or "=" in attrs:
                        return "gff3"
                    if gtf_hits > 0:
                        return "gtf"
            except ValueError:
                pass
        if 3 <= len(first_data) <= 12:
            try:
                s0 = int(first_data[1])
                e0 = int(first_data[2])
                if s0 >= 0 and e0 > s0:
                    return "bed"
            except ValueError:
                pass

    if ext in (".gff", ".gff3"):
        return "gff3"
    if ext == ".gtf":
        return "gtf"
    if ext == ".bed":
        return "bed"
    raise ValueError(
        f"Could not detect annotation format (GFF3, GTF, or BED) for {path}"
    )


def _parse_gff3_attrs(raw: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in raw.split(";"):
        part = part.strip()
        if not part or "=" not in part:
            continue
        k, v = part.split("=", 1)
        k = k.strip()
        if k in ("ID", "Parent", "gene_id", "transcript_id", "locus_tag", "gene", "Name"):
            v = v.strip()
            if "%" in v:
                v = unquote(v)
            out[k] = v
    return out


def _parse_gtf_attrs(raw: str) -> tuple[str | None, str | None]:
    gene_id: str | None = None
    tx_id: str | None = None
    for part in raw.split(";"):
        part = part.strip()
        if not part:
            continue
        sp = part.find(" ")
        if sp < 0:
            continue
        k = part[:sp]
        if k == "gene_id":
            v = part[sp + 1 :].strip()
            if len(v) >= 2 and v[0] == '"' and v[-1] == '"':
                v = v[1:-1]
            gene_id = v
        elif k == "transcript_id":
            v = part[sp + 1 :].strip()
            if len(v) >= 2 and v[0] == '"' and v[-1] == '"':
                v = v[1:-1]
            tx_id = v
        if gene_id is not None and tx_id is not None:
            break
    return gene_id, tx_id


def _merge_spans(spans: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    if not spans:
        return []
    ordered = sorted(spans)
    merged: list[tuple[int, int]] = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe:
            if e > pe:
                merged[-1] = (ps, e)
        else:
            merged.append((s, e))
    return merged


def _merged_length(spans: Sequence[tuple[int, int]]) -> int:
    return sum(e - s for s, e in _merge_spans(spans))


def _subtract_spans(
    s: int,
    e: int,
    blockers: Sequence[tuple[int, int]],
    blocker_ends: Sequence[int],
) -> list[tuple[int, int]]:
    """Return disjoint sub-intervals of ``[s, e)`` not covered by sorted disjoint ``blockers``."""
    if s >= e or not blockers:
        return [(s, e)] if s < e else []
    idx = bisect.bisect_right(blocker_ends, s)
    out: list[tuple[int, int]] = []
    cur = s
    n = len(blockers)
    while idx < n and cur < e:
        bs, be = blockers[idx]
        if bs >= e:
            break
        if bs > cur:
            out.append((cur, bs))
        if be > cur:
            cur = be
        idx += 1
    if cur < e:
        out.append((cur, e))
    return out


class _ParsedAnnotation:
    """Parsed annotation holding selected transcripts and raw/derived class access."""

    def __init__(
        self,
        fmt: AnnotationFormat,
        chroms: set[str],
        raw_types_present: set[str],
        selected_transcripts: dict[str, list[_TranscriptData]],
        all_gene_spans: dict[str, list[tuple[int, int]]],
        raw_features: dict[str, dict[str, list[_Interval]]],
        n_genes_total: int,
        n_transcripts_selected: int,
        bed_stranded: dict[str, list[_Interval]] | None = None,
        has_stranded_bed: bool = False,
    ) -> None:
        self.fmt = fmt
        self.chroms = chroms
        self.raw_types_present = raw_types_present
        self.selected_transcripts = selected_transcripts  # chrom -> list[_TranscriptData]
        self.all_gene_spans = all_gene_spans  # chrom -> merged gene spans
        self.raw_features = raw_features  # ftype -> chrom -> list[_Interval]
        self.n_genes_total = n_genes_total
        self.n_transcripts_selected = n_transcripts_selected
        self.bed_stranded = bed_stranded or {}
        self.has_stranded_bed = has_stranded_bed

    def available_classes(self) -> list[str]:
        avail = set(self.raw_types_present)
        # Check which derived classes actually have regions.
        has_intron = False
        has_first_intron = False
        has_utr5 = False
        has_utr3 = False
        has_upstream = False
        for txs in self.selected_transcripts.values():
            for tx in txs:
                ex = _merge_spans(tx.exons)
                if len(ex) >= 2:
                    has_intron = True
                    if tx.strand in ("+", "-"):
                        has_first_intron = True
                if tx.strand in ("+", "-"):
                    has_upstream = True
                if tx.cds and ex:
                    cd = _merge_spans(tx.cds)
                    cmin, cmax = cd[0][0], cd[-1][1]
                    has_left = any(es < cmin for es, _ in ex)
                    has_right = any(ee > cmax for _, ee in ex)
                    if tx.strand == "+":
                        if has_left:
                            has_utr5 = True
                        if has_right:
                            has_utr3 = True
                    elif tx.strand == "-":
                        if has_right:
                            has_utr5 = True
                        if has_left:
                            has_utr3 = True
        if has_intron:
            avail.add("intron")
        if has_first_intron:
            avail.add("first_intron")
        if has_utr5:
            avail.add("utr5")
        if has_utr3:
            avail.add("utr3")
        if self.all_gene_spans:
            avail.add("intergenic")
        if has_upstream or self.has_stranded_bed:
            avail.add("upstream:N")
        return sorted(avail)

    def intervals_for_class(
        self,
        class_name: str,
        chrom: str,
        chrom_len: int,
    ) -> list[_Interval]:
        """Return 0-based half-open intervals clamped to ``[0, chrom_len)``."""
        up_n = _parse_upstream_spec(class_name)
        if up_n is not None:
            return self._upstream_intervals(chrom, chrom_len, up_n)

        if class_name == "intergenic":
            return self._intergenic_intervals(chrom, chrom_len)

        if class_name in ("intron", "first_intron", "utr5", "utr3"):
            return self._transcript_derived_intervals(class_name, chrom, chrom_len)

        # Raw feature type (GFF3/GTF col 3 or BED col 4).
        if class_name == "CDS" and self.fmt != "bed":
            out: list[_Interval] = []
            for tx in self.selected_transcripts.get(chrom, ()):
                for s, e in _merge_spans(tx.cds):
                    cs, ce = max(0, s), min(chrom_len, e)
                    if ce > cs:
                        out.append(_Interval(cs, ce, tx.strand, tx.gene_id))
            if out:
                return out
        if class_name == "exon" and self.fmt != "bed":
            out = []
            for tx in self.selected_transcripts.get(chrom, ()):
                for s, e in _merge_spans(tx.exons):
                    cs, ce = max(0, s), min(chrom_len, e)
                    if ce > cs:
                        out.append(_Interval(cs, ce, tx.strand, tx.gene_id))
            if out:
                return out
        if class_name in _SUB_TRANSCRIPT_TYPES and self.fmt != "bed":
            out = []
            for tx in self.selected_transcripts.get(chrom, ()):
                spans = tx.other_children.get(class_name)
                if spans:
                    for s, e in _merge_spans(spans):
                        cs, ce = max(0, s), min(chrom_len, e)
                        if ce > cs:
                            out.append(_Interval(cs, ce, tx.strand, tx.gene_id))
            if out:
                return out

        raw_list = self.raw_features.get(class_name, {}).get(chrom, ())
        out = []
        for iv in raw_list:
            cs, ce = max(0, iv.start), min(chrom_len, iv.end)
            if ce > cs:
                out.append(_Interval(cs, ce, iv.strand, iv.gene))
        return out

    def _intergenic_intervals(self, chrom: str, chrom_len: int) -> list[_Interval]:
        spans = self.all_gene_spans.get(chrom, [])
        clamped = [(max(0, s), min(chrom_len, e)) for s, e in spans if min(chrom_len, e) > max(0, s)]
        merged = _merge_spans(clamped)
        out: list[_Interval] = []
        cur = 0
        for s, e in merged:
            if s > cur:
                out.append(_Interval(cur, s, ".", f"intergenic:{chrom}:{cur}-{s}"))
            if e > cur:
                cur = e
        if cur < chrom_len:
            out.append(_Interval(cur, chrom_len, ".", f"intergenic:{chrom}:{cur}-{chrom_len}"))
        return out

    def _upstream_intervals(self, chrom: str, chrom_len: int, n_bp: int) -> list[_Interval]:
        out: list[_Interval] = []
        txs = self.selected_transcripts.get(chrom, ())
        if txs:
            for tx in txs:
                if tx.strand not in ("+", "-"):
                    continue
                if tx.exons:
                    tx_start = min(s for s, _ in tx.exons)
                    tx_end = max(e for _, e in tx.exons)
                elif tx.cds:
                    tx_start = min(s for s, _ in tx.cds)
                    tx_end = max(e for _, e in tx.cds)
                else:
                    tx_start, tx_end = tx.start, tx.end
                if tx.strand == "+":
                    s, e = max(0, tx_start - n_bp), min(chrom_len, tx_start)
                else:
                    s, e = max(0, tx_end), min(chrom_len, tx_end + n_bp)
                if e > s:
                    out.append(_Interval(s, e, tx.strand, tx.gene_id))
            return out
        # Fallback for BED files: upstream of each stranded BED feature.
        if self.fmt == "bed":
            for iv in self.bed_stranded.get(chrom, ()):
                if iv.strand == "+":
                    s, e = max(0, iv.start - n_bp), min(chrom_len, iv.start)
                elif iv.strand == "-":
                    s, e = max(0, iv.end), min(chrom_len, iv.end + n_bp)
                else:
                    continue
                if e > s:
                    out.append(_Interval(s, e, iv.strand, iv.gene))
        return out

    def _transcript_derived_intervals(
        self,
        class_name: str,
        chrom: str,
        chrom_len: int,
    ) -> list[_Interval]:
        out: list[_Interval] = []
        for tx in self.selected_transcripts.get(chrom, ()):
            ex = _merge_spans(tx.exons)
            if not ex:
                continue
            if class_name in ("intron", "first_intron"):
                if len(ex) < 2:
                    continue
                introns: list[tuple[int, int]] = []
                for i in range(len(ex) - 1):
                    s, e = ex[i][1], ex[i + 1][0]
                    if e > s:
                        introns.append((s, e))
                if not introns:
                    continue
                if class_name == "first_intron":
                    if tx.strand not in ("+", "-"):
                        continue
                    chosen = [introns[-1]] if tx.strand == "-" else [introns[0]]
                else:
                    chosen = introns
                for s, e in chosen:
                    cs, ce = max(0, s), min(chrom_len, e)
                    if ce > cs:
                        out.append(_Interval(cs, ce, tx.strand, tx.gene_id))
            elif class_name in ("utr5", "utr3"):
                if not tx.cds or tx.strand not in ("+", "-"):
                    continue
                cd = _merge_spans(tx.cds)
                cmin, cmax = cd[0][0], cd[-1][1]
                left_utr: list[tuple[int, int]] = []
                right_utr: list[tuple[int, int]] = []
                for es, ee in ex:
                    if es < cmin:
                        ue = min(ee, cmin)
                        if ue > es:
                            left_utr.append((es, ue))
                    if ee > cmax:
                        us = max(es, cmax)
                        if ee > us:
                            right_utr.append((us, ee))
                if tx.strand == "+":
                    parts = left_utr if class_name == "utr5" else right_utr
                else:
                    parts = right_utr if class_name == "utr5" else left_utr
                for s, e in parts:
                    cs, ce = max(0, s), min(chrom_len, e)
                    if ce > cs:
                        out.append(_Interval(cs, ce, tx.strand, tx.gene_id))
        return out


def _select_best_transcripts(
    tx_by_gene: dict[str, list[_TranscriptData]],
) -> tuple[dict[str, list[_TranscriptData]], int]:
    """Select one transcript per gene: longest coding (CDS > 0), else longest."""
    selected_by_chrom: dict[str, list[_TranscriptData]] = defaultdict(list)
    n_selected = 0
    for gene_id in sorted(tx_by_gene):
        txs = tx_by_gene[gene_id]
        if not txs:
            continue
        best_tx: _TranscriptData | None = None
        best_key: tuple[int, int, int, int, str] | None = None
        for tx in txs:
            cds_len = _merged_length(tx.cds)
            exon_len = _merged_length(tx.exons) if tx.exons else cds_len
            span_len = max(0, tx.end - tx.start)
            is_coding = 1 if cds_len > 0 else 0
            # Sort descending by (is_coding, cds_len, exon_len, span_len),
            # and ascending by tx_id for deterministic tie-breaking.
            key = (is_coding, cds_len, exon_len, span_len)
            if best_tx is None or best_key is None:
                best_tx = tx
                best_key = (*key, tx.tx_id)
            else:
                prev_num = best_key[:4]
                if key > prev_num or (key == prev_num and tx.tx_id < best_key[4]):
                    best_tx = tx
                    best_key = (*key, tx.tx_id)
        if best_tx is not None:
            selected_by_chrom[best_tx.chrom].append(best_tx)
            n_selected += 1
    return selected_by_chrom, n_selected


def _parse_annotation(
    path: Path,
    requested_classes: tuple[str, str],
    chrom_filter: set[str] | None = None,
) -> _ParsedAnnotation:
    fmt = _detect_annotation_format(path)
    want_raw = {c for c in requested_classes if not _is_derived_class(c)}
    need_upstream = any(c.startswith("upstream:") for c in requested_classes)

    if fmt == "bed":
        return _parse_bed(path, want_raw, chrom_filter, need_upstream=need_upstream)
    if fmt == "gtf":
        return _parse_gtf(path, want_raw, chrom_filter)
    return _parse_gff3(path, want_raw, chrom_filter)


def _parse_bed(
    path: Path,
    want_raw: set[str],
    chrom_filter: set[str] | None,
    *,
    need_upstream: bool = False,
) -> _ParsedAnnotation:
    chroms: set[str] = set()
    raw_types: set[str] = set()
    raw_features: dict[str, dict[str, list[_Interval]]] = defaultdict(lambda: defaultdict(list))
    bed_stranded: dict[str, list[_Interval]] = defaultdict(list)
    has_stranded_bed = False
    gene_spans_raw: dict[str, list[tuple[int, int]]] = defaultdict(list)

    row_idx = 0
    with _open_text_maybe_gz(path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.startswith("#") or line.startswith(("track ", "browser ")):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                parts = line.split()
            if len(parts) < 3:
                raise ValueError(f"Malformed BED line (< 3 columns) in {path}: {line!r}")
            chrom = parts[0]
            chroms.add(chrom)
            if chrom_filter is not None and chrom not in chrom_filter:
                continue
            start = int(parts[1])
            end = int(parts[2])
            if start < 0 or end <= start:
                raise ValueError(
                    f"Invalid BED coordinates [{start}, {end}) in {path}: {line!r}"
                )
            name = parts[3] if len(parts) >= 4 and parts[3] and parts[3] != "." else "region"
            strand = parts[5] if len(parts) >= 6 and parts[5] in ("+", "-") else "."
            raw_types.add(name)
            gene_spans_raw[chrom].append((start, end))
            gid = f"{name}:{chrom}:{start}-{end}#{row_idx}"
            if strand in ("+", "-"):
                has_stranded_bed = True
                if need_upstream:
                    bed_stranded[chrom].append(_Interval(start, end, strand, gid))
            if name in want_raw:
                raw_features[name][chrom].append(_Interval(start, end, strand, gid))
            row_idx += 1

    all_gene_spans = {c: _merge_spans(sp) for c, sp in gene_spans_raw.items()}
    return _ParsedAnnotation(
        fmt="bed",
        chroms=chroms,
        raw_types_present=raw_types,
        selected_transcripts={},
        all_gene_spans=all_gene_spans,
        raw_features=raw_features,
        n_genes_total=row_idx,
        n_transcripts_selected=0,
        bed_stranded=bed_stranded,
        has_stranded_bed=has_stranded_bed,
    )


def _parse_gtf(
    path: Path,
    want_raw: set[str],
    chrom_filter: set[str] | None,
) -> _ParsedAnnotation:
    chroms: set[str] = set()
    raw_types: set[str] = set()
    genes: dict[str, _GeneData] = {}
    txs: dict[str, _TranscriptData] = {}
    tx_by_gene: dict[str, list[_TranscriptData]] = defaultdict(list)
    tx_ftype: dict[str, str] = {}
    raw_features: dict[str, dict[str, list[_Interval]]] = defaultdict(lambda: defaultdict(list))
    all_spans_by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    want_other_sub = want_raw & (_SUB_TRANSCRIPT_TYPES - {"exon", "CDS"})
    want_tx_level = want_raw & _TRANSCRIPT_LEVEL_TYPES
    want_non_sub_raw = want_raw - _SUB_TRANSCRIPT_TYPES - _TRANSCRIPT_LEVEL_TYPES

    row_idx = 0
    with _open_text_maybe_gz(path) as fh:
        for raw_line in fh:
            if not raw_line or raw_line[0] == "#":
                continue
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            chrom = parts[0]
            chroms.add(chrom)
            if chrom_filter is not None and chrom not in chrom_filter:
                continue
            ftype = parts[2]
            raw_types.add(ftype)
            s1 = int(parts[3])
            e1 = int(parts[4])
            if s1 < 1 or e1 < s1:
                raise ValueError(
                    f"Invalid 1-based GTF coordinates [{s1}, {e1}] in {path}: {line!r}"
                )
            start = s1 - 1
            end = e1
            strand = parts[6] if parts[6] in ("+", "-") else "."
            gene_id, tx_id = _parse_gtf_attrs(parts[8])

            if ftype in _GENE_LEVEL_TYPES:
                gid = gene_id or f"gene_{row_idx}"
                genes[gid] = _GeneData(gid, chrom, start, end, strand)
                all_spans_by_chrom[chrom].append((start, end))
                if ftype in want_non_sub_raw:
                    raw_features[ftype][chrom].append(_Interval(start, end, strand, gid))
            elif ftype in _TRANSCRIPT_LEVEL_TYPES:
                gid = gene_id or tx_id or f"gene_{row_idx}"
                tid = tx_id or f"tx_{row_idx}"
                td = txs.get(tid)
                if td is None:
                    td = _TranscriptData(tid, gid, chrom, start, end, strand, [], [], {})
                    txs[tid] = td
                    tx_by_gene[gid].append(td)
                else:
                    td.start = min(td.start, start)
                    td.end = max(td.end, end)
                tx_ftype[tid] = ftype
                all_spans_by_chrom[chrom].append((start, end))
            elif ftype in ("exon", "CDS") or ftype in want_other_sub:
                gid = gene_id or tx_id or f"gene_{row_idx}"
                tid = tx_id or f"__tx__{gid}"
                td = txs.get(tid)
                if td is None:
                    td = _TranscriptData(tid, gid, chrom, start, end, strand, [], [], {})
                    txs[tid] = td
                    tx_by_gene[gid].append(td)
                else:
                    td.start = min(td.start, start)
                    td.end = max(td.end, end)
                if ftype == "exon":
                    td.exons.append((start, end))
                elif ftype == "CDS":
                    td.cds.append((start, end))
                elif ftype in want_other_sub:
                    td.other_children.setdefault(ftype, []).append((start, end))
                all_spans_by_chrom[chrom].append((start, end))
            elif ftype in want_non_sub_raw:
                gid = gene_id or f"{ftype}:{chrom}:{start}-{end}#{row_idx}"
                raw_features[ftype][chrom].append(_Interval(start, end, strand, gid))
            row_idx += 1

    # Ensure genes that only had gene records still contribute spans.
    selected_by_chrom, n_sel = _select_best_transcripts(tx_by_gene)
    if want_tx_level:
        for chrom, tlist in selected_by_chrom.items():
            for td in tlist:
                tf = tx_ftype.get(td.tx_id)
                if tf is not None and tf in want_tx_level:
                    raw_features[tf][chrom].append(_Interval(td.start, td.end, td.strand, td.gene_id))

    all_gene_spans = {c: _merge_spans(sp) for c, sp in all_spans_by_chrom.items()}
    n_genes = len(set(genes.keys()) | set(tx_by_gene.keys()))
    return _ParsedAnnotation(
        fmt="gtf",
        chroms=chroms,
        raw_types_present=raw_types,
        selected_transcripts=selected_by_chrom,
        all_gene_spans=all_gene_spans,
        raw_features=raw_features,
        n_genes_total=n_genes,
        n_transcripts_selected=n_sel,
    )


def _parse_gff3(
    path: Path,
    want_raw: set[str],
    chrom_filter: set[str] | None,
) -> _ParsedAnnotation:
    chroms: set[str] = set()
    raw_types: set[str] = set()

    # Two-stage in-memory resolution so out-of-order GFF3 lines resolve cleanly.
    genes: dict[str, _GeneData] = {}
    tx_records: dict[str, tuple[str, str, int, int, str, str]] = {}  # tx_id -> (gene_id, chrom, s, e, strand, ftype)
    # Child tuples: (ftype, chrom, start, end, strand, parents_tuple, feat_id, fallback_gene)
    children: list[tuple[str, str, int, int, str, tuple[str, ...], str | None, str | None]] = []
    standalone: list[tuple[str, str, int, int, str, tuple[str, ...], str | None, str | None]] = []
    all_spans_by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    want_other_sub = want_raw & (_SUB_TRANSCRIPT_TYPES - {"exon", "CDS"})
    want_non_sub_raw = want_raw - _SUB_TRANSCRIPT_TYPES

    row_idx = 0
    with _open_text_maybe_gz(path) as fh:
        for raw_line in fh:
            if not raw_line:
                continue
            if raw_line[0] == "#":
                if raw_line.startswith("##FASTA"):
                    break
                continue
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            chrom = parts[0]
            chroms.add(chrom)
            if chrom_filter is not None and chrom not in chrom_filter:
                continue
            ftype = parts[2]
            raw_types.add(ftype)
            s1 = int(parts[3])
            e1 = int(parts[4])
            if s1 < 1 or e1 < s1:
                raise ValueError(
                    f"Invalid 1-based GFF3 coordinates [{s1}, {e1}] in {path}: {line!r}"
                )
            start = s1 - 1
            end = e1
            strand = parts[6] if parts[6] in ("+", "-") else "."
            attrs = _parse_gff3_attrs(parts[8])
            feat_id = attrs.get("ID")
            parent_raw = attrs.get("Parent")
            parents = tuple(p.strip() for p in parent_raw.split(",") if p.strip()) if parent_raw else ()
            fallback_gene = attrs.get("gene_id") or attrs.get("locus_tag") or attrs.get("gene")

            if ftype in _GENE_LEVEL_TYPES or ftype.endswith("_gene"):
                gid = feat_id or fallback_gene or f"gene_{row_idx}"
                genes[gid] = _GeneData(gid, chrom, start, end, strand)
                all_spans_by_chrom[chrom].append((start, end))
                if ftype in want_non_sub_raw:
                    standalone.append((ftype, chrom, start, end, strand, parents, gid, gid))
            elif ftype in _TRANSCRIPT_LEVEL_TYPES:
                tid = feat_id or attrs.get("transcript_id") or f"tx_{row_idx}"
                gid = parents[0] if parents else (fallback_gene or tid)
                tx_records[tid] = (gid, chrom, start, end, strand, ftype)
                all_spans_by_chrom[chrom].append((start, end))
            elif ftype in ("exon", "CDS") or ftype in want_other_sub:
                children.append((ftype, chrom, start, end, strand, parents, feat_id, fallback_gene))
                all_spans_by_chrom[chrom].append((start, end))
            else:
                if ftype in want_non_sub_raw or (parents and feat_id):
                    standalone.append((ftype, chrom, start, end, strand, parents, feat_id, fallback_gene))
            row_idx += 1

    # Promote any standalone feature whose ID is referenced as Parent of an exon/CDS to a transcript.
    referenced_parents: set[str] = set()
    for _, _, _, _, _, parents, _, _ in children:
        referenced_parents.update(parents)

    remaining_standalone: list[tuple[str, str, int, int, str, tuple[str, ...], str | None, str | None]] = []
    for rec in standalone:
        ftype, chrom, start, end, strand, parents, feat_id, fallback_gene = rec
        if feat_id is not None and feat_id in referenced_parents and feat_id not in genes and feat_id not in tx_records:
            gid = parents[0] if parents else (fallback_gene or feat_id)
            tx_records[feat_id] = (gid, chrom, start, end, strand, ftype)
            all_spans_by_chrom[chrom].append((start, end))
        else:
            remaining_standalone.append(rec)

    txs: dict[str, _TranscriptData] = {}
    tx_by_gene: dict[str, list[_TranscriptData]] = defaultdict(list)
    tx_ftype: dict[str, str] = {}
    for tid, (gid, chrom, start, end, strand, ftype) in tx_records.items():
        td = _TranscriptData(tid, gid, chrom, start, end, strand, [], [], {})
        txs[tid] = td
        tx_by_gene[gid].append(td)
        tx_ftype[tid] = ftype

    for ftype, chrom, start, end, strand, parents, feat_id, fallback_gene in children:
        target_tids: list[str] = []
        if parents:
            for p in parents:
                if p in txs:
                    target_tids.append(p)
                elif p in genes:
                    # Direct child of a gene (e.g. prokaryotic CDS -> gene): create synthetic transcript.
                    syn_tid = f"__tx__{p}"
                    if syn_tid not in txs:
                        gd = genes[p]
                        td = _TranscriptData(syn_tid, p, gd.chrom, gd.start, gd.end, gd.strand, [], [], {})
                        txs[syn_tid] = td
                        tx_by_gene[p].append(td)
                    target_tids.append(syn_tid)
                else:
                    # Parent transcript wasn't declared explicitly; infer it.
                    gid = fallback_gene or p
                    td = _TranscriptData(p, gid, chrom, start, end, strand, [], [], {})
                    txs[p] = td
                    tx_by_gene[gid].append(td)
                    target_tids.append(p)
        else:
            gid = fallback_gene or feat_id or f"gene_{chrom}_{start}_{end}"
            syn_tid = f"__tx__{gid}"
            if syn_tid not in txs:
                td = _TranscriptData(syn_tid, gid, chrom, start, end, strand, [], [], {})
                txs[syn_tid] = td
                tx_by_gene[gid].append(td)
            target_tids.append(syn_tid)

        for tid in target_tids:
            td = txs[tid]
            td.start = min(td.start, start)
            td.end = max(td.end, end)
            if ftype == "exon":
                td.exons.append((start, end))
            elif ftype == "CDS":
                td.cds.append((start, end))
            elif ftype in want_other_sub:
                td.other_children.setdefault(ftype, []).append((start, end))

    selected_by_chrom, n_sel = _select_best_transcripts(tx_by_gene)

    raw_features: dict[str, dict[str, list[_Interval]]] = defaultdict(lambda: defaultdict(list))
    # Populate transcript-level requested types from selected transcripts only.
    for chrom, tlist in selected_by_chrom.items():
        for td in tlist:
            tf = tx_ftype.get(td.tx_id)
            if tf is not None and tf in want_non_sub_raw:
                raw_features[tf][chrom].append(_Interval(td.start, td.end, td.strand, td.gene_id))

    for ftype, chrom, start, end, strand, parents, feat_id, fallback_gene in remaining_standalone:
        if ftype not in want_non_sub_raw:
            continue
        gid = fallback_gene or (parents[0] if parents else None) or feat_id or f"{ftype}:{chrom}:{start}-{end}"
        raw_features[ftype][chrom].append(_Interval(start, end, strand, gid))

    all_gene_spans = {c: _merge_spans(sp) for c, sp in all_spans_by_chrom.items()}
    n_genes = len(set(genes.keys()) | set(tx_by_gene.keys()))
    return _ParsedAnnotation(
        fmt="gff3",
        chroms=chroms,
        raw_types_present=raw_types,
        selected_transcripts=selected_by_chrom,
        all_gene_spans=all_gene_spans,
        raw_features=raw_features,
        n_genes_total=n_genes,
        n_transcripts_selected=n_sel,
    )


# ---------------------------------------------------------------------------
# Deterministic seed helper
# ---------------------------------------------------------------------------
def _derive_seed(seed: int, *parts: object) -> int:
    h = hashlib.blake2b(digest_size=8)
    h.update(str(seed).encode("utf-8"))
    for p in parts:
        h.update(b"\x00")
        h.update(str(p).encode("utf-8"))
    return int.from_bytes(h.digest(), "little", signed=False)


# ---------------------------------------------------------------------------
# Step 6: Exact O(n * L) canonical 20-mer near-copy deduplication
# ---------------------------------------------------------------------------
def _canonical_kmers_batch(seqs_2d: np.ndarray, k: int = _NEAR_COPY_K) -> np.ndarray:
    """Compute canonical ``k``-mers (shape ``(B, W - k + 1)``, ``uint64``) in O(B * W)."""
    b_size, w_len = seqs_2d.shape
    n_k = w_len - k + 1
    if b_size == 0 or n_k <= 0:
        return np.empty((b_size, max(n_k, 0)), dtype=np.uint64)

    mask = np.uint64((1 << (2 * k)) - 1)
    shift = np.uint64(2 * (k - 1))
    two = np.uint64(2)
    three = np.uint64(3)

    fwd = np.zeros(b_size, dtype=np.uint64)
    rev = np.zeros(b_size, dtype=np.uint64)
    for j in range(k - 1):
        base = seqs_2d[:, j].astype(np.uint64)
        fwd = (fwd << two) | base
        rev = (rev >> two) | ((three - base) << shift)

    out = np.empty((b_size, n_k), dtype=np.uint64)
    for j in range(k - 1, w_len):
        base = seqs_2d[:, j].astype(np.uint64)
        fwd = ((fwd << two) & mask) | base
        rev = (rev >> two) | ((three - base) << shift)
        out[:, j - (k - 1)] = np.minimum(fwd, rev)
    return out


def _dedup_near_copies_splits(
    disc_windows: list[_CandidateWindow],
    held_windows: list[_CandidateWindow],
    *,
    seed: int,
    k: int = _NEAR_COPY_K,
) -> tuple[list[_CandidateWindow], int, int, list[_CandidateWindow], int, int]:
    """Drop windows sharing ANY canonical ``k``-mer on either strand.

    Uses a compact ``uint64`` sort-filter so only k-mers appearing in >= 2
    distinct windows enter the greedy keep-first index (eliminating per-k-mer
    Python ``int`` overhead while remaining bit-for-bit identical to a full
    hash-set scan). Discovery windows are processed strictly before held-out
    windows so held-out data never influences discovery selection and held-out
    windows cannot retain paralog near-copies of discovery windows.
    """
    n_d = len(disc_windows)
    n_h = len(held_windows)
    n_all = n_d + n_h
    if n_all == 0:
        return [], 0, 0, [], 0, 0

    w_len = int(disc_windows[0].seq.size if n_d > 0 else held_windows[0].seq.size)
    n_k = w_len - k + 1
    if n_k <= 0:
        return list(disc_windows), 0, 0, list(held_windows), 0, 0

    rng_d = np.random.default_rng(_derive_seed(seed, "step6_dedup", "discovery"))
    order_d = rng_d.permutation(n_d)
    rng_h = np.random.default_rng(_derive_seed(seed, "step6_dedup", "held_out"))
    order_h = rng_h.permutation(n_h)

    ordered_wins: list[_CandidateWindow] = [disc_windows[int(i)] for i in order_d.tolist()]
    ordered_wins.extend(held_windows[int(i)] for i in order_h.tolist())

    flat_k = np.empty(n_all * n_k, dtype=np.uint64)
    batch_size = 2048
    for start in range(0, n_all, batch_size):
        end = min(n_all, start + batch_size)
        mat = np.stack([ordered_wins[i].seq for i in range(start, end)], axis=0)
        kmers = _canonical_kmers_batch(mat, k=k)
        flat_k[start * n_k : end * n_k] = kmers.ravel()

    order_k = np.argsort(flat_k, kind="quicksort")
    sk = flat_k[order_k]
    del flat_k
    dup_adj = sk[1:] == sk[:-1]

    kept_ord = np.ones(n_all, dtype=bool)
    if np.any(dup_adj):
        is_dup = np.zeros(sk.size, dtype=bool)
        is_dup[:-1] |= dup_adj
        is_dup[1:] |= dup_adj
        dup_k = sk[is_dup]
        dup_w = (order_k[is_dup] // n_k).astype(np.int32)
        del order_k, sk, dup_adj, is_dup

        shared_by_pos: dict[int, list[int]] = defaultdict(list)
        cuts = np.flatnonzero(dup_k[1:] != dup_k[:-1]) + 1
        starts = np.concatenate(([0], cuts))
        ends = np.concatenate((cuts, [dup_k.size]))
        for r0, r1 in zip(starts.tolist(), ends.tolist()):
            ws = set(dup_w[r0:r1].tolist())
            if len(ws) >= 2:
                kv = int(dup_k[r0])
                for w_pos in ws:
                    shared_by_pos[w_pos].append(kv)
        del dup_k, dup_w

        seen_shared: set[int] = set()
        for pos in range(n_all):
            klist = shared_by_pos.get(pos)
            if klist is None:
                continue
            if seen_shared.isdisjoint(klist):
                seen_shared.update(klist)
            else:
                kept_ord[pos] = False
    else:
        del order_k, sk, dup_adj

    kept_d_flags = np.zeros(n_d, dtype=bool)
    drop_d_a = 0
    drop_d_b = 0
    for pos, orig_idx in enumerate(order_d.tolist()):
        if kept_ord[pos]:
            kept_d_flags[orig_idx] = True
        elif disc_windows[orig_idx].label == 1:
            drop_d_a += 1
        else:
            drop_d_b += 1

    kept_h_flags = np.zeros(n_h, dtype=bool)
    drop_h_a = 0
    drop_h_b = 0
    for off, orig_idx in enumerate(order_h.tolist()):
        if kept_ord[n_d + off]:
            kept_h_flags[orig_idx] = True
        elif held_windows[orig_idx].label == 1:
            drop_h_a += 1
        else:
            drop_h_b += 1

    kept_d = [w for i, w in enumerate(disc_windows) if kept_d_flags[i]]
    kept_h = [w for i, w in enumerate(held_windows) if kept_h_flags[i]]
    return kept_d, drop_d_a, drop_d_b, kept_h, drop_h_a, drop_h_b


# ---------------------------------------------------------------------------
# Step 7: Joint (GC bin, CpG count bin) matching into Corpus.strata
# ---------------------------------------------------------------------------
def _match_gc_cpg_strata(
    windows: list[_CandidateWindow],
    *,
    seed: int,
    split_tag: str,
) -> tuple[list[tuple[_CandidateWindow, int]], int, int, int, int, int]:
    """Match class A (label=1) and class B (label=0) 1:1 on joint (GC, CpG) bins.

    Returns
    -------
    matched : list of ``(window, stratum_id)``
    unmatched_a, unmatched_b : counts dropped from bins with zero partner class
    balance_a, balance_b : excess counts dropped to achieve exact 1:1 balance
    n_strata : number of non-empty matched strata
    """
    if not windows:
        return [], 0, 0, 0, 0, 0

    w_len = int(windows[0].seq.size)
    cpg_bin_width = max(1, round(w_len / 100.0))

    bins_a: dict[tuple[int, int], list[int]] = defaultdict(list)
    bins_b: dict[tuple[int, int], list[int]] = defaultdict(list)

    for idx, w in enumerate(windows):
        arr = w.seq
        gc_count = int(np.count_nonzero((arr == 1) | (arr == 2)))
        cpg_count = int(np.count_nonzero((arr[:-1] == 1) & (arr[1:] == 2)))
        gc_bin = min((gc_count * 20) // w_len, 19)  # 5% GC bins
        cpg_bin = min(cpg_count // cpg_bin_width, 10)
        key = (gc_bin, cpg_bin)
        if w.label == 1:
            bins_a[key].append(idx)
        else:
            bins_b[key].append(idx)

    all_keys = sorted(set(bins_a.keys()) | set(bins_b.keys()))
    rng = np.random.default_rng(_derive_seed(seed, "step7_match", split_tag))

    unmatched_a = 0
    unmatched_b = 0
    balance_a = 0
    balance_b = 0
    selected_pairs: list[tuple[int, int]] = []  # (orig_idx, stratum_id)
    stratum_id = 0

    for key in all_keys:
        la = bins_a.get(key, [])
        lb = bins_b.get(key, [])
        na, nb = len(la), len(lb)
        if na == 0 or nb == 0:
            unmatched_a += na
            unmatched_b += nb
            continue
        m = min(na, nb)
        if na > m:
            chosen_a = sorted(rng.choice(la, size=m, replace=False).tolist())
            balance_a += na - m
        else:
            chosen_a = la
        if nb > m:
            chosen_b = sorted(rng.choice(lb, size=m, replace=False).tolist())
            balance_b += nb - m
        else:
            chosen_b = lb
        for idx in chosen_a:
            selected_pairs.append((idx, stratum_id))
        for idx in chosen_b:
            selected_pairs.append((idx, stratum_id))
        stratum_id += 1

    selected_pairs.sort(key=lambda pair: pair[0])
    matched = [(windows[idx], st) for idx, st in selected_pairs]
    return matched, unmatched_a, unmatched_b, balance_a, balance_b, stratum_id


# ---------------------------------------------------------------------------
# Report helpers & output writers
# ---------------------------------------------------------------------------
def _empty_step_counts() -> dict[str, dict[str, int]]:
    return {
        "raw_intervals": {"a": 0, "b": 0},
        "raw_potential_windows": {"a": 0, "b": 0},
        "step1_overlap_dropped": {"a": 0, "b": 0},
        "step2_cut_windows": {"a": 0, "b": 0},
        "step3_n_invalid_dropped": {"a": 0, "b": 0},
        "step3_repeats_dropped": {"a": 0, "b": 0},
        "step3_quality_kept": {"a": 0, "b": 0},
        "step4_oriented_reverse_complement": {"a": 0, "b": 0},
        "step5_per_gene_dropped": {"a": 0, "b": 0},
        "step5_per_gene_kept": {"a": 0, "b": 0},
        "step6_near_copy_dropped": {"a": 0, "b": 0},
        "step6_near_copy_kept": {"a": 0, "b": 0},
        "step7_unmatched_strata_dropped": {"a": 0, "b": 0},
        "step7_strata_balance_dropped": {"a": 0, "b": 0},
        "step7_matched_kept": {"a": 0, "b": 0},
    }


def _pack_split_corpus(
    matched: list[tuple[_CandidateWindow, int]],
    *,
    split_name: str,
    strand_mode: StrandMode,
) -> tuple[Corpus, list[WindowRecord]]:
    prefix = "d" if split_name == "discovery" else "h"
    seqs: list[np.ndarray] = []
    seq_ids: list[str] = []
    labels: list[int] = []
    strata: list[int] = []
    records: list[WindowRecord] = []

    for i, (w, st) in enumerate(matched):
        sid = f"{prefix}{i:06d}_{w.chrom}_{w.start}_{w.end}"
        seqs.append(w.seq)
        seq_ids.append(sid)
        labels.append(w.label)
        strata.append(st)
        records.append(
            WindowRecord(
                seq_id=sid,
                chrom=w.chrom,
                start=w.start,
                end=w.end,
                strand=w.strand,
                feature_class=w.feature_class,
                label=w.label,
                gene=w.gene,
                split=split_name,
                stratum=st,
            )
        )

    corp = corpus_from_sequences(
        seqs,
        seq_ids=seq_ids,
        strand_mode=strand_mode,
        labels=np.asarray(labels, dtype=np.int32),
        strata=np.asarray(strata, dtype=np.int32),
    )
    return corp, records


def _write_split_files(corpus: Corpus, stem: Path) -> list[Path]:
    fa_path = stem.with_suffix(".fa")
    lab_path = Path(f"{stem}.labels.tsv")
    st_path = Path(f"{stem}.strata.tsv")

    with open(fa_path, "wt", encoding="utf-8", newline="\n") as fh:
        for i in range(corpus.n_seqs):
            sv = corpus.seq_view(i)
            chars = np.full(sv.size, "N", dtype="<U1")
            valid = sv < ALPHABET_SIZE
            if np.any(valid):
                chars[valid] = _BASE_ALPHA[sv[valid]]
            fh.write(f">{corpus.seq_ids[i]}\n{''.join(chars.tolist())}\n")

    assert corpus.labels is not None
    with open(lab_path, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("seq_id\tlabel\n")
        for sid, lab in zip(corpus.seq_ids, corpus.labels.tolist()):
            fh.write(f"{sid}\t{int(lab)}\n")

    assert corpus.strata is not None
    with open(st_path, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("seq_id\tstratum\n")
        for sid, st in zip(corpus.seq_ids, corpus.strata.tolist()):
            fh.write(f"{sid}\t{int(st)}\n")

    return [fa_path, lab_path, st_path]


def write_windows_output(
    result: WindowsResult,
    out_dir: str | os.PathLike[str],
) -> dict[str, Path]:
    """Write FASTA, labels, strata, ``windows.tsv``, and strict ``report.json``."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}

    d_fa, d_lab, d_st = _write_split_files(result.discovery, out / "discovery")
    written["discovery_fasta"] = d_fa
    written["discovery_labels"] = d_lab
    written["discovery_strata"] = d_st

    if result.held_out is not None:
        h_fa, h_lab, h_st = _write_split_files(result.held_out, out / "held_out")
        written["held_out_fasta"] = h_fa
        written["held_out_labels"] = h_lab
        written["held_out_strata"] = h_st

    win_tsv = out / "windows.tsv"
    with open(win_tsv, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("seq_id\tchrom\tstart\tend\tstrand\tclass\tlabel\tgene\tsplit\tstratum\n")
        for rec in result.records:
            fh.write(
                f"{rec.seq_id}\t{rec.chrom}\t{rec.start}\t{rec.end}\t{rec.strand}\t"
                f"{rec.feature_class}\t{rec.label}\t{rec.gene}\t{rec.split}\t{rec.stratum}\n"
            )
    written["windows_tsv"] = win_tsv

    report_path = out / "report.json"
    report_path.write_text(
        json.dumps(result.report, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    written["report_json"] = report_path
    return written


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------
def _validate_positive_int(val: int, name: str) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise TypeError(f"{name} must be an integer, got {val!r}")
    out = int(val)
    if out < 1:
        raise ValueError(f"{name} must be >= 1, got {out}")
    return out


def _effective_min_windows(min_windows: int, window_len: int, word_order: int | None) -> int:
    req = min_windows
    if word_order is not None:
        r = _validate_positive_int(word_order, "word_order")
        if r < 2:
            raise ValueError(f"word_order must be >= 2, got {r}")
        if window_len < r:
            raise ValueError(
                f"window_len={window_len} must be >= word_order={r}"
            )
        # Ensure at least ~5 expected counts per cell on average across 4^r cells.
        order_req = math.ceil((5.0 * (ALPHABET_SIZE ** r)) / max(1, window_len - r + 1))
        req = max(req, order_req)
    return req


def windows_from_annotation(
    genome_fasta: str | os.PathLike[str],
    annotation_path: str | os.PathLike[str],
    *,
    class_a: str,
    class_b: str,
    hold_out: Sequence[str] | None = None,
    window_len: int = 200,
    per_gene: int = 1,
    keep_repeats: bool = False,
    min_windows: int = 20,
    word_order: int | None = None,
    seed: int = 0,
    out_dir: str | os.PathLike[str] | None = None,
    chroms: Sequence[str] | None = None,
) -> WindowsResult:
    """Build clean, composition-matched sequence windows from a genome and annotation.

    Parameters
    ----------
    genome_fasta
        Path to reference genome FASTA (plain or ``.gz``). Streamed one
        chromosome at a time so peak memory tracks the largest chromosome.
    annotation_path
        Path to GFF3 (1-based inclusive), GTF (1-based inclusive), or BED
        (0-based half-open) annotation file (plain or ``.gz``).
    class_a, class_b
        Feature classes to contrast. May be any raw feature type (GFF3/GTF
        column 3) or BED name (column 4), or any of the six derived classes
        ``intron``, ``first_intron``, ``utr5``, ``utr3``, ``intergenic``,
        ``upstream:N``. Class A receives label ``1``; class B receives ``0``.
    hold_out
        Optional chromosome names to place in ``held_out`` instead of
        ``discovery``.
    window_len
        Fixed non-overlapping window length in nt (default ``200``).
    per_gene
        Maximum windows kept per gene (or intergenic gap) per class (default
        ``1``). Values ``> 1`` emit a :class:`UserWarning`.
    keep_repeats
        If ``False`` (default), drop windows containing soft-masked lowercase
        bases. Set ``True`` to retain lowercase repeat bases.
    min_windows
        Minimum matched windows required in each class per split (default
        ``20``).
    word_order
        Optional target word order ``r >= 2`` used to enforce a minimum window
        count sufficient for ``4^r`` word cells.
    seed
        Deterministic RNG seed for per-gene sampling, near-copy tie-breaking,
        and GC+CpG stratum balancing.
    out_dir
        If given, write ``discovery.{fa,labels.tsv,strata.tsv}`` (plus
        ``held_out.*`` when ``hold_out`` is set), ``windows.tsv``, and strict
        RFC 8259 ``report.json``.
    chroms
        Optional subset of chromosome names to include.
    """
    genome_p = Path(genome_fasta)
    annot_p = Path(annotation_path)
    if not genome_p.exists():
        raise FileNotFoundError(f"Genome FASTA not found: {genome_p}")
    if not annot_p.exists():
        raise FileNotFoundError(f"Annotation file not found: {annot_p}")

    if not class_a or not class_b:
        raise ValueError("Both class_a and class_b must be non-empty strings.")
    if class_a == class_b:
        raise ValueError(f"class_a and class_b must be distinct, both are {class_a!r}.")

    # Validate upstream:N syntax upfront.
    _parse_upstream_spec(class_a)
    _parse_upstream_spec(class_b)

    w_len = _validate_positive_int(window_len, "window_len")
    pg = _validate_positive_int(per_gene, "per_gene")
    min_win = _validate_positive_int(min_windows, "min_windows")
    word_order_i = None if word_order is None else _validate_positive_int(word_order, "word_order")
    req_min = _effective_min_windows(min_win, w_len, word_order_i)
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)):
        raise TypeError(f"seed must be an integer, got {seed!r}")
    seed_i = int(seed)

    if pg > 1:
        warnings.warn(
            f"per_gene={pg} > 1: multiple windows from the same gene are not "
            "independent and can severely inflate permutation contrast false-positive "
            "rates (see docs/ANNOTATION_INPUT_PLAN.md §2). Use per_gene=1 for "
            "calibrated inference.",
            UserWarning,
            stacklevel=2,
        )

    hold_out_list = [str(c).strip() for c in (hold_out or ()) if str(c).strip()]
    hold_out_set = set(hold_out_list)
    chrom_filter = {str(c).strip() for c in chroms if str(c).strip()} if chroms is not None else None
    if chrom_filter is not None and hold_out_set:
        chrom_filter = chrom_filter | hold_out_set

    # Parse annotation once.
    annot = _parse_annotation(annot_p, (class_a, class_b), chrom_filter=chrom_filter)
    if not annot.chroms:
        raise ValueError(f"Annotation file contains no features: {annot_p}")

    # Validate requested classes exist (either raw feature types or valid derived classes).
    avail_classes = annot.available_classes()
    for req_cls in (class_a, class_b):
        if _is_derived_class(req_cls):
            canonical_check = "upstream:N" if req_cls.startswith("upstream:") else req_cls
            if canonical_check not in avail_classes:
                raise ValueError(
                    f"Requested class {req_cls!r} has no regions in {annot_p}. "
                    f"Available classes in file: {', '.join(avail_classes) if avail_classes else '(none)'}."
                )
        elif req_cls not in annot.raw_types_present:
            raise ValueError(
                f"Requested class {req_cls!r} is absent from {annot_p}. "
                f"Available classes in file: {', '.join(avail_classes) if avail_classes else '(none)'}."
            )

    # Determine which chromosomes we need to buffer sequence for.
    target_chroms = set(annot.chroms)
    if chrom_filter is not None:
        target_chroms &= chrom_filter

    # Validate both requested classes produce at least one interval on target_chroms.
    has_any_a = False
    has_any_b = False
    sentinel_len = 10**12
    for ch in target_chroms:
        if not has_any_a and annot.intervals_for_class(class_a, ch, sentinel_len):
            has_any_a = True
        if not has_any_b and annot.intervals_for_class(class_b, ch, sentinel_len):
            has_any_b = True
        if has_any_a and has_any_b:
            break

    if not has_any_a:
        raise ValueError(
            f"Requested class {class_a!r} produced no regions in {annot_p}. "
            f"Available classes in file: {', '.join(avail_classes)}."
        )
    if not has_any_b:
        raise ValueError(
            f"Requested class {class_b!r} produced no regions in {annot_p}. "
            f"Available classes in file: {', '.join(avail_classes)}."
        )

    # Stream genome FASTA one chromosome at a time: execute Steps 1-3 & 5 per chrom,
    # while tracking strand presence strictly over matched genome chromosomes.
    genome_chroms_seen: list[str] = []
    matched_chroms: list[str] = []
    disc_chroms: list[str] = []
    held_chroms: list[str] = []
    matched_has_unstranded = (class_a == "intergenic" or class_b == "intergenic")
    minus_kept_step3: dict[str, dict[str, int]] = {
        "discovery": {"a": 0, "b": 0},
        "held_out": {"a": 0, "b": 0},
    }

    split_steps: dict[str, dict[str, dict[str, int]]] = {
        "discovery": _empty_step_counts(),
        "held_out": _empty_step_counts(),
    }
    split_candidates: dict[str, list[_CandidateWindow]] = {
        "discovery": [],
        "held_out": [],
    }
    # Track gene IDs across chroms in case a malformed annotation repeats a gene ID.
    gene_chroms_seen: dict[tuple[str, int, str], set[str]] = defaultdict(set)

    for chrom, seq_buf, chrom_len in _iter_fasta_chroms(genome_p, needed_chroms=target_chroms):
        genome_chroms_seen.append(chrom)
        if seq_buf is None or chrom not in target_chroms:
            continue

        matched_chroms.append(chrom)
        split_name = "held_out" if chrom in hold_out_set else "discovery"
        if split_name == "held_out":
            held_chroms.append(chrom)
        else:
            disc_chroms.append(chrom)

        sc = split_steps[split_name]
        ivs_a = annot.intervals_for_class(class_a, chrom, chrom_len)
        ivs_b = annot.intervals_for_class(class_b, chrom, chrom_len)
        if not matched_has_unstranded:
            if any(iv.strand not in ("+", "-") for iv in ivs_a) or any(
                iv.strand not in ("+", "-") for iv in ivs_b
            ):
                matched_has_unstranded = True

        sc["raw_intervals"]["a"] += len(ivs_a)
        sc["raw_intervals"]["b"] += len(ivs_b)
        raw_pot_a = sum((iv.end - iv.start) // w_len for iv in ivs_a)
        raw_pot_b = sum((iv.end - iv.start) // w_len for iv in ivs_b)
        sc["raw_potential_windows"]["a"] += raw_pot_a
        sc["raw_potential_windows"]["b"] += raw_pot_b

        # Step 1: Drop any region where classes A and B overlap.
        merged_a = _merge_spans([(iv.start, iv.end) for iv in ivs_a])
        merged_b = _merge_spans([(iv.start, iv.end) for iv in ivs_b])
        ends_a = [e for _, e in merged_a]
        ends_b = [e for _, e in merged_b]

        clean_a: list[_Interval] = []
        for iv in ivs_a:
            for s, e in _subtract_spans(iv.start, iv.end, merged_b, ends_b):
                clean_a.append(_Interval(s, e, iv.strand, iv.gene))

        clean_b: list[_Interval] = []
        for iv in ivs_b:
            for s, e in _subtract_spans(iv.start, iv.end, merged_a, ends_a):
                clean_b.append(_Interval(s, e, iv.strand, iv.gene))

        cut_a = sum((iv.end - iv.start) // w_len for iv in clean_a)
        cut_b = sum((iv.end - iv.start) // w_len for iv in clean_b)
        sc["step1_overlap_dropped"]["a"] += raw_pot_a - cut_a
        sc["step1_overlap_dropped"]["b"] += raw_pot_b - cut_b
        sc["step2_cut_windows"]["a"] += cut_a
        sc["step2_cut_windows"]["b"] += cut_b

        # Steps 2 & 3: Cut non-overlapping windows and filter N/invalid & repeats.
        # Group surviving windows by (label, gene) for immediate Step 5 per chrom;
        # Step 4 strand orientation is applied once matched-chrom strand_mode is finalized.
        grouped: dict[tuple[int, str], list[_CandidateWindow]] = defaultdict(list)

        for label, key_ch, fcls, clean_ivs in (
            (1, "a", class_a, clean_a),
            (0, "b", class_b, clean_b),
        ):
            for iv in clean_ivs:
                if iv.end - iv.start < w_len:
                    continue
                for pos in range(iv.start, iv.end - w_len + 1, w_len):
                    raw_view = np.frombuffer(seq_buf, dtype=np.uint8, count=w_len, offset=pos)
                    enc_upper = _LUT_UPPER[raw_view]
                    if np.any(enc_upper >= ALPHABET_SIZE):
                        sc["step3_n_invalid_dropped"][key_ch] += 1
                        continue
                    if not keep_repeats:
                        enc_mask = _LUT_MASK[raw_view]
                        if np.any(enc_mask >= ALPHABET_SIZE):
                            sc["step3_repeats_dropped"][key_ch] += 1
                            continue
                    sc["step3_quality_kept"][key_ch] += 1
                    if iv.strand == "-":
                        minus_kept_step3[split_name][key_ch] += 1

                    win_seq = np.ascontiguousarray(enc_upper, dtype=np.uint8)
                    grouped[(label, iv.gene)].append(
                        _CandidateWindow(
                            chrom=chrom,
                            start=pos,
                            end=pos + w_len,
                            strand=iv.strand,
                            feature_class=fcls,
                            label=label,
                            gene=iv.gene,
                            split=split_name,
                            seq=win_seq,
                        )
                    )

        # Release chromosome sequence buffer before Step 5 / next chromosome.
        del seq_buf

        # Step 5: Keep at most per_gene windows per (gene, class), deterministic with seed.
        for label, gene_id in sorted(grouped.keys()):
            wins_g = grouped[(label, gene_id)]
            wins_g.sort(key=lambda w: (w.start, w.end))
            key_ch = "a" if label == 1 else "b"
            gene_chroms_seen[(split_name, label, gene_id)].add(chrom)
            m = len(wins_g)
            if m <= pg:
                split_candidates[split_name].extend(wins_g)
                sc["step5_per_gene_kept"][key_ch] += m
            else:
                g_rng = np.random.default_rng(_derive_seed(seed_i, "step5", chrom, gene_id, label))
                chosen = sorted(g_rng.choice(m, size=pg, replace=False).tolist())
                for idx in chosen:
                    split_candidates[split_name].append(wins_g[idx])
                sc["step5_per_gene_dropped"][key_ch] += m - pg
                sc["step5_per_gene_kept"][key_ch] += pg

    # Hard error 1: Chromosome name mismatch between genome and annotation.
    if not matched_chroms:
        g_sample = ", ".join(genome_chroms_seen[:6]) or "(none)"
        a_sample = ", ".join(sorted(annot.chroms)[:6]) or "(none)"
        raise ValueError(
            "Chromosome names do not match between genome FASTA and annotation file "
            f"(e.g. 'chr1' vs '1' vs 'NC_000001.11'). "
            f"Genome chromosomes (sample): [{g_sample}]; "
            f"annotation chromosomes (sample): [{a_sample}]."
        )

    # Validate any requested hold-out chromosomes were matched.
    if hold_out_set:
        missing_ho = sorted(hold_out_set - set(matched_chroms))
        if missing_ho:
            raise ValueError(
                f"Hold-out chromosome(s) not found in matched genome/annotation: "
                f"{', '.join(missing_ho)}. Matched chromosomes: {', '.join(matched_chroms[:10])}."
            )

    # Edge-case guard: if any gene_id spanned >1 chromosome in a split, enforce per_gene globally.
    for split_name in ("discovery", "held_out"):
        multi_genes = {
            (lbl, gid)
            for (sp, lbl, gid), chs in gene_chroms_seen.items()
            if sp == split_name and len(chs) > 1
        }
        if not multi_genes:
            continue
        sc = split_steps[split_name]
        kept_list: list[_CandidateWindow] = []
        bucket: dict[tuple[int, str], list[_CandidateWindow]] = defaultdict(list)
        for w in split_candidates[split_name]:
            if (w.label, w.gene) in multi_genes:
                bucket[(w.label, w.gene)].append(w)
            else:
                kept_list.append(w)
        for (lbl, gid), wins_g in sorted(bucket.items()):
            key_ch = "a" if lbl == 1 else "b"
            if len(wins_g) <= pg:
                kept_list.extend(wins_g)
            else:
                g_rng = np.random.default_rng(_derive_seed(seed_i, "step5_global", split_name, gid, lbl))
                chosen = sorted(g_rng.choice(len(wins_g), size=pg, replace=False).tolist())
                for idx in chosen:
                    kept_list.append(wins_g[idx])
                extra_drop = len(wins_g) - pg
                sc["step5_per_gene_dropped"][key_ch] += extra_drop
                sc["step5_per_gene_kept"][key_ch] -= extra_drop
        split_candidates[split_name] = kept_list

    # Finalize strand_mode strictly over matched genome chromosomes and apply Step 4 orientation.
    strand_mode: StrandMode = "both" if matched_has_unstranded else "single"
    if strand_mode == "single":
        for split_name in ("discovery", "held_out"):
            split_steps[split_name]["step4_oriented_reverse_complement"]["a"] = minus_kept_step3[split_name]["a"]
            split_steps[split_name]["step4_oriented_reverse_complement"]["b"] = minus_kept_step3[split_name]["b"]
            for w in split_candidates[split_name]:
                if w.strand == "-":
                    w.seq = np.ascontiguousarray((3 - w.seq)[::-1], dtype=np.uint8)

    # Step 6: Exact canonical 20-mer near-copy deduplication (discovery first, then held_out).
    active_splits = ("discovery", "held_out") if hold_out_set else ("discovery",)
    dedup_d, drop6_da, drop6_db, dedup_h, drop6_ha, drop6_hb = _dedup_near_copies_splits(
        split_candidates["discovery"],
        split_candidates["held_out"] if hold_out_set else [],
        seed=seed_i,
    )
    split_deduped: dict[str, list[_CandidateWindow]] = {
        "discovery": dedup_d,
        "held_out": dedup_h,
    }
    split_drop6: dict[str, tuple[int, int]] = {
        "discovery": (drop6_da, drop6_db),
        "held_out": (drop6_ha, drop6_hb),
    }

    corpora: dict[str, Corpus] = {}
    all_records: list[WindowRecord] = []
    splits_report: dict[str, Any] = {}

    for split_name in active_splits:
        sc = split_steps[split_name]
        deduped = split_deduped[split_name]
        drop6_a, drop6_b = split_drop6[split_name]

        sc["step6_near_copy_dropped"]["a"] = drop6_a
        sc["step6_near_copy_dropped"]["b"] = drop6_b
        kept6_a = sum(1 for w in deduped if w.label == 1)
        kept6_b = len(deduped) - kept6_a
        sc["step6_near_copy_kept"]["a"] = kept6_a
        sc["step6_near_copy_kept"]["b"] = kept6_b

        # Step 7: Joint (GC bin, CpG count bin) matching into strata.
        matched, unm_a, unm_b, bal_a, bal_b, n_strata = _match_gc_cpg_strata(
            deduped, seed=seed_i, split_tag=split_name
        )
        sc["step7_unmatched_strata_dropped"]["a"] = unm_a
        sc["step7_unmatched_strata_dropped"]["b"] = unm_b
        sc["step7_strata_balance_dropped"]["a"] = bal_a
        sc["step7_strata_balance_dropped"]["b"] = bal_b
        kept7_a = sum(1 for w, _ in matched if w.label == 1)
        kept7_b = len(matched) - kept7_a
        sc["step7_matched_kept"]["a"] = kept7_a
        sc["step7_matched_kept"]["b"] = kept7_b

        # Hard error 3: Too few windows remaining for either class.
        if kept7_a < req_min or kept7_b < req_min:
            raise ValueError(
                f"Too few matched windows in {split_name!r} split for contrast "
                f"{class_a!r} vs {class_b!r}: got {kept7_a} ({class_a}) and "
                f"{kept7_b} ({class_b}), require at least {req_min} per class "
                f"(window_len={w_len}, word_order={word_order_i}). "
                f"Step counts: cut=({sc['step2_cut_windows']['a']},{sc['step2_cut_windows']['b']}), "
                f"quality_kept=({sc['step3_quality_kept']['a']},{sc['step3_quality_kept']['b']}), "
                f"per_gene_kept=({sc['step5_per_gene_kept']['a']},{sc['step5_per_gene_kept']['b']}), "
                f"near_copy_kept=({sc['step6_near_copy_kept']['a']},{sc['step6_near_copy_kept']['b']}), "
                f"matched_kept=({kept7_a},{kept7_b})."
            )

        corp, recs = _pack_split_corpus(matched, split_name=split_name, strand_mode=strand_mode)
        corpora[split_name] = corp
        all_records.extend(recs)
        splits_report[split_name] = {
            "n_windows_a": kept7_a,
            "n_windows_b": kept7_b,
            "n_windows_total": len(matched),
            "n_strata": n_strata,
            "chroms": held_chroms if split_name == "held_out" else disc_chroms,
            "steps": sc,
        }

    # Aggregate step counts across active splits.
    total_steps = _empty_step_counts()
    for split_name in active_splits:
        sc = split_steps[split_name]
        for k_step, vals in sc.items():
            total_steps[k_step]["a"] += vals["a"]
            total_steps[k_step]["b"] += vals["b"]

    report: dict[str, Any] = {
        "genome": str(genome_p),
        "annotation": str(annot_p),
        "annotation_format": annot.fmt,
        "class_a": class_a,
        "class_b": class_b,
        "label_map": {class_a: 1, class_b: 0},
        "strand_mode": strand_mode,
        "window_len": w_len,
        "per_gene": pg,
        "keep_repeats": bool(keep_repeats),
        "min_windows": req_min,
        "word_order": word_order_i,
        "seed": seed_i,
        "hold_out_chroms": hold_out_list,
        "matched_chroms": matched_chroms,
        "n_genes_total": annot.n_genes_total,
        "n_transcripts_selected": annot.n_transcripts_selected,
        "steps": total_steps,
        "splits": {
            "discovery": splits_report["discovery"],
            "held_out": splits_report.get("held_out"),
        },
    }

    result = WindowsResult(
        discovery=corpora["discovery"],
        held_out=corpora.get("held_out"),
        records=tuple(all_records),
        report=report,
        strand_mode=strand_mode,
    )

    if out_dir is not None:
        write_windows_output(result, out_dir)

    return result


__all__ = [
    "AnnotationFormat",
    "DERIVED_CLASSES",
    "WindowRecord",
    "WindowsResult",
    "windows_from_annotation",
    "write_windows_output",
]
