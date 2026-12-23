"""Comprehensive tests for annotation-guided window extraction (``damask.regions`` and ``damask windows``).

Covers all seven rows of ``docs/ANNOTATION_INPUT_PLAN.md`` §6 plus all seven
cleaning steps, hard error conditions, CLI integration, and step-count
conservation invariants:
  1. Exact coordinates (GFF3 1-based inclusive & BED 0-based half-open on + and - strands, plain & .gz).
  2. Derived classes (intron, first_intron, utr5, utr3, intergenic, upstream:N)
     and longest-coding-transcript selection on a hand-worked 2-transcript gene on + and - strands.
  3. All 7 cleaning steps, step-count conservation, strict RFC 8259 report.json, hard errors, and CLI.
  4. Oracle-failure simulation from §2 (400 genes, 10 windows/gene, 30% repeated-tract genes).
  5. Random split by gene (400 runs confirming FWER near 0.05).
  6. Planted word recovered with the right sign through ``scan_contrast``.
  7. Real-data human hg38 + GENCODE CDS vs 3' UTR showing TAG depleted in CDS (skipped if local files absent).
  8. Peak-memory ``tracemalloc`` check confirming streaming peak tracks 1 chromosome, not whole genome.
"""

from __future__ import annotations

import gzip
import json
import tracemalloc
import warnings
from pathlib import Path

import numpy as np
import pytest

import damask
from damask import cli, pipeline, regions
from damask.masks import str_to_word_code
from damask.types import ScanConfig

_RC_TABLE = str.maketrans("ACGTacgt", "TGCAtgca")
_BASE_STR = np.array(["A", "C", "G", "T"], dtype="<U1")


def _revcomp(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def _decode_corpus_seq(corp: damask.Corpus, i: int) -> str:
    return "".join(_BASE_STR[corp.seq_view(i)].tolist())


def _balanced_seq(rng: np.random.Generator, length: int) -> str:
    """Generate a random ACGT sequence with exact 50% GC and zero CpG variance drift.

    Creates windows whose (GC, CpG) bins match cleanly for small hand-worked
    coordinate/derived-class tests while staying free of accidental 20-mer collisions.
    """
    # Build random A/T and C/G pairs without creating CpG variation: use blocks of 4
    # containing A, C, G, T in random order, avoiding C immediately followed by G if needed.
    # Better: sample random permutation of equal A,C,G,T counts so GC is exact 50%,
    # and reject until CpG count lies in a fixed target band [target_lo, target_hi].
    half = length // 2
    q1 = half // 2
    q2 = half - q1
    rem = length - 2 * half
    target_cpg = max(1, round(length / 16))
    for _ in range(500):
        arr = np.array(
            [0] * q1 + [3] * (q2 + rem) + [1] * q1 + [2] * q2,
            dtype=np.uint8,
        )
        rng.shuffle(arr)
        cpg = int(np.count_nonzero((arr[:-1] == 1) & (arr[1:] == 2)))
        if cpg == target_cpg:
            return "".join(_BASE_STR[arr].tolist())
    return "".join(_BASE_STR[arr].tolist())


def _assert_step_conservation(steps: dict[str, dict[str, int]]) -> None:
    for cls_k in ("a", "b"):
        assert steps["raw_potential_windows"][cls_k] - steps["step1_overlap_dropped"][cls_k] == steps["step2_cut_windows"][cls_k]
        assert (
            steps["step2_cut_windows"][cls_k]
            - steps["step3_n_invalid_dropped"][cls_k]
            - steps["step3_repeats_dropped"][cls_k]
            == steps["step3_quality_kept"][cls_k]
        )
        assert (
            steps["step3_quality_kept"][cls_k] - steps["step5_per_gene_dropped"][cls_k]
            == steps["step5_per_gene_kept"][cls_k]
        )
        assert (
            steps["step5_per_gene_kept"][cls_k] - steps["step6_near_copy_dropped"][cls_k]
            == steps["step6_near_copy_kept"][cls_k]
        )
        assert (
            steps["step6_near_copy_kept"][cls_k]
            - steps["step7_unmatched_strata_dropped"][cls_k]
            - steps["step7_strata_balance_dropped"][cls_k]
            == steps["step7_matched_kept"][cls_k]
        )
    assert steps["step7_matched_kept"]["a"] == steps["step7_matched_kept"]["b"]


# ---------------------------------------------------------------------------
# Row 1: Exact coordinates (GFF3 1-based & BED 0-based on + and - strands)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("compress", [False, True])
def test_exact_coordinates_gff3_and_bed_both_strands(tmp_path: Path, compress: bool) -> None:
    rng = np.random.default_rng(101)
    win = 40
    # Construct a 600-bp chromosome with distinct, matched-GC/CpG 40-bp segments at known 0-based offsets.
    chrom_list = list("A" * 600)
    seg_a_plus = _balanced_seq(rng, win)   # 0-based [20, 60)  -> GFF3 21..60,  + strand
    seg_a_minus = _balanced_seq(rng, win)  # 0-based [120, 160) -> GFF3 121..160, - strand
    seg_b_plus = _balanced_seq(rng, win)   # 0-based [220, 260) -> GFF3 221..260, + strand
    seg_b_minus = _balanced_seq(rng, win)  # 0-based [320, 360) -> GFF3 321..360, - strand
    chrom_list[20:60] = list(seg_a_plus)
    chrom_list[120:160] = list(seg_a_minus)
    chrom_list[220:260] = list(seg_b_plus)
    chrom_list[320:360] = list(seg_b_minus)
    chrom_seq = "".join(chrom_list)

    fa_path = tmp_path / ("genome.fa.gz" if compress else "genome.fa")
    gff_path = tmp_path / ("ann.gff3.gz" if compress else "ann.gff3")
    bed_path = tmp_path / ("ann.bed.gz" if compress else "ann.bed")

    fa_text = f">chr1\n{chrom_seq[:300]}\n{chrom_seq[300:]}\n"
    gff_text = "\n".join([
        "##gff-version 3",
        "chr1\tsrc\tfeatA\t21\t60\t.\t+\t.\tID=a1;gene_id=ga1",
        "chr1\tsrc\tfeatA\t121\t160\t.\t-\t.\tID=a2;gene_id=ga2",
        "chr1\tsrc\tfeatB\t221\t260\t.\t+\t.\tID=b1;gene_id=gb1",
        "chr1\tsrc\tfeatB\t321\t360\t.\t-\t.\tID=b2;gene_id=gb2",
        "",
    ])
    bed_text = "\n".join([
        "chr1\t20\t60\tfeatA\t0\t+",
        "chr1\t120\t160\tfeatA\t0\t-",
        "chr1\t220\t260\tfeatB\t0\t+",
        "chr1\t320\t360\tfeatB\t0\t-",
        "",
    ])

    for p, txt in ((fa_path, fa_text), (gff_path, gff_text), (bed_path, bed_text)):
        if compress:
            with gzip.open(p, "wt", encoding="utf-8") as fh:
                fh.write(txt)
        else:
            p.write_text(txt, encoding="utf-8")

    expected_a = {seg_a_plus, _revcomp(seg_a_minus)}
    expected_b = {seg_b_plus, _revcomp(seg_b_minus)}
    expected_coords = {(20, 60, "+", 1), (120, 160, "-", 1), (220, 260, "+", 0), (320, 360, "-", 0)}

    for ann_p, expected_fmt in ((gff_path, "gff3"), (bed_path, "bed")):
        res = damask.windows_from_annotation(
            fa_path,
            ann_p,
            class_a="featA",
            class_b="featB",
            window_len=win,
            per_gene=1,
            min_windows=1,
            seed=0,
        )
        assert res.strand_mode == "single"
        assert res.held_out is None
        assert res.report["annotation_format"] == expected_fmt
        assert res.discovery.n_seqs == 4
        assert res.report["steps"]["step4_oriented_reverse_complement"] == {"a": 1, "b": 1}
        _assert_step_conservation(res.report["steps"])

        got_a = {_decode_corpus_seq(res.discovery, i) for i in range(res.discovery.n_seqs) if res.discovery.labels[i] == 1}
        got_b = {_decode_corpus_seq(res.discovery, i) for i in range(res.discovery.n_seqs) if res.discovery.labels[i] == 0}
        assert got_a == expected_a
        assert got_b == expected_b

        got_coords = {(r.start, r.end, r.strand, r.label) for r in res.records}
        assert got_coords == expected_coords

    # Unstranded BED (no strand column) -> strand_mode == "both" and NO reverse complementation.
    bed_unstr = tmp_path / "unstr.bed"
    bed_unstr.write_text(
        "chr1\t20\t60\tfeatA\nchr1\t120\t160\tfeatA\nchr1\t220\t260\tfeatB\nchr1\t320\t360\tfeatB\n",
        encoding="utf-8",
    )
    res_u = regions.windows_from_annotation(
        fa_path, bed_unstr, class_a="featA", class_b="featB", window_len=win, min_windows=1
    )
    assert res_u.strand_mode == "both"
    got_a_u = {_decode_corpus_seq(res_u.discovery, i) for i in range(res_u.discovery.n_seqs) if res_u.discovery.labels[i] == 1}
    assert got_a_u == {seg_a_plus, seg_a_minus}


# ---------------------------------------------------------------------------
# Row 2: Derived classes + 2-transcript selection on + and - strands
# ---------------------------------------------------------------------------
def test_derived_classes_hand_worked_two_transcript_genes_plus_and_minus(tmp_path: Path) -> None:
    """Hand-worked genome with two 2-transcript coding genes (one +, one -).

    Gene G_plus (+ strand, genomic [200, 1000)):
      - tx_short (non-coding OR shorter coding): exons [200, 320), [600, 1000); CDS [620, 740) -> CDS len 120
      - tx_long  (longest coding, SELECTED):
          exon1: [200, 360)  -> utr5 part [200, 280), CDS part [280, 360) (len 80)
          intron1 (first_intron on +): [360, 480) (len 120)
          exon2: [480, 640)  -> CDS part [480, 640) (len 160)
          intron2 (second intron on +): [640, 760) (len 120)
          exon3: [760, 960)  -> CDS part [760, 840) (len 80), utr3 part [840, 960) (len 120)
        Total CDS len = 320 > 120, so tx_long MUST be selected!
        upstream:80 on + -> [120, 200)

    Intergenic gaps (chrom length 2400):
      - [0, 200)
      - [1000, 1320)
      - [2120, 2400)

    Gene G_minus (- strand, genomic [1320, 2120)):
      - tx_m_noncoding (longer exon span 700, CDS len 0): exon [1320, 2020) -> MUST NOT beat coding tx!
      - tx_m_coding (longest coding, SELECTED):
          exon3 (3' end on -): [1360, 1560) -> utr3 part [1360, 1480) (len 120), CDS [1480, 1560) (len 80)
          intron2 (second intron on -): [1560, 1680) (len 120)
          exon2: [1680, 1840) -> CDS [1680, 1840) (len 160)
          intron1 (FIRST intron on -!): [1840, 1960) (len 120)
          exon1 (5' end on -): [1960, 2120) -> CDS [1960, 2040) (len 80), utr5 part [2040, 2120) (len 80)
        Total CDS len = 320 > 0, so tx_m_coding MUST be selected even though tx_m_noncoding has longer exons!
        upstream:80 on - -> [2120, 2200)
    """
    rng = np.random.default_rng(202)
    win = 40
    # Build 2400-bp chromosome tiled in 40-bp balanced blocks so every derived region
    # has matched GC & CpG and unique 20-mers.
    blocks = [_balanced_seq(rng, win) for _ in range(2400 // win)]
    chrom_seq = "".join(blocks)
    assert len(chrom_seq) == 2400

    fa_path = tmp_path / "genome.fa"
    fa_path.write_text(f">chr1\n{chrom_seq}\n", encoding="utf-8")

    # 1-based inclusive GFF3 (intentionally shuffled row order for robustness check).
    gff_lines = [
        "##gff-version 3",
        # G_plus
        "chr1\tsim\tgene\t201\t1000\t.\t+\t.\tID=G_plus",
        "chr1\tsim\tmRNA\t201\t1000\t.\t+\t.\tID=tx_short;Parent=G_plus",
        "chr1\tsim\texon\t201\t320\t.\t+\t.\tParent=tx_short",
        "chr1\tsim\texon\t601\t1000\t.\t+\t.\tParent=tx_short",
        "chr1\tsim\tCDS\t621\t740\t.\t+\t0\tParent=tx_short",
        # tx_long children before mRNA line to test out-of-order GFF3 resolution
        "chr1\tsim\texon\t201\t360\t.\t+\t.\tParent=tx_long",
        "chr1\tsim\tCDS\t281\t360\t.\t+\t0\tParent=tx_long",
        "chr1\tsim\texon\t481\t640\t.\t+\t.\tParent=tx_long",
        "chr1\tsim\tCDS\t481\t640\t.\t+\t0\tParent=tx_long",
        "chr1\tsim\texon\t761\t960\t.\t+\t.\tParent=tx_long",
        "chr1\tsim\tCDS\t761\t840\t.\t+\t0\tParent=tx_long",
        "chr1\tsim\tmRNA\t201\t960\t.\t+\t.\tID=tx_long;Parent=G_plus",
        # G_minus (aligned on 40-bp blocks)
        "chr1\tsim\tgene\t1321\t2120\t.\t-\t.\tID=G_minus",
        "chr1\tsim\ttranscript\t1321\t2020\t.\t-\t.\tID=tx_m_noncoding;Parent=G_minus",
        "chr1\tsim\texon\t1321\t2020\t.\t-\t.\tParent=tx_m_noncoding",
        "chr1\tsim\tmRNA\t1361\t2120\t.\t-\t.\tID=tx_m_coding;Parent=G_minus",
        "chr1\tsim\texon\t1361\t1560\t.\t-\t.\tParent=tx_m_coding",
        "chr1\tsim\tCDS\t1481\t1560\t.\t-\t0\tParent=tx_m_coding",
        "chr1\tsim\texon\t1681\t1840\t.\t-\t.\tParent=tx_m_coding",
        "chr1\tsim\tCDS\t1681\t1840\t.\t-\t0\tParent=tx_m_coding",
        "chr1\tsim\texon\t1961\t2120\t.\t-\t.\tParent=tx_m_coding",
        "chr1\tsim\tCDS\t1961\t2040\t.\t-\t0\tParent=tx_m_coding",
    ]
    gff_path = tmp_path / "genes.gff3"
    gff_path.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    # 1. utr5 vs utr3 (both stranded -> single)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res_utr = regions.windows_from_annotation(
            fa_path, gff_path, class_a="utr5", class_b="utr3",
            window_len=win, per_gene=10, min_windows=1, seed=0,
        )
    assert res_utr.strand_mode == "single"
    utr5_recs = [r for r in res_utr.records if r.feature_class == "utr5"]
    utr3_recs = [r for r in res_utr.records if r.feature_class == "utr3"]
    # utr5 intervals: + [200, 280), - [2040, 2120)
    assert all((200 <= r.start < r.end <= 280) if r.strand == "+" else (2040 <= r.start < r.end <= 2120) for r in utr5_recs)
    # utr3 intervals: + [840, 960), - [1360, 1480)
    assert all((840 <= r.start < r.end <= 960) if r.strand == "+" else (1360 <= r.start < r.end <= 1480) for r in utr3_recs)
    # Verify reverse-complement orientation on - strand records.
    for i, r in enumerate(res_utr.records):
        expected = _revcomp(chrom_seq[r.start:r.end]) if r.strand == "-" else chrom_seq[r.start:r.end]
        assert _decode_corpus_seq(res_utr.discovery, i) == expected

    # 2. first_intron vs CDS (verify + gets leftmost [360, 480) and - gets RIGHTMOST [1840, 1960)!)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res_fi = regions.windows_from_annotation(
            fa_path, gff_path, class_a="first_intron", class_b="CDS",
            window_len=win, per_gene=10, min_windows=1, seed=0,
        )
    fi_recs = [r for r in res_fi.records if r.feature_class == "first_intron"]
    assert len(fi_recs) == 6  # 3 windows of 40bp in [360,480) + 3 windows of 40bp in [1840,1960)
    assert {(r.start, r.end, r.strand) for r in fi_recs} == {
        (360, 400, "+"), (400, 440, "+"), (440, 480, "+"),
        (1840, 1880, "-"), (1880, 1920, "-"), (1920, 1960, "-"),
    }

    # 3. intron (all introns) vs upstream:80
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res_iu = regions.windows_from_annotation(
            fa_path, gff_path, class_a="intron", class_b="upstream:80",
            window_len=win, per_gene=10, min_windows=1, seed=0,
        )
    assert res_iu.strand_mode == "single"
    up_recs = [r for r in res_iu.records if r.feature_class == "upstream:80"]
    # upstream:80 -> + [120, 200) (2 windows), - [2120, 2200) (2 windows)
    assert {(r.start, r.end, r.strand) for r in up_recs} == {
        (120, 160, "+"), (160, 200, "+"),
        (2120, 2160, "-"), (2160, 2200, "-"),
    }
    in_recs = [r for r in res_iu.records if r.feature_class == "intron"]
    valid_intron_ranges = [(360, 480), (640, 760), (1560, 1680), (1840, 1960)]
    assert all(any(lo <= r.start < r.end <= hi for lo, hi in valid_intron_ranges) for r in in_recs)

    # 4. intron vs intergenic (unstranded -> strand_mode == "both", intergenic strictly outside genes)
    res_ig = regions.windows_from_annotation(
        fa_path, gff_path, class_a="intron", class_b="intergenic",
        window_len=win, per_gene=1, min_windows=1, seed=0,
    )
    assert res_ig.strand_mode == "both"
    ig_recs = [r for r in res_ig.records if r.feature_class == "intergenic"]
    valid_ig_ranges = [(0, 200), (1000, 1320), (2120, 2400)]
    assert len(ig_recs) >= 1
    assert all(r.strand == "." and any(lo <= r.start < r.end <= hi for lo, hi in valid_ig_ranges) for r in ig_recs)
    # In strand_mode="both", no sequence is reverse-complemented.
    for i, r in enumerate(res_ig.records):
        assert _decode_corpus_seq(res_ig.discovery, i) == chrom_seq[r.start:r.end]

    # 5. Non-coding 2-transcript gene selects longest non-coding transcript.
    gff_nc = tmp_path / "nc.gff3"
    gff_nc.write_text("\n".join([
        "##gff-version 3",
        "chr1\tsim\tgene\t201\t1000\t.\t+\t.\tID=G_nc",
        "chr1\tsim\ttranscript\t201\t500\t.\t+\t.\tID=nc_short;Parent=G_nc",
        "chr1\tsim\texon\t201\t280\t.\t+\t.\tParent=nc_short",
        "chr1\tsim\texon\t401\t480\t.\t+\t.\tParent=nc_short",
        "chr1\tsim\ttranscript\t201\t1000\t.\t+\t.\tID=nc_long;Parent=G_nc",
        "chr1\tsim\texon\t201\t400\t.\t+\t.\tParent=nc_long",
        "chr1\tsim\texon\t601\t960\t.\t+\t.\tParent=nc_long",
        "",
    ]), encoding="utf-8")
    res_nc = regions.windows_from_annotation(
        fa_path, gff_nc, class_a="intron", class_b="intergenic",
        window_len=win, per_gene=1, min_windows=1, seed=0,
    )
    nc_in = [r for r in res_nc.records if r.feature_class == "intron"]
    assert len(nc_in) == 1
    # nc_long intron is [400, 600), whereas nc_short intron was [280, 400).
    assert 400 <= nc_in[0].start < nc_in[0].end <= 600


# ---------------------------------------------------------------------------
# All 7 cleaning steps, hard errors, and CLI integration
# ---------------------------------------------------------------------------
def test_cleaning_pipeline_steps_errors_and_cli(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    rng = np.random.default_rng(303)
    win = 40
    # Build 2 chromosomes (chr1 discovery, chr2 held_out) testing all 7 steps:
    # - Step 1 overlap between A and B
    # - Step 3 N bases and lowercase soft-masked repeats
    # - Step 5 per_gene > 1 warning
    # - Step 6 near-copy 20-mer dedup (forward + RC) and internal self-repeat NOT dropped
    # - Step 7 unmatched GC/CpG strata dropped & 1:1 matching
    chunks = [_balanced_seq(rng, win) for _ in range(120)]
    # Inject N in chunk 2
    chunks[2] = chunks[2][:10] + "N" + chunks[2][11:]
    # Inject soft-masked lowercase repeat in chunk 3
    chunks[3] = chunks[3][:10] + chunks[3][10:25].lower() + chunks[3][25:]
    # Inject near-copy sharing a 20-mer (forward) between chunk 4 and chunk 5
    chunks[5] = chunks[4][:20] + chunks[5][20:]
    # Inject near-copy sharing a 20-mer (reverse complement) between chunk 6 and chunk 7
    chunks[7] = _revcomp(chunks[6][:20]) + chunks[7][20:]
    # Inject internal repeated 20-mer inside chunk 8 (must NOT self-drop!)
    half_20 = _balanced_seq(rng, 20)
    chunks[8] = half_20 + half_20
    # Inject extreme GC (100% AT) in chunk 9 so it is an unmatched stratum
    chunks[9] = "".join(rng.choice(["A", "T"], size=win).tolist())

    chr1_seq = "".join(chunks[:60])
    chr2_seq = "".join(chunks[60:120])

    fa = tmp_path / "g.fa"
    fa.write_text(f">chr1\n{chr1_seq}\n>chr2\n{chr2_seq}\n", encoding="utf-8")

    # Build BED with distinct features across chr1 and chr2.
    bed_lines: list[str] = []
    # Overlap test: chunk 0 claimed by BOTH A and B (dropped in Step 1!)
    bed_lines.append(f"chr1\t0\t{win}\tA\t0\t+")
    bed_lines.append(f"chr1\t0\t{win}\tB\t0\t+")
    # Chunk 1..9 in class A (different features/genes), plus chunks 10..29 in A, 30..55 in B
    for idx in range(1, 30):
        bed_lines.append(f"chr1\t{idx * win}\t{(idx + 1) * win}\tA\t0\t+")
    for idx in range(30, 58):
        bed_lines.append(f"chr1\t{idx * win}\t{(idx + 1) * win}\tB\t0\t+")
    # Multi-window feature for per_gene test on chr1: [58*win, 60*win) (2 windows)
    bed_lines.append(f"chr1\t{58 * win}\t{60 * win}\tB\t0\t+")
    # chr2 held_out: 25 A windows + 25 B windows
    for idx in range(25):
        bed_lines.append(f"chr2\t{idx * win}\t{(idx + 1) * win}\tA\t0\t+")
    for idx in range(25, 50):
        bed_lines.append(f"chr2\t{idx * win}\t{(idx + 1) * win}\tB\t0\t-")

    bed = tmp_path / "ann.bed"
    bed.write_text("\n".join(bed_lines) + "\n", encoding="utf-8")

    # Test keep_repeats=False vs keep_repeats=True
    res_strict = regions.windows_from_annotation(
        fa, bed, class_a="A", class_b="B", hold_out=["chr2"],
        window_len=win, per_gene=1, keep_repeats=False, min_windows=5, seed=0,
    )
    d_steps = res_strict.report["splits"]["discovery"]["steps"]
    _assert_step_conservation(d_steps)
    _assert_step_conservation(res_strict.report["splits"]["held_out"]["steps"])
    _assert_step_conservation(res_strict.report["steps"])
    assert d_steps["step1_overlap_dropped"] == {"a": 1, "b": 1}
    assert d_steps["step3_n_invalid_dropped"]["a"] == 1
    assert d_steps["step3_repeats_dropped"]["a"] == 1
    assert d_steps["step5_per_gene_dropped"]["b"] == 1
    assert d_steps["step6_near_copy_dropped"]["a"] == 2  # forward + RC 20-mer duplicates dropped
    assert d_steps["step7_unmatched_strata_dropped"]["a"] >= 1  # 100% AT chunk 9 unmatched
    # Internal self-repeat chunk 8 must survive Step 6 (may be kept if stratum matches).
    # Verify exact 1:1 balance in every stratum of discovery and held_out.
    for corp in (res_strict.discovery, res_strict.held_out):
        assert corp is not None
        assert corp.labels is not None and corp.strata is not None
        for st in np.unique(corp.strata):
            m = corp.strata == st
            assert int(np.sum(corp.labels[m] == 1)) == int(np.sum(corp.labels[m] == 0)) >= 1

    res_keep_rep = regions.windows_from_annotation(
        fa, bed, class_a="A", class_b="B", hold_out=["chr2"],
        window_len=win, per_gene=1, keep_repeats=True, min_windows=5, seed=0,
    )
    assert res_keep_rep.report["splits"]["discovery"]["steps"]["step3_repeats_dropped"]["a"] == 0

    # per_gene > 1 emits UserWarning
    with pytest.warns(UserWarning, match="per_gene=2 > 1"):
        regions.windows_from_annotation(
            fa, bed, class_a="A", class_b="B", window_len=win, per_gene=2, min_windows=5, seed=0
        )

    # Hard error 1: chromosome mismatch (chr1 vs 1)
    bad_bed = tmp_path / "bad_chrom.bed"
    bad_bed.write_text(f"1\t0\t{win}\tA\t0\t+\n1\t{win}\t{2*win}\tB\t0\t+\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Chromosome names do not match"):
        regions.windows_from_annotation(fa, bad_bed, class_a="A", class_b="B", window_len=win, min_windows=1)

    # Hard error 2: absent class lists available classes
    with pytest.raises(ValueError, match="Available classes in file:.*A.*B"):
        regions.windows_from_annotation(fa, bed, class_a="NONEXISTENT", class_b="B", window_len=win, min_windows=1)

    # Hard error 2b: bad upstream:N spec
    with pytest.raises(ValueError, match="positive integer"):
        regions.windows_from_annotation(fa, bed, class_a="upstream:0", class_b="B", window_len=win, min_windows=1)
    with pytest.raises(ValueError, match="upstream:N"):
        regions.windows_from_annotation(fa, bed, class_a="upstream:abc", class_b="B", window_len=win, min_windows=1)

    # Hard error 3: too few windows (min_windows and word_order)
    with pytest.raises(ValueError, match="Too few matched windows"):
        regions.windows_from_annotation(fa, bed, class_a="A", class_b="B", window_len=win, min_windows=500)
    with pytest.raises(ValueError, match="Too few matched windows"):
        regions.windows_from_annotation(
            fa, bed, class_a="A", class_b="B", window_len=win, min_windows=1, word_order=5
        )

    # CLI help text includes all 3 known limits from §7
    parser = cli.build_parser()
    help_text = parser._subparsers._group_actions[0].choices["windows"].format_help()
    assert "r >= 3" in help_text and "r = 2" in help_text
    assert "shuffled-base control" in help_text
    assert "Transposon copies" in help_text

    # CLI end-to-end: damask windows -> damask contrast
    out_win = tmp_path / "win_out"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        rc = cli.main([
            "windows", str(fa), str(bed),
            "--a", "A", "--b", "B",
            "--hold-out", "chr2",
            "--window-len", str(win),
            "--per-gene", "2",
            "--min-windows", "5",
            "--seed", "0",
            "--out-dir", str(out_win),
        ])
    assert rc == 0
    err_txt = capsys.readouterr().err
    assert "--per-gene 2 > 1" in err_txt

    for fname in (
        "discovery.fa", "discovery.labels.tsv", "discovery.strata.tsv",
        "held_out.fa", "held_out.labels.tsv", "held_out.strata.tsv",
        "windows.tsv", "report.json",
    ):
        assert (out_win / fname).exists(), f"Missing expected output {fname}"

    # Strict RFC 8259 JSON check (rejects NaN/Infinity)
    rep_loaded = json.loads(
        (out_win / "report.json").read_text(encoding="utf-8"),
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259 constant: {c}")),
    )
    assert rep_loaded["label_map"] == {"A": 1, "B": 0}
    _assert_step_conservation(rep_loaded["steps"])

    # Run `damask contrast` unchanged on `damask windows` output!
    out_ct = tmp_path / "contrast_out"
    rc_ct = cli.main([
        "contrast",
        "--fasta", str(out_win / "discovery.fa"),
        "--labels", str(out_win / "discovery.labels.tsv"),
        "--strata", str(out_win / "discovery.strata.tsv"),
        "--orders", "3", "--max-span", "3",
        "--strand", rep_loaded["strand_mode"],
        "--n-perm", "29",
        "--out-dir", str(out_ct),
    ])
    assert rc_ct == 0
    assert (out_ct / "contrasts.tsv").exists()


# ---------------------------------------------------------------------------
# Row 3: Oracle-failure simulation from §2
# ---------------------------------------------------------------------------
def test_oracle_failure_multi_window_per_gene_vs_one_per_gene(tmp_path: Path) -> None:
    """§2 oracle-failure test: 400 genes, 10 windows of 200 nt, 30% repeated-tract genes.

    With ``per_gene=10`` (all windows), within-gene non-independence severely
    inflates family-wise false positives; with ``per_gene=1`` (default), FWER
    stays calibrated near alpha = 0.05.
    """
    rng = np.random.default_rng(2026)
    n_genes = 400
    n_win_per_gene = 10
    win_len = 200
    gene_len = n_win_per_gene * win_len
    n_affected = int(0.30 * n_genes)  # 120 genes carrying their own repeated tract

    # Construct a 400-gene genome once. Each affected gene carries its own
    # repeated short motif (a 3-mer planted at 18 non-overlapping slots in every
    # window of that gene — correlated across the gene's 10 windows without
    # creating 20-mer near-copies across windows).
    gene_seqs: list[str] = []
    motif_pool = [
        np.array([0, 1, 2], dtype=np.uint8),  # ACG
        np.array([1, 2, 0], dtype=np.uint8),  # CGA
        np.array([2, 0, 1], dtype=np.uint8),  # GAC
        np.array([3, 0, 2], dtype=np.uint8),  # TAG
        np.array([0, 3, 2], dtype=np.uint8),  # ATG
        np.array([2, 3, 0], dtype=np.uint8),  # GTA
    ]
    for g in range(n_genes):
        arr = rng.integers(0, 4, size=(n_win_per_gene, win_len), dtype=np.uint8)
        if g < n_affected:
            motif = motif_pool[g % len(motif_pool)]
            for w in range(n_win_per_gene):
                slots = rng.choice(win_len // 5, size=18, replace=False) * 5
                for s in slots:
                    arr[w, s : s + 3] = motif
        gene_seqs.append("".join(_BASE_STR[arr.ravel()].tolist()))

    fa = tmp_path / "sim400.fa"
    fa.write_text(">chr1\n" + "".join(gene_seqs) + "\n", encoding="utf-8")

    # Build a single GFF3 with all 400 genes to test extraction + verify both
    # per_gene=10 and per_gene=1 through windows_from_annotation, then run 40
    # true-null random gene-class splits.
    n_reps = 40
    rej_all = 0
    rej_one = 0

    # Pre-extract windows via windows_from_annotation on rep 0 to exercise the full
    # annotation pipeline for both per_gene=10 and per_gene=1, and extract per-gene
    # window banks cleanly for fast 40-rep null evaluation.
    gff0 = tmp_path / "sim400_0.gff3"
    perm0 = rng.permutation(n_genes)
    cls_map0 = {int(g): ("A" if i < n_genes // 2 else "B") for i, g in enumerate(perm0)}
    lines0 = ["##gff-version 3"]
    for g in range(n_genes):
        s1 = g * gene_len + 1
        e1 = (g + 1) * gene_len
        lines0.append(f"chr1\tsim\t{cls_map0[g]}\t{s1}\t{e1}\t.\t+\t.\tID=g{g};gene_id=g{g}")
    gff0.write_text("\n".join(lines0) + "\n", encoding="utf-8")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res_all_0 = regions.windows_from_annotation(
            fa, gff0, class_a="A", class_b="B", window_len=win_len, per_gene=10, min_windows=20, seed=0
        )
    res_one_0 = regions.windows_from_annotation(
        fa, gff0, class_a="A", class_b="B", window_len=win_len, per_gene=1, min_windows=20, seed=0
    )
    # Confirm windows_from_annotation genuinely yields ~10x more windows for per_gene=10 vs per_gene=1.
    assert res_all_0.discovery.n_seqs >= 5 * res_one_0.discovery.n_seqs

    # Evaluate 40 true-null random gene assignments (keeping all 10 windows per gene
    # vs 1 window per gene) with r=3, n_perm=199, alpha=0.05.
    all_u8 = damask.io.encode_sequence("".join(gene_seqs)).reshape(n_genes, n_win_per_gene, win_len)
    one_u8 = all_u8[:, 0, :]

    for rep in range(n_reps):
        gene_labels = np.zeros(n_genes, dtype=np.int32)
        gene_labels[rng.choice(n_genes, size=n_genes // 2, replace=False)] = 1

        # All 10 windows per gene
        c_all = damask.io.corpus_from_sequences(
            list(all_u8.reshape(-1, win_len)),
            strand_mode="single",
            labels=np.repeat(gene_labels, n_win_per_gene),
        )
        r_all = pipeline.scan_contrast(
            c_all,
            ScanConfig(orders=(3,), max_span=3, strand_mode="single", seed=100 + rep),
            alpha=0.05,
            n_perm=199,
            stratified=False,
            compute_rungs=False,
        )
        if bool(np.any(r_all.rejected)):
            rej_all += 1

        # One window per gene
        c_one = damask.io.corpus_from_sequences(
            list(one_u8),
            strand_mode="single",
            labels=gene_labels,
        )
        r_one = pipeline.scan_contrast(
            c_one,
            ScanConfig(orders=(3,), max_span=3, strand_mode="single", seed=500 + rep),
            alpha=0.05,
            n_perm=199,
            stratified=False,
            compute_rungs=False,
        )
        if bool(np.any(r_one.rejected)):
            rej_one += 1

    fwer_all = rej_all / n_reps
    fwer_one = rej_one / n_reps
    assert fwer_all >= 0.50, f"Expected severe inflation with all windows, got FWER={fwer_all:.3f}"
    assert fwer_one <= 0.15, f"Expected calibrated FWER near 0.05 with 1 window/gene, got FWER={fwer_one:.3f}"


# ---------------------------------------------------------------------------
# Row 4: Random split by gene (400 runs confirming FWER near 0.05)
# ---------------------------------------------------------------------------
def test_random_split_by_gene_fwer_400_runs(tmp_path: Path) -> None:
    """One class split at random by gene over 400 runs gives FWER near 0.05."""
    rng = np.random.default_rng(404)
    n_genes = 200
    win_len = 200
    # Heterogeneous genes (different GC levels) extracted via windows_from_annotation
    # with per_gene=1, then randomly split by gene 400 times.
    seqs_str: list[str] = []
    gff_lines = ["##gff-version 3"]
    pos = 0
    for g in range(n_genes):
        gc_p = 0.40 if g % 2 == 0 else 0.60
        at_p = (1.0 - gc_p) / 2.0
        cg_p = gc_p / 2.0
        arr = rng.choice(4, size=2 * win_len, p=[at_p, cg_p, cg_p, at_p]).astype(np.uint8)
        seqs_str.append("".join(_BASE_STR[arr].tolist()))
        cls = "A" if g < n_genes // 2 else "B"
        gff_lines.append(f"chr1\tsim\t{cls}\t{pos + 1}\t{pos + 2 * win_len}\t.\t+\t.\tID=g{g};gene_id=g{g}")
        pos += 2 * win_len

    fa = tmp_path / "split.fa"
    fa.write_text(">chr1\n" + "".join(seqs_str) + "\n", encoding="utf-8")
    gff = tmp_path / "split.gff3"
    gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    res = regions.windows_from_annotation(
        fa, gff, class_a="A", class_b="B", window_len=win_len, per_gene=1, min_windows=20, seed=0
    )
    corp0 = res.discovery
    assert corp0.strata is not None
    # Each sequence comes from a distinct gene; randomly permute gene labels within strata 400 times.
    n_runs = 400
    n_rej = 0
    base_seqs = [corp0.seq_view(i) for i in range(corp0.n_seqs)]
    strata = corp0.strata
    uniq_strata = np.unique(strata)

    for run in range(n_runs):
        perm_labels = np.empty(corp0.n_seqs, dtype=np.int32)
        for st in uniq_strata:
            idx = np.flatnonzero(strata == st)
            half = idx.size // 2
            lbl = np.array([1] * half + [0] * (idx.size - half), dtype=np.int32)
            perm_labels[idx] = rng.permutation(lbl)
        c_run = damask.io.corpus_from_sequences(
            base_seqs, strand_mode="single", labels=perm_labels, strata=strata
        )
        sc = pipeline.scan_contrast(
            c_run,
            ScanConfig(orders=(3,), max_span=3, strand_mode="single", seed=run),
            alpha=0.05,
            n_perm=99,
            stratified=True,
            compute_rungs=False,
        )
        if bool(np.any(sc.rejected)):
            n_rej += 1

    fwer = n_rej / n_runs
    # Binomial(400, 0.05): mean 0.05, SD 0.0109 -> [0.015, 0.095] is >3 SD wide.
    assert 0.015 <= fwer <= 0.095, f"Random split FWER={fwer:.4f} ({n_rej}/{n_runs}) not near 0.05"


# ---------------------------------------------------------------------------
# Row 5: Planted word recovered with the right sign through scan_contrast
# ---------------------------------------------------------------------------
def test_planted_word_recovered_with_right_sign(tmp_path: Path) -> None:
    """Planted word enriched in class A (+ sign) and depleted in class A (- sign)."""
    rng = np.random.default_rng(505)
    n_genes = 160
    win_len = 200
    # Generate 160 genes each with a 200-bp class-A exon and 200-bp class-B intron.
    # Plant ACG enriched in class A (expect positive joint_delta_diff) and
    # deplete TAG in class A (expect negative joint_delta_diff).
    parts: list[str] = []
    gff_lines = ["##gff-version 3"]
    pos = 0
    for g in range(n_genes):
        a_arr = rng.integers(0, 4, size=win_len, dtype=np.uint8)
        b_arr = rng.integers(0, 4, size=win_len, dtype=np.uint8)
        # Deplete TAG (3, 0, 2) in class A by swapping middle A -> C
        for j in range(win_len - 2):
            if a_arr[j] == 3 and a_arr[j + 1] == 0 and a_arr[j + 2] == 2:
                a_arr[j + 1] = 1
        # Enrich GAT (2, 0, 3) in class A
        for s in rng.choice(win_len // 5, size=8, replace=False) * 5:
            a_arr[s : s + 3] = np.array([2, 0, 3], dtype=np.uint8)

        a_str = "".join(_BASE_STR[a_arr].tolist())
        b_str = "".join(_BASE_STR[b_arr].tolist())
        # Put half on - strand (stored as revcomp on genome) to also verify orientation!
        strand = "-" if g % 2 == 1 else "+"
        g_a = _revcomp(a_str) if strand == "-" else a_str
        g_b = _revcomp(b_str) if strand == "-" else b_str

        parts.append(g_a)
        parts.append(g_b)
        gff_lines.append(f"chr1\tsim\tclassA\t{pos + 1}\t{pos + win_len}\t.\t{strand}\t.\tID=a{g};gene_id=g{g}")
        gff_lines.append(f"chr1\tsim\tclassB\t{pos + win_len + 1}\t{pos + 2 * win_len}\t.\t{strand}\t.\tID=b{g};gene_id=g{g}")
        pos += 2 * win_len

    fa = tmp_path / "planted.fa"
    fa.write_text(">chr1\n" + "".join(parts) + "\n", encoding="utf-8")
    gff = tmp_path / "planted.gff3"
    gff.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    res = regions.windows_from_annotation(
        fa, gff, class_a="classA", class_b="classB", window_len=win_len, per_gene=1, min_windows=20, seed=0
    )
    assert res.strand_mode == "single"

    sc = pipeline.scan_contrast(
        res.discovery,
        ScanConfig(orders=(3,), max_span=3, strand_mode="single", seed=0),
        alpha=0.05,
        n_perm=199,
        stratified=True,
        compute_rungs=False,
    )
    ct = sc.contrasts
    gat_idx = int(np.flatnonzero(ct.word_code == str_to_word_code("GAT"))[0])
    tag_idx = int(np.flatnonzero(ct.word_code == str_to_word_code("TAG"))[0])

    assert bool(sc.rejected[gat_idx]), f"Expected GAT to be rejected, p_adj={sc.p_adj[gat_idx]}"
    assert float(ct.joint_delta_diff[gat_idx]) > 0.0, f"Expected GAT enriched (+), got {ct.joint_delta_diff[gat_idx]}"

    assert bool(sc.rejected[tag_idx]), f"Expected TAG to be rejected, p_adj={sc.p_adj[tag_idx]}"
    assert float(ct.joint_delta_diff[tag_idx]) < 0.0, f"Expected TAG depleted (-), got {ct.joint_delta_diff[tag_idx]}"


# ---------------------------------------------------------------------------
# Row 6: Real data — hg38 + GENCODE CDS vs 3' UTR shows TAG depleted in CDS
# ---------------------------------------------------------------------------
def test_real_data_hg38_cds_vs_utr3_tag_depleted() -> None:
    """Real human hg38 + GENCODE v46 CDS vs utr3 on held-out chromosomes shows TAG depleted in CDS."""
    hg38 = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
    gencode = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
    if not (hg38.exists() and gencode.exists()):
        pytest.skip("Local hg38.fa.gz and GENCODE GTF not available")

    res = regions.windows_from_annotation(
        hg38,
        gencode,
        class_a="CDS",
        class_b="utr3",
        chroms=["chr17", "chr21", "chr22"],
        hold_out=["chr17", "chr21"],
        window_len=200,
        per_gene=1,
        keep_repeats=False,
        min_windows=20,
        seed=0,
    )
    assert res.strand_mode == "single"
    assert res.held_out is not None
    assert res.held_out.n_seqs >= 200
    _assert_step_conservation(res.report["steps"])

    sc = pipeline.scan_contrast(
        res.held_out,
        ScanConfig(orders=(3,), max_span=3, strand_mode="single", seed=0),
        alpha=0.05,
        n_perm=199,
        stratified=True,
        compute_rungs=False,
    )
    tag_idx = int(np.flatnonzero(sc.contrasts.word_code == str_to_word_code("TAG"))[0])
    assert bool(sc.rejected[tag_idx]), f"Expected TAG rejected on held-out human CDS vs utr3, p_adj={sc.p_adj[tag_idx]}"
    assert float(sc.contrasts.joint_delta_diff[tag_idx]) < 0.0, (
        f"Expected TAG depleted in CDS (< 0), got {sc.contrasts.joint_delta_diff[tag_idx]}"
    )


# ---------------------------------------------------------------------------
# Row 7: Peak memory tracks 1 chromosome, not whole genome (tracemalloc)
# ---------------------------------------------------------------------------
def test_streaming_peak_memory_tracks_single_chromosome(tmp_path: Path) -> None:
    """Streaming peak memory scales with one chromosome, not total genome size."""
    rng = np.random.default_rng(707)
    chrom_len = 2_000_000  # 2 MB per chromosome
    win_len = 200
    # Use a fixed 1000-bp filler chunk so building the 20 MB test FASTA takes < 0.1s.
    filler = "ACGT" * 250

    def _build_genome(n_chroms: int, prefix: str) -> tuple[Path, Path]:
        fa = tmp_path / f"{prefix}.fa"
        bed = tmp_path / f"{prefix}.bed"
        bed_lines: list[str] = []
        with open(fa, "wt", encoding="utf-8") as fh:
            for c in range(n_chroms):
                cname = f"chr{c + 1}"
                fh.write(f">{cname}\n")
                # Place 4 unique balanced windows per class at the start of the chromosome,
                # followed by filler to reach chrom_len = 2 MB.
                head_parts: list[str] = []
                for k in range(4):
                    s_a = len(head_parts) * win_len
                    head_parts.append(_balanced_seq(rng, win_len))
                    bed_lines.append(f"{cname}\t{s_a}\t{s_a + win_len}\tA\t0\t+")
                    s_b = len(head_parts) * win_len
                    head_parts.append(_balanced_seq(rng, win_len))
                    bed_lines.append(f"{cname}\t{s_b}\t{s_b + win_len}\tB\t0\t+")
                head_str = "".join(head_parts)  # 8 * 200 = 1600 bp
                fh.write(head_str + "\n")
                rem = chrom_len - len(head_str)
                n_full, tail = divmod(rem, len(filler))
                for _ in range(n_full):
                    fh.write(filler + "\n")
                if tail:
                    fh.write(filler[:tail] + "\n")
        bed.write_text("\n".join(bed_lines) + "\n", encoding="utf-8")
        return fa, bed

    fa_small, bed_small = _build_genome(2, "small_2chr")    # 4 MB genome
    fa_large, bed_large = _build_genome(10, "large_10chr")  # 20 MB genome (5x larger)

    def _measure_peak(fa: Path, bed: Path) -> int:
        tracemalloc.start()
        try:
            res = regions.windows_from_annotation(
                fa, bed, class_a="A", class_b="B", window_len=win_len, per_gene=1, min_windows=1, seed=0
            )
            assert res.discovery.n_seqs >= 4
            _, peak = tracemalloc.get_traced_memory()
            return int(peak)
        finally:
            tracemalloc.stop()

    peak_small = _measure_peak(fa_small, bed_small)
    peak_large = _measure_peak(fa_large, bed_large)
    total_large_bytes = 10 * chrom_len  # 20 MB

    # Peak for 20 MB genome must track ~1 chromosome (2 MB), not whole genome (20 MB).
    assert peak_large < 0.30 * total_large_bytes, (
        f"Peak memory {peak_large / 1e6:.2f} MB too close to whole genome {total_large_bytes / 1e6:.2f} MB"
    )
    assert peak_large < 2.0 * peak_small, (
        f"Peak memory scaled too steeply from 2 chroms ({peak_small / 1e6:.2f} MB) "
        f"to 10 chroms ({peak_large / 1e6:.2f} MB)"
    )


# ---------------------------------------------------------------------------
# Pass 10 regressions (items #1-#7 from regions-verifier audit)
# ---------------------------------------------------------------------------
def test_pass10_regressions_gtf_tx_ftype_gff2_bed9_strand_first_intron_cli(tmp_path: Path) -> None:
    rng = np.random.default_rng(1010)
    win = 40
    blocks = [_balanced_seq(rng, win) for _ in range(60)]
    chrom_seq = "".join(blocks)  # 2400 bp
    fa = tmp_path / "g.fa"
    fa.write_text(f">chr1\n{chrom_seq}\n", encoding="utf-8")

    # 1. GTF transcript-level ftype isolation (`transcript` vs `tRNA`) + 2. `##gff-version 2` header
    gtf = tmp_path / "mixed_v2.gtf"
    gtf.write_text("\n".join([
        "##gff-version 2",
        # 3 stranded multi-exon transcripts (`g1a`, `g1b`, `g1c`)
        'chr1\tsrc\ttranscript\t1\t200\t.\t+\t.\tgene_id "g1a"; transcript_id "t1a";',
        'chr1\tsrc\texon\t1\t80\t.\t+\t.\tgene_id "g1a"; transcript_id "t1a";',
        'chr1\tsrc\texon\t121\t200\t.\t+\t.\tgene_id "g1a"; transcript_id "t1a";',
        'chr1\tsrc\ttranscript\t201\t400\t.\t+\t.\tgene_id "g1b"; transcript_id "t1b";',
        'chr1\tsrc\texon\t201\t280\t.\t+\t.\tgene_id "g1b"; transcript_id "t1b";',
        'chr1\tsrc\texon\t321\t400\t.\t+\t.\tgene_id "g1b"; transcript_id "t1b";',
        'chr1\tsrc\ttranscript\t401\t600\t.\t-\t.\tgene_id "g1c"; transcript_id "t1c";',
        'chr1\tsrc\texon\t401\t480\t.\t-\t.\tgene_id "g1c"; transcript_id "t1c";',
        'chr1\tsrc\texon\t521\t600\t.\t-\t.\tgene_id "g1c"; transcript_id "t1c";',
        # 3 stranded tRNAs (`g2a`, `g2b`, `g2c`)
        'chr1\tsrc\ttRNA\t601\t760\t.\t+\t.\tgene_id "g2a"; transcript_id "t2a";',
        'chr1\tsrc\texon\t601\t760\t.\t+\t.\tgene_id "g2a"; transcript_id "t2a";',
        'chr1\tsrc\ttRNA\t761\t920\t.\t+\t.\tgene_id "g2b"; transcript_id "t2b";',
        'chr1\tsrc\texon\t761\t920\t.\t+\t.\tgene_id "g2b"; transcript_id "t2b";',
        'chr1\tsrc\ttRNA\t921\t1080\t.\t-\t.\tgene_id "g2c"; transcript_id "t2c";',
        'chr1\tsrc\texon\t921\t1080\t.\t-\t.\tgene_id "g2c"; transcript_id "t2c";',
        # Unstranded multi-exon transcript (must be skipped for first_intron)
        'chr1\tsrc\ttranscript\t1201\t1400\t.\t.\t.\tgene_id "g_unstr"; transcript_id "t_unstr";',
        'chr1\tsrc\texon\t1201\t1280\t.\t.\t.\tgene_id "g_unstr"; transcript_id "t_unstr";',
        'chr1\tsrc\texon\t1321\t1400\t.\t.\t.\tgene_id "g_unstr"; transcript_id "t_unstr";',
        # Unstranded feature on an extra contig absent from genome FASTA (must NOT flip strand_mode)
        'chr_absent\tsrc\ttRNA\t1\t200\t.\t.\t.\tgene_id "g_abs"; transcript_id "t_abs";',
        "",
    ]), encoding="utf-8")

    # #1 & #2: `transcript` vs `tRNA` isolates each type cleanly and detects `gtf` despite `##gff-version 2`.
    res_tx = regions.windows_from_annotation(
        fa, gtf, class_a="transcript", class_b="tRNA",
        window_len=win, per_gene=1, min_windows=1, seed=0,
    )
    assert res_tx.report["annotation_format"] == "gtf"
    tx_genes = {r.gene for r in res_tx.records if r.feature_class == "transcript"}
    trna_genes = {r.gene for r in res_tx.records if r.feature_class == "tRNA"}
    assert trna_genes == {"g2a", "g2b", "g2c"}
    assert tx_genes.isdisjoint({"g2a", "g2b", "g2c"})

    # #2, #4, #5, #6: `first_intron` works on `##gff-version 2` GTF, skips unstranded `g_unstr`,
    # ignores unstranded `chr_absent` so `strand_mode == "single"`, and serializes `np.int64(2)`.
    res_fi = regions.windows_from_annotation(
        fa, gtf, class_a="first_intron", class_b="tRNA",
        window_len=win, per_gene=1, min_windows=1, seed=0,
        word_order=np.int64(2),
        out_dir=tmp_path / "out_gtf",
    )
    assert res_fi.report["annotation_format"] == "gtf"
    assert res_fi.strand_mode == "single"
    fi_genes = {r.gene for r in res_fi.records if r.feature_class == "first_intron"}
    assert fi_genes == {"g1a", "g1b", "g1c"}  # g_unstr skipped!
    rep_json = json.loads((tmp_path / "out_gtf" / "report.json").read_text(encoding="utf-8"))
    assert rep_json["word_order"] == 2 and type(rep_json["word_order"]) is int

    # #6b: If ONLY unstranded multi-exon transcripts exist, `first_intron` is rejected as absent.
    gtf_only_unstr = tmp_path / "only_unstr.gtf"
    gtf_only_unstr.write_text("\n".join([
        'chr1\tsrc\texon\t1\t80\t.\t.\t.\tgene_id "gu"; transcript_id "tu";',
        'chr1\tsrc\texon\t121\t200\t.\t.\t.\tgene_id "gu"; transcript_id "tu";',
        "",
    ]), encoding="utf-8")
    with pytest.raises(ValueError, match="first_intron.*no regions"):
        regions.windows_from_annotation(
            fa, gtf_only_unstr, class_a="first_intron", class_b="intergenic",
            window_len=win, min_windows=1,
        )

    # #3: BED9 with numeric col-4 name + integer col-5 score (both `.bed` and non-`.bed` extension).
    bed9_lines = "\n".join([
        "chr1\t0\t40\t101\t500\t+\t0\t40\t255,0,0",
        "chr1\t40\t80\t101\t500\t+\t40\t80\t255,0,0",
        "chr1\t80\t120\t101\t500\t+\t80\t120\t255,0,0",
        "chr1\t120\t160\t202\t600\t+\t120\t160\t0,0,255",
        "chr1\t160\t200\t202\t600\t+\t160\t200\t0,0,255",
        "chr1\t200\t240\t202\t600\t+\t200\t240\t0,0,255",
        "",
    ])
    for fname in ("ann9.bed", "ann9.txt"):
        p9 = tmp_path / fname
        p9.write_text(bed9_lines, encoding="utf-8")
        res9 = regions.windows_from_annotation(
            fa, p9, class_a="101", class_b="202", window_len=win, min_windows=1, seed=0
        )
        assert res9.report["annotation_format"] == "bed"
        assert res9.discovery.n_seqs == 6

    # #7: CLI `--word-order` enforces order-derived minimum window requirement.
    rc_ok = cli.main([
        "windows", str(fa), str(tmp_path / "ann9.bed"),
        "--a", "101", "--b", "202",
        "--window-len", str(win),
        "--min-windows", "1",
        "--word-order", "2",
        "--out-dir", str(tmp_path / "cli_wo_ok"),
    ])
    assert rc_ok == 0
    assert json.loads((tmp_path / "cli_wo_ok" / "report.json").read_text(encoding="utf-8"))["word_order"] == 2

    rc_fail = cli.main([
        "windows", str(fa), str(tmp_path / "ann9.bed"),
        "--a", "101", "--b", "202",
        "--window-len", str(win),
        "--min-windows", "1",
        "--word-order", "5",
        "--out-dir", str(tmp_path / "cli_wo_fail"),
    ])
    assert rc_fail == 2
