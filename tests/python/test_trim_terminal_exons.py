"""Comprehensive unit tests for bin/extract_fl_read_ends.py and bin/trim_gtf_terminal_exons.py."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import pysam
import pytest

BIN_DIR = Path(__file__).resolve().parents[2] / "bin"
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

import extract_fl_read_ends as ext
import trim_gtf_terminal_exons as trim


def _make_fasta(tmp_path: Path, chrom_seqs: dict[str, str]) -> Path:
    fa_path = tmp_path / "ref.fa"
    with open(fa_path, "w", encoding="utf-8") as fh:
        for chrom, seq in chrom_seqs.items():
            fh.write(f">{chrom}\n")
            fh.writelines(seq[i : i + 80] + "\n" for i in range(0, len(seq), 80))
    pysam.faidx(str(fa_path))
    return fa_path


def _make_alignment(
    out_path: Path,
    chrom_lens: dict[str, int],
    reads_spec: list[dict[str, object]],
    fasta_path: Path | None = None,
) -> Path:
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c, "LN": ln} for c, ln in chrom_lens.items()],
    }
    is_cram = str(out_path).endswith(".cram")
    mode = "wc" if is_cram else "wb"
    kwargs = {"reference_filename": str(fasta_path)} if is_cram else {}
    with pysam.AlignmentFile(str(out_path), mode, header=header, **kwargs) as out:
        for idx, spec in enumerate(reads_spec):
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = str(spec.get("name", f"read_{idx}"))
            seg.flag = int(spec.get("flag", 0))
            if not (seg.flag & 0x4):
                seg.reference_id = out.get_tid(str(spec["chrom"]))
                seg.reference_start = int(spec["start0"])
                seg.mapping_quality = int(spec.get("mapq", 60))
                seg.cigartuples = list(spec["cigar"])
                qlen = sum(length for op, length in seg.cigartuples if op in (0, 1, 4, 7, 8))
                seq = spec.get("seq")
                if seq is None:
                    seq = "C" * qlen
                assert len(seq) == qlen, f"seq len {len(seq)} != cigar query len {qlen}"
                seg.query_sequence = str(seq)
                seg.query_qualities = pysam.qualitystring_to_array("I" * qlen)
            else:
                seg.reference_id = -1
                seg.reference_start = -1
                seg.query_sequence = "ACGT" * 10
                seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
            out.write(seg)
    return out_path


def _read_gtf_features(gtf_path: Path) -> list[tuple[str, str, int, int, str, str]]:
    feats = []
    with open(gtf_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            tid = trim.extract_attr(p[8], trim.TID_RE, trim.TID_FALLBACK_RE) or ""
            feats.append((p[0], p[2], int(p[3]), int(p[4]), p[6], tid))
    return feats


def _read_tsv(tsv_path: Path) -> dict[str, dict[str, str]]:
    with open(tsv_path, encoding="utf-8") as fh:
        return {row["transcript_id"]: row for row in csv.DictReader(fh, delimiter="\t")}


def test_plus_strand_multi_exon_trim_polya_and_pas(tmp_path: Path) -> None:
    """+ strand multi-exon transcript: trims outer ends, preserves internal exon, detects poly(A) & PAS."""
    # Construct 3000-bp chr1 with canonical PAS AATAAA at 1-based 1920..1925 (within 50 bp upstream of TES=1950)
    seq = list("G" * 3000)
    seq[1919:1925] = list("AATAAA")
    fa_path = _make_fasta(tmp_path, {"chr1": "".join(seq)})

    # Assembled transcript TX_PLUS (+):
    #   Exon 1: 100..500  (over-extended 5' start at 100; FL reads start around 300)
    #   Exon 2: 800..950  (internal exon - must NEVER change)
    #   Exon 3: 1500..2200 (over-extended 3' end at 2200; FL reads end around 1950)
    #   Introns: (501, 799) and (951, 1499) -> lengths 299 and 549
    gtf_path = tmp_path / "in.gtf"
    gtf_path.write_text(
        "# test header\n"
        'chr1\tStringTie\ttranscript\t100\t2200\t1000\t+\t.\tgene_id "G1"; transcript_id "TX_PLUS";\n'
        'chr1\tStringTie\texon\t100\t500\t1000\t+\t.\tgene_id "G1"; transcript_id "TX_PLUS"; exon_number "1";\n'
        'chr1\tStringTie\texon\t800\t950\t1000\t+\t.\tgene_id "G1"; transcript_id "TX_PLUS"; exon_number "2";\n'
        'chr1\tStringTie\texon\t1500\t2200\t1000\t+\t.\tgene_id "G1"; transcript_id "TX_PLUS"; exon_number "3";\n',
        encoding="utf-8",
    )

    def _spliced_read(
        start1: int, end1: int, polya_tail: str = "", flag: int = 0
    ) -> dict[str, object]:
        e1_len = 500 - start1 + 1
        e2_len = 950 - 800 + 1  # 151
        e3_len = end1 - 1500 + 1
        cigar = [(0, e1_len), (3, 299), (0, e2_len), (3, 549), (0, e3_len)]
        if polya_tail:
            cigar.append((4, len(polya_tail)))
        body_seq = "C" * (e1_len + e2_len + e3_len) + polya_tail
        return {
            "chrom": "chr1",
            "start0": start1 - 1,
            "cigar": cigar,
            "seq": body_seq,
            "flag": flag,
        }

    reads = [
        # 4 exact-chain FL reads clustered tightly around 300..1950, 3 with valid >=10nt >=90% A tail
        _spliced_read(300, 1950, polya_tail="A" * 15),
        _spliced_read(300, 1950, polya_tail="A" * 12),
        _spliced_read(301, 1949, polya_tail="AAAAAAAAAG"),  # 9/10 = 90% A -> valid
        _spliced_read(299, 1951, polya_tail="AAAAA"),  # < 10 nt -> NOT polyA
        # 1 exact-chain FL read with low-A soft-clip (50% A -> NOT polyA)
        _spliced_read(300, 1950, polya_tail="ACACACACAC"),
        # Secondary & supplementary reads at far-away coords -> MUST be ignored (-F 0x904)
        _spliced_read(110, 2190, flag=0x100),
        _spliced_read(110, 2190, flag=0x800),
        {"flag": 0x4},  # unmapped -> ignored
        # Wrong intron chain (shifted intron) -> MUST be ignored
        {
            "chrom": "chr1",
            "start0": 100 - 1,
            "cigar": [(0, 400), (3, 300), (0, 151), (3, 549), (0, 400)],
        },
    ]
    bam_path = _make_alignment(tmp_path / "sample.bam", {"chr1": 3000}, reads)
    fl_path = tmp_path / "sample.fl_read_ends.tsv.gz"

    assert (
        ext.main(["--gtf", str(gtf_path), "--alignment", str(bam_path), "--output", str(fl_path)])
        == 0
    )

    out_gtf = tmp_path / "trimmed.gtf"
    out_tsv = tmp_path / "report.tsv"
    assert (
        trim.main(
            [
                "--gtf",
                str(gtf_path),
                "--fl-ends",
                str(fl_path),
                "--fasta",
                str(fa_path),
                "--output-gtf",
                str(out_gtf),
                "--output-tsv",
                str(out_tsv),
            ]
        )
        == 0
    )

    feats = _read_gtf_features(out_gtf)
    assert feats == [
        ("chr1", "transcript", 300, 1950, "+", "TX_PLUS"),
        ("chr1", "exon", 300, 500, "+", "TX_PLUS"),
        ("chr1", "exon", 800, 950, "+", "TX_PLUS"),  # internal exon untouched
        ("chr1", "exon", 1500, 1950, "+", "TX_PLUS"),
    ]

    rep = _read_tsv(out_tsv)["TX_PLUS"]
    assert int(rep["n_fl_reads"]) == 5
    assert int(rep["n_polya_reads"]) == 3
    assert int(rep["delta_5p"]) == 200  # 300 - 100
    assert int(rep["delta_3p"]) == 250  # 2200 - 1950
    assert rep["trimmed"] == "True"
    assert int(rep["pk_tss"]) == 300
    assert int(rep["pk_tes"]) == 1950
    assert int(rep["tes_polya_pk"]) == 1950
    assert rep["has_canonical_pas"] == "True"
    assert rep["has_any12_pas"] == "True"
    assert rep["pas_hexamer"] == "AATAAA"


def test_minus_strand_descending_exons_polyt_and_rc_pas(tmp_path: Path) -> None:
    """- strand transcript with GENCODE-style descending exons: poly(T) soft-clip + RC PAS."""
    # For - strand TES = 400 (genomic left), 50 bp upstream on - strand is genomic 400..449.
    # Place revcomp("ATTAAA") = "TTTAAT" at 1-based 420..425 (0-based 419..425).
    seq = list("G" * 3000)
    seq[419:425] = list("TTTAAT")
    fa_path = _make_fasta(tmp_path, {"chr1": "".join(seq)})

    # Exons listed in descending genomic order (5'->3' on - strand):
    #   Exon 1 (5' on -): 1500..2200 (reads end at 1800)
    #   Exon 2 (internal): 900..1050 (must NOT change)
    #   Exon 3 (3' on -): 100..600   (reads start at 400)
    # Introns: (601, 899) len 299; (1051, 1499) len 449
    gtf_path = tmp_path / "minus.gtf"
    gtf_path.write_text(
        'chr1\tGENCODE\tgene\t100\t2200\t.\t-\t.\tgene_id "G_MINUS";\n'
        'chr1\tGENCODE\ttranscript\t100\t2200\t.\t-\t.\tgene_id "G_MINUS"; transcript_id "TX_MINUS";\n'
        'chr1\tGENCODE\texon\t1500\t2200\t.\t-\t.\tgene_id "G_MINUS"; transcript_id "TX_MINUS";\n'
        'chr1\tGENCODE\texon\t900\t1050\t.\t-\t.\tgene_id "G_MINUS"; transcript_id "TX_MINUS";\n'
        'chr1\tGENCODE\texon\t100\t600\t.\t-\t.\tgene_id "G_MINUS"; transcript_id "TX_MINUS";\n',
        encoding="utf-8",
    )

    def _minus_read(start1: int, end1: int, polyt_prefix: str = "") -> dict[str, object]:
        e_left = 600 - start1 + 1
        e_mid = 1050 - 900 + 1
        e_right = end1 - 1500 + 1
        cigar = []
        if polyt_prefix:
            cigar.append((4, len(polyt_prefix)))
        cigar.extend([(0, e_left), (3, 299), (0, e_mid), (3, 449), (0, e_right)])
        seq_str = polyt_prefix + "C" * (e_left + e_mid + e_right)
        return {"chrom": "chr1", "start0": start1 - 1, "cigar": cigar, "seq": seq_str, "flag": 16}

    reads = [
        _minus_read(400, 1800, polyt_prefix="T" * 14),
        _minus_read(400, 1800, polyt_prefix="T" * 11),
        _minus_read(401, 1799, polyt_prefix="TTTTTTTTTC"),  # 9/10 = 90% T -> valid
        _minus_read(399, 1801, polyt_prefix=""),
    ]
    bam_path = _make_alignment(tmp_path / "minus.bam", {"chr1": 3000}, reads)
    fl_path = tmp_path / "minus.fl.tsv.gz"
    ext.main(["--gtf", str(gtf_path), "--alignment", str(bam_path), "--output", str(fl_path)])

    out_gtf = tmp_path / "minus.trimmed.gtf"
    out_tsv = tmp_path / "minus.report.tsv"
    trim.main(
        [
            "--gtf",
            str(gtf_path),
            "--fl-ends",
            str(fl_path),
            "--fasta",
            str(fa_path),
            "--output-gtf",
            str(out_gtf),
            "--output-tsv",
            str(out_tsv),
        ]
    )

    feats = _read_gtf_features(out_gtf)
    assert feats == [
        ("chr1", "gene", 400, 1800, "-", ""),
        ("chr1", "transcript", 400, 1800, "-", "TX_MINUS"),
        ("chr1", "exon", 1500, 1800, "-", "TX_MINUS"),
        ("chr1", "exon", 900, 1050, "-", "TX_MINUS"),  # internal untouched
        ("chr1", "exon", 400, 600, "-", "TX_MINUS"),
    ]

    rep = _read_tsv(out_tsv)["TX_MINUS"]
    assert int(rep["n_fl_reads"]) == 4
    assert int(rep["n_polya_reads"]) == 3
    assert int(rep["delta_5p"]) == 400  # 2200 - 1800
    assert int(rep["delta_3p"]) == 300  # 400 - 100
    assert int(rep["pk_tss"]) == 1800
    assert int(rep["pk_tes"]) == 400
    assert int(rep["tes_polya_pk"]) == 400
    assert rep["has_canonical_pas"] == "True"
    assert rep["pas_hexamer"] == "ATTAAA"


def test_mono_exon_overlap_and_min_exon_len(tmp_path: Path) -> None:
    """Mono-exon transcript matches >=50% overlap unspliced reads and enforces min_exon_len."""
    gtf_path = tmp_path / "mono.gtf"
    gtf_path.write_text(
        'chr1\tStringTie\ttranscript\t1000\t1599\t1000\t+\t.\tgene_id "GM"; transcript_id "TX_MONO";\n'
        'chr1\tStringTie\texon\t1000\t1599\t1000\t+\t.\tgene_id "GM"; transcript_id "TX_MONO";\n',
        encoding="utf-8",
    )
    # Transcript length = 600 bp (1000..1599). 50% overlap = 300 bp.
    reads = [
        # 4 unspliced reads covering 1100..1450 (351 bp >= 300 bp -> matched)
        {"chrom": "chr1", "start0": 1100 - 1, "cigar": [(0, 351)]},
        {"chrom": "chr1", "start0": 1100 - 1, "cigar": [(0, 351)]},
        {"chrom": "chr1", "start0": 1101 - 1, "cigar": [(0, 349)]},
        {"chrom": "chr1", "start0": 1099 - 1, "cigar": [(0, 353)]},
        # Unspliced read with only 200 bp overlap (< 50%) -> ignored
        {"chrom": "chr1", "start0": 1000 - 1, "cigar": [(0, 200)]},
        # Spliced read overlapping locus -> ignored for mono-exon
        {"chrom": "chr1", "start0": 1000 - 1, "cigar": [(0, 200), (3, 100), (0, 200)]},
    ]
    bam_path = _make_alignment(tmp_path / "mono.bam", {"chr1": 3000}, reads)
    fl_path = tmp_path / "mono.fl.tsv.gz"
    ext.main(["--gtf", str(gtf_path), "--alignment", str(bam_path), "--output", str(fl_path)])

    out_gtf = tmp_path / "mono.trimmed.gtf"
    out_tsv = tmp_path / "mono.report.tsv"
    trim.main(
        [
            "--gtf",
            str(gtf_path),
            "--fl-ends",
            str(fl_path),
            "--output-gtf",
            str(out_gtf),
            "--output-tsv",
            str(out_tsv),
        ]
    )

    feats = _read_gtf_features(out_gtf)
    assert feats == [
        ("chr1", "transcript", 1100, 1450, "+", "TX_MONO"),
        ("chr1", "exon", 1100, 1450, "+", "TX_MONO"),
    ]
    assert int(_read_tsv(out_tsv)["TX_MONO"]["n_fl_reads"]) == 4

    # Direct unit test of mono-exon overly collapsed pass-through (Must-fix #2)
    clipped_mono = trim.clip_terminal_exons([(1000, 1599)], pk_lo=1300, pk_hi=1305, min_exon_len=25)
    assert clipped_mono == [(1000, 1599)]
    assert 1000 <= clipped_mono[0][0] <= clipped_mono[0][1] <= 1599

    clipped_multi = trim.clip_terminal_exons(
        [(100, 500), (800, 950), (1500, 2200)], pk_lo=495, pk_hi=1505, min_exon_len=25
    )
    assert clipped_multi == [(476, 500), (800, 950), (1500, 1524)]

    # Already-short terminal exon (<25 bp) preserved untouched
    short_orig = trim.clip_terminal_exons(
        [(490, 500), (1500, 1510)], pk_lo=495, pk_hi=1505, min_exon_len=25
    )
    assert short_orig == [(490, 500), (1500, 1510)]


def test_below_min_fl_reads_passthrough_and_multisample_pooling(tmp_path: Path) -> None:
    """< min_fl_reads passes through unchanged; pooling across samples reaches threshold."""
    gtf_path = tmp_path / "pool.gtf"
    gtf_path.write_text(
        'chr1\tStringTie\ttranscript\t100\t1200\t1000\t+\t.\tgene_id "GP"; transcript_id "TX_LOW";\n'
        'chr1\tStringTie\texon\t100\t400\t1000\t+\t.\tgene_id "GP"; transcript_id "TX_LOW";\n'
        'chr1\tStringTie\texon\t800\t1200\t1000\t+\t.\tgene_id "GP"; transcript_id "TX_LOW";\n',
        encoding="utf-8",
    )
    # Intron is (401, 799) -> len 399
    r_spec = {
        "chrom": "chr1",
        "start0": 250 - 1,
        "cigar": [(0, 151), (3, 399), (0, 201)],
    }  # 250..1000
    bam1 = _make_alignment(tmp_path / "s1.bam", {"chr1": 2000}, [r_spec, r_spec])
    bam2 = _make_alignment(tmp_path / "s2.bam", {"chr1": 2000}, [r_spec, r_spec])
    fl1 = tmp_path / "s1.fl.tsv.gz"
    fl2 = tmp_path / "s2.fl.tsv.gz"
    ext.main(["--gtf", str(gtf_path), "--alignment", str(bam1), "--output", str(fl1)])
    ext.main(["--gtf", str(gtf_path), "--alignment", str(bam2), "--output", str(fl2)])

    # Single sample (2 reads < min_fl_reads=3) -> pass-through unchanged
    out_gtf_1 = tmp_path / "single.gtf"
    out_tsv_1 = tmp_path / "single.tsv"
    trim.main(
        [
            "--gtf",
            str(gtf_path),
            "--fl-ends",
            str(fl1),
            "--output-gtf",
            str(out_gtf_1),
            "--output-tsv",
            str(out_tsv_1),
        ]
    )
    assert _read_gtf_features(out_gtf_1) == _read_gtf_features(gtf_path)
    assert _read_tsv(out_tsv_1)["TX_LOW"]["trimmed"] == "False"
    assert int(_read_tsv(out_tsv_1)["TX_LOW"]["n_fl_reads"]) == 2

    # Pooled across both samples (4 reads >= 3) -> trimmed to 250..1000
    out_gtf_2 = tmp_path / "pooled.gtf"
    out_tsv_2 = tmp_path / "pooled.tsv"
    trim.main(
        [
            "--gtf",
            str(gtf_path),
            "--fl-ends",
            str(fl1),
            str(fl2),
            "--output-gtf",
            str(out_gtf_2),
            "--output-tsv",
            str(out_tsv_2),
        ]
    )
    assert _read_gtf_features(out_gtf_2) == [
        ("chr1", "transcript", 250, 1000, "+", "TX_LOW"),
        ("chr1", "exon", 250, 400, "+", "TX_LOW"),
        ("chr1", "exon", 800, 1000, "+", "TX_LOW"),
    ]
    rep = _read_tsv(out_tsv_2)["TX_LOW"]
    assert rep["trimmed"] == "True"
    assert int(rep["n_fl_reads"]) == 4
    assert int(rep["n_samples_with_fl"]) == 2


def test_cram_native_extraction_and_idempotency(tmp_path: Path) -> None:
    """CRAM input works natively without .crai index, requires --fasta, and trimming is idempotent."""
    fa_path = _make_fasta(tmp_path, {"chr1": "ACGT" * 600})  # 2400 bp
    gtf_path = tmp_path / "cram_test.gtf"
    gtf_path.write_text(
        'chr1\tStringTie\ttranscript\t100\t1500\t1000\t+\t.\tgene_id "GC"; transcript_id "TX_CRAM";\n'
        'chr1\tStringTie\texon\t100\t400\t1000\t+\t.\tgene_id "GC"; transcript_id "TX_CRAM";\n'
        'chr1\tStringTie\texon\t800\t1500\t1000\t+\t.\tgene_id "GC"; transcript_id "TX_CRAM";\n',
        encoding="utf-8",
    )
    # Build reads whose sequence matches reference so CRAM encodes cleanly
    ref_seq = "ACGT" * 600
    reads = []
    for s1, e1 in [(220, 1180), (220, 1180), (221, 1179), (219, 1181)]:
        e1_seq = ref_seq[s1 - 1 : 400]
        e2_seq = ref_seq[800 - 1 : e1]
        reads.append(
            {
                "chrom": "chr1",
                "start0": s1 - 1,
                "cigar": [(0, len(e1_seq)), (3, 399), (0, len(e2_seq))],
                "seq": e1_seq + e2_seq,
            }
        )
    cram_path = _make_alignment(tmp_path / "sample.cram", {"chr1": 2400}, reads, fasta_path=fa_path)
    assert not Path(str(cram_path) + ".crai").exists()

    # CRAM without --fasta must raise ValueError
    with pytest.raises(ValueError, match="Reference FASTA"):
        ext.extract_fl_read_ends(gtf_path, cram_path, fasta_path=None)

    fl_path = tmp_path / "cram.fl.tsv.gz"
    ext.main(
        [
            "--gtf",
            str(gtf_path),
            "--alignment",
            str(cram_path),
            "--fasta",
            str(fa_path),
            "--output",
            str(fl_path),
        ]
    )

    # First trim pass
    gtf_pass1 = tmp_path / "pass1.gtf"
    tsv_pass1 = tmp_path / "pass1.tsv"
    stats1 = trim.trim_gtf(gtf_path, [fl_path], gtf_pass1, tsv_pass1, fasta_path=fa_path)
    assert stats1["n_trimmed"] == 1

    # Second trim pass on already-trimmed GTF -> byte-for-byte identical, n_trimmed == 0
    gtf_pass2 = tmp_path / "pass2.gtf"
    tsv_pass2 = tmp_path / "pass2.tsv"
    stats2 = trim.trim_gtf(gtf_pass1, [fl_path], gtf_pass2, tsv_pass2, fasta_path=fa_path)
    assert stats2["n_trimmed"] == 0
    assert gtf_pass1.read_text(encoding="utf-8") == gtf_pass2.read_text(encoding="utf-8")


def test_tie_breaking_is_outermost_and_strand_symmetric() -> None:
    """When read ends do not cluster, ties must pick the outermost coordinate."""
    counts = {1000: 1, 1500: 1, 2000: 1}
    assert trim.gaussian_peak(counts, window=5, std=1.0, side="left") == 1000
    assert trim.gaussian_peak(counts, window=5, std=1.0, side="right") == 2000
    exons = [(100, 300), (1001, 3000)]
    clipped = trim.clip_terminal_exons(
        exons,
        pk_lo=trim.gaussian_peak({120: 1, 200: 1}, side="left"),
        pk_hi=trim.gaussian_peak(counts, side="right"),
        min_exon_len=25,
    )
    assert clipped == [(120, 300), (1001, 2000)]


def test_mono_exon_inverted_peaks_pass_through_unchanged() -> None:
    """Inverted independent peaks on a single-exon transcript must not shrink to 25 bp."""
    exons = [(50, 210)]
    assert trim.clip_terminal_exons(exons, pk_lo=130, pk_hi=120, min_exon_len=25) == [(50, 210)]
    assert trim.clip_terminal_exons(exons, pk_lo=120, pk_hi=130, min_exon_len=25) == [(50, 210)]
    assert trim.clip_terminal_exons(exons, pk_lo=70, pk_hi=190, min_exon_len=25) == [(70, 190)]
