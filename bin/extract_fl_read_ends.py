#!/usr/bin/env python3
"""Extract per-sample full-length (FL) read 5'/3' end coordinates from a BAM or CRAM.

Scans primary alignments (-F 0x904) in a single sequential pass (no .bai/.crai
index required), matches reads to assembled GTF transcripts by exact intron
chain (multi-exon) or >=50% reciprocal-of-transcript overlap (mono-exon), and
emits compact per-transcript coordinate count histograms plus strand-aware 3'
soft-clipped poly(A)/poly(T) tail counts.

Usage:
    extract_fl_read_ends.py \\
        --gtf assembled.gtf \\
        --alignment sample.cram \\
        --fasta genome.fa \\
        --output sample.fl_read_ends.tsv.gz
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import TextIO

import pysam

BIN_SIZE = 10_000
TID_RE = re.compile(r'(?:^|;\s*)transcript_id\s+"([^"]+)"')
TID_FALLBACK_RE = re.compile(r"(?:^|;)transcript_id=([^;\s]+)")


def open_text(path: str | Path, mode: str = "rt") -> TextIO:
    """Open plain or gzipped text file."""
    path_str = str(path)
    if path_str.endswith(".gz"):
        return gzip.open(path_str, mode, encoding="utf-8")
    return open(path_str, mode, encoding="utf-8")


def extract_transcript_id(attrs: str) -> str | None:
    """Extract transcript_id from GTF/GFF3 attribute column."""
    m = TID_RE.search(attrs)
    if m:
        return m.group(1)
    m = TID_FALLBACK_RE.search(attrs)
    if m:
        return m.group(1)
    return None


def parse_gtf_transcripts(
    gtf_path: str | Path,
) -> tuple[
    dict[tuple[str, tuple[tuple[int, int], ...]], list[tuple[str, str]]],
    dict[str, dict[int, list[tuple[str, str, int, int]]]],
    int,
]:
    """Index GTF transcripts into multi-exon intron-chain lookup and mono-exon bins.

    Returns:
        multi_exon_index: (chrom, intron_chain) -> [(tid, strand), ...]
        mono_exon_bins: chrom -> bin_id -> [(tid, strand, start, end), ...]
        n_transcripts: total number of indexed transcripts
    """
    tx_exons: dict[str, list[tuple[int, int]]] = defaultdict(list)
    tx_meta: dict[str, tuple[str, str]] = {}

    with open_text(gtf_path, "rt") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "exon":
                continue
            tid = extract_transcript_id(parts[8])
            if not tid:
                continue
            chrom = parts[0]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            tx_exons[tid].append((start, end))
            if tid not in tx_meta:
                tx_meta[tid] = (chrom, strand)

    multi_exon_index: dict[tuple[str, tuple[tuple[int, int], ...]], list[tuple[str, str]]] = (
        defaultdict(list)
    )
    mono_exon_bins: dict[str, dict[int, list[tuple[str, str, int, int]]]] = defaultdict(
        lambda: defaultdict(list)
    )

    for tid, exons in tx_exons.items():
        chrom, strand = tx_meta[tid]
        exons.sort()
        if len(exons) > 1:
            introns = tuple((exons[i][1] + 1, exons[i + 1][0] - 1) for i in range(len(exons) - 1))
            multi_exon_index[(chrom, introns)].append((tid, strand))
        else:
            tx_start, tx_end = exons[0]
            entry = (tid, strand, tx_start, tx_end)
            for b in range(tx_start // BIN_SIZE, tx_end // BIN_SIZE + 1):
                mono_exon_bins[chrom][b].append(entry)

    return multi_exon_index, mono_exon_bins, len(tx_exons)


def has_softclip_polya(
    read: pysam.AlignedSegment,
    tx_strand: str,
    min_len: int = 10,
    min_frac: float = 0.9,
    max_check_len: int = 20,
) -> bool:
    """Check 3' soft-clipped segment adjacent to alignment for a poly(A)/poly(T) tail.

    Inspects the alignment-proximal prefix (up to ``max_check_len`` nt) so any
    residual sequencing adapter downstream of the poly(A) tail does not defeat
    detection.
    """
    ct = read.cigartuples
    seq = read.query_sequence
    if not ct or not seq:
        return False
    if tx_strand == "+":
        op, length = ct[-1]
        if op == 4 and length >= min_len:
            check_len = min(length, max_check_len)
            tail = seq[-length:][:check_len].upper()
            return (tail.count("A") / check_len) >= min_frac
    elif tx_strand == "-":
        op, length = ct[0]
        if op == 4 and length >= min_len:
            check_len = min(length, max_check_len)
            tail = seq[:length][-check_len:].upper()
            return (tail.count("T") / check_len) >= min_frac
    return False


def extract_read_structure(
    read: pysam.AlignedSegment,
) -> tuple[int, int, tuple[tuple[int, int], ...]] | None:
    """Extract 1-based inclusive (start, end, intron_chain) from a read's CIGAR."""
    ct = read.cigartuples
    if not ct:
        return None
    pos = read.reference_start
    if pos < 0:
        return None
    r_start = -1
    r_end = -1
    r_introns: list[tuple[int, int]] = []
    for op, length in ct:
        if op in (0, 7, 8):  # M, =, X
            if r_start < 0:
                r_start = pos + 1  # 1-based inclusive
            r_end = pos + length
            pos += length
        elif op == 3:  # N (splice junction / intron)
            r_introns.append((pos + 1, pos + length))
            pos += length
        elif op == 2:  # D (deletion)
            pos += length
    if r_start < 0:
        return None
    return r_start, r_end, tuple(r_introns)


def format_counter(counts: Counter[int]) -> str:
    """Serialize a coordinate Counter as sorted 'pos:count,...'."""
    if not counts:
        return ""
    return ",".join(f"{pos}:{counts[pos]}" for pos in sorted(counts))


def extract_fl_read_ends(
    gtf_path: str | Path,
    alignment_path: str | Path,
    fasta_path: str | Path | None = None,
    min_mapq: int = 0,
    min_monoexon_overlap: float = 0.5,
    polya_min_len: int = 10,
    polya_min_frac: float = 0.9,
) -> dict[str, dict[str, object]]:
    """Scan alignment file against GTF and return per-transcript FL read-end histograms."""
    multi_exon_index, mono_exon_bins, _ = parse_gtf_transcripts(gtf_path)

    aln_str = str(alignment_path)
    is_cram = aln_str.lower().endswith(".cram")
    if is_cram and not fasta_path:
        raise ValueError("Reference FASTA (--fasta) is required when reading CRAM files.")

    open_kwargs: dict[str, object] = {"threads": 2}
    if is_cram:
        mode = "rc"
        open_kwargs["reference_filename"] = str(fasta_path)
    else:
        mode = "rb"

    start_counts: dict[str, Counter[int]] = defaultdict(Counter)
    end_counts: dict[str, Counter[int]] = defaultdict(Counter)
    polya_tes_counts: dict[str, Counter[int]] = defaultdict(Counter)
    n_fl: Counter[str] = Counter()
    n_polya: Counter[str] = Counter()

    with pysam.AlignmentFile(aln_str, mode, **open_kwargs) as aln:
        for read in aln.fetch(until_eof=True):
            # Primary alignments only (-F 0x904: unmapped | secondary | supplementary)
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < min_mapq:
                continue

            chrom = read.reference_name
            if not chrom:
                continue

            struct = extract_read_structure(read)
            if struct is None:
                continue
            r_start, r_end, r_introns = struct

            matched: list[tuple[str, str]] = []
            if r_introns:
                hits = multi_exon_index.get((chrom, r_introns))
                if hits:
                    matched.extend(hits)
            else:
                chrom_bins = mono_exon_bins.get(chrom)
                if chrom_bins:
                    seen_tids: set[str] = set()
                    for b in range(r_start // BIN_SIZE, r_end // BIN_SIZE + 1):
                        bin_entries = chrom_bins.get(b)
                        if not bin_entries:
                            continue
                        for tid, tx_strand, tx_start, tx_end in bin_entries:
                            if tid in seen_tids:
                                continue
                            seen_tids.add(tid)
                            ov = min(r_end, tx_end) - max(r_start, tx_start) + 1
                            if ov >= min_monoexon_overlap * (tx_end - tx_start + 1):
                                matched.append((tid, tx_strand))

            if not matched:
                continue

            polya_cache: dict[str, bool] = {}
            for tid, tx_strand in matched:
                start_counts[tid][r_start] += 1
                end_counts[tid][r_end] += 1
                n_fl[tid] += 1
                if tx_strand not in polya_cache:
                    polya_cache[tx_strand] = has_softclip_polya(
                        read, tx_strand, min_len=polya_min_len, min_frac=polya_min_frac
                    )
                if polya_cache[tx_strand]:
                    n_polya[tid] += 1
                    tes_pos = r_end if tx_strand == "+" else r_start
                    polya_tes_counts[tid][tes_pos] += 1

    results: dict[str, dict[str, object]] = {}
    for tid in sorted(n_fl):
        results[tid] = {
            "n_fl": n_fl[tid],
            "n_polya": n_polya[tid],
            "start_counts": start_counts[tid],
            "end_counts": end_counts[tid],
            "polya_tes_counts": polya_tes_counts[tid],
        }
    return results


def write_fl_ends_tsv(results: dict[str, dict[str, object]], output_path: str | Path) -> None:
    """Write compact per-transcript FL read-end histograms to TSV (or TSV.GZ)."""
    out_path = Path(output_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open_text(out_path, "wt") as fh:
        fh.write("transcript_id\tn_fl\tn_polya\tstart_counts\tend_counts\tpolya_tes_counts\n")
        for tid in sorted(results):
            rec = results[tid]
            fh.write(
                f"{tid}\t{rec['n_fl']}\t{rec['n_polya']}\t"
                f"{format_counter(rec['start_counts'])}\t"
                f"{format_counter(rec['end_counts'])}\t"
                f"{format_counter(rec['polya_tes_counts'])}\n"
            )


def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Extract exact-intron-chain FL read 5'/3' ends from a BAM/CRAM against a GTF."
    )
    ap.add_argument("--gtf", required=True, help="Input assembled GTF file (.gtf or .gtf.gz).")
    ap.add_argument("--alignment", required=True, help="Input BAM or CRAM alignment file.")
    ap.add_argument("--fasta", default=None, help="Reference genome FASTA (required for CRAM).")
    ap.add_argument(
        "--output", required=True, help="Output TSV(.gz) file of FL read-end histograms."
    )
    ap.add_argument(
        "--min-mapq", type=int, default=0, help="Minimum MAPQ for primary alignments (default: 0)."
    )
    ap.add_argument(
        "--min-monoexon-overlap",
        type=float,
        default=0.5,
        help=(
            "Minimum fraction of mono-exon transcript overlapped by unspliced read (default: 0.5)."
        ),
    )
    ap.add_argument(
        "--polya-min-len",
        type=int,
        default=10,
        help="Minimum 3' soft-clipped length to call a poly(A)/poly(T) tail (default: 10).",
    )
    ap.add_argument(
        "--polya-min-frac",
        type=float,
        default=0.9,
        help="Minimum A/T fraction in 3' soft-clip to call a poly(A)/poly(T) tail (default: 0.9).",
    )
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_argparser().parse_args(argv)
    results = extract_fl_read_ends(
        gtf_path=args.gtf,
        alignment_path=args.alignment,
        fasta_path=args.fasta,
        min_mapq=args.min_mapq,
        min_monoexon_overlap=args.min_monoexon_overlap,
        polya_min_len=args.polya_min_len,
        polya_min_frac=args.polya_min_frac,
    )
    write_fl_ends_tsv(results, args.output)
    total_reads = sum(int(r["n_fl"]) for r in results.values())
    print(
        f"[extract_fl_read_ends] {len(results):,} transcripts matched, "
        f"{total_reads:,} FL reads -> {args.output}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
