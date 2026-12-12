#!/usr/bin/env python3
"""Trim outer terminal exon boundaries of an assembled GTF using pooled FL read ends.

Implements the CRAM-native LAPA + Mandalorion 5-bp Gaussian-smoothed peak method:
  - Pools 1..N per-sample FL read-end histogram files produced by extract_fl_read_ends.py
  - For transcripts with >= --min-fl-reads (default 3) pooled exact-chain FL reads,
    calls 5-bp Gaussian-smoothed peaks (window=5, std=1.0) for 5' TSS and 3' TES
  - Clips ONLY outer terminal exon boundaries (never expanding beyond assembled
    bounds, never modifying internal exons or splice junctions, enforcing
    --min-exon-len >= 25 bp)
  - Passes through transcripts with < --min-fl-reads unchanged
  - Annotates canonical PAS hexamers (AATAAA/ATTAAA and 12-hexamer set within
    50 bp upstream of the called TES) + FL/poly(A) read counts in a companion TSV

Usage:
    trim_gtf_terminal_exons.py \\
        --gtf assembled.gtf \\
        --fl-ends sample1.fl_read_ends.tsv.gz sample2.fl_read_ends.tsv.gz \\
        --fasta genome.fa \\
        --output-gtf trimmed.gtf \\
        --output-tsv trim_report.tsv
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import TextIO

import numpy as np
import pysam

TID_RE = re.compile(r'(?:^|;\s*)transcript_id\s+"([^"]+)"')
TID_FALLBACK_RE = re.compile(r"(?:^|;)transcript_id=([^;\s]+)")
GID_RE = re.compile(r'(?:^|;\s*)gene_id\s+"([^"]+)"')
GID_FALLBACK_RE = re.compile(r"(?:^|;)gene_id=([^;\s]+)")

PAS_CANON: tuple[str, ...] = ("AATAAA", "ATTAAA")
PAS_ALL12: tuple[str, ...] = (
    "AATAAA",
    "ATTAAA",
    "AGTAAA",
    "TATAAA",
    "CATAAA",
    "GATAAA",
    "AATATA",
    "AATACA",
    "AATAGA",
    "ACTAAA",
    "AAGAAA",
    "AATGAA",
)
REV_TBL = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def open_text(path: str | Path, mode: str = "rt") -> TextIO:
    """Open plain or gzipped text file."""
    path_str = str(path)
    if path_str.endswith(".gz"):
        return gzip.open(path_str, mode, encoding="utf-8")
    return open(path_str, mode, encoding="utf-8")


def extract_attr(
    attrs: str, primary_re: re.Pattern[str], fallback_re: re.Pattern[str]
) -> str | None:
    """Extract a GTF/GFF3 attribute value."""
    m = primary_re.search(attrs)
    if m:
        return m.group(1)
    m = fallback_re.search(attrs)
    if m:
        return m.group(1)
    return None


def parse_counter_field(field: str) -> Counter[int]:
    """Parse 'pos:count,pos:count,...' into Counter[int]."""
    out: Counter[int] = Counter()
    field = field.strip()
    if not field:
        return out
    for item in field.split(","):
        pos_s, cnt_s = item.split(":")
        out[int(pos_s)] += int(cnt_s)
    return out


def pool_fl_end_files(
    fl_end_paths: list[str | Path],
) -> tuple[
    dict[str, Counter[int]],
    dict[str, Counter[int]],
    dict[str, Counter[int]],
    Counter[str],
    Counter[str],
    Counter[str],
]:
    """Pool 1..N per-sample FL read-end TSV(.gz) files into per-transcript Counters."""
    start_counts: dict[str, Counter[int]] = defaultdict(Counter)
    end_counts: dict[str, Counter[int]] = defaultdict(Counter)
    polya_tes_counts: dict[str, Counter[int]] = defaultdict(Counter)
    n_fl: Counter[str] = Counter()
    n_polya: Counter[str] = Counter()
    n_samples: Counter[str] = Counter()

    for path in fl_end_paths:
        with open_text(path, "rt") as fh:
            header = fh.readline()
            if not header:
                continue
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 5:
                    continue
                tid = parts[0]
                fl_cnt = int(parts[1])
                pa_cnt = int(parts[2])
                if fl_cnt <= 0:
                    continue
                n_fl[tid] += fl_cnt
                n_polya[tid] += pa_cnt
                n_samples[tid] += 1
                start_counts[tid].update(parse_counter_field(parts[3]))
                end_counts[tid].update(parse_counter_field(parts[4]))
                if len(parts) >= 6 and parts[5]:
                    polya_tes_counts[tid].update(parse_counter_field(parts[5]))

    return start_counts, end_counts, polya_tes_counts, n_fl, n_polya, n_samples


def gaussian_peak(
    counts: Counter[int] | dict[int, int],
    window: int = 5,
    std: float = 1.0,
    side: str = "left",
) -> int:
    """LAPA-style Gaussian-smoothed mode of 1-based genomic coordinates.

    On exact score ties (within 1e-12), breaks ties conservatively toward the
    outer boundary (`min` coordinate for ``side="left"``, ``max`` coordinate for
    ``side="right"``) so sparse/unclustered read ends are strand-symmetric and
    never aggressively truncated.
    """
    if not counts:
        return -1
    if len(counts) == 1:
        return next(iter(counts))
    half = window // 2
    offsets = np.arange(-half, half + 1, dtype=int)
    weights = np.exp(-0.5 * (offsets / std) ** 2)
    candidates: set[int] = set()
    for p in counts:
        for d in offsets:
            candidates.add(p + int(d))
    best_pos = -1
    best_score = -1.0
    for p in sorted(candidates):
        s = 0.0
        for d, w in zip(offsets, weights, strict=True):
            c = counts.get(p + int(d), 0)
            if c:
                s += c * float(w)
        if side == "right":
            if s >= best_score - 1e-12:
                best_score = max(best_score, s)
                best_pos = p
        else:
            if s > best_score + 1e-12:
                best_score = s
                best_pos = p
    return best_pos


def clip_terminal_exons(
    exons: list[tuple[int, int]],
    pk_lo: int,
    pk_hi: int,
    min_exon_len: int = 25,
) -> list[tuple[int, int]]:
    """Clip ONLY outer terminal exon boundaries toward (pk_lo, pk_hi).

    Rules:
      - Never expand beyond original assembled outer bounds
      - Never modify internal exons or splice junctions
      - Enforce terminal exon length >= min_exon_len (preserving original exon
        if it was already shorter than min_exon_len)
      - For single-exon transcripts, if independent start/end peaks invert or
        collapse below min_exon_len, pass through the original exon unchanged
      - Idempotent when applied repeatedly with the same peaks
    """
    if not exons:
        return []
    sorted_exons = sorted(exons)
    if len(sorted_exons) == 1:
        a0, b0 = sorted_exons[0]
        if b0 - a0 + 1 <= min_exon_len:
            return [(a0, b0)]
        cand_a = max(a0, pk_lo)
        cand_b = min(b0, pk_hi)
        if cand_a <= cand_b and (cand_b - cand_a + 1) >= min_exon_len:
            return [(cand_a, cand_b)]
        # Inverted or overly collapsed mono-exon peaks: pass through safely
        return [(a0, b0)]

    out = list(sorted_exons)
    # Leftmost exon (a0, b0): keep inner splice boundary b0 fixed
    a0, b0 = out[0]
    max_a0 = max(a0, b0 - min_exon_len + 1)
    new_a0 = min(max(a0, pk_lo), max_a0)
    out[0] = (new_a0, b0)

    # Rightmost exon (ak, bk): keep inner splice boundary ak fixed
    ak, bk = out[-1]
    min_bk = min(bk, ak + min_exon_len - 1)
    new_bk = max(min(bk, pk_hi), min_bk)
    out[-1] = (ak, new_bk)

    return out


def check_pas_hexamers(
    fa: pysam.FastaFile | None,
    chrom: str,
    tes_1based: int,
    strand: str,
    pas_window: int = 50,
    ref_set: set[str] | None = None,
) -> tuple[str, str, str]:
    """Check for canonical and 12-hexamer PAS motifs within pas_window upstream of TES.

    Returns:
        (has_canonical_pas, has_any12_pas, matched_hexamer)
    """
    if fa is None or strand not in ("+", "-"):
        return "NA", "NA", "NA"
    if ref_set is not None:
        if chrom not in ref_set:
            return "NA", "NA", "NA"
    elif chrom not in fa.references:
        return "NA", "NA", "NA"
    chrom_len = fa.get_reference_length(chrom)
    if strand == "+":
        start0 = max(0, tes_1based - pas_window)
        end0 = min(chrom_len, tes_1based)
        if end0 <= start0:
            return "False", "False", "NONE"
        seq = fa.fetch(chrom, start0, end0).upper()
    else:
        start0 = max(0, tes_1based - 1)
        end0 = min(chrom_len, tes_1based + pas_window - 1)
        if end0 <= start0:
            return "False", "False", "NONE"
        seq = fa.fetch(chrom, start0, end0).upper().translate(REV_TBL)[::-1]

    matched = "NONE"
    for hexamer in PAS_ALL12:
        if hexamer in seq:
            matched = hexamer
            break
    has_canon = any(h in seq for h in PAS_CANON)
    has_any12 = matched != "NONE"
    return str(has_canon), str(has_any12), matched


def trim_gtf(
    gtf_path: str | Path,
    fl_end_paths: list[str | Path],
    output_gtf: str | Path,
    output_tsv: str | Path,
    fasta_path: str | Path | None = None,
    min_fl_reads: int = 3,
    window: int = 5,
    std: float = 1.0,
    min_exon_len: int = 25,
    pas_window: int = 50,
) -> dict[str, int]:
    """Trim outer terminal exons of GTF transcripts and emit trimmed GTF + TSV report."""
    start_counts, end_counts, polya_tes_counts, n_fl, n_polya, n_samples = pool_fl_end_files(
        fl_end_paths
    )

    # First pass: collect exon coordinates, metadata, and gene membership per transcript
    tx_exons: dict[str, list[tuple[int, int]]] = defaultdict(list)
    tx_meta: dict[str, tuple[str, str]] = {}
    tx_gene: dict[str, str] = {}
    tx_order: list[str] = []
    seen_tids: set[str] = set()

    with open_text(gtf_path, "rt") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feat = parts[2]
            if feat not in ("transcript", "exon"):
                continue
            tid = extract_attr(parts[8], TID_RE, TID_FALLBACK_RE)
            if not tid:
                continue
            if tid not in seen_tids:
                seen_tids.add(tid)
                tx_order.append(tid)
                tx_meta[tid] = (parts[0], parts[6])
            if tid not in tx_gene:
                gid = extract_attr(parts[8], GID_RE, GID_FALLBACK_RE)
                if gid:
                    tx_gene[tid] = gid
            if feat == "exon":
                tx_exons[tid].append((int(parts[3]), int(parts[4])))

    # Compute trimmed coordinates and report rows
    # Map tid -> (orig_left_exon, orig_right_exon, new_start, new_end)
    tx_updates: dict[str, tuple[tuple[int, int], tuple[int, int], int, int]] = {}
    gene_bounds: dict[str, list[int]] = {}
    report_rows: list[dict[str, object]] = []

    fa = pysam.FastaFile(str(fasta_path)) if fasta_path else None
    ref_set = set(fa.references) if fa is not None else None
    n_trimmed = 0
    n_eligible = 0

    try:
        for tid in tx_order:
            exons = sorted(tx_exons.get(tid, []))
            if not exons:
                continue
            chrom, strand = tx_meta[tid]
            orig_start, orig_end = exons[0][0], exons[-1][1]
            orig_len = sum(b - a + 1 for a, b in exons)

            fl_cnt = int(n_fl.get(tid, 0))
            pa_cnt = int(n_polya.get(tid, 0))
            samp_cnt = int(n_samples.get(tid, 0))

            pk_lo = gaussian_peak(start_counts[tid], window=window, std=std, side="left") if fl_cnt > 0 else -1
            pk_hi = gaussian_peak(end_counts[tid], window=window, std=std, side="right") if fl_cnt > 0 else -1
            pk_tss = (pk_lo if strand != "-" else pk_hi) if fl_cnt > 0 else -1
            pk_tes = (pk_hi if strand != "-" else pk_lo) if fl_cnt > 0 else -1
            tes_polya_pk = (
                gaussian_peak(
                    polya_tes_counts[tid],
                    window=window,
                    std=std,
                    side="right" if strand != "-" else "left",
                )
                if pa_cnt >= min_fl_reads and polya_tes_counts.get(tid)
                else -1
            )

            if fl_cnt >= min_fl_reads:
                n_eligible += 1
                new_exons = clip_terminal_exons(exons, pk_lo, pk_hi, min_exon_len=min_exon_len)
            else:
                new_exons = exons

            new_start, new_end = new_exons[0][0], new_exons[-1][1]
            new_len = sum(b - a + 1 for a, b in new_exons)
            was_trimmed = (new_start != orig_start) or (new_end != orig_end)
            if was_trimmed:
                n_trimmed += 1
                tx_updates[tid] = (exons[0], exons[-1], new_start, new_end)

            gid = tx_gene.get(tid)
            if gid:
                if gid not in gene_bounds:
                    gene_bounds[gid] = [new_start, new_end]
                else:
                    gene_bounds[gid][0] = min(gene_bounds[gid][0], new_start)
                    gene_bounds[gid][1] = max(gene_bounds[gid][1], new_end)

            delta_left = new_start - orig_start
            delta_right = orig_end - new_end
            delta_5p = delta_left if strand != "-" else delta_right
            delta_3p = delta_right if strand != "-" else delta_left

            called_tes = new_end if strand != "-" else new_start
            has_canon_pas, has_any12_pas, pas_hexamer = check_pas_hexamers(
                fa, chrom, called_tes, strand, pas_window=pas_window, ref_set=ref_set
            )

            report_rows.append(
                {
                    "transcript_id": tid,
                    "chrom": chrom,
                    "strand": strand,
                    "n_exons": len(exons),
                    "orig_start": orig_start,
                    "orig_end": orig_end,
                    "orig_len": orig_len,
                    "trimmed_start": new_start,
                    "trimmed_end": new_end,
                    "trimmed_len": new_len,
                    "delta_5p": delta_5p,
                    "delta_3p": delta_3p,
                    "trimmed": was_trimmed,
                    "n_fl_reads": fl_cnt,
                    "n_polya_reads": pa_cnt,
                    "n_samples_with_fl": samp_cnt,
                    "pk_tss": pk_tss,
                    "pk_tes": pk_tes,
                    "tes_polya_pk": tes_polya_pk,
                    "has_canonical_pas": has_canon_pas,
                    "has_any12_pas": has_any12_pas,
                    "pas_hexamer": pas_hexamer,
                }
            )
    finally:
        if fa is not None:
            fa.close()

    # Second pass: rewrite GTF preserving structure, comments, attributes, and internal exons
    out_gtf_path = Path(output_gtf)
    out_gtf_path.parent.mkdir(parents=True, exist_ok=True)
    with open_text(gtf_path, "rt") as fin, open_text(out_gtf_path, "wt") as fout:
        for line in fin:
            if not line or line.startswith("#"):
                fout.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                fout.write(line)
                continue
            feat = parts[2]
            if feat == "gene":
                gid = extract_attr(parts[8], GID_RE, GID_FALLBACK_RE)
                if gid and gid in gene_bounds:
                    parts[3] = str(gene_bounds[gid][0])
                    parts[4] = str(gene_bounds[gid][1])
                    fout.write("\t".join(parts) + "\n")
                else:
                    fout.write(line)
            elif feat == "transcript":
                tid = extract_attr(parts[8], TID_RE, TID_FALLBACK_RE)
                if tid and tid in tx_updates:
                    _, _, new_s, new_e = tx_updates[tid]
                    parts[3] = str(new_s)
                    parts[4] = str(new_e)
                    fout.write("\t".join(parts) + "\n")
                else:
                    fout.write(line)
            elif feat == "exon":
                tid = extract_attr(parts[8], TID_RE, TID_FALLBACK_RE)
                if tid and tid in tx_updates:
                    orig_left, orig_right, new_s, new_e = tx_updates[tid]
                    cur = (int(parts[3]), int(parts[4]))
                    if cur == orig_left and cur == orig_right:
                        # Mono-exon transcript
                        parts[3] = str(new_s)
                        parts[4] = str(new_e)
                    elif cur == orig_left:
                        parts[3] = str(new_s)
                    elif cur == orig_right:
                        parts[4] = str(new_e)
                    fout.write("\t".join(parts) + "\n")
                else:
                    fout.write(line)
            else:
                fout.write(line)

    # Write companion TSV report
    out_tsv_path = Path(output_tsv)
    out_tsv_path.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "transcript_id",
        "chrom",
        "strand",
        "n_exons",
        "orig_start",
        "orig_end",
        "orig_len",
        "trimmed_start",
        "trimmed_end",
        "trimmed_len",
        "delta_5p",
        "delta_3p",
        "trimmed",
        "n_fl_reads",
        "n_polya_reads",
        "n_samples_with_fl",
        "pk_tss",
        "pk_tes",
        "tes_polya_pk",
        "has_canonical_pas",
        "has_any12_pas",
        "pas_hexamer",
    ]
    with open_text(out_tsv_path, "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in report_rows:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")

    return {
        "n_transcripts": len(report_rows),
        "n_eligible": n_eligible,
        "n_trimmed": n_trimmed,
    }


def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description=(
            "Trim outer terminal exon boundaries of an assembled GTF using pooled FL read ends."
        )
    )
    ap.add_argument("--gtf", required=True, help="Input assembled GTF file (.gtf or .gtf.gz).")
    ap.add_argument(
        "--fl-ends",
        required=True,
        nargs="+",
        action="extend",
        help="One or more per-sample FL read-end TSV(.gz) files from extract_fl_read_ends.py.",
    )
    ap.add_argument(
        "--fasta", default=None, help="Optional reference genome FASTA for PAS hexamer annotation."
    )
    ap.add_argument("--output-gtf", required=True, help="Output trimmed GTF file.")
    ap.add_argument(
        "--output-tsv", required=True, help="Output companion trimming/PAS report TSV file."
    )
    ap.add_argument(
        "--min-fl-reads",
        type=int,
        default=3,
        help="Minimum pooled FL reads required to trim a transcript (default: 3).",
    )
    ap.add_argument(
        "--window",
        type=int,
        default=5,
        help="Gaussian smoothing window width in bp (default: 5).",
    )
    ap.add_argument(
        "--std",
        type=float,
        default=1.0,
        help="Gaussian smoothing standard deviation in bp (default: 1.0).",
    )
    ap.add_argument(
        "--min-exon-len",
        type=int,
        default=25,
        help="Minimum allowed terminal exon length in bp after clipping (default: 25).",
    )
    ap.add_argument(
        "--pas-window",
        type=int,
        default=50,
        help="Window upstream of called TES (in bp) to search for PAS hexamers (default: 50).",
    )
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_argparser().parse_args(argv)
    stats = trim_gtf(
        gtf_path=args.gtf,
        fl_end_paths=args.fl_ends,
        output_gtf=args.output_gtf,
        output_tsv=args.output_tsv,
        fasta_path=args.fasta,
        min_fl_reads=args.min_fl_reads,
        window=args.window,
        std=args.std,
        min_exon_len=args.min_exon_len,
        pas_window=args.pas_window,
    )
    print(
        f"[trim_gtf_terminal_exons] {stats['n_transcripts']:,} transcripts, "
        f"{stats['n_eligible']:,} >= {args.min_fl_reads} FL reads, "
        f"{stats['n_trimmed']:,} trimmed -> {args.output_gtf}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
