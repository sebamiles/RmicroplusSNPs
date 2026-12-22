#!/usr/bin/env python3
"""Intersect GenMap unique positions with padded exons into a callable mask BED."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def load_bed(path: Path) -> list[tuple[str, int, int]]:
    intervals = []
    # Stream line-by-line; read_text().splitlines() would hold the whole file
    # plus a list of every line in RAM (fatal for multi-GB inputs).
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            intervals.append((parts[0], int(parts[1]), int(parts[2])))
    intervals.sort()
    return intervals


def parse_bedgraph_unique(path: Path, min_score: float) -> list[tuple[str, int, int]]:
    """Collapse consecutive unique (score >= min_score) positions into BED intervals.

    The GenMap bedGraph can be tens of GB (one record per genomic interval), so
    the file is streamed one line at a time and only the collapsed unique runs
    are retained in memory.
    """
    intervals: list[tuple[str, int, int]] = []
    cur_chrom = ""
    cur_start = cur_end = -1
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.split()
            if len(parts) < 4:
                continue
            chrom, start, end, score_s = parts[0], int(parts[1]), int(parts[2]), parts[3]
            try:
                score = float(score_s)
            except ValueError:
                continue
            if score < min_score:
                if cur_chrom:
                    intervals.append((cur_chrom, cur_start, cur_end))
                    cur_chrom = ""
                continue
            if chrom == cur_chrom and start <= cur_end:
                cur_end = max(cur_end, end)
            else:
                if cur_chrom:
                    intervals.append((cur_chrom, cur_start, cur_end))
                cur_chrom, cur_start, cur_end = chrom, start, end
    if cur_chrom:
        intervals.append((cur_chrom, cur_start, cur_end))
    return intervals


def intersect(a: list[tuple[str, int, int]], b: list[tuple[str, int, int]]) -> list[tuple[str, int, int]]:
    """Intersect two sorted BED interval lists."""
    out: list[tuple[str, int, int]] = []
    i = j = 0
    while i < len(a) and j < len(b):
        ca, sa, ea = a[i]
        cb, sb, eb = b[j]
        if ca < cb or (ca == cb and ea <= sb):
            i += 1
            continue
        if cb < ca or (ca == cb and eb <= sa):
            j += 1
            continue
        # overlap
        chrom = ca
        start = max(sa, sb)
        end = min(ea, eb)
        if end > start:
            out.append((chrom, start, end))
        if ea < eb:
            i += 1
        else:
            j += 1
    return out


def total_bp(intervals: list[tuple[str, int, int]]) -> int:
    return sum(e - s for _, s, e in intervals)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--exons", required=True, help="Padded exon BED")
    parser.add_argument("--bedgraph", required=True, help="GenMap bedGraph")
    parser.add_argument("--out-bed", required=True)
    parser.add_argument("--out-summary", required=True)
    parser.add_argument("--min-score", type=float, default=1.0)
    args = parser.parse_args()

    exons = load_bed(Path(args.exons))
    unique = parse_bedgraph_unique(Path(args.bedgraph), args.min_score)
    mask = intersect(exons, unique)
    out = Path(args.out_bed)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in mask), encoding="utf-8")
    exon_bp = total_bp(exons)
    mask_bp = total_bp(mask)
    summary = {
        "exon_bp": exon_bp,
        "unique_mappable_exon_bp": mask_bp,
        "fraction_retained": (mask_bp / exon_bp) if exon_bp else 0.0,
        "min_score": args.min_score,
        "n_mask_intervals": len(mask),
    }
    Path(args.out_summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
