#!/usr/bin/env python3
"""Build padded, merged exon BED from GFF/GTF and optional scatter lists."""

from __future__ import annotations

import argparse
from pathlib import Path


def parse_exons(ann: Path) -> list[tuple[str, int, int]]:
    intervals: list[tuple[str, int, int]] = []
    with open(ann, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5 or parts[2] != "exon":
                continue
            chrom = parts[0]
            start = int(parts[3]) - 1  # BED 0-based
            end = int(parts[4])
            if end > start:
                intervals.append((chrom, start, end))
    return intervals


def load_fai(path: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.split()
            if len(parts) >= 2:
                lengths[parts[0]] = int(parts[1])
    return lengths


def merge(
    intervals: list[tuple[str, int, int]],
    pad: int,
    contig_lengths: dict[str, int] | None = None,
) -> list[tuple[str, int, int]]:
    """Pad and merge exon intervals, clipping to contig ends when lengths are known."""
    padded: list[tuple[str, int, int]] = []
    for chrom, start, end in intervals:
        left = max(0, start - pad)
        right = end + pad
        if contig_lengths is not None:
            length = contig_lengths.get(chrom)
            if length is None:
                continue
            left = min(left, length)
            right = min(right, length)
        if right > left:
            padded.append((chrom, left, right))
    padded.sort()
    merged: list[tuple[str, int, int]] = []
    for chrom, start, end in padded:
        if not merged or chrom != merged[-1][0] or start > merged[-1][2]:
            merged.append((chrom, start, end))
        else:
            prev = merged[-1]
            merged[-1] = (prev[0], prev[1], max(prev[2], end))
    return merged


def write_bed(intervals: list[tuple[str, int, int]], out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8") as handle:
        for chrom, start, end in intervals:
            handle.write(f"{chrom}\t{start}\t{end}\n")


def scatter(intervals: list[tuple[str, int, int]], n: int, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    n = max(1, n)
    # Balance by total bases
    sizes = [e - s for _, s, e in intervals]
    total = sum(sizes) or 1
    target = total / n
    shards: list[list[tuple[str, int, int]]] = [[] for _ in range(n)]
    loads = [0] * n
    for iv, sz in zip(intervals, sizes):
        i = loads.index(min(loads))
        shards[i].append(iv)
        loads[i] += sz
    for i, shard in enumerate(shards):
        write_bed(shard, out_dir / f"shard_{i:03d}.bed")
    # Also write interval_list style for GATK (contig:start-end, 1-based)
    for i, shard in enumerate(shards):
        with open(out_dir / f"shard_{i:03d}.intervals", "w", encoding="utf-8") as handle:
            for chrom, start, end in shard:
                handle.write(f"{chrom}:{start + 1}-{end}\n")


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--ann", required=True, help="GFF or GTF")
    p.add_argument("--out-bed", required=True)
    p.add_argument("--pad", type=int, default=5)
    p.add_argument(
        "--fai",
        default="",
        help="FASTA .fai used to clip padded ends to contig lengths",
    )
    p.add_argument("--scatter-n", type=int, default=0)
    p.add_argument("--scatter-dir", default="")
    args = p.parse_args()
    exons = parse_exons(Path(args.ann))
    contig_lengths = load_fai(Path(args.fai)) if args.fai else None
    merged = merge(exons, args.pad, contig_lengths)
    write_bed(merged, Path(args.out_bed))
    print(f"exon_bed: {len(exons)} exons -> {len(merged)} merged intervals -> {args.out_bed}")
    if args.scatter_n > 0 and args.scatter_dir:
        scatter(merged, args.scatter_n, Path(args.scatter_dir))
        print(f"scattered into {args.scatter_n} shards under {args.scatter_dir}")


if __name__ == "__main__":
    main()
