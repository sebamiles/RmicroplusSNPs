#!/usr/bin/env python3
"""Subtract editing-site BED positions from a VCF (exclude from popgen)."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def load_sites(bed: Path) -> set[tuple[str, int]]:
    sites: set[tuple[str, int]] = set()
    if not bed.is_file() or bed.stat().st_size == 0:
        return sites
    for line in bed.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        chrom, start, end = parts[0], int(parts[1]), int(parts[2])
        for pos in range(start + 1, end + 1):
            sites.add((chrom, pos))
    return sites


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--editing-bed", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    exclude = load_sites(Path(args.editing_bed))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    kept = removed = 0
    opener = gzip.open if str(out).endswith(".gz") else open
    with open_text(Path(args.vcf)) as src, opener(out, "wt", encoding="utf-8") as dest:  # type: ignore[arg-type]
        for line in src:
            if line.startswith("#"):
                dest.write(line)
                continue
            parts = line.split("\t", 2)
            chrom, pos = parts[0], int(parts[1])
            if (chrom, pos) in exclude:
                removed += 1
                continue
            dest.write(line)
            kept += 1
    print(f"exclude_editing_sites: kept={kept} removed={removed}")


if __name__ == "__main__":
    main()
