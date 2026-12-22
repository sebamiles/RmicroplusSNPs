#!/usr/bin/env python3
"""Clean NCBI GTF for STAR / annotation (drop gene rows and empty transcript_id)."""

from __future__ import annotations

import argparse
from pathlib import Path

KEEP = {"transcript", "exon", "CDS", "UTR", "five_prime_UTR", "three_prime_UTR"}


def clean_gtf(src: Path, dest: Path) -> dict[str, int]:
    kept = skipped = 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(src, encoding="utf-8", errors="replace") as hin, open(dest, "w", encoding="utf-8") as hout:
        hout.write("##cleaned NCBI GTF (gene rows / empty transcript_id dropped)\n")
        for line in hin:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                skipped += 1
                continue
            feat, attrs = parts[2], parts[8]
            if feat not in KEEP:
                skipped += 1
                continue
            if 'transcript_id ""' in attrs or 'transcript_id ""' in attrs:
                skipped += 1
                continue
            if "transcript_id " not in attrs:
                skipped += 1
                continue
            hout.write(line if line.endswith("\n") else line + "\n")
            kept += 1
    return {"kept": kept, "skipped": skipped}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--in", dest="inp", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()
    stats = clean_gtf(Path(args.inp), Path(args.out))
    print(f"clean_gtf: kept={stats['kept']} skipped={stats['skipped']} -> {args.out}")


if __name__ == "__main__":
    main()
