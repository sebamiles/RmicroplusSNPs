#!/usr/bin/env python3
"""Add Kraken2 taxid headers to FASTA references."""

from __future__ import annotations

import argparse
from pathlib import Path


def label_fasta(source: Path, output: Path, taxid: int) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with source.open(encoding="utf-8", errors="replace") as incoming, output.open("w", encoding="utf-8") as outgoing:
        for line in incoming:
            if line.startswith(">"):
                body = line[1:].rstrip("\n")
                if " " in body:
                    seq_id, description = body.split(" ", 1)
                    outgoing.write(f">{seq_id}|kraken:taxid|{taxid} {description}\n")
                else:
                    outgoing.write(f">{body}|kraken:taxid|{taxid}\n")
            else:
                outgoing.write(line)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--taxid", required=True, type=int)
    args = parser.parse_args()
    label_fasta(Path(args.source), Path(args.out), args.taxid)


if __name__ == "__main__":
    main()
