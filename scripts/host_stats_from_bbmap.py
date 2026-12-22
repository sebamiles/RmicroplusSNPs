#!/usr/bin/env python3
"""Write host depletion stats from kept R1 and optional fastp JSON."""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path


def n_fastq_records(path: Path) -> int:
    n = 0
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:  # type: ignore[arg-type]
        for _ in handle:
            n += 1
    return n // 4


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--sample", required=True)
    p.add_argument("--kept-r1", required=True)
    p.add_argument("--fastp-json", default="")
    p.add_argument("--out", required=True)
    args = p.parse_args()
    kept = n_fastq_records(Path(args.kept_r1))
    total = kept
    jp = Path(args.fastp_json) if args.fastp_json else None
    if jp and jp.is_file():
        data = json.loads(jp.read_text(encoding="utf-8"))
        total_reads = int(data.get("summary", {}).get("after_filtering", {}).get("total_reads", 0))
        if total_reads:
            total = total_reads // 2
    host_frac = max(0.0, 1.0 - (kept / total)) if total else 0.0
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        f"sample_id\ttotal_pairs\tkept_pairs\thost_fraction\n"
        f"{args.sample}\t{total}\t{kept}\t{host_frac:.6f}\n",
        encoding="utf-8",
    )
    print(out.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
