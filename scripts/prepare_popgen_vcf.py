#!/usr/bin/env python3
"""Restrict a filtered VCF to cross-batch callable SNPs for pop-gen tools."""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.suffix == ".gz" else open(
        path, encoding="utf-8", errors="replace"
    )


def open_write(path: Path):
    """Write gzip only when explicitly requested; the pipeline bgzips separately.

    Emitting plain text lets the caller run ``bgzip`` to produce a BGZF file that
    ``tabix`` can index (Python's ``gzip`` output is not BGZF and breaks tabix).
    """
    if str(path).endswith(".gz"):
        return gzip.open(path, "wt", encoding="utf-8")
    return open(path, "w", encoding="utf-8")


def called(value: str) -> bool:
    return value.split(":", 1)[0] not in {".", "./.", ".|."}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--min-call-rate", type=float, default=0.8)
    parser.add_argument("--min-batch-call", type=float, default=0.5)
    args = parser.parse_args()

    with open(args.samples, encoding="utf-8") as handle:
        metadata = list(csv.DictReader(handle, delimiter="\t"))
    batch_by_sample = {row["sample_id"]: row["batch"] for row in metadata}

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    kept = total = 0
    with open_text(Path(args.vcf)) as source, open_write(out) as dest:
        sample_names: list[str] = []
        batches: dict[str, list[int]] = {}
        for line in source:
            if line.startswith("##"):
                dest.write(line)
                continue
            if line.startswith("#CHROM"):
                dest.write(line)
                sample_names = line.rstrip("\n").split("\t")[9:]
                for index, sample in enumerate(sample_names):
                    batches.setdefault(batch_by_sample.get(sample, "unknown"), []).append(index)
                continue
            total += 1
            fields = line.rstrip("\n").split("\t")
            genotypes = fields[9:]
            is_called = [called(value) for value in genotypes]
            if sum(is_called) / len(is_called) < args.min_call_rate:
                continue
            if any(sum(is_called[index] for index in indices) / len(indices) < args.min_batch_call for indices in batches.values()):
                continue
            dest.write(line)
            kept += 1
    print(f"popgen callability VCF: kept={kept} of {total} SNPs")


if __name__ == "__main__":
    main()
