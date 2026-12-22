#!/usr/bin/env python3
"""Write vcftools-compatible sample lists per population.

Populations are the distinct `population` values in the sample sheet.
Also writes `balanced_<population>.txt`: samples of each population from the
batch in which both contrast populations (first two distinct populations)
are present with the largest balanced size (maximin, then total).
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, str]] = []
    with open(args.samples, encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="	"))

    pop_labels: list[str] = []
    for r in rows:
        if r["population"] not in pop_labels:
            pop_labels.append(r["population"])
    groups: dict[str, list[str]] = {pop: [] for pop in pop_labels}
    by_batch_pop: dict[tuple[str, str], list[str]] = defaultdict(list)
    for r in rows:
        groups[r["population"]].append(r["sample_id"])
        by_batch_pop[(r["batch"], r["population"])].append(r["sample_id"])

    if len(pop_labels) >= 2:
        a, b = pop_labels[0], pop_labels[1]
        batches = sorted({r["batch"] for r in rows})
        def score(batch: str) -> tuple[int, int]:
            na = len(by_batch_pop.get((batch, a), []))
            nb = len(by_batch_pop.get((batch, b), []))
            return (min(na, nb), na + nb)
        best = max(batches, key=lambda bt: (score(bt), bt))
        if score(best)[0] > 0:
            for pop in pop_labels:
                groups[f"balanced_{pop}"] = by_batch_pop.get((best, pop), [])

    for name, sample_ids in groups.items():
        (outdir / f"{name}.txt").write_text("\n".join(sample_ids) + ("\n" if sample_ids else ""), encoding="utf-8")


if __name__ == "__main__":
    main()
