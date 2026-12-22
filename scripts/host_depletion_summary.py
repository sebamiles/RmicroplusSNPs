#!/usr/bin/env python3
"""Aggregate per-sample host depletion stats stratified by population and batch."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--stats-glob-dir", required=True, help="Directory with *.host_stats.tsv")
    p.add_argument("--samples", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    samples = {}
    with open(args.samples, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            samples[row["sample_id"]] = row

    rows = []
    d = Path(args.stats_glob_dir)
    for path in sorted(d.glob("*.host_stats.tsv")):
        with open(path, encoding="utf-8") as handle:
            rdr = csv.DictReader(handle, delimiter="\t")
            for row in rdr:
                sid = row["sample_id"]
                meta = samples.get(sid, {})
                row["population"] = meta.get("population", "")
                row["batch"] = meta.get("batch", "")
                rows.append(row)

    by_pop: dict[str, list[float]] = defaultdict(list)
    by_batch: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        try:
            frac = float(row.get("host_fraction", "0") or 0)
        except ValueError:
            frac = 0.0
        by_pop[row.get("population", "")].append(frac)
        by_batch[row.get("batch", "")].append(frac)

    def mean(xs: list[float]) -> float | None:
        return sum(xs) / len(xs) if xs else None

    summary = {
        "n_samples": len(rows),
        "mean_host_fraction_by_population": {k: mean(v) for k, v in by_pop.items()},
        "mean_host_fraction_by_batch": {k: mean(v) for k, v in by_batch.items()},
        "note": "Host depletion applied to ALL populations (blood-meal RNA).",
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out.with_suffix(".tsv"), "w", encoding="utf-8", newline="") as handle:
        if rows:
            w = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
