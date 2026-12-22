#!/usr/bin/env python3
"""Generate a groups TSV (group<TAB>sample_id) from config/samples.tsv.

Rows: one per population, plus one per `subgroup` value within a population
if a subgroup column is present. Used by 20_pop_distance.py aggregation.

Usage: python3 scripts/analyses/make_groups_tsv.py [--samples config/samples.tsv] [--out config/groups.tsv]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from groups import by_population, by_subgroup, load_samples


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", default="config/samples.tsv")
    ap.add_argument("--out", default="config/groups.tsv")
    args = ap.parse_args()

    samples = load_samples(args.samples)
    rows: list[tuple[str, str]] = []
    for pop, ids in by_population(samples).items():
        rows += [(pop, sid) for sid in ids]
    for pop, subs in by_subgroup(samples).items():
        for sub, ids in subs.items():
            rows += [(f"{pop}-{sub}", sid) for sid in ids]

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8") as fh:
        fh.write("group\tsample_id\n")
        for grp, sid in rows:
            fh.write(f"{grp}\t{sid}\n")
    print(f"Wrote {out} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
