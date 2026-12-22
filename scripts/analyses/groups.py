#!/usr/bin/env python3
"""Sample-group helpers shared by scripts/analyses/*.

Groups are derived from the sample sheet (config/samples.tsv by default,
override with SNP_ROOT or --samples in the calling script):

- one group per distinct value of the `population` column, in file order;
- the two-population contrast uses the first two distinct populations
  (override with --pop-a / --pop-b where a script exposes it);
- optional finer groups come from a `subgroup` column if present
  (e.g. subclusters discovered by PCA in a first pass — add the column
  yourself, then re-run; nothing is hardcoded).

No sample IDs, population names, or study-specific labels live here.
"""
from __future__ import annotations

import csv
import os
from pathlib import Path


def load_samples(samples_tsv: str | Path | None = None) -> list[dict[str, str]]:
    if samples_tsv is None:
        root = Path(os.environ.get("SNP_ROOT", ".")).resolve()
        samples_tsv = root / "config" / "samples.tsv"
    with open(samples_tsv, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def populations(samples: list[dict[str, str]]) -> list[str]:
    seen: list[str] = []
    for row in samples:
        pop = row["population"]
        if pop not in seen:
            seen.append(pop)
    return seen


def by_population(samples: list[dict[str, str]]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = {pop: [] for pop in populations(samples)}
    for row in samples:
        groups[row["population"]].append(row["sample_id"])
    return groups


def two_populations(
    samples: list[dict[str, str]],
    pop_a: str | None = None,
    pop_b: str | None = None,
) -> tuple[str, str]:
    pops = populations(samples)
    if len(pops) < 2:
        raise ValueError(f"Need >= 2 populations in sample sheet, found {pops}")
    a = pop_a or pops[0]
    b = pop_b or next(p for p in pops if p != a)
    return a, b


def by_subgroup(samples: list[dict[str, str]]) -> dict[str, dict[str, list[str]]]:
    """Optional `subgroup` column -> {population: {subgroup: [sample_id]}}."""
    out: dict[str, dict[str, list[str]]] = {}
    for row in samples:
        sub = (row.get("subgroup") or "").strip()
        if sub:
            out.setdefault(row["population"], {}).setdefault(sub, []).append(row["sample_id"])
    return out


def display_name(samples: list[dict[str, str]], sample_id: str) -> str:
    for row in samples:
        if row["sample_id"] == sample_id:
            return row.get("display_name") or sample_id
    return sample_id
