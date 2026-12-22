#!/usr/bin/env python3
"""Summarise primary vs secondary assembly differences and mapping affinity."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def fasta_stats(path: Path) -> dict:
    n_seq = total = 0
    lengths = []
    length = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if length:
                    lengths.append(length)
                    total += length
                n_seq += 1
                length = 0
            else:
                length += len(line.strip())
        if length:
            lengths.append(length)
            total += length
    lengths.sort(reverse=True)
    n50 = 0
    acc = 0
    for L in lengths:
        acc += L
        if acc >= total / 2:
            n50 = L
            break
    return {
        "n_contigs": n_seq,
        "total_bp": total,
        "n50": n50,
        "max_contig": lengths[0] if lengths else 0,
    }


def count_mummer_snps(path: Path) -> int:
    n = 0
    if not path.is_file():
        return 0
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip() or line.startswith("[") or line.startswith("=") or "NUCMER" in line:
            continue
        parts = line.split()
        if len(parts) >= 11:
            try:
                int(parts[0])
            except ValueError:
                continue
            n += 1
    return n


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--primary-fasta", required=True)
    parser.add_argument("--secondary-fasta", required=True)
    parser.add_argument("--mummer-snps", required=True)
    parser.add_argument("--affinity", required=True)
    parser.add_argument("--primary-core-qc", required=True)
    parser.add_argument("--secondary-core-qc", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-json", required=True)
    args = parser.parse_args()

    primary = fasta_stats(Path(args.primary_fasta))
    secondary = fasta_stats(Path(args.secondary_fasta))
    n_snps = count_mummer_snps(Path(args.mummer_snps))
    primary_qc = json.loads(Path(args.primary_core_qc).read_text(encoding="utf-8"))
    secondary_qc = json.loads(Path(args.secondary_core_qc).read_text(encoding="utf-8"))

    with open(args.samples, encoding="utf-8") as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))
    pops = {r["sample_id"]: r["population"] for r in samples}

    affinity = {}
    if Path(args.affinity).is_file():
        with open(args.affinity, encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                affinity[row["sample_id"]] = float(row.get("affinity", 0) or 0)

    rows = []
    for sid, pop in pops.items():
        p_map = primary_qc.get("per_sample_unique_map_pct", {}).get(sid)
        s_map = secondary_qc.get("per_sample_unique_map_pct", {}).get(sid)
        better = "tie"
        if p_map is not None and s_map is not None:
            better = "primary" if p_map >= s_map else "secondary"
        rows.append(
            {
                "sample_id": sid,
                "population": pop,
                "primary_unique_map_pct": p_map if p_map is not None else "",
                "secondary_unique_map_pct": s_map if s_map is not None else "",
                "secondary_allele_affinity": affinity.get(sid, ""),
                "higher_mapping_genome": better,
            }
        )

    out_tsv = Path(args.out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with out_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "sample_id", "population", "primary_unique_map_pct",
                "secondary_unique_map_pct", "secondary_allele_affinity",
                "higher_mapping_genome",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    prefer_primary = sum(1 for r in rows if r["higher_mapping_genome"] == "primary")
    prefer_secondary = sum(1 for r in rows if r["higher_mapping_genome"] == "secondary")
    summary = {
        "primary_assembly": primary,
        "secondary_assembly": secondary,
        "size_ratio_primary_over_secondary": (
            primary["total_bp"] / secondary["total_bp"] if secondary["total_bp"] else None
        ),
        "inter_assembly_snp_sites": n_snps,
        "n_samples_prefer_primary_mapping": prefer_primary,
        "n_samples_prefer_secondary_mapping": prefer_secondary,
        "recommended_primary_for_figures": (
            "primary" if prefer_primary >= prefer_secondary else "secondary"
        ),
        "note": (
            "Dual-genome affinity is a QC heuristic under reference-mapping bias, "
            "not an ancestry estimate. Report both assemblies; emphasise the "
            "better-fitting assembly for main figures."
        ),
    }
    Path(args.out_json).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
