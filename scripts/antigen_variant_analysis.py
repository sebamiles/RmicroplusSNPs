#!/usr/bin/env python3
"""Create an antigen-focused per-SNP population comparison table."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def antigen_variant_rows(
    antigens: list[dict[str, str]],
    variants: list[dict[str, str]],
    frequencies: dict[str, dict[str, str]],
    fst: dict[str, str],
) -> list[dict[str, str]]:
    rows = []
    for antigen in antigens:
        gene_ids = {antigen.get("gene_id", ""), antigen.get("gene_name", "")}
        for variant in variants:
            if variant.get("gene", "") not in gene_ids:
                continue
            key = ":".join(variant[field] for field in ("chrom", "pos", "ref", "alt"))
            rows.append(
                {
                    "antigen_id": antigen["query_id"],
                    "antigen_gene_id": antigen.get("gene_id", ""),
                    "antigen_gene_name": antigen.get("gene_name", ""),
                    **variant,
                    **{k: v for k, v in frequencies.get(key, {}).items() if k.startswith("p_")},
                    "weir_cockerham_fst": fst.get(f"{variant['chrom']}:{variant['pos']}", ""),
                }
            )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--antigens", required=True)
    parser.add_argument("--variants", required=True)
    parser.add_argument("--frequencies", required=True)
    parser.add_argument("--fst", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    frequencies = {row["site"]: row for row in read_tsv(Path(args.frequencies))}
    fst = {
        f"{row['CHROM']}:{row['POS']}": row.get("WEIR_AND_COCKERHAM_FST", "")
        for row in read_tsv(Path(args.fst))
    }
    rows = antigen_variant_rows(
        read_tsv(Path(args.antigens)),
        read_tsv(Path(args.variants)),
        frequencies,
        fst,
    )
    output = Path(args.out)
    output.parent.mkdir(parents=True, exist_ok=True)
    p_cols = sorted({k for row in frequencies.values() for k in row if k.startswith("p_")})
    fields = [
        "antigen_id", "antigen_gene_id", "antigen_gene_name", "chrom", "pos",
        "ref", "alt", "gene", "consequence", "impact", "subclass", "editing_flag",
        *p_cols, "weir_cockerham_fst",
    ]
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
