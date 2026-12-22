#!/usr/bin/env python3
"""STRING protein-interaction network for a user-supplied gene list.

Usage:
  python3 A13_string_network.py --genes genes.tsv [--taxid 74575] [--out results/analyses/string_network]

genes.tsv columns: gene_id, description (description used as STRING query
name; protein names work better than LOC ids). Optionally add reciprocal
BLAST confirmation in your own workflow — STRING mapping by name is a
heuristic and must be verified per gene.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd
import requests


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True, help="TSV with gene_id and description/name columns")
    ap.add_argument("--taxid", type=int, default=74575, help="STRING taxid to restrict to (default: Ixodes scapularis 74575)")
    ap.add_argument("--out", default="results/analyses/string_network")
    args = ap.parse_args()

    genes = pd.read_csv(args.genes, sep="\t")
    name_col = "description" if "description" in genes.columns else genes.columns[1]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for _, r in genes.iterrows():
        query = str(r[name_col])
        resp = requests.get(
            "https://version-12-0.string-db.org/api/json/mapping",
            params={"identifiers": query, "species": args.taxid}, timeout=60,
        )
        resp.raise_for_status()
        mapping = resp.json()
        rows.append({"gene_id": r[genes.columns[0]], "query": query,
                     "string_id": mapping[0]["stringId"] if mapping else "",
                     "preferred_name": mapping[0]["preferredName"] if mapping else ""})
    hits = pd.DataFrame(rows)
    hits.to_csv(out / "string_mapping.tsv", sep="\t", index=False)

    ids = hits.loc[hits.string_id != "", "string_id"].tolist()
    if len(ids) >= 2:
        resp = requests.get(
            "https://version-12-0.string-db.org/api/json/network",
            params={"identifiers": "%0d".join(ids), "species": args.taxid,
                    "required_score": 400}, timeout=120,
        )
        resp.raise_for_status()
        pd.DataFrame(resp.json()).to_csv(out / "string_network.tsv", sep="\t", index=False)
    print(f"Wrote {out}/string_mapping.tsv" + (" and string_network.tsv" if len(ids) >= 2 else " (network skipped: <2 mapped)"))


if __name__ == "__main__":
    main()
