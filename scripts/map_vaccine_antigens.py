#!/usr/bin/env python3
"""Map supplied vaccine-antigen transcripts to a reference genome."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def parse_fasta(path: Path) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    identifier = description = ""
    sequence: list[str] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier:
                records.append((identifier, description, "".join(sequence).upper()))
            fields = line[1:].split(maxsplit=1)
            identifier = fields[0]
            description = fields[1] if len(fields) == 2 else ""
            sequence = []
        else:
            sequence.append(line)
    if identifier:
        records.append((identifier, description, "".join(sequence).upper()))
    return records


def parse_paf(path: Path) -> list[dict[str, object]]:
    hits: list[dict[str, object]] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split("\t")
        if len(parts) < 12:
            continue
        query_length = int(parts[1])
        query_start, query_end = int(parts[2]), int(parts[3])
        matches, aligned_bases = int(parts[9]), int(parts[10])
        if aligned_bases == 0:
            continue
        tags = {tag.split(":", 2)[0]: tag.split(":", 2)[-1] for tag in parts[12:] if tag.count(":") >= 2}
        score = int(tags.get("AS", matches))
        hits.append(
            {
                "query_id": parts[0],
                "target": parts[5],
                "start": int(parts[7]) + 1,
                "end": int(parts[8]),
                "strand": parts[4],
                "identity": matches / aligned_bases,
                "query_coverage": (query_end - query_start) / query_length,
                "score": score,
            }
        )
    return hits


def select_unique_hits(
    hits: list[dict[str, object]],
    min_identity: float,
    min_coverage: float,
    score_margin: float,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    by_query: dict[str, list[dict[str, object]]] = defaultdict(list)
    rejected: list[dict[str, object]] = []
    for hit in hits:
        if float(hit["identity"]) < min_identity or float(hit["query_coverage"]) < min_coverage:
            rejected.append({**hit, "reason": "below_threshold"})
        else:
            by_query[str(hit["query_id"])].append(hit)

    selected: list[dict[str, object]] = []
    for query_id, candidates in by_query.items():
        candidates.sort(key=lambda row: int(row["score"]), reverse=True)
        best = candidates[0]
        if len(candidates) > 1 and int(candidates[1]["score"]) >= int(best["score"]) * (1 - score_margin):
            rejected.extend({**row, "reason": "ambiguous"} for row in candidates)
            continue
        selected.append(best)
        rejected.extend({**row, "reason": "lower_scoring"} for row in candidates[1:])
    return selected, rejected


def load_genes(gff: Path) -> list[dict[str, object]]:
    genes: list[dict[str, object]] = []
    for line in gff.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 9 or fields[2] not in {"gene", "mRNA", "transcript"}:
            continue
        attributes = {}
        for item in fields[8].split(";"):
            if "=" in item:
                key, value = item.split("=", 1)
                attributes[key] = value
        gene_id = attributes.get("gene", attributes.get("Parent", attributes.get("ID", "")))
        if gene_id:
            genes.append(
                {
                    "target": fields[0],
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "gene_id": gene_id,
                    "gene_name": attributes.get("Name", ""),
                }
            )
    return genes


def annotate_gene(hit: dict[str, object], genes: list[dict[str, object]]) -> dict[str, object]:
    overlaps = [
        gene
        for gene in genes
        if gene["target"] == hit["target"] and int(gene["start"]) <= int(hit["end"]) and int(gene["end"]) >= int(hit["start"])
    ]
    if not overlaps:
        return {**hit, "gene_id": "", "gene_name": ""}
    overlaps.sort(key=lambda gene: min(int(hit["end"]), int(gene["end"])) - max(int(hit["start"]), int(gene["start"])), reverse=True)
    return {**hit, "gene_id": overlaps[0]["gene_id"], "gene_name": overlaps[0]["gene_name"]}


def write_rows(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--paf", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--out-selected", required=True)
    parser.add_argument("--out-review", required=True)
    parser.add_argument("--min-identity", type=float, default=0.95)
    parser.add_argument("--min-coverage", type=float, default=0.80)
    parser.add_argument("--score-margin", type=float, default=0.05)
    args = parser.parse_args()

    expected = {record[0] for record in parse_fasta(Path(args.fasta))}
    hits = parse_paf(Path(args.paf))
    selected, rejected = select_unique_hits(hits, args.min_identity, args.min_coverage, args.score_margin)
    observed = {str(hit["query_id"]) for hit in hits}
    rejected.extend({"query_id": query_id, "reason": "unmapped"} for query_id in sorted(expected - observed))
    genes = load_genes(Path(args.gff))
    selected = [annotate_gene(hit, genes) for hit in selected]
    fields = ["query_id", "target", "start", "end", "strand", "identity", "query_coverage", "score", "gene_id", "gene_name", "reason"]
    write_rows(Path(args.out_selected), selected, fields)
    write_rows(Path(args.out_review), rejected, fields)


if __name__ == "__main__":
    main()
