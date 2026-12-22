#!/usr/bin/env python3
"""Aggregate MultiQC / popgen / host / dualgenome summaries into a Markdown report."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def read_json(path: Path):
    if path.is_file():
        return json.loads(path.read_text(encoding="utf-8"))
    return None


def count_rows(path: Path) -> int:
    if not path.is_file() or path.stat().st_size == 0:
        return 0
    with path.open(encoding="utf-8") as handle:
        return max(0, sum(1 for _ in handle) - 1)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--genome", default="primary")
    p.add_argument("--host-summary", default="")
    p.add_argument("--popgen-summary", default="")
    p.add_argument("--core-summary", default="")
    p.add_argument("--versions", default="")
    p.add_argument("--antigen-loci", default="")
    p.add_argument("--antigen-snps", default="")
    p.add_argument("--gene-variability", default="")
    p.add_argument("--batch-summary", default="")
    p.add_argument("--permutation-summary", default="")
    p.add_argument("--epitope-summary", default="")
    args = p.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    md = outdir / "report.md"

    host = read_json(Path(args.host_summary)) if args.host_summary else None
    pop = read_json(Path(args.popgen_summary)) if args.popgen_summary else None
    core = read_json(Path(args.core_summary)) if args.core_summary else None
    vers = read_json(Path(args.versions)) if args.versions else None
    batch = read_json(Path(args.batch_summary)) if args.batch_summary else None
    perm = read_json(Path(args.permutation_summary)) if args.permutation_summary else None

    lines = [
        f"# SNPs report — {args.genome}",
        "",
        "## Library / design",
        "",
        "- totalRNA_stranded, fr_firststrand (reverse), non-polyA, paired-end",
        "- Host depletion applied to **all** populations",
        "- GATK RNA-seq joint calling; no BAM reuse; no genotype residualization",
        "- Framed as **expressed-variant differentiation** (RNA-Seq-Pop style)",
        "- Vaccine antigens mapped by sequence identity; epitopes via BepiPred/DiscoTope",
        "- See `docs/publication/` for Methods, limitations, and output manifest",
        "",
    ]
    if core:
        lines += ["## Core QC", "", "```json", json.dumps(core, indent=2), "```", ""]
    if host:
        lines += ["## Host depletion", "", "```json", json.dumps(host, indent=2), "```", ""]
    if batch:
        lines += [
            "## Batch confounding",
            "",
            "```json",
            json.dumps(batch, indent=2),
            "```",
            "",
            "- Prefer balanced-batch-restricted contrasts alongside full-cohort analyses.",
            "- `subline` values are metadata aliases only; populations are the distinct `population` values.",
            "",
        ]
    if pop:
        lines += [
            "## Population genetics",
            "",
            "```json",
            json.dumps(pop, indent=2),
            "```",
            "",
            "### Caveats",
            "",
        ]
        for c in pop.get("caveats", []):
            lines.append(f"- {c}")
        lines.append("")
    if perm:
        lines += [
            "## Permutation FST",
            "",
            "```json",
            json.dumps(perm, indent=2),
            "```",
            "",
        ]
    if args.antigen_loci:
        lines += [
            "## Vaccine antigens",
            "",
            f"- Mapped antigen loci: {count_rows(Path(args.antigen_loci))}",
            f"- Antigen SNPs with population metrics: {count_rows(Path(args.antigen_snps)) if args.antigen_snps else 0}",
            f"- Epitope ns enrichment rows: {count_rows(Path(args.epitope_summary)) if args.epitope_summary else 0}",
            "- Ambiguous or unmapped antigen sequences are retained in `antigen_mapping_review.tsv`",
            "",
        ]
    if args.gene_variability:
        classifications = {}
        path = Path(args.gene_variability)
        if path.is_file() and path.stat().st_size:
            with path.open(encoding="utf-8") as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    classifications[row["classification"]] = classifications.get(row["classification"], 0) + 1
        lines += [
            "## Gene variability",
            "",
            "```json",
            json.dumps(classifications, indent=2),
            "```",
            "",
            "- Genes below callability/mappability thresholds are never called invariant.",
            "",
        ]
    if vers:
        lines += ["## Tool versions", "", "```json", json.dumps(vers, indent=2), "```", ""]

    md.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {md}")


if __name__ == "__main__":
    main()
