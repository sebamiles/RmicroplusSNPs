#!/usr/bin/env python3
"""Aggregate REDItools-style or provisional editing tables into a site BED.

Supports either a REDItools tabular output (chrom, position, ...) or the
pipeline variants.tsv editing_flag column. Emits a BED of sites to exclude
from population-genetic VCFs when DNA is unavailable.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def from_variants_tsv(path: Path) -> list[tuple[str, int, str, str]]:
    rows = []
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("editing_flag") == "yes":
                rows.append((row["chrom"], int(row["pos"]), row["ref"], row["alt"]))
    return rows


def from_reditools(path: Path, min_cov: int, min_qual: float) -> list[tuple[str, int, str, str]]:
    """Parse REDItools2 table (Region, Position, Reference, Strand, Coverage, MeanQ, BaseCount, AllSubs, ...)."""
    rows = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        header = None
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                # Detect header vs data
                if parts[0].lower() in {"region", "chromosome", "chrom", "contig"}:
                    header = [p.lower() for p in parts]
                    continue
                header = []
            if header:
                rec = dict(zip(header, parts))
                chrom = rec.get("region") or rec.get("chromosome") or rec.get("chrom") or parts[0]
                pos = int(rec.get("position") or rec.get("pos") or parts[1])
                ref = (rec.get("reference") or parts[2]).upper()
                cov = int(float(rec.get("coverage", rec.get("cov", parts[4] if len(parts) > 4 else 0)) or 0))
                qual = float(rec.get("meanq", rec.get("quality", parts[5] if len(parts) > 5 else 0)) or 0)
                subs = (rec.get("allsubs") or rec.get("substitution") or "").upper()
            else:
                chrom, pos, ref = parts[0], int(parts[1]), parts[2].upper()
                cov = int(float(parts[4])) if len(parts) > 4 else 0
                qual = float(parts[5]) if len(parts) > 5 else 0.0
                subs = parts[7].upper() if len(parts) > 7 else ""
            if cov < min_cov or qual < min_qual:
                continue
            # Prefer A>G / T>C editing substitutions
            if "AG" in subs.replace(">", "") or "TC" in subs.replace(">", "") or "A>G" in subs or "T>C" in subs:
                alt = "G" if ref == "A" else ("C" if ref == "T" else "N")
                if alt != "N":
                    rows.append((chrom, pos, ref, alt))
            elif ref == "A":
                rows.append((chrom, pos, ref, "G"))
            elif ref == "T":
                rows.append((chrom, pos, ref, "C"))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--variants-tsv", default="")
    parser.add_argument("--reditools", nargs="*", default=[])
    parser.add_argument("--out-bed", required=True)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-summary", required=True)
    parser.add_argument("--min-coverage", type=int, default=10)
    parser.add_argument("--min-quality", type=float, default=25)
    args = parser.parse_args()

    sites: dict[tuple[str, int], tuple[str, str, str]] = {}
    source = "none"
    if args.reditools:
        source = "reditools"
        for path in args.reditools:
            for chrom, pos, ref, alt in from_reditools(Path(path), args.min_coverage, args.min_quality):
                sites[(chrom, pos)] = (ref, alt, "reditools")
    if args.variants_tsv and Path(args.variants_tsv).is_file():
        if not sites:
            source = "variants_tsv_provisional"
        for chrom, pos, ref, alt in from_variants_tsv(Path(args.variants_tsv)):
            sites.setdefault((chrom, pos), (ref, alt, "provisional_AG_TC"))

    out_bed = Path(args.out_bed)
    out_tsv = Path(args.out_tsv)
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with out_bed.open("w", encoding="utf-8") as bed, out_tsv.open("w", encoding="utf-8", newline="") as tsv:
        writer = csv.DictWriter(
            tsv,
            fieldnames=["chrom", "pos", "ref", "alt", "source"],
            delimiter="\t",
        )
        writer.writeheader()
        for (chrom, pos), (ref, alt, src) in sorted(sites.items()):
            bed.write(f"{chrom}\t{pos - 1}\t{pos}\n")
            writer.writerow({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "source": src})

    summary = {
        "n_editing_sites": len(sites),
        "source": source,
        "note": (
            "Without matched DNA, editing vs genomic SNP ambiguity remains. "
            "These sites are excluded from popgen VCFs when editing.exclude_from_popgen=true."
        ),
    }
    Path(args.out_summary).write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
