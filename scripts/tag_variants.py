#!/usr/bin/env python3
"""Add Ti/Tv and EDITING_CANDIDATE INFO flags; export tidy TSV from annotated VCF."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

TI = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
EDIT = {("A", "G"), ("T", "C")}  # A-to-I candidates (sense / antisense)


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def parse_ann(info: str) -> tuple[str, str, str]:
    """Return (gene, consequence, impact) from SnpEff ANN= field if present."""
    for item in info.split(";"):
        if item.startswith("ANN="):
            first = item[4:].split(",")[0]
            bits = first.split("|")
            # Allele|Annotation|Impact|Gene_Name|...
            if len(bits) >= 4:
                return bits[3], bits[1], bits[2]
    return "", "", ""


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--in", dest="inp", required=True)
    p.add_argument("--out-vcf", required=True)
    p.add_argument("--out-tsv", required=True)
    args = p.parse_args()
    inp = Path(args.inp)
    out_vcf = Path(args.out_vcf)
    out_tsv = Path(args.out_tsv)
    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    opener = gzip.open if str(out_vcf).endswith(".gz") else open
    with open_text(inp) as hin, opener(out_vcf, "wt", encoding="utf-8") as hout, open(  # type: ignore[arg-type]
        out_tsv, "w", encoding="utf-8"
    ) as tsv:
        tsv.write("chrom\tpos\tref\talt\tgene\tconsequence\timpact\tsubclass\tediting_flag\n")
        header_done = False
        for line in hin:
            if line.startswith("##"):
                hout.write(line)
                continue
            if line.startswith("#CHROM"):
                if not header_done:
                    hout.write(
                        '##INFO=<ID=SUBCLASS,Number=1,Type=String,Description="transition or transversion">\n'
                    )
                    hout.write(
                        '##INFO=<ID=EDITING_CANDIDATE,Number=0,Type=Flag,Description="A>G or T>C RNA-editing candidate">\n'
                    )
                    header_done = True
                hout.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            ref, alt = parts[3].upper(), parts[4].upper()
            subclass = "transition" if (ref, alt) in TI else "transversion"
            editing = (ref, alt) in EDIT
            info = parts[7]
            info = f"{info};SUBCLASS={subclass}"
            if editing:
                info = f"{info};EDITING_CANDIDATE"
            parts[7] = info
            hout.write("\t".join(parts) + "\n")
            gene, cons, impact = parse_ann(info)
            tsv.write(
                f"{parts[0]}\t{parts[1]}\t{ref}\t{alt}\t{gene}\t{cons}\t{impact}\t"
                f"{subclass}\t{'yes' if editing else 'no'}\n"
            )
    print(f"tagged -> {out_vcf} and {out_tsv}")


if __name__ == "__main__":
    main()
