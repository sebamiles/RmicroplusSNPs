#!/usr/bin/env python3
"""Score samples by affinity to secondary-genome alleles at inter-assembly SNP sites."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def load_mummer_snps(path: Path) -> dict[tuple[str, int], str]:
    """Parse show-snps -ClrT output: {(primary_chrom, primary_pos): alt_allele_on_secondary}.

    NUCmer is run with secondary as reference and primary as query so the suffix
    tree fits in RAM. Primary coordinates therefore come from the query columns.
    """
    out: dict[tuple[str, int], str] = {}
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.strip() or line.startswith("[") or line.startswith("=") or "NUCMER" in line:
                continue
            parts = line.split()
            # show-snps -ClrT columns:
            # P1, reference SUB, query SUB, P2, BUFF, DIST, LEN R, LEN Q,
            # FRM, reference TAG, query TAG. `-T` makes this tab-delimited.
            if len(parts) < 11:
                continue
            try:
                pos = int(parts[3])
            except ValueError:
                continue
            ref_allele, primary_allele = parts[1], parts[2]
            chrom = parts[-1]
            if (
                len(ref_allele) == 1
                and len(primary_allele) == 1
                and ref_allele != "."
                and primary_allele != "."
                and ref_allele != primary_allele
            ):
                out[(chrom, pos)] = ref_allele.upper()
    return out


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--mummer-snps", required=True)
    p.add_argument("--vcf", required=True, help="Primary-genome HC VCF")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    inter = load_mummer_snps(Path(args.mummer_snps))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    scores: dict[str, list[int]] = {}
    with open_text(Path(args.vcf)) as handle:
        cols = []
        for line in handle:
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")[9:]
                scores = {c: [0, 0] for c in cols}  # match, total
                continue
            if line.startswith("#") or not cols:
                continue
            parts = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = parts[0], int(parts[1]), parts[3].upper(), parts[4].upper()
            key = (chrom, pos)
            if key not in inter:
                continue
            sec_allele = inter[key]
            for i, sid in enumerate(cols):
                gt = parts[9 + i].split(":")[0].replace("|", "/")
                if gt in ("./.", ".", ""):
                    continue
                alleles = set()
                for a in gt.split("/"):
                    if a == "0":
                        alleles.add(ref)
                    elif a == "1":
                        alleles.add(alt)
                scores[sid][1] += 1
                if sec_allele in alleles:
                    scores[sid][0] += 1

    with open(out, "w", encoding="utf-8") as handle:
        handle.write("sample_id\tn_sites\tn_secondary_like\taffinity\n")
        for sid, (m, t) in scores.items():
            aff = (m / t) if t else 0.0
            handle.write(f"{sid}\t{t}\t{m}\t{aff:.6f}\n")
    print(f"wrote {out} ({len(inter)} inter-assembly SNPs indexed)")


if __name__ == "__main__":
    main()
