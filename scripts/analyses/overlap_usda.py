#!/usr/bin/env python3
"""Overlap of BIME FST-outlier genes (>=1 significant site) with the USDA assembly.

Matching key: NCBI GeneID (Dbxref=GeneID:...) parsed from each assembly's
annotation.gff -- stable across the two R. microplus builds.
"""
import csv, re
from pathlib import Path
from collections import defaultdict
from detox_common import ROOT, OUTDIR

SEC_GFF = ROOT / "resources/genomes/secondary/annotation.gff"
PRI_GFF = ROOT / "resources/genomes/primary/annotation.gff"
REBUILT = OUTDIR / "detox_gene_fst_rebuilt.tsv"

def parse_gff(path):
    loc2geneid = {}
    geneids = set()
    n_gene = 0
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            n_gene += 1
            a = f[8]
            m = re.search(r"ID=gene-(LOC\w+)", a)
            g = re.search(r"GeneID:(\d+)", a)
            if m and g:
                loc2geneid[m.group(1)] = g.group(1)
                geneids.add(g.group(1))
    return loc2geneid, geneids, n_gene

sec_loc2gid, sec_gids, sec_ngene = parse_gff(SEC_GFF)
pri_loc2gid, pri_gids, pri_ngene = parse_gff(PRI_GFF)

print(f"[BIME/secondary] gene lines={sec_ngene}, genes w/ GeneID={len(sec_gids)}")
print(f"[USDA/primary ] gene lines={pri_ngene}, genes w/ GeneID={len(pri_gids)}")
print(f"[overall] BIME genes also present in USDA (by GeneID): "
      f"{len(sec_gids & pri_gids)} / {len(sec_gids)} "
      f"({100*len(sec_gids & pri_gids)/max(len(sec_gids),1):.1f}%)")

# FST outliers (478)
outliers = []
with REBUILT.open() as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["is_significant"].strip().lower() in ("yes", "true", "1"):
            outliers.append(r["gene_id"])
print(f"\n[FST outliers] n={len(outliers)}")

rows = []
n_shared = n_nogeneid = 0
for loc in outliers:
    gid = sec_loc2gid.get(loc)
    if gid is None:
        n_nogeneid += 1
        rows.append((loc, "", "BIME-only (no GeneID in BIME gff)"))
        continue
    if gid in pri_gids:
        n_shared += 1
        # find the USDA LOC for this GeneID
        usda_loc = next((l for l, g in pri_loc2gid.items() if g == gid), "")
        rows.append((loc, gid, f"shared ({usda_loc})"))
    else:
        rows.append((loc, gid, "BIME-only"))

print(f"[outliers in USDA] shared with USDA: {n_shared}")
print(f"[outliers BIME-only] {len(outliers)-n_shared} "
      f"(of which {n_nogeneid} lacked a GeneID)")
print(f"[fraction of outliers shared] {100*n_shared/len(outliers):.1f}%")

OUT = OUTDIR / "outlier_genes_usda_overlap.tsv"
with OUT.open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["bime_loc", "ncbi_geneid", "status_usda"])
    w.writerows(rows)
print(f"[wrote] {OUT}")
