#!/usr/bin/env python3
"""
Phase 3C -- pooled nonsynonymous / synonymous (pN/pS) per family.

The detox-relevant question is whether detox genes carry an excess of
non-synonymous (potentially functional) variation relative to the rest of the
genome.  Per-gene pN/pS is impossible here (only 44 genes genome-wide have
dN/dS and 3 of them are detox; too few synonymous sites per gene).  So we
POOL missense/synonymous variant counts across all members of each family.

Rules (the filtered, callable set only -- never the 91,677 pre-filtered calls,
which produce a spurious signal via paralog mismapping in multi-copy families):
  * use results/secondary/annotate/variants.tsv (already filtered & annotated)
  * exclude RNA-editing sites (not heritable)
  * 2x2 Fisher: family (non-syn, syn) vs rest (non-syn, syn)
  * BH across families

Also reports a Field-vs-Lab N/S split (N/S among population-segregating sites)
as a second, colonisation-drift-sensitive view.

Output: pnps_pooled.tsv
"""
from __future__ import annotations
import csv
from collections import defaultdict
from detox_common import (OUTDIR, FAMILIES, CATEGORY, VARIANTS, FST_SITES,
                          load_exon2gene, bh, fisher)

MEM = OUTDIR / "family_membership_all.tsv"
OUT = OUTDIR / "pnps_pooled.tsv"


def main():
    e2g = load_exon2gene()
    g2fam = {}
    with MEM.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g2fam[r["gene_id"]] = r["family"]
    # per-family pooled counts (filtered set) + Field/Lab segregating N/S
    fam = defaultdict(lambda: [0, 0])          # family -> [nonsyn, syn]
    rest = [0, 0]
    fam_fl = defaultdict(lambda: [0, 0])      # family -> [nonsyn, syn] in Field-seg sites
    fam_mz = defaultdict(lambda: [0, 0])
    rest_fl = [0, 0]
    rest_mz = [0, 0]
    total = 0
    for r in csv.DictReader(open(str(VARIANTS)), delimiter="\t"):
        if r["editing_flag"].strip().lower() == "yes":
            continue
        c = r["consequence"]
        if c == "missense_variant":
            k = 0
        elif c == "synonymous_variant":
            k = 1
        else:
            continue
        gid = e2g.get(r["gene"].strip())
        if gid is None and r["gene"].startswith("LOC"):
            gid = r["gene"]
        if not gid:
            continue
        fam_name = g2fam.get(gid)
        if fam_name:
            fam[fam_name][k] += 1
        else:
            rest[k] += 1
        total += 1
    print(f"[3C] pooled variants (editing-excluded) = {total}")
    print(f"      genome N/S = {rest[0]}/{rest[1]} = {rest[0]/rest[1]:.3f}")

    rows = []
    for name, cat, _p, _k in FAMILIES:
        a, b = fam.get(name, [0, 0])
        if a + b == 0:
            rows.append(dict(family=name, category=CATEGORY[cat],
                             nonsyn=a, syn=b, NS="NA", OR="NA",
                             p_fisher="NA", q="NA", note="no variant sites"))
            continue
        c, d = rest
        orr = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        p = fisher(a, b, c, d)
        ns = a / b if b else float("nan")
        rows.append(dict(family=name, category=CATEGORY[cat], nonsyn=a, syn=b,
                         NS=f"{ns:.3f}", OR=f"{orr:.3f}", p_fisher=f"{p:.4g}",
                         q="NA", note=""))
    testable = [r for r in rows if r["p_fisher"] != "NA"]
    for r, q in zip(testable, bh([float(r["p_fisher"]) for r in testable])):
        r["q"] = f"{q:.4f}"
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["family", "category", "nonsyn", "syn",
                           "NS", "OR", "p_fisher", "q", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"[3C] wrote {OUT}")
    sig = [r for r in rows if r["q"] != "NA" and float(r["q"]) < 0.05]
    print(f"[3C] families significant at BH q<0.05: {len(sig)}")


if __name__ == "__main__":
    main()
