#!/usr/bin/env python3
"""
Phase 3A -- family enrichment among FST outliers, with a CALLABLE-SITE-MATCHED
permutation null.

Why matched: assayed genes have median span 37 kb vs 15 kb genome-wide, so a
naive random draw over-represents long genes and makes every large family look
enriched.  We stratify assayed genes into deciles by number of callable sites
and, for each family, draw the same per-stratum gene counts as its real
assayed membership.  This equates the two sets on callability by construction.

Output: enrichment_matched_perm.tsv
"""
from __future__ import annotations
import csv
import random
from pathlib import Path
from collections import defaultdict
from detox_common import OUTDIR, FAMILIES, CATEGORY, bh

MEM = OUTDIR / "family_membership_all.tsv"
FST = OUTDIR / "detox_gene_fst_rebuilt.tsv"
OUT = OUTDIR / "enrichment_matched_perm.tsv"
NPERM = 10000
NSTRATA = 10
random.seed(20260901)


def main():
    # family -> assayed members + outlier members
    fam_assayed = defaultdict(set)
    fam_all = defaultdict(set)
    with MEM.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            fam_all[r["family"]].add(r["gene_id"])
            if r["in_assayed"] == "yes":
                fam_assayed[r["family"]].add(r["gene_id"])

    fst = {}
    with FST.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            fst[r["gene_id"]] = r
    assayed = set(fst)
    sig = {g for g in assayed if fst[g]["is_significant"] == "yes"}
    print(f"[3A] assayed={len(assayed)} outliers={len(sig)}")

    # strata by callable-site count (deciles over assayed genes)
    counts = sorted(int(fst[g]["n_valid_fst"]) for g in assayed)
    edges = [counts[min(len(counts) * (i + 1) // NSTRATA, len(counts) - 1)]
             for i in range(NSTRATA)]
    edges = sorted(set(edges))
    strata = defaultdict(list)  # stratum idx -> genes
    g2stratum = {}
    for g in assayed:
        c = int(fst[g]["n_valid_fst"])
        s = 0
        for i, e in enumerate(edges):
            if c <= e:
                s = i
                break
        g2stratum[g] = s
        strata[s].append(g)
    print(f"[3A] strata edges (callable sites) = {edges}")

    rows = []
    for name, cat, _p, _k in FAMILIES:
        members = fam_assayed.get(name, set())
        obs = len(members & sig)
        n = len(members)
        if n < 2:
            rows.append(dict(family=name, category=CATEGORY[cat], n_assayed=n,
                             n_outliers=obs, pct_outliers="NA",
                             null_mean="NA", emp_p="NA", q="NA",
                             note="underpowered (n_assayed<2)"))
            continue
        # stratum composition of the real family
        comp = defaultdict(int)
        for g in members:
            comp[g2stratum[g]] += 1
        # permutation null
        null = []
        for _ in range(NPERM):
            draw = set()
            for s, k in comp.items():
                pool = strata[s]
                if not pool:
                    continue
                draw.update(random.choices(pool, k=k))
            null.append(len(draw & sig))
        emp_p = (1 + sum(1 for x in null if x >= obs)) / (1 + NPERM)
        null_mean = sum(null) / len(null)
        pct = 100 * obs / n
        rows.append(dict(family=name, category=CATEGORY[cat], n_assayed=n,
                         n_outliers=obs, pct_outliers=f"{pct:.1f}",
                         null_mean=f"{null_mean:.2f}", emp_p=f"{emp_p:.4g}",
                         q="NA", note=""))
    # BH over the testable families
    testable = [r for r in rows if r["emp_p"] != "NA"]
    for r, q in zip(testable, bh([float(r["emp_p"]) for r in testable])):
        r["q"] = f"{q:.4f}"

    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["family", "category", "n_assayed",
                           "n_outliers", "pct_outliers", "null_mean", "emp_p",
                           "q", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"[3A] wrote {OUT}")
    sig_fams = [r for r in rows if r["q"] != "NA" and float(r["q"]) < 0.05]
    print(f"[3A] families significant at BH q<0.05: {len(sig_fams)}")
    for r in sig_fams:
        print(f"      {r['family']:38s} n={r['n_assayed']:3d} "
              f"out={r['n_outliers']} p={r['emp_p']} q={r['q']}")


if __name__ == "__main__":
    main()
