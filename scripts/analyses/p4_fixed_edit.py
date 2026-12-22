#!/usr/bin/env python3
"""
Phase 4 -- two more axes that do NOT require a callable FST SNP, so they fill
the gap left by FST's length bias:

(A) FIXED / PRIVATE DIFFERENCES recomputed from the callable VCF (secondary
    annotation space, consistent with everything else): a site is a fixed
    population difference when one population is near-fixed for the ALT
    (AF>=0.95) and the other near-fixed for the REF (AF<=0.05).  For each family
    we count member genes carrying >=1 such site and test it against a
    callable-site-matched permutation null.

(B) RNA-EDITING FRACTION.  variants.tsv flags RNA-editing sites genome-wide.
    Per gene, editing fraction = editing sites / annotated sites.  We compare
    each family's distribution to the transcriptome-wide background with
    Mann-Whitney U (BH-corrected).

Outputs: fixed_diff_perm.tsv, editing_fraction.tsv
"""
from __future__ import annotations
import csv
import gzip
import random
from collections import defaultdict
from pathlib import Path
import numpy as np
from groups import load_samples as _ls, two_populations as _two_pops
POP_A, POP_B = _two_pops(_ls())
from detox_common import (OUTDIR, FAMILIES, CATEGORY, VARIANTS, FST_SITES,
                          CALLABLE_VCF, load_exon2gene, load_sample_pop, bh,
                          mannwhitney)

MEM = OUTDIR / "family_membership_all.tsv"
FST = OUTDIR / "detox_gene_fst_rebuilt.tsv"
OUT_FIXED = OUTDIR / "fixed_diff_perm.tsv"
OUT_EDIT = OUTDIR / "editing_fraction.tsv"
NPERM = 10000
NSTRATA = 10
random.seed(20260901)
FIX_FIELD = 0.95
FIX_LAB = 0.05


def strata_of(assayed, fst):
    counts = sorted(int(fst[g]["n_valid_fst"]) for g in assayed)
    edges = sorted({counts[min(len(counts) * (i + 1) // NSTRATA, len(counts) - 1)]
                    for i in range(NSTRATA)})
    g2s = {}
    for g in assayed:
        c = int(fst[g]["n_valid_fst"])
        s = 0
        for i, e in enumerate(edges):
            if c <= e:
                s = i
                break
        g2s[g] = s
    pools = defaultdict(list)
    for g, s in g2s.items():
        pools[s].append(g)
    return g2s, pools


def main():
    e2g = load_exon2gene()
    sp = load_sample_pop()
    samples = list(sp.keys())
    pop = np.array([1 if sp[s] == POP_A else 0 for s in samples])  # 1 = first population in sample sheet

    g2fam = {}
    with MEM.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g2fam[r["gene_id"]] = r["family"]
    fam_assayed = defaultdict(set)
    with MEM.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["in_assayed"] == "yes":
                fam_assayed[r["family"]].add(r["gene_id"])

    fst = {}
    with FST.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            fst[r["gene_id"]] = r
    assayed = set(fst)
    g2s, pools = strata_of(assayed, fst)

    # site -> gene via secondary permutation_fst_sites
    site_gene = {}
    with FST_SITES.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gid = e2g.get(r["gene"].strip())
            if gid is None and r["gene"].startswith("LOC"):
                gid = r["gene"]
            if gid:
                site_gene[(r["chrom"], int(r["pos"]))] = gid

    # ---- (A) fixed / private differences from permutation_fst_sites ----
    # (same filtered callable site set; abs_af_diff already computed there)
    gene_diff = defaultdict(int)
    n_fixed_sites = 0
    with FST_SITES.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                afd = float(r["abs_af_diff"])
            except (TypeError, ValueError):
                continue
            if afd >= FIX_FIELD:        # effectively fixed between populations
                n_fixed_sites += 1
                gid = e2g.get(r["gene"].strip())
                if gid is None and r["gene"].startswith("LOC"):
                    gid = r["gene"]
                if gid:
                    gene_diff[gid] += 1
    print(f"[4A] callable sites (FST table); abs_af_diff>=0.95 sites="
          f"{n_fixed_sites}; genes carrying >=1 = {len(gene_diff)}")

    rows_fix = []
    for name, cat, _p, _k in FAMILIES:
        members = fam_assayed.get(name, set())
        obs = sum(1 for g in members if gene_diff.get(g, 0) > 0)
        n = len(members)
        if n < 2:
            rows_fix.append(dict(family=name, category=CATEGORY[cat],
                                 n_assayed=n, n_genes_with_diff=obs, emp_p="NA",
                                 q="NA", note="underpowered"))
            continue
        comp = defaultdict(int)
        for g in members:
            comp[g2s[g]] += 1
        null = []
        for _ in range(NPERM):
            draw = set()
            for s, k in comp.items():
                if pools[s]:
                    draw.update(random.choices(pools[s], k=k))
            null.append(sum(1 for g in draw if gene_diff.get(g, 0) > 0))
        emp_p = (1 + sum(1 for x in null if x >= obs)) / (1 + NPERM)
        rows_fix.append(dict(family=name, category=CATEGORY[cat], n_assayed=n,
                             n_genes_with_diff=obs,
                             expected_null=f"{sum(null)/len(null):.2f}",
                             emp_p=f"{emp_p:.4g}", q="NA", note=""))
    testable = [r for r in rows_fix if r["emp_p"] != "NA"]
    for r, q in zip(testable, bh([float(r["emp_p"]) for r in testable])):
        r["q"] = f"{q:.4f}"
    with OUT_FIXED.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["family", "category", "n_assayed",
                           "n_genes_with_diff", "expected_null", "emp_p", "q", "note"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows_fix)
    print(f"[4A] wrote {OUT_FIXED}")

    # ---- (B) RNA-editing fraction ----
    gene_edit = defaultdict(lambda: [0, 0])
    with open(str(VARIANTS), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gid = e2g.get(r["gene"].strip())
            if gid is None and r["gene"].startswith("LOC"):
                gid = r["gene"]
            if not gid:
                continue
            gene_edit[gid][1] += 1
            if r["editing_flag"].strip().lower() == "yes":
                gene_edit[gid][0] += 1
    frac = {g: (e / t if t else 0.0) for g, (e, t) in gene_edit.items()}
    all_genes = set(frac)
    bg_vals = [frac[g] for g in all_genes]
    print(f"[4B] genes with variant annotation = {len(all_genes)}; "
          f"median editing fraction = {sorted(bg_vals)[len(bg_vals)//2]:.4f}")

    rows_ed = []
    for name, cat, _p, _k in FAMILIES:
        fam_genes = {g for g in all_genes if g2fam.get(g) == name}
        if len(fam_genes) < 3:
            rows_ed.append(dict(family=name, category=CATEGORY[cat],
                                n_genes=len(fam_genes), median_edit="NA",
                                mean_edit="NA", median_bg="NA", p_mw="NA", q="NA",
                                note="underpowered"))
            continue
        fam_vals = [frac[g] for g in fam_genes]
        rest = [frac[g] for g in all_genes if g2fam.get(g) != name]
        _u, z, p = mannwhitney(fam_vals, rest)
        rows_ed.append(dict(family=name, category=CATEGORY[cat],
                            n_genes=len(fam_genes),
                            median_edit=f"{sorted(fam_vals)[len(fam_vals)//2]:.4f}",
                            mean_edit=f"{sum(fam_vals)/len(fam_vals):.4f}",
                            median_bg=f"{sorted(rest)[len(rest)//2]:.4f}",
                            p_mw=f"{p:.4g}" if p == p else "NA", q="NA", note=""))
    testable = [r for r in rows_ed if r["p_mw"] != "NA"]
    for r, q in zip(testable, bh([float(r["p_mw"]) for r in testable])):
        r["q"] = f"{q:.4f}"
    with OUT_EDIT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["family", "category", "n_genes",
                           "median_edit", "mean_edit", "median_bg", "p_mw", "q",
                           "note"], delimiter="\t")
        w.writeheader()
        w.writerows(rows_ed)
    print(f"[4B] wrote {OUT_EDIT}")


if __name__ == "__main__":
    main()
