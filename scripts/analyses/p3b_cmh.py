#!/usr/bin/env python3
"""
Phase 3B -- does family X show Field-vs-Lab differentiation across its sites?
Cochran-Mantel-Haenszel (CMH) on 2x2 (Field alt / Field ref / Lab alt / Lab ref)
stratified by site, compared against the genome-wide background with a
POPULATION-LABEL PERMUTATION NULL.

Critical: the null permutes the Field/Lab label assignment across the 30
samples and, within each permutation, recomputes BOTH the family statistic and
the genome-wide statistic, recording the difference.  This standardises the
family against the background in the same permutation, which is what controls
for callability/length/expression simultaneously.  A raw (non-standardised)
null would be far too narrow (permuted labels destroy real structure) and the
test would be anti-conservative.

Output: cmh_label_perm.tsv
"""
from __future__ import annotations
import csv
import gzip
import random
from pathlib import Path
from collections import defaultdict
import numpy as np
from groups import load_samples as _ls, two_populations as _two_pops
POP_A, POP_B = _two_pops(_ls())
from detox_common import (OUTDIR, FAMILIES, CATEGORY,
                          load_exon2gene, load_sample_pop, bh,
                          CALLABLE_VCF, FST_SITES)

MEM = OUTDIR / "family_membership_all.tsv"
OUT = OUTDIR / "cmh_label_perm.tsv"
NPERM = 1000
random.seed(20260901)


def cmh_stats(alt, called, mask):
    """CMH statistic over sites for a given Field-sample mask (bool array len 30)."""
    sel_f = mask & called          # (nsites, 30) bool
    sel_l = (~mask) & called
    fa = (alt * sel_f).sum(axis=1)
    fcall = sel_f.sum(axis=1)
    fra = 2 * fcall - fa
    la = (alt * sel_l).sum(axis=1)
    lcall = sel_l.sum(axis=1)
    lra = 2 * lcall - la
    a, b, c, d = fa, fra, la, lra
    n = a + b + c + d
    r1, r2 = a + c, b + d
    c1, c2 = a + b, c + d
    with np.errstate(divide="ignore", invalid="ignore"):
        E = np.where(n > 0, r1 * c1 / n, 0.0)
        var = np.where((n > 1) & (n > 0), r1 * r2 * c1 * c2 / (n * n * (n - 1)), 0.0)
    ok = (n > 1) & (var > 0)
    if ok.sum() == 0:
        return 0.0
    s = (a - E)[ok].sum()
    v = var[ok].sum()
    if v <= 0:
        return 0.0
    return float(s * s / v)


def main():
    sp = load_sample_pop()
    samples = list(sp.keys())
    pop = np.array([1 if sp[s] == POP_A else 0 for s in samples])  # 1 = first population in sample sheet
    # read callable VCF -> per-site alt counts, called mask, and chrom:pos
    alt_rows = []
    called_rows = []
    vcf_chrom_pos = []
    with gzip.open(str(CALLABLE_VCF), "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            gt = f[9:]
            alt_rows.append(np.array([g.count("1") + g.count("2") for g in gt],
                                     dtype=np.int64))
            called_rows.append(np.array([0 if ("." in g) else 1 for g in gt],
                                        dtype=np.int64))
            vcf_chrom_pos.append((f[0], int(f[1])))
    alt = np.array(alt_rows)          # (nsites, 30)
    called = np.array(called_rows)     # (nsites, 30)
    print(f"[3B] VCF sites={alt.shape[0]} samples={alt.shape[1]}")
    # site -> gene via permutation_fst_sites
    e2g = load_exon2gene()
    site_gene = {}
    with FST_SITES.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            gid = e2g.get(r["gene"].strip())
            if gid is None and r["gene"].startswith("LOC"):
                gid = r["gene"]
            if gid:
                site_gene[(r["chrom"], int(r["pos"]))] = gid
    # gene -> family
    g2fam = {}
    with MEM.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g2fam[r["gene_id"]] = r["family"]
    fam_per_site = np.array([g2fam.get(site_gene.get(cp, ""), "") for cp in vcf_chrom_pos],
                            dtype=object)
    print(f"[3B] sites with family assignment = {(fam_per_site != '').sum()}")

    mask0 = pop.astype(bool)
    genome_stat = cmh_stats(alt, called, mask0)
    print(f"[3B] genome-wide CMH statistic = {genome_stat:.1f}")

    rows = []
    for name, cat, _p, _k in FAMILIES:
        idx = np.where(fam_per_site == name)[0]
        if len(idx) < 5:
            rows.append(dict(family=name, category=CATEGORY[cat],
                             n_sites=len(idx), family_cmh="NA",
                             genome_cmh=f"{genome_stat:.1f}", diff="NA",
                             emp_p="NA", q="NA", note="underpowered (<5 sites)"))
            continue
        fstat = cmh_stats(alt[idx], called[idx], mask0)
        diff_obs = fstat - genome_stat
        # label permutation null (standardised)
        diffs = np.empty(NPERM)
        for i in range(NPERM):
            perm = np.random.permutation(pop).astype(bool)
            gs = cmh_stats(alt, called, perm)
            fs = cmh_stats(alt[idx], called[idx], perm)
            diffs[i] = fs - gs
        emp_p = (1 + np.sum(np.abs(diffs) >= abs(diff_obs))) / (1 + NPERM)
        rows.append(dict(family=name, category=CATEGORY[cat], n_sites=len(idx),
                         family_cmh=f"{fstat:.1f}", genome_cmh=f"{genome_stat:.1f}",
                         diff=f"{diff_obs:.1f}", emp_p=f"{emp_p:.4g}", q="NA",
                         note=""))
    testable = [r for r in rows if r["emp_p"] != "NA"]
    for r, q in zip(testable, bh([float(r["emp_p"]) for r in testable])):
        r["q"] = f"{q:.4f}"
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["family", "category", "n_sites",
                           "family_cmh", "genome_cmh", "diff", "emp_p", "q", "note"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"[3B] wrote {OUT}")
    sig = [r for r in rows if r["q"] != "NA" and float(r["q"]) < 0.05]
    print(f"[3B] families significant at BH q<0.05: {len(sig)}")


if __name__ == "__main__":
    main()
