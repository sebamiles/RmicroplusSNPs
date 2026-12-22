#!/usr/bin/env python3
"""
Phase 2 -- build the ~40-family detoxification/resistance panel from the
full-proteome Pfam assignment, validate with positive/negative controls,
and write gene-level family membership + genome/assayed/outlier census.

Inputs : all_genes_pfam.tsv (Phase 1), detox_gene_fst_rebuilt.tsv (Phase 0),
         annotation.gff (products), resources/tick_resistance_genes.tsv
Outputs: family_membership_all.tsv, detox_panel_census.tsv,
         control_validation.tsv
"""
from __future__ import annotations
import csv
import re
from pathlib import Path
from collections import defaultdict
from detox_common import (OUTDIR, FAMILIES, CATEGORY, CURATED_RESISTANCE,
                          load_gene_products, load_resistance_terms)

MEM = OUTDIR / "family_membership_all.tsv"
CENSUS = OUTDIR / "detox_panel_census.tsv"
CTRL = OUTDIR / "control_validation.tsv"

CURATED_TO_FAMILY = {
    "VGSC (pyrethroid)": "VGSC (pyrethroid)",
    "AChE (organophosphate)": "AChE (organophosphate)",
    "GluCl (macrocyclic lactone)": "GluCl (macrocyclic lactone)",
    "GABA-R / Rdl (fipronil)": "GABA-R / Rdl (fipronil)",
    "Ryanodine receptor (diamide)": "Ryanodine receptor (diamide)",
    "Chitin synthase (benzoylurea)": "Chitin synthase (benzoylurea)",
    "Cytochrome b (bifenazate)": "Cytochrome b (bifenazate)",
    "Carboxylesterase / CCE": "Carboxylesterase / CCE",
    "Glutathione S-transferase": "Glutathione S-transferase",
    "Cytochrome P450": "Cytochrome P450",
    "ABC transporter": "ABC transporter",
    "Defensin": "Defensin",
    "Kunitz / BmTI protease inhibitor": "Kunitz / BmTI protease inhibitor",
}


def load_fst():
    d = {}
    with (OUTDIR / "detox_gene_fst_rebuilt.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d[r["gene_id"]] = r
    return d


def load_gene_pfam():
    d = {}
    with (OUTDIR / "all_genes_pfam.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d[r["gene_id"]] = set(r["pfam_accs"].split(";")) if r["pfam_accs"] else set()
    return d


def assign_family(pfams, text):
    for name, cat, plist, kw in FAMILIES:
        pfam_hit = (plist is None) or bool(plist and pfams & set(plist))
        kw_hit = (kw is None) or bool(text and re.search(kw, text, re.I))
        if pfam_hit and kw_hit:
            return name, cat
    return None, None


def main():
    products = load_gene_products()
    gene_pfam = load_gene_pfam()
    fst = load_fst()
    resist = load_resistance_terms()

    all_genes = set(gene_pfam) | set(products)
    membership = defaultdict(set)          # family -> gene set
    gene_to_family = {}
    rows = []
    for g in sorted(all_genes):
        pfams = gene_pfam.get(g, set())
        text = " | ".join(products.get(g, set()))
        fam, cat = assign_family(pfams, text)
        if fam is None:
            continue
        membership[fam].add(g)
        gene_to_family[g] = fam
        f = fst.get(g)
        fam_plist = next((p for n, c, p, k in FAMILIES if n == fam), None)
        route = "pfam" if (fam_plist and pfams & set(fam_plist)) else "keyword"
        rows.append([g, fam, CATEGORY[cat], route,
                     "yes" if f else "no",
                     f["n_valid_fst"] if f else "NA",
                     f["mean_fst"] if f else "NA",
                     f["max_fst"] if f else "NA",
                     f["n_sig_sites"] if f else "NA",
                     f["is_significant"] if f else "NA",
                     text[:200]])

    with MEM.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id", "family", "category", "route", "in_assayed",
                    "n_valid_fst", "mean_fst", "max_fst", "n_sig_sites",
                    "is_significant", "products"])
        w.writerows(rows)
    print(f"[p2] genes assigned to >=1 family = {len(gene_to_family)}")

    # census: genome / assayed / outlier per family
    with CENSUS.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "category", "n_genome", "n_assayed",
                    "n_outliers", "pct_outliers", "n_genes_no_pfam_hit"])
        for name, cat, _p, _k in FAMILIES:
            members = membership.get(name, set())
            assayed = {g for g in members if g in fst}
            outliers = {g for g in assayed if fst[g]["is_significant"] == "yes"}
            w.writerow([name, CATEGORY[cat], len(members), len(assayed),
                        len(outliers),
                        f"{100*len(outliers)/len(assayed):.1f}" if assayed else "NA",
                        sum(1 for g in members if not gene_pfam.get(g))])
    print(f"[p2] wrote {CENSUS} ({len(FAMILIES)} families)")

    # ---- control validation ----
    def find_by_kw(pattern):
        rx = re.compile(pattern, re.I)
        return {g for g in all_genes if any(rx.search(t) for t in products.get(g, set()))}

    pos = {
        "AQP2 (aquaporin, positive control)": find_by_kw(r"aquaporin"),
        "VDAC (positive control)": find_by_kw(r"voltage-dependent anion|VDAC|porin"),
    }
    neg = {
        "Ribosomal (negative control)": find_by_kw(r"ribosomal|ribosome|60S|40S"),
        "Histone (negative control)": find_by_kw(r"histone"),
    }
    with CTRL.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["control", "type", "n_genes", "n_assayed", "n_outliers",
                    "pct_outliers", "max_mean_fst", "genes"])
        for label, genes in {**pos, **neg}.items():
            kind = "positive" if label in pos else "negative"
            assayed = {g for g in genes if g in fst}
            outliers = {g for g in assayed if fst[g]["is_significant"] == "yes"}
            mfst = max((float(fst[g]["mean_fst"]) for g in assayed), default=float("nan"))
            w.writerow([label, kind, len(genes), len(assayed), len(outliers),
                        f"{100*len(outliers)/len(assayed):.1f}" if assayed else "NA",
                        f"{mfst:.4f}" if assayed else "NA",
                        ";".join(sorted(genes)[:12])])
    print(f"[p2] wrote {CTRL}")

    # ---- curated resistance-gene coverage (validation of target-set discovery) ----
    print("\n[p2] Curated resistance-gene coverage (literature list -> LOC hits):")
    for symbol, (category, terms) in resist.items():
        hit_genes = set()
        for g in all_genes:
            txt = " | ".join(products.get(g, set())).lower()
            if any(t in txt for t in terms):
                hit_genes.add(g)
        fam = CURATED_TO_FAMILY.get(symbol, "?")
        n_ass = len(hit_genes & set(fst))
        n_out = len({g for g in hit_genes if g in fst and fst[g]["is_significant"] == "yes"})
        print(f"   {symbol:42s} -> family={fam:30s} hits={len(hit_genes):3d} "
              f"assayed={n_ass:3d} outliers={n_out}")


if __name__ == "__main__":
    main()
