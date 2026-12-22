#!/usr/bin/env python3
"""
Detox / resistance REPERTOIRE census:  genome -> assayable -> FST-outlier.

Answers: "how big is this family really, how much of it can I even test, and
how much of it comes out as differentiated?"

The point of this table is that the old 87-gene set is not a detox repertoire
-- it is whatever the keyword+InterPro hybrid happened to catch inside a
2,118-gene window.  Real family sizes in the BIME annotation are 1-2 orders of
magnitude larger, and the fraction that is assayable for FST is ~11%.

Outputs: results/analyses/detox/detox_repertoire_census.tsv
"""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path

import importlib.util

_spec = importlib.util.spec_from_file_location(
    "dse", Path(__file__).with_name("detox_set_enrichment.py"))
dse = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dse)

ROOT = Path(__import__("os").environ.get("SNP_ROOT", ".")).resolve()
OUTDIR = ROOT / "results" / "analyses" / "detox"


def main():
    genes, exon2gene = dse.load_annotation()
    coding = {g for g, v in genes.items() if v["products"] or v["proteins"]}
    gfst = dse.rebuild_gene_fst(exon2gene)
    for v in gfst.values():
        v["mean_fst"] = (sum(v["fst"]) / len(v["fst"])) if v["fst"] else float("nan")
        v["n_valid"] = len(v["fst"])
        v["is_sig"] = v["sig"] > 0
    assayed = {g for g, v in gfst.items() if v["n_valid"] > 0}
    sig_genes = {g for g in assayed if gfst[g]["is_sig"]}
    bg_genes = assayed - sig_genes

    p2g = dse.load_protein2gene()
    ips_hits = dse.load_ips_hits()

    kw_re = [(i, re.compile(kw, re.I))
             for i, (_n, _c, _a, kw) in enumerate(dse.FAMILIES)]
    kw_g = [set() for _ in dse.FAMILIES]
    for gid, v in genes.items():
        text = " | ".join(v["products"])
        if not text:
            continue
        for i, rx in kw_re:
            if rx.search(text):
                kw_g[i].add(gid)
    ips_g = [set() for _ in dse.FAMILIES]
    for prot, fams in ips_hits.items():
        g = p2g.get(prot)
        if g:
            for i in fams:
                ips_g[i].add(g)

    # longest coding transcript length proxy = gene span
    span = {g: v["end"] - v["start"] + 1 for g, v in genes.items()}
    med_span = _median([span[g] for g in coding])
    med_span_assayed = _median([span[g] for g in assayed if g in span])

    rows = []
    for i, (name, cat, _a, _k) in enumerate(dse.FAMILIES):
        k_all = kw_g[i] & coding
        k_ass = kw_g[i] & assayed
        k_sig = k_ass & sig_genes
        k_non = k_ass - k_sig
        p = dse.fisher(len(k_sig), len(k_non),
                       len(sig_genes) - len(k_sig),
                       len(assayed) - len(k_ass)
                       - (len(sig_genes) - len(k_sig)))
        orr = dse._or(len(k_sig), len(k_non),
                      len(sig_genes) - len(k_sig),
                      len(assayed) - len(k_ass)
                      - (len(sig_genes) - len(k_sig)))
        rows.append(dict(
            family=name, category=dse.CATEGORY[cat],
            n_genome=len(k_all),
            n_assayed=len(k_ass),
            pct_assayable=round(100 * len(k_ass) / len(k_all), 1) if k_all else float("nan"),
            n_sig=len(k_sig),
            pct_sig_of_assayed=round(100 * len(k_sig) / len(k_ass), 1) if k_ass else float("nan"),
            odds_ratio=orr,
            p_fisher=p,
            n_ips_assayed=len(ips_g[i] & assayed),
            median_span_kb=round(_median([span[g] for g in k_all]) / 1000, 1) if k_all else float("nan"),
        ))
    qs = dse.bh([r["p_fisher"] for r in rows])
    for r, q in zip(rows, qs):
        r["q_bh"] = round(q, 4)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0].keys())
    with (OUTDIR / "detox_repertoire_census.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    print("=" * 112)
    print("DETOX REPERTOIRE CENSUS — genome -> assayable -> FST-outlier")
    print(f"  coding genes in BIME annotation : {len(coding)}")
    print(f"  assayable for FST (>=1 site)    : {len(assayed)} "
          f"({100*len(assayed)/len(coding):.1f}%)")
    print(f"  FST-outlier genes               : {len(sig_genes)} "
          f"({100*len(sig_genes)/len(assayed):.1f}% of assayable)")
    print(f"  median gene span: all coding {med_span/1000:.1f} kb | "
          f"assayed {med_span_assayed/1000:.1f} kb  (assayability is length-biased)")
    print("=" * 112)
    print(f"{'family':32s}{'cat':5s}{'genome':>7s}{'assay':>7s}{'%ass':>6s}"
          f"{'sig':>5s}{'%sig':>7s}{'OR':>7s}{'p':>9s}{'q':>7s}{'IPS':>5s}{'kb':>7s}")
    print("-" * 112)
    for r in sorted(rows, key=lambda r: -r["n_genome"]):
        def f(x, w=7, p=3):
            if x != x:
                return "NA".rjust(w)
            if isinstance(x, float) and 0 < abs(x) < 0.001:
                return f"{x:.1e}".rjust(w)
            return (f"{x:.{p}f}" if isinstance(x, float) else str(x)).rjust(w)
        print(f"{r['family'][:32]:32s}{r['category'][:4]:5s}"
              f"{r['n_genome']:>7d}{r['n_assayed']:>7d}"
              f"{f(r['pct_assayable'],6,1)}{r['n_sig']:>5d}"
              f"{f(r['pct_sig_of_assayed'],7,1)}{f(r['odds_ratio'],7)}"
              f"{f(r['p_fisher'],9)}{f(r['q_bh'],7)}"
              f"{r['n_ips_assayed']:>5d}{f(r['median_span_kb'],7,1)}")
    print("-" * 112)
    print(f"background: {100*len(sig_genes)/len(assayed):.1f}% of assayable genes "
          f"are FST outliers")
    print(f"\nwrote {OUTDIR/'detox_repertoire_census.tsv'}")


def _median(v):
    v = sorted(v)
    if not v:
        return float("nan")
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


if __name__ == "__main__":
    main()
