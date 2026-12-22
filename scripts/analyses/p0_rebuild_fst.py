#!/usr/bin/env python3
"""Phase 0 -- rebuild a clean, consistent gene-level FST table.

Outlier definition: a gene carries >=1 site with Benjamini-Hochberg
q <= 0.05 in permutation_fst_sites.tsv.  This is the consistent 478-gene
definition (the published "720" used a looser, undocumented per-feature
flag and must be retired).

Output: results/analyses/detox/detox_gene_fst_rebuilt.tsv
        columns: gene_id, n_sites, n_valid_fst, mean_fst, max_fst,
                 n_sig_sites, min_q, max_abs_af_diff, n_callable_sites, is_significant
"""
from __future__ import annotations
import csv
from pathlib import Path
from detox_common import (ROOT, ANN_GFF, FST_SITES, OUTDIR,
                          load_exon2gene)

OUT = OUTDIR / "detox_gene_fst_rebuilt.tsv"


def main():
    e2g = load_exon2gene()
    per_gene = {}
    unmapped = 0
    total_rows = 0
    with FST_SITES.open(encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            total_rows += 1
            gid = e2g.get(r["gene"].strip())
            if gid is None:
                if r["gene"].startswith("LOC"):
                    gid = r["gene"]
                else:
                    unmapped += 1
                    continue
            g = per_gene.setdefault(gid, dict(sites=0, fst=[], sig=0,
                                              minq=1.0, max_afd=0.0))
            g["sites"] += 1
            try:
                v = float(r["weir_cockerham_fst"])
                if v == v:
                    g["fst"].append(v)
            except (TypeError, ValueError):
                pass
            if r["significant"].strip().lower() in ("yes", "true", "1"):
                g["sig"] += 1
            try:
                g["minq"] = min(g["minq"], float(r["q_value"]))
            except (TypeError, ValueError):
                pass
            try:
                g["max_afd"] = max(g["max_afd"], float(r["abs_af_diff"]))
            except (TypeError, ValueError):
                pass

    print(f"[p0] FST site rows={total_rows}, genes={len(per_gene)}, "
          f"unmapped features={unmapped}")

    assayed = {g for g, v in per_gene.items() if v["fst"]}
    sig = {g for g in assayed if per_gene[g]["sig"] > 0}
    bg = assayed - sig
    print(f"[p0] assayed genes (>=1 valid FST site) = {len(assayed)}")
    print(f"[p0] FST outliers (>=1 significant site)   = {len(sig)} "
          f"({100*len(sig)/len(assayed):.1f}% of assayed)")
    print(f"[p0] non-significant                        = {len(bg)}")

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id", "n_sites", "n_valid_fst", "mean_fst", "max_fst",
                    "n_sig_sites", "min_q", "max_abs_af_diff",
                    "n_callable_sites", "is_significant"])
        for g in sorted(assayed):
            v = per_gene[g]
            mean = sum(v["fst"]) / len(v["fst"])
            mx = max(v["fst"])
            w.writerow([g, v["sites"], len(v["fst"]), f"{mean:.6f}",
                        f"{mx:.6f}", v["sig"], f"{v['minq']:.6g}",
                        f"{v['max_afd']:.6g}", v["sites"],
                        "yes" if g in sig else "no"])
    print(f"[p0] wrote {OUT}  ({len(assayed)} assayed, {len(sig)} outliers)")
    # expose counts for the report
    return len(assayed), len(sig)


if __name__ == "__main__":
    main()
