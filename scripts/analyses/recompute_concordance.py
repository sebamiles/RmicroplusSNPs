#!/usr/bin/env python3

import os as _os
from pathlib import Path
_R = _os.environ.get("SNP_ROOT", ".")
"""Recompute per-gene FST concordance between the two reference assemblies.

Question: is the manuscript's "r = 0.483, n = 1,247" reproducible?

The pipeline stores FST per *site* in
  results/{primary,secondary}/popgen/permutation_fst_sites.tsv
and an exon-feature-level summary in
  results/{primary,secondary}/popgen/permutation_fst_genes.tsv

The `gene` column is mostly RefSeq exon features ("exon-XM_037419026.1-1"),
not LOC genes. We therefore test several matching keys:
  A. exon feature, version-agnostic      XM_037419026-1
  B. transcript, version-agnostic        XM_037419026
  C. real LOC gene via GTF tx->gene map  LOC119167497
for both the site table (aggregated) and the gene table.
"""
import re
import numpy as np
import pandas as pd
from scipy import stats

ROOT = str(Path(_R).resolve())


def tx2gene(gtf):
    rx_g = re.compile(r'gene_id "([^"]+)"')
    rx_t = re.compile(r'transcript_id "([^"]+)"')
    out = {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            g, t = rx_g.search(f[8]), rx_t.search(f[8])
            if g and t:
                out.setdefault(t.group(1), g.group(1))
    return out


def key_exon(g):
    m = re.match(r"exon-((?:XM|XR)_\d+)\.\d+-(\d+)", str(g))
    return f"{m.group(1)}-{m.group(2)}" if m else None


def key_tx(g):
    m = re.match(r"exon-((?:XM|XR)_\d+)\.\d+-\d+", str(g))
    return m.group(1) if m else None


def key_loc(g, map_):
    m = re.match(r"exon-((?:XM|XR)_\d+\.\d+)-\d+", str(g))
    if m:
        return map_.get(m.group(1))
    return str(g) if str(g).startswith("LOC") else None


def corr(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[ok], np.asarray(y)[ok]
    r, p = stats.pearsonr(x, y)
    rho = stats.spearmanr(x, y)[0]
    return len(x), r, r * r, rho, p


def run(pgenome, sgenome, table, keyfn):
    cols = ["fst"] if table == "sites" else ["mean_weir_fst"]
    p = pd.read_csv(f"{ROOT}/results/{pgenome}/popgen/permutation_fst_{table}.tsv", sep="\t")
    s = pd.read_csv(f"{ROOT}/results/{sgenome}/popgen/permutation_fst_{table}.tsv", sep="\t")
    for d in (p, s):
        if table == "sites":
            d["val"] = pd.to_numeric(d["weir_cockerham_fst"], errors="coerce")
        else:
            d["val"] = pd.to_numeric(d["mean_weir_fst"], errors="coerce")
        d["k"] = d["gene"].apply(keyfn)
    pm = p.dropna(subset=["val", "k"]).groupby("k")["val"].mean()
    sm = s.dropna(subset=["val", "k"]).groupby("k")["val"].mean()
    common = pm.index.intersection(sm.index)
    return corr(pm.loc[common].values, sm.loc[common].values)


if __name__ == "__main__":
    p_tx = tx2gene(f"{ROOT}/resources/genomes/primary/annotation.gtf")
    s_tx = tx2gene(f"{ROOT}/resources/genomes/secondary/annotation.gtf")

    print(f"{'match key':<34}{'table':<8}{'n':>6}{'r':>9}{'R2':>9}{'rho':>9}{'p':>12}")
    for name, fn, table in [
        ("A exon feature (fig4f/panel_h)", key_exon, "genes"),
        ("A exon feature (fig4f/panel_h)", key_exon, "sites"),
        ("B transcript", key_tx, "sites"),
        ("C LOC gene (GTF tx->gene)", lambda g: key_loc(g, p_tx), None),
    ]:
        if table is None:  # LOC needs per-assembly maps -> handle separately
            p = pd.read_csv(f"{ROOT}/results/primary/popgen/permutation_fst_sites.tsv", sep="\t")
            s = pd.read_csv(f"{ROOT}/results/secondary/popgen/permutation_fst_sites.tsv", sep="\t")
            for d, mp in ((p, p_tx), (s, s_tx)):
                d["val"] = pd.to_numeric(d["weir_cockerham_fst"], errors="coerce")
                d["k"] = d["gene"].apply(lambda g: key_loc(g, mp))
            pm = p.dropna(subset=["val", "k"]).groupby("k")["val"].mean()
            sm = s.dropna(subset=["val", "k"]).groupby("k")["val"].mean()
            common = pm.index.intersection(sm.index)
            n, r, r2, rho, pv = corr(pm.loc[common].values, sm.loc[common].values)
            print(f"{name:<34}{'sites':<8}{n:>6}{r:>9.3f}{r2:>9.3f}{rho:>9.3f}{pv:>12.2e}")
        else:
            n, r, r2, rho, pv = run("primary", "secondary", table, fn)
            print(f"{name:<34}{table:<8}{n:>6}{r:>9.3f}{r2:>9.3f}{rho:>9.3f}{pv:>12.2e}")
