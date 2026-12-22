#!/usr/bin/env python3

"""GO enrichment of FST significant vs background genes using InterProScan GO terms.

Pipeline:
  1. Parse InterProScan TSV output (15 cols) for significant and background sets.
     GO terms live in column 14 as 'GO:0000001(InterPro)|GO:0000002(PANTHER)'; the
     '(source)' suffix is stripped and GO IDs deduplicated.
  2. Map protein -> gene via the 'ACC|GENE' FASTA header embedded in column 1.
  3. For every GO term present in >= 1 significant gene, build a 2x2 contingency
     (significant-with-term / significant-without-term vs background-with-term /
     background-without-term) and run a one-sided Fisher exact test.
  4. Benjamini-Hochberg FDR across all tested terms.
  5. Write go_enrichment.tsv (FDR < 0.05, sorted by odds ratio) plus an
     all-terms table, and a publication dot plot (top 20 by FDR).

Outputs (results/secondary/annotate/):
  go_enrichment.tsv          significant terms, sorted by odds ratio
  go_enrichment_all.tsv      every tested term, sorted by FDR
  GO_enrichment_dotplot.png/pdf
"""

from __future__ import annotations
import os as _os
from pathlib import Path as _Path
_R = _os.environ.get("SNP_ROOT", ".")
Path = _Path

import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
def save(fig, stem, outdir):
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(outdir / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(outdir / f"{stem}.png", dpi=300, bbox_inches="tight")


def legend_box(ax, title, text, **kw):
    ax.text(0.99, 0.99, text, transform=ax.transAxes, ha="right", va="top", fontsize=7,
            bbox=dict(boxstyle="round", facecolor="white", alpha=0.9, edgecolor="#999999"))

ANNOTATE = Path(_R) / "results/secondary/annotate"
GO_JSON = Path("/home/smiles/tools/interproscan-5.77-108.0/work/kvs/idb/goterms.json")
OUTDIR = ANNOTATE
GO_RE = re.compile(r"GO:\d{7}")

FDR_ALPHA = 0.05
TOP_N = 20
OR_CAP = 200.0  # display cap for odds ratio on the dot plot

ONT_COLORS = {
    "biological_process": "#1f77b4",
    "molecular_function": "#d62728",
    "cellular_component": "#2ca02c",
}


def bh_fdr(pvalues: list[float]) -> list[float]:
    n = len(pvalues)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvalues[i])
    qvals = [0.0] * n
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        rank = i + 1
        val = min(prev, pvalues[idx] * n / rank)
        qvals[idx] = val
        prev = val
    return qvals


def parse_ips_tsv(path: Path) -> dict[str, set[str]]:
    """Return {protein_header: set(go_terms)} from an InterProScan TSV."""
    protein_go: dict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 15:
                continue
            protein = parts[0]
            go_col = parts[13]
            if go_col == "-" or not go_col:
                continue
            for go in GO_RE.findall(go_col):
                protein_go[protein].add(go)
    return dict(protein_go)


def load_gene_map(path: Path) -> tuple[set[str], set[str], dict[str, set[str]]]:
    """Return (sig_genes, bg_genes, gene_to_proteins) from gene_protein_map.tsv."""
    sig_genes: set[str] = set()
    bg_genes: set[str] = set()
    gene_proteins: dict[str, set[str]] = defaultdict(set)
    with path.open(encoding="utf-8") as fh:
        next(fh)  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            gene, protein, flag = parts[1], parts[2], parts[3].strip().lower()
            gene_proteins[gene].add(protein)
            (sig_genes if flag == "yes" else bg_genes).add(gene)
    return sig_genes, bg_genes, dict(gene_proteins)


def load_go_terms(path: Path) -> dict[str, tuple[str, str]]:
    """Load GO ID -> (name, aspect) from InterProScan's goterms.json."""
    data = json.load(open(path, encoding="utf-8"))
    out = {}
    aspect_map = {"P": "biological_process", "F": "molecular_function",
                  "C": "cellular_component"}
    for go_id, (name, aspect) in data.get("terms", {}).items():
        out[go_id] = (name, aspect_map.get(aspect, aspect))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ips-sig", type=Path,
                    default=OUTDIR / "fst_significant_ips.tsv")
    ap.add_argument("--ips-bg", type=Path,
                    default=OUTDIR / "fst_background_ips.tsv")
    ap.add_argument("--gene-map", type=Path, default=OUTDIR / "gene_protein_map.tsv")
    ap.add_argument("--go-json", type=Path, default=GO_JSON)
    ap.add_argument("--outdir", type=Path, default=OUTDIR)
    ap.add_argument("--fdr-alpha", type=float, default=FDR_ALPHA)
    ap.add_argument("--top-n", type=int, default=TOP_N)
    args = ap.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)

    sig_genes, bg_genes, gene_proteins = load_gene_map(args.gene_map)
    sig_go = parse_ips_tsv(args.ips_sig)
    bg_go = parse_ips_tsv(args.ips_bg)
    go_meta = load_go_terms(args.go_json)

    # protein header ('ACC|GENE') -> gene
    def header_gene(header: str) -> str | None:
        if "|" in header:
            return header.split("|", 1)[1]
        return None

    # gene -> set of GO terms (union across isoforms)
    gene2go: dict[str, set[str]] = defaultdict(set)
    for header, terms in list(sig_go.items()) + list(bg_go.items()):
        gene = header_gene(header)
        if gene:
            gene2go[gene].update(terms)

    fg_total = len(sig_genes)
    bg_total = len(bg_genes)
    print(f"significant genes (with protein): {fg_total}")
    print(f"background genes (with protein):  {bg_total}")
    print(f"proteins with IPS GO hits: sig={len(sig_go)}, bg={len(bg_go)}")

    # Collect per-term counts
    term_counts = defaultdict(lambda: [0, 0, 0, 0])  # fg_with, bg_with, fg_without, bg_without
    for gene in sig_genes:
        for go in gene2go.get(gene, set()):
            term_counts[go][0] += 1
    for gene in bg_genes:
        for go in gene2go.get(gene, set()):
            term_counts[go][1] += 1
    for go in term_counts:
        term_counts[go][2] = fg_total - term_counts[go][0]
        term_counts[go][3] = bg_total - term_counts[go][1]

    # Test terms present in >= 1 significant gene
    rows = []
    for go, (fg_w, bg_w, fg_wo, bg_wo) in term_counts.items():
        if fg_w < 1:
            continue
        table = [[fg_w, fg_wo], [bg_w, bg_wo]]
        try:
            oddsratio, p = fisher_exact(table, alternative="greater")
        except Exception as exc:  # noqa: BLE001
            print(f"fisher failed for {go}: {exc}")
            continue
        rows.append({
            "go_term": go,
            "foreground_count": fg_w,
            "foreground_total": fg_total,
            "background_count": bg_w,
            "background_total": bg_total,
            "odds_ratio": float(oddsratio) if np.isfinite(oddsratio) else float("inf"),
            "p_value": p,
        })

    # BH FDR
    rows.sort(key=lambda r: r["p_value"])
    qvals = bh_fdr([r["p_value"] for r in rows])
    for r, q in zip(rows, qvals):
        r["fdr"] = q
    rows.sort(key=lambda r: (r["fdr"], -r["odds_ratio"]))
    for r in rows:
        name, aspect = go_meta.get(r["go_term"], (r["go_term"], "unknown"))
        r["go_description"] = name
        r["ontology"] = aspect

    n_tested = len(rows)
    n_sig = sum(1 for r in rows if r["fdr"] < args.fdr_alpha)
    print(f"GO terms tested: {n_tested}; significant (FDR<{args.fdr_alpha}): {n_sig}")

    sig_rows = [r for r in rows if r["fdr"] < args.fdr_alpha]
    sig_rows.sort(key=lambda r: r["odds_ratio"], reverse=True)

    # ---- write TSVs ----
    cols = ["go_term", "go_description", "ontology", "foreground_count",
            "foreground_total", "background_count", "background_total",
            "odds_ratio", "p_value", "fdr"]
    out_sig = args.outdir / "go_enrichment.tsv"
    with out_sig.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sig_rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    out_all = args.outdir / "go_enrichment_all.tsv"
    with out_all.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # ---- dot plot (top N by FDR; fall back to nominal p when nothing
    # survives FDR so the figure still shows the best candidates) ----
    top = sorted(rows, key=lambda r: r["fdr"])[: args.top_n]
    if top:
        use_nominal = n_sig == 0
        make_dotplot(top, args.outdir, go_meta, args, use_nominal=use_nominal)

    print(f"wrote {out_sig} ({len(sig_rows)} rows), {out_all} ({len(rows)} rows)")
    print("\nTop 10 significant GO terms by FDR:")
    for r in rows[:10]:
        if r["fdr"] < args.fdr_alpha:
            print(f"  {r['go_term']} {r['go_description']} [{r['ontology']}] "
                  f"fg={r['foreground_count']}/{r['foreground_total']} "
                  f"bg={r['background_count']}/{r['background_total']} "
                  f"OR={r['odds_ratio']:.2f} p={r['p_value']:.3g} FDR={r['fdr']:.3g}")


def make_dotplot(rows: list[dict], outdir: Path, go_meta: dict, args,
                 use_nominal: bool = False) -> None:
    fig, ax = plt.subplots(figsize=(9.5, 0.42 * len(rows) + 2.2))
    rows = list(reversed(rows))  # most significant at top
    y = np.arange(len(rows))
    x = [min(r["odds_ratio"], OR_CAP) for r in rows]
    if use_nominal:
        score = [-np.log10(max(r["p_value"], 1e-300)) for r in rows]
        size_label = "-log10(p-value)"
    else:
        score = [-np.log10(max(r["fdr"], 1e-300)) for r in rows]
        size_label = "-log10(FDR)"
    sizes = 60 + 340 * (np.array(score) / max(max(score), 1e-9))
    colors = [ONT_COLORS.get(r["ontology"], "#999999") for r in rows]

    ax.scatter(x, y, s=sizes, c=colors, alpha=0.75, edgecolors="black",
               linewidths=0.5, zorder=3)

    labels = []
    for r in rows:
        name = r["go_description"] if r["go_description"] != r["go_term"] else r["go_term"]
        if len(name) > 55:
            name = name[:52].rsplit(" ", 1)[0] + " ..."
        labels.append(f"{name}  ({r['go_term']})")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xlabel("Odds ratio (log scale, capped at 200)")
    ax.set_ylabel("")
    ax.set_title("Gene Ontology enrichment of significantly differentiated genes\n"
                 "(FST permutation, FDR 5%) vs non-significant background")
    ax.set_xlim(0.6, OR_CAP * 1.6)
    ax.grid(axis="x", ls=":", alpha=0.4)

    # size legend
    for q in [0.001, 0.01, 0.05]:
        s = 60 + 340 * (-np.log10(q) / max(max(score), 1e-9))
        ax.scatter([], [], s=s, c="#888888", alpha=0.6,
                   label=f"{q:g}")
    # color legend
    for ont, col in ONT_COLORS.items():
        ax.scatter([], [], s=80, c=col, alpha=0.8, label=ont)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=True,
              fontsize=7, title=f"Size: {size_label}")

    sel_desc = "top 20 by FDR" if not use_nominal else \
        "top 20 by nominal p-value (no term passed FDR<0.05)"
    stats = [
        f"{len(rows)} GO terms shown ({sel_desc})",
        f"Significant genes: {rows[0]['foreground_total']}; background genes: {rows[0]['background_total']}",
        f"Fisher exact test (one-sided, greater), Benjamini-Hochberg FDR across {len(rows)}+ tested terms",
    ]
    legend_box(ax, "GO enrichment", "GO terms from InterProScan (GOA mapping of Pfam/PANTHER/... signatures).",
               stats=stats,
               caveats=["Odds ratio capped at 200 for display; genes without any InterProScan GO hit are counted as lacking the term.",
                        "Enrichment is relative to non-significant FST genes, not the whole proteome."],
               fontsize=7)
    save(fig, "GO_enrichment_dotplot", outdir)
    plt.close(fig)


if __name__ == "__main__":
    main()
