#!/usr/bin/env python3
"""Permutation-based FST / allele-frequency divergence with BH-FDR and rarefaction."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from popgen_analysis import allele_freq, allele_frequency_divergence, gt_to_dose


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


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


def load_weir(path: Path) -> dict[str, float]:
    out: dict[str, float] = {}
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            try:
                out[f"{row['CHROM']}:{row['POS']}"] = float(row["WEIR_AND_COCKERHAM_FST"])
            except (KeyError, ValueError):
                continue
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--weir-fst", required=True)
    parser.add_argument("--variants", default="", help="optional annotated variants.tsv for gene labels")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--n-perm", type=int, default=1000)
    parser.add_argument("--fdr-alpha", type=float, default=0.05)
    parser.add_argument("--rarefy", action="store_true")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    with open(args.samples, encoding="utf-8") as handle:
        meta = list(csv.DictReader(handle, delimiter="\t"))
    pops = {r["sample_id"]: r["population"] for r in meta}
    weir = load_weir(Path(args.weir_fst))

    gene_by_site: dict[str, str] = {}
    if args.variants and Path(args.variants).is_file():
        with open(args.variants, encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                gene_by_site[f"{row['chrom']}:{row['pos']}"] = row.get("gene", "")

    # Read genotype matrix for sites present in Weir table.
    sites = []
    with open_text(Path(args.vcf)) as handle:
        sample_ids: list[str] = []
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                sample_ids = line.rstrip("\n").split("\t")[9:]
                continue
            parts = line.rstrip("\n").split("\t")
            key = f"{parts[0]}:{parts[1]}"
            if key not in weir:
                continue
            doses = [gt_to_dose(parts[9 + i].split(":")[0]) for i in range(len(sample_ids))]
            sites.append(
                {
                    "chrom": parts[0],
                    "pos": parts[1],
                    "key": key,
                    "site": f"{parts[0]}:{parts[1]}:{parts[3]}:{parts[4]}",
                    "fst": weir[key],
                    "doses": doses,
                    "gene": gene_by_site.get(key, ""),
                }
            )

    # Contrast = first two distinct populations in the sample sheet.
    pop_labels: list[str] = []
    for r in meta:
        if r["population"] not in pop_labels:
            pop_labels.append(r["population"])
    if len(pop_labels) < 2:
        raise ValueError(f"permutation_fst needs >= 2 populations, found {pop_labels}")
    pop_a, pop_b = pop_labels[0], pop_labels[1]
    col_a = "".join(ch if ch.isalnum() or ch == "_" else "_" for ch in pop_a)
    col_b = "".join(ch if ch.isalnum() or ch == "_" else "_" for ch in pop_b)
    idx_a = [i for i, s in enumerate(sample_ids) if pops.get(s) == pop_a]
    idx_b = [i for i, s in enumerate(sample_ids) if pops.get(s) == pop_b]
    n_rare = min(len(idx_a), len(idx_b)) if args.rarefy else None
    if n_rare and args.rarefy:
        idx_a = list(rng.choice(idx_a, size=n_rare, replace=False))
        idx_b = list(rng.choice(idx_b, size=n_rare, replace=False))

    labels = np.array([0] * len(idx_a) + [1] * len(idx_b))
    all_idx = idx_a + idx_b

    site_rows = []
    for site in sites:
        doses = [site["doses"][i] for i in all_idx]
        d_c = [doses[i] for i, lab in enumerate(labels) if lab == 0]
        d_m = [doses[i] for i, lab in enumerate(labels) if lab == 1]
        pc, pm = allele_freq(d_c), allele_freq(d_m)
        if pc is None or pm is None:
            continue
        obs = abs(pc - pm)
        null_ge = 0
        for _ in range(args.n_perm):
            perm = labels.copy()
            rng.shuffle(perm)
            d_c_p = [doses[i] for i, lab in enumerate(perm) if lab == 0]
            d_m_p = [doses[i] for i, lab in enumerate(perm) if lab == 1]
            pc_p, pm_p = allele_freq(d_c_p), allele_freq(d_m_p)
            if pc_p is None or pm_p is None:
                continue
            if abs(pc_p - pm_p) >= obs:
                null_ge += 1
        p = (null_ge + 1) / (args.n_perm + 1)
        site_rows.append(
            {
                "site": site["site"],
                "chrom": site["chrom"],
                "pos": site["pos"],
                "gene": site["gene"],
                "weir_cockerham_fst": site["fst"],
                "abs_af_diff": obs,
                f"p_{col_a}": pc,
                f"p_{col_b}": pm,
                "empirical_p": p,
            }
        )

    pvals = [r["empirical_p"] for r in site_rows]
    qvals = bh_fdr(pvals)
    for row, q in zip(site_rows, qvals):
        row["q_value"] = q
        row["significant"] = "yes" if q <= args.fdr_alpha else "no"

    sites_path = outdir / "permutation_fst_sites.tsv"
    with sites_path.open("w", encoding="utf-8", newline="") as handle:
        fields = [
            "site", "chrom", "pos", "gene", "weir_cockerham_fst", "abs_af_diff",
            f"p_{col_a}", f"p_{col_b}", "empirical_p", "q_value", "significant",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(site_rows)

    # Gene-level: mean |AF diff| and min empirical p across sites
    by_gene: dict[str, list[dict]] = defaultdict(list)
    for row in site_rows:
        if row["gene"]:
            by_gene[row["gene"]].append(row)
    gene_rows = []
    for gene, rows in sorted(by_gene.items()):
        mean_fst = float(np.mean([r["weir_cockerham_fst"] for r in rows]))
        mean_diff = float(np.mean([r["abs_af_diff"] for r in rows]))
        min_p = min(r["empirical_p"] for r in rows)
        gene_rows.append(
            {
                "gene": gene,
                "n_sites": len(rows),
                "mean_weir_fst": mean_fst,
                "mean_abs_af_diff": mean_diff,
                "min_empirical_p": min_p,
            }
        )
    gene_q = bh_fdr([r["min_empirical_p"] for r in gene_rows])
    for row, q in zip(gene_rows, gene_q):
        row["q_value"] = q
        row["significant"] = "yes" if q <= args.fdr_alpha else "no"

    genes_path = outdir / "permutation_fst_genes.tsv"
    with genes_path.open("w", encoding="utf-8", newline="") as handle:
        fields = [
            "gene", "n_sites", "mean_weir_fst", "mean_abs_af_diff",
            "min_empirical_p", "q_value", "significant",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(gene_rows)

    summary = {
        "n_sites_tested": len(site_rows),
        "n_genes_tested": len(gene_rows),
        "n_perm": args.n_perm,
        "fdr_alpha": args.fdr_alpha,
        "n_significant_sites": sum(1 for r in site_rows if r["significant"] == "yes"),
        "n_significant_genes": sum(1 for r in gene_rows if r["significant"] == "yes"),
        "populations": pop_labels,
        "contrast": [pop_a, pop_b],
        "rarefied_n_per_population": n_rare,
        "framing": "expressed_variant_differentiation_rna_seq",
    }
    (outdir / "permutation_fst_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
