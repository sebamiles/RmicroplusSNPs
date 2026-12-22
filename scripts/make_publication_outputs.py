#!/usr/bin/env python3
"""Create a complete, selectable set of publication-ready SNP figures/tables.

Each panel is generated independently so a valid result is available even when
an optional analysis has no data (for example no editing candidates).
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

PALETTE = ["#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]
POP_ORDER: list[str] = []


def color_for(population: str) -> str:
    if population in POP_ORDER:
        return PALETTE[POP_ORDER.index(population) % len(PALETTE)]
    return PALETTE[hash(population) % len(PALETTE)]
FIGURE_DPI = 350


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t") if path.is_file() and path.stat().st_size else pd.DataFrame()


def save(fig: plt.Figure, outdir: Path, stem: str) -> list[str]:
    files = []
    for suffix in (".pdf", ".png"):
        path = outdir / f"{stem}{suffix}"
        fig.savefig(path, dpi=FIGURE_DPI, bbox_inches="tight")
        files.append(str(path))
    plt.close(fig)
    return files


def add_empty(ax: plt.Axes, text: str) -> None:
    ax.text(0.5, 0.5, text, ha="center", va="center", transform=ax.transAxes)
    ax.set_axis_off()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--genome", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    results = Path(args.results)
    genome_dir = results / args.genome
    outdir = Path(args.outdir)
    figure_dir = outdir / "figures"
    table_dir = outdir / "tables"
    figure_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)
    manifest: dict[str, list[str]] = {"figures": [], "tables": []}

    samples = read_tsv(Path(args.samples))
    POP_ORDER.clear()
    if "population" in samples.columns:
        for pop in samples["population"]:
            if pop not in POP_ORDER:
                POP_ORDER.append(pop)
    host = read_tsv(results / "host" / "host_depletion_summary.tsv")
    pca = read_tsv(genome_dir / "popgen" / "pca_scores.tsv")
    fst = read_tsv(genome_dir / "popgen" / "weir_fst.weir.fst")
    variants = read_tsv(genome_dir / "annotate" / "variants.tsv")
    sfs_by_pop = {
        path.stem.removeprefix("sfs_"): read_tsv(path)
        for path in sorted((genome_dir / "popgen").glob("sfs_*.tsv"))
    }
    affinity = read_tsv(results / "dual" / "genome_affinity.tsv")
    editing = read_tsv(genome_dir / "editing" / "editing_candidates.tsv")
    antigen_loci = read_tsv(genome_dir / "antigens" / "antigen_loci.tsv")
    antigen_snps = read_tsv(genome_dir / "antigens" / "antigen_population_SNPs.tsv")
    gene_variability = read_tsv(genome_dir / "gene_metrics" / "gene_variability.tsv")
    core = json.loads((genome_dir / "variants" / "core_qc_summary.json").read_text())
    pop_summary = json.loads((genome_dir / "popgen" / "popgen_summary.json").read_text())

    # Tables: metadata, host/mapping QC, annotation consequences, top FST, candidates.
    samples.to_csv(table_dir / "Table_S1_sample_metadata.tsv", sep="\t", index=False)
    manifest["tables"].append(str(table_dir / "Table_S1_sample_metadata.tsv"))

    map_rates = pd.DataFrame(
        [{"sample_id": sid, "unique_mapping_pct": value} for sid, value in core["per_sample_unique_map_pct"].items()]
    )
    host_metrics = host.drop(columns=["population", "batch"], errors="ignore")
    qc = samples.merge(host_metrics, on="sample_id", how="left").merge(map_rates, on="sample_id", how="left")
    qc.to_csv(table_dir / "Table_S2_read_host_mapping_QC.tsv", sep="\t", index=False)
    manifest["tables"].append(str(table_dir / "Table_S2_read_host_mapping_QC.tsv"))

    if not variants.empty:
        consequence = (
            variants.fillna("")
            .groupby(["consequence", "impact"], dropna=False)
            .size()
            .reset_index(name="n_variants")
            .sort_values("n_variants", ascending=False)
        )
        consequence.to_csv(table_dir / "Table_S3_variant_consequences.tsv", sep="\t", index=False)
        manifest["tables"].append(str(table_dir / "Table_S3_variant_consequences.tsv"))
    if not fst.empty:
        column = "WEIR_AND_COCKERHAM_FST"
        top_fst = fst.sort_values(column, ascending=False).head(1000)
        top_fst.to_csv(table_dir / "Table_S4_top_Weir_Cockerham_FST_sites.tsv", sep="\t", index=False)
        manifest["tables"].append(str(table_dir / "Table_S4_top_Weir_Cockerham_FST_sites.tsv"))
    if not editing.empty:
        editing.to_csv(table_dir / "Table_S5_editing_candidates.tsv", sep="\t", index=False)
        manifest["tables"].append(str(table_dir / "Table_S5_editing_candidates.tsv"))
    if not affinity.empty:
        affinity.to_csv(table_dir / "Table_S6_secondary_genome_affinity.tsv", sep="\t", index=False)
        manifest["tables"].append(str(table_dir / "Table_S6_secondary_genome_affinity.tsv"))
    antigen_loci.to_csv(table_dir / "Table_S7_vaccine_antigen_loci.tsv", sep="\t", index=False)
    manifest["tables"].append(str(table_dir / "Table_S7_vaccine_antigen_loci.tsv"))
    antigen_snps.to_csv(table_dir / "Table_S8_vaccine_antigen_population_SNPs.tsv", sep="\t", index=False)
    manifest["tables"].append(str(table_dir / "Table_S8_vaccine_antigen_population_SNPs.tsv"))
    gene_variability.to_csv(table_dir / "Table_S9_gene_variability.tsv", sep="\t", index=False)
    manifest["tables"].append(str(table_dir / "Table_S9_gene_variability.tsv"))

    # Figure 1: design + QC. 
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.5))
    counts = samples.groupby(["population", "batch"]).size().unstack(fill_value=0)
    counts.T.plot(kind="bar", stacked=True, color=[color_for(c) for c in counts.index], ax=axes[0])
    axes[0].set_title("Study design")
    axes[0].set_xlabel("Batch")
    axes[0].set_ylabel("Samples")
    axes[0].legend(title="Population")
    if not host.empty:
        for population, frame in host.groupby("population"):
            axes[1].scatter(frame["batch"], frame["host_fraction"] * 100, label=population, color=color_for(population))
        axes[1].set_title("Host RNA removed")
        axes[1].set_xlabel("Batch")
        axes[1].set_ylabel("Host-mapped read pairs (%)")
        axes[1].legend()
    else:
        add_empty(axes[1], "Host-depletion QC unavailable")
    if not qc.empty:
        for population, frame in qc.groupby("population"):
            axes[2].scatter(frame["batch"], frame["unique_mapping_pct"], label=population, color=color_for(population))
        axes[2].axhline(70, color="#666666", lw=0.8, ls="--")
        axes[2].set_title(f"Unique mapping — {args.genome}")
        axes[2].set_xlabel("Batch")
        axes[2].set_ylabel("Uniquely mapped reads (%)")
    else:
        add_empty(axes[2], "Mapping QC unavailable")
    manifest["figures"] += save(fig, figure_dir, "Figure_1_study_design_and_QC")

    # Figure 2: PCA by population, by batch, and balanced-batch-restricted.
    pca_b2 = read_tsv(genome_dir / "popgen" / "pca_scores_balanced.tsv")
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8))
    if not pca.empty and {"PC1", "PC2"}.issubset(pca.columns):
        for population, frame in pca.groupby("population"):
            axes[0].scatter(frame.PC1, frame.PC2, label=population, color=color_for(population), s=38)
            for row in frame.itertuples():
                axes[0].annotate(row.sample_id, (row.PC1, row.PC2), fontsize=6, xytext=(2, 2), textcoords="offset points")
        axes[0].set_title("PCA by population")
        axes[0].set_xlabel("PC1")
        axes[0].set_ylabel("PC2")
        axes[0].legend()
        for batch, frame in pca.groupby("batch"):
            axes[1].scatter(frame.PC1, frame.PC2, label=batch, s=38)
        axes[1].set_title("PCA by sequencing batch")
        axes[1].set_xlabel("PC1")
        axes[1].set_ylabel("PC2")
        axes[1].legend(title="Batch")
    else:
        add_empty(axes[0], "No PCA sites after callability filter")
        axes[1].set_axis_off()
    if not pca_b2.empty and {"PC1", "PC2"}.issubset(pca_b2.columns):
        for population, frame in pca_b2.groupby("population"):
            axes[2].scatter(frame.PC1, frame.PC2, label=population, color=color_for(population), s=38)
        axes[2].set_title("PCA balanced batch only")
        axes[2].set_xlabel("PC1")
        axes[2].set_ylabel("PC2")
        axes[2].legend()
    else:
        add_empty(axes[2], "No balanced-batch PCA")
    manifest["figures"] += save(fig, figure_dir, "Figure_2_population_structure_PCA")

    # Figure 3: actual Weir-Cockerham FST distribution / Manhattan.
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    if not fst.empty and "WEIR_AND_COCKERHAM_FST" in fst:
        values = pd.to_numeric(fst["WEIR_AND_COCKERHAM_FST"], errors="coerce").dropna()
        axes[0].hist(values, bins=60, color="#4D4D4D", edgecolor="white")
        axes[0].set_title("Weir–Cockerham FST distribution")
        axes[0].set_xlabel("FST")
        axes[0].set_ylabel("Sites")
        chroms = list(dict.fromkeys(fst["CHROM"].astype(str)))
        offsets, labels, current = [], [], 0
        for index, chrom in enumerate(chroms):
            frame = fst[fst["CHROM"].astype(str) == chrom].copy()
            positions = pd.to_numeric(frame["POS"], errors="coerce")
            x = positions + current
            axes[1].scatter(x, frame["WEIR_AND_COCKERHAM_FST"], s=2, color="#4D4D4D" if index % 2 else "#009E73")
            offsets.append(float(x.median()))
            labels.append(chrom)
            current += float(positions.max()) if positions.notna().any() else 0
        axes[1].set_title("Genome-wide FST")
        axes[1].set_xlabel("Reference coordinates")
        axes[1].set_ylabel("Weir–Cockerham FST")
        if len(labels) <= 20:
            axes[1].set_xticks(offsets, labels, rotation=60, ha="right", fontsize=6)
    else:
        add_empty(axes[0], "No Weir–Cockerham FST output")
        axes[1].set_axis_off()
    manifest["figures"] += save(fig, figure_dir, "Figure_3_FST_landscape")

    # Figure 4: spectrum and functional consequences.
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.5))
    if not variants.empty:
        variants["substitution"] = variants["ref"].fillna("") + ">" + variants["alt"].fillna("")
        substitution_counts = variants["substitution"].value_counts().sort_values(ascending=False)
        substitution_counts.plot(kind="bar", ax=axes[0], color="#56B4E9")
        axes[0].set_title("Substitution spectrum")
        axes[0].set_ylabel("Variants")
        consequence_counts = variants["consequence"].fillna("unannotated").value_counts().head(12)
        consequence_counts.sort_values().plot(kind="barh", ax=axes[1], color="#CC79A7")
        axes[1].set_title("Functional consequences")
        editing_count = int((variants["editing_flag"] == "yes").sum())
        axes[2].bar(["Genomic", "Editing candidates"], [len(variants) - editing_count, editing_count], color=["#0072B2", "#E69F00"])
        axes[2].set_title("A-to-I editing candidates")
        axes[2].set_ylabel("Variants")
    else:
        for axis in axes:
            add_empty(axis, "No annotated variants")
    manifest["figures"] += save(fig, figure_dir, "Figure_4_variant_spectrum_and_annotation")

    # Figure 5: folded site frequency spectra.
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for pop_label, sfs_df in sfs_by_pop.items():
        if not sfs_df.empty:
            ax.step(sfs_df.mac, sfs_df["count"], where="mid", label=pop_label, color=color_for(pop_label))
    if any(not df.empty for df in sfs_by_pop.values()):
        ax.set_title("Folded site-frequency spectrum")
        ax.set_xlabel("Minor allele count")
        ax.set_ylabel("Sites")
        ax.legend()
    else:
        add_empty(ax, "No callable SNPs for SFS")
    manifest["figures"] += save(fig, figure_dir, "Figure_5_folded_SFS")

    # Figure 6: genome affinity, if dual-genome coordinate mapping succeeded.
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    if not affinity.empty:
        affinity = affinity.merge(samples[["sample_id", "population", "batch"]], on="sample_id", how="left")
        for population, frame in affinity.groupby("population"):
            ax.scatter(frame["population"], frame["affinity"], color=color_for(population), label=population, s=42)
        ax.set_title("Secondary-reference affinity")
        ax.set_ylabel("Proportion carrying secondary allele")
        ax.set_xlabel("")
        ax.legend()
    else:
        add_empty(ax, "No inter-assembly sites mapped")
    manifest["figures"] += save(fig, figure_dir, "Figure_6_dual_genome_affinity")

    # Supplementary antigen-specific population comparisons and gene classes.
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    if not antigen_snps.empty:
        plot_data = antigen_snps.copy()
        plot_data["weir_cockerham_fst"] = pd.to_numeric(plot_data["weir_cockerham_fst"], errors="coerce")
        plot_data = plot_data.dropna(subset=["weir_cockerham_fst"])
        if not plot_data.empty:
            order = plot_data.groupby("antigen_id")["weir_cockerham_fst"].median().sort_values().index
            plot_data.boxplot(column="weir_cockerham_fst", by="antigen_id", ax=axes[0], grid=False)
            axes[0].set_title("Vaccine-antigen SNP differentiation")
            axes[0].set_xlabel("Antigen")
            axes[0].set_ylabel("Weir–Cockerham FST")
            axes[0].tick_params(axis="x", rotation=60)
        else:
            add_empty(axes[0], "No antigen SNPs with FST estimates")
    else:
        add_empty(axes[0], "No mapped antigen SNPs")
    if not gene_variability.empty:
        counts = gene_variability["classification"].value_counts()
        counts.reindex(["invariant", "variable", "hypervariable", "insufficient_callability"], fill_value=0).plot(
            kind="bar", color=["#56B4E9", "#999999", "#D55E00", "#CCCCCC"], ax=axes[1]
        )
        axes[1].set_title("Coverage-aware gene classifications")
        axes[1].set_xlabel("")
        axes[1].set_ylabel("Genes")
        axes[1].tick_params(axis="x", rotation=35)
    else:
        add_empty(axes[1], "No gene-variability metrics")
    manifest["figures"] += save(fig, figure_dir, "Supplementary_antigen_and_gene_variability")

    # Admixture figures: only plot output after successful ADMIXTURE invocation.
    q_files = sorted((genome_dir / "popgen" / "admixture").glob("hc.*.Q"))
    for q_file in q_files:
        try:
            q = np.loadtxt(q_file)
            q = np.atleast_2d(q)
            if len(q) != len(samples):
                continue
            order = samples.assign(_index=np.arange(len(samples))).sort_values(["population", "batch", "sample_id"])
            fig, ax = plt.subplots(figsize=(9, 3.5))
            bottom = np.zeros(len(order))
            for component in range(q.shape[1]):
                values = q[order._index.to_numpy(), component]
                ax.bar(np.arange(len(order)), values, bottom=bottom, width=0.9, label=f"Cluster {component + 1}")
                bottom += values
            ax.set_xticks(np.arange(len(order)), order.sample_id, rotation=70, ha="right", fontsize=7)
            ax.set_ylim(0, 1)
            ax.set_ylabel("Ancestry proportion")
            ax.set_title(f"ADMIXTURE K={q.shape[1]} (interpret cautiously; RNA-derived SNPs, n=30)")
            ax.legend(ncol=min(5, q.shape[1]), loc="upper right")
            manifest["figures"] += save(fig, figure_dir, f"Supplementary_ADMIXTURE_K{q.shape[1]}")
        except ValueError:
            continue

    (outdir / "publication_output_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    (outdir / "README.txt").write_text(
        "All figures are 350-dpi PNG and vector PDF. Tables are TSV. "
        "Choose only panels that pass QC and are appropriate for the final manuscript.\n"
        f"Genome: {args.genome}; callability-filtered sites: {pop_summary.get('n_sites_callability_filtered')}\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
