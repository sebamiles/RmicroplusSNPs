"""Versions + final Markdown report."""


rule record_versions:
    output:
        json=RESULTS / "versions.json",
    shell:
        """
        python scripts/record_versions.py {output.json}
        """


rule write_report:
    input:
        versions=RESULTS / "versions.json",
        host=RESULTS / "host" / "host_depletion_summary.json",
        core=RESULTS / "{genome}" / "variants" / "core_qc_summary.json",
        popgen=RESULTS / "{genome}" / "popgen" / "popgen_summary.json",
        batch=RESULTS / "{genome}" / "popgen" / "batch_confounding_summary.json",
        perm=RESULTS / "{genome}" / "popgen" / "permutation_fst_summary.json",
        editing=RESULTS / "{genome}" / "editing" / "editing_summary.json",
        antigen_loci=RESULTS / "{genome}" / "antigens" / "antigen_loci.tsv",
        antigen_snps=RESULTS / "{genome}" / "antigens" / "antigen_population_SNPs.tsv",
    output:
        md=RESULTS / "report" / "{genome}" / "report.md",
    shell:
        """
        python scripts/write_report.py \
          --outdir results/report/{wildcards.genome} \
          --genome {wildcards.genome} \
          --host-summary {input.host} \
          --popgen-summary {input.popgen} \
          --core-summary {input.core} \
          --versions {input.versions} \
          --antigen-loci {input.antigen_loci} \
          --antigen-snps {input.antigen_snps} \
          --batch-summary {input.batch} \
          --permutation-summary {input.perm} \
        """


rule publication_outputs:
    """Produce selectable publication-ready PDF/PNG figures and TSV tables."""
    input:
        samples=config["samples_tsv"],
        host=RESULTS / "host" / "host_depletion_summary.json",
        core=RESULTS / "{genome}" / "variants" / "core_qc_summary.json",
        popgen=RESULTS / "{genome}" / "popgen" / "popgen_summary.json",
        pca=RESULTS / "{genome}" / "popgen" / "pca_scores.tsv",
        pca_b2=RESULTS / "{genome}" / "popgen" / "pca_scores_balanced.tsv",
        batch=RESULTS / "{genome}" / "popgen" / "batch_confounding_summary.json",
        fst=RESULTS / "{genome}" / "popgen" / "weir_fst.weir.fst",
        perm=RESULTS / "{genome}" / "popgen" / "permutation_fst_sites.tsv",
        annotated=RESULTS / "{genome}" / "annotate" / "variants.tsv",
        editing=RESULTS / "{genome}" / "editing" / "editing_candidates.tsv",
        *DUAL_TARGETS,
        antigen_loci=RESULTS / "{genome}" / "antigens" / "antigen_loci.tsv",
        antigen_snps=RESULTS / "{genome}" / "antigens" / "antigen_population_SNPs.tsv",
        admixture_k2=RESULTS / "{genome}" / "popgen" / "admixture" / "hc.2.Q",
        admixture_k3=RESULTS / "{genome}" / "popgen" / "admixture" / "hc.3.Q",
    output:
        manifest=RESULTS / "publication" / "{genome}" / "publication_output_manifest.json",
        qc_table=RESULTS / "publication" / "{genome}" / "tables" / "Table_S2_read_host_mapping_QC.tsv",
        pca_pdf=RESULTS / "publication" / "{genome}" / "figures" / "Figure_2_population_structure_PCA.pdf",
        fst_pdf=RESULTS / "publication" / "{genome}" / "figures" / "Figure_3_FST_landscape.pdf",
    shell:
        """
        python scripts/make_publication_outputs.py \
          --genome {wildcards.genome} \
          --samples {input.samples} \
          --results results \
          --outdir results/publication/{wildcards.genome}
        """


rule export_publication_docs:
    input:
        versions=RESULTS / "versions.json",
        samples=config["samples_tsv"],
        config="config/config.yaml",
    output:
        manifest="docs/publication/06_output_manifest.md",
        overview="docs/publication/00_overview.md",
    shell:
        """
        python scripts/export_publication_docs.py \
          --config {input.config} \
          --samples {input.samples} \
          --versions {input.versions} \
          --outdir docs/publication \
          --results results
        """


