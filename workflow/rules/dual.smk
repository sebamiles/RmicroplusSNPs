"""Dual-genome MUMmer alignment + genome-affinity scores + comparison summary."""


rule mummer_align:
    """Whole-genome alignment: primary assembly vs secondary assembly.

    Uses minimap2 (v2.31, asm5 preset).  Both MUMmer 3/4 AND single-shot
    minimap2 OOM on 2.5 Gbp genomes within 50 GB WSL.  Workaround: split
    the query (primary) genome into ~500 MB chunks, align each separately,
    and merge results via the converter script.
    """
    input:
        primary=RESOURCES / "genomes" / "primary" / "genome.fna",
        secondary=RESOURCES / "genomes" / "secondary" / "genome.fna",
    output:
        snps=RESULTS / "dual" / "primary_vs_secondary.snps",
    params:
        reference=lambda w, input: input.secondary
        if MUMMER_REFERENCE == "secondary"
        else input.primary,
        query=lambda w, input: input.primary
        if MUMMER_QUERY == "primary"
        else input.secondary,
        ref_fa=lambda w, input: input.secondary
        if MUMMER_REFERENCE == "secondary"
        else input.primary,
        qry_fa=lambda w, input: input.primary
        if MUMMER_QUERY == "primary"
        else input.secondary,
    threads: 1
    resources:
        mem_mb=20000,
        heavy_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p results/dual
        if {ENV_CMP} && command -v minimap2 >/dev/null 2>&1; then
          {ENV_CMP} && python scripts/chunked_minimap2.py \
            --reference {params.reference} \
            --query {params.query} \
            --ref-fasta {params.ref_fa} \
            --qry-fasta {params.qry_fa} \
            --chunk-mb 50 \
            --out {output.snps}
        else
          echo "ERROR: minimap2 is required for dual-genome alignment." >&2
          exit 2
        fi
        """


rule genome_affinity:
    input:
        snps=RESULTS / "dual" / "primary_vs_secondary.snps",
        vcf=RESULTS / "primary" / "variants" / "hc.vcf.gz",
    output:
        tsv=RESULTS / "dual" / "genome_affinity.tsv",
    shell:
        """
        python scripts/dual_genome_affinity.py \
          --mummer-snps {input.snps} \
          --vcf {input.vcf} \
          --out {output.tsv}
        """


rule genome_comparison_summary:
    input:
        primary=RESOURCES / "genomes" / "primary" / "genome.fna",
        secondary=RESOURCES / "genomes" / "secondary" / "genome.fna",
        snps=RESULTS / "dual" / "primary_vs_secondary.snps",
        affinity=RESULTS / "dual" / "genome_affinity.tsv",
        primary_qc=RESULTS / "primary" / "variants" / "core_qc_summary.json",
        secondary_qc=RESULTS / "secondary" / "variants" / "core_qc_summary.json",
        samples=config["samples_tsv"],
    output:
        tsv=RESULTS / "dual" / "genome_comparison_by_sample.tsv",
        json=RESULTS / "dual" / "genome_comparison_summary.json",
    shell:
        """
        python scripts/genome_comparison_summary.py \
          --primary-fasta {input.primary} \
          --secondary-fasta {input.secondary} \
          --mummer-snps {input.snps} \
          --affinity {input.affinity} \
          --primary-core-qc {input.primary_qc} \
          --secondary-core-qc {input.secondary_qc} \
          --samples {input.samples} \
          --out-tsv {output.tsv} \
          --out-json {output.json}
        """
