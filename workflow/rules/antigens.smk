"""Map vaccine antigens to each reference and intersect with population SNPs."""


rule map_vaccine_antigens:
    input:
        antigens=WORKDIR / config["antigens"]["fasta"],
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
        gff=RESOURCES / "genomes" / "{genome}" / "annotation.gff",
    output:
        paf=RESULTS / "{genome}" / "antigens" / "vaccine_antigens.paf",
        selected=RESULTS / "{genome}" / "antigens" / "antigen_loci.tsv",
        review=RESULTS / "{genome}" / "antigens" / "antigen_mapping_review.tsv",
    threads: 4
    resources:
        mem_mb=MEM_MINIMAP,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.paf})
        {ENV_CORE} && minimap2 -x splice -t {threads} -c --cs=long \
          {input.fasta} {input.antigens} > {output.paf}
        python scripts/map_vaccine_antigens.py \
          --fasta {input.antigens} \
          --paf {output.paf} \
          --gff {input.gff} \
          --out-selected {output.selected} \
          --out-review {output.review} \
          --min-identity {config[antigens][min_identity]} \
          --min-coverage {config[antigens][min_coverage]} \
          --score-margin {config[antigens][score_margin]}
        """


rule antigen_variant_analysis:
    input:
        antigens=RESULTS / "{genome}" / "antigens" / "antigen_loci.tsv",
        variants=RESULTS / "{genome}" / "annotate" / "variants.tsv",
        frequencies=RESULTS / "{genome}" / "popgen" / "per_site_allele_frequency_divergence.tsv",
        fst=RESULTS / "{genome}" / "popgen" / "weir_fst.weir.fst",
    output:
        tsv=RESULTS / "{genome}" / "antigens" / "antigen_population_SNPs.tsv",
    shell:
        """
        python scripts/antigen_variant_analysis.py \
          --antigens {input.antigens} \
          --variants {input.variants} \
          --frequencies {input.frequencies} \
          --fst {input.fst} \
          --out {output.tsv}
        """


