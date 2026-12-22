"""RNA-editing candidates (REDItools when available) + exclusion from popgen."""


rule reditools_sample:
    """Per-sample REDItools2 RNA-only scan on SplitNCigar BAMs.

    Uses tools/REDItools2 when present. Falls back to an empty headered table
    if the tool fails; aggregate_editing_sites then uses provisional A>G/T>C
    flags from variants.tsv.
    """
    input:
        bam=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.split.bam",
        bai=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.split.bai",
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
    output:
        table=RESULTS / "{genome}" / "editing" / "reditools" / "{sample}.txt",
    params:
        min_cov=config["editing"]["min_coverage"],
        min_qual=config["editing"]["min_quality"],
        strand=config["editing"].get("strand", 2),
        reditools=config["editing"].get(
            "reditools_py", "tools/REDItools2/src/cineca/reditools.py"
        ),
    threads: 2
    resources:
        mem_mb=MEM_REDITOOLS,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.table})
        RT="{params.reditools}"
        if [ -f "$RT" ]; then
          # REDItools2: -f BAM -r FASTA -o OUT -q min MAPQ -l min column depth -s strand
          python "$RT" \
            -f {input.bam} \
            -r {input.fasta} \
            -o {output.table} \
            -q {params.min_qual} \
            -l {params.min_cov} \
            -s {params.strand} \
            -S \
            || true
        fi
        if [ ! -s {output.table} ]; then
          printf 'Region\\tPosition\\tReference\\tStrand\\tCoverage\\tMeanQ\\tBaseCount[A,C,G,T]\\tAllSubs\\tFrequency\\n' > {output.table}
        fi
        """


rule aggregate_editing_sites:
    input:
        variants=RESULTS / "{genome}" / "annotate" / "variants.tsv",
        reditools=expand(
            RESULTS / "{{genome}}" / "editing" / "reditools" / "{sample}.txt",
            sample=SAMPLE_IDS,
        ),
    output:
        bed=RESULTS / "{genome}" / "editing" / "editing_sites.bed",
        tsv=RESULTS / "{genome}" / "editing" / "editing_candidates.tsv",
        summary=RESULTS / "{genome}" / "editing" / "editing_summary.json",
    params:
        min_cov=config["editing"]["min_coverage"],
        min_qual=config["editing"]["min_quality"],
    shell:
        """
        python scripts/aggregate_editing_sites.py \
          --variants-tsv {input.variants} \
          --reditools {input.reditools} \
          --out-bed {output.bed} \
          --out-tsv {output.tsv} \
          --out-summary {output.summary} \
          --min-coverage {params.min_cov} \
          --min-quality {params.min_qual}
        """


# Backward-compatible alias used by older report wiring
rule editing_candidates:
    input:
        summary=RESULTS / "{genome}" / "editing" / "editing_summary.json",
        tsv=RESULTS / "{genome}" / "editing" / "editing_candidates.tsv",
    output:
        touch=RESULTS / "{genome}" / "editing" / "editing_candidates.done",
    shell:
        "touch {output.touch}"
