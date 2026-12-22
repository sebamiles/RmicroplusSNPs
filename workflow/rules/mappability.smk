"""GenMap mappability → exon∩unique callable mask per genome."""


rule genmap_index:
    input:
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
    output:
        done=RESOURCES / "genomes" / "{genome}" / "genmap" / "index.done",
    params:
        idx=lambda w: RESOURCES / "genomes" / w.genome / "genmap" / "index",
    threads: 8
    resources:
        mem_mb=MEM_GENMAP,
        genmap_slot=1,
    shell:
        """
        set -euo pipefail
        # GenMap requires -I to not exist yet; mkdir of the index path itself breaks indexing.
        mkdir -p $(dirname {params.idx})
        rm -rf {params.idx}
        {ENV_CORE} && genmap index -F {input.fasta} -I {params.idx}
        touch {output.done}
        """


rule stage_genmap_index:
    """Copy the GenMap index to durable ext4 for fast mapping."""
    input:
        done=RESOURCES / "genomes" / "{genome}" / "genmap" / "index.done",
    output:
        done=EXT4_WORK_ROOT / "genmap" / "{genome}" / "index.done",
    params:
        source=lambda w: RESOURCES / "genomes" / w.genome / "genmap" / "index",
        dest=lambda w: EXT4_WORK_ROOT / "genmap" / w.genome / "index",
    resources:
        mem_mb=1000,
        genmap_slot=1,
    shell:
        """
        set -euo pipefail
        tmp="{params.dest}.tmp"
        rm -rf "$tmp"
        mkdir -p "$tmp"
        cp -a {params.source}/. "$tmp/"
        test -n "$(ls -A "$tmp")"
        rm -rf {params.dest}
        mkdir -p $(dirname {params.dest})
        mv "$tmp" {params.dest}
        touch {output.done}
        """


rule genmap_map:
    input:
        done=ancient(EXT4_WORK_ROOT / "genmap" / "{genome}" / "index.done"),
    output:
        bedgraph=RESOURCES / "genomes" / "{genome}" / "genmap" / "mappability.bedgraph",
    params:
        idx=lambda w: EXT4_WORK_ROOT / "genmap" / w.genome / "index",
        outdir=lambda w: SCRATCH_ROOT / "genmap" / w.genome / "map",
        k=config["mappability"]["k"],
        e=config["mappability"]["e"],
    threads: 8
    resources:
        mem_mb=MEM_GENMAP,
        genmap_slot=1,
    shell:
        """
        set -euo pipefail
        rm -rf {params.outdir}
        mkdir -p {params.outdir}
        trap 'rm -rf {params.outdir}' EXIT
        {ENV_CORE} && genmap map -K {params.k} -E {params.e} \
          -I {params.idx} -O {params.outdir} -bg -t
        # GenMap writes <fasta_stem>.bedgraph into -O; normalise name.
        bg=$(ls {params.outdir}/*.bedgraph | head -n 1)
        cp -f "$bg" {output.bedgraph}
        rm -rf {params.outdir}
        trap - EXIT
        """


rule build_callable_mask:
    input:
        exons=RESOURCES / "genomes" / "{genome}" / "exons.padded.bed",
        bedgraph=RESOURCES / "genomes" / "{genome}" / "genmap" / "mappability.bedgraph",
    output:
        bed=RESOURCES / "genomes" / "{genome}" / "callable_mask.bed",
        summary=RESOURCES / "genomes" / "{genome}" / "callable_mask_summary.json",
    params:
        min_score=config["mappability"]["min_score"],
    resources:
        mem_mb=MEM_CALLABLE,
    shell:
        """
        python scripts/build_callable_mask.py \
          --exons {input.exons} \
          --bedgraph {input.bedgraph} \
          --out-bed {output.bed} \
          --out-summary {output.summary} \
          --min-score {params.min_score}
        """
