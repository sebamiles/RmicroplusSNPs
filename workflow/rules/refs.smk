"""Download and index tick genomes + host reference."""


rule download_genome:
    output:
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
        gff=RESOURCES / "genomes" / "{genome}" / "annotation.gff",
        gtf=RESOURCES / "genomes" / "{genome}" / "annotation.gtf",
        protein=RESOURCES / "genomes" / "{genome}" / "protein.faa",
        done=RESOURCES / "genomes" / "{genome}" / "download.done",
    params:
        fasta_url=lambda w: REFCFG[w.genome]["fasta_url"],
        gff_url=lambda w: REFCFG[w.genome]["gff_url"],
        gtf_url=lambda w: REFCFG[w.genome]["gtf_url"],
        protein_url=lambda w: REFCFG[w.genome]["protein_url"],
        outdir=lambda w: genome_dir(w.genome),
    threads: 2
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        bash scripts/download_url.sh "{params.fasta_url}" {output.fasta}.gz
        bash scripts/download_url.sh "{params.gff_url}" {output.gff}.gz
        bash scripts/download_url.sh "{params.gtf_url}" {output.gtf}.gz
        bash scripts/download_url.sh "{params.protein_url}" {output.protein}.gz
        gunzip -f {output.fasta}.gz
        gunzip -f {output.gff}.gz
        gunzip -f {output.gtf}.gz
        gunzip -f {output.protein}.gz
        touch {output.done}
        """


rule download_host:
    output:
        fasta=RESOURCES / "host" / "GCF_002263795.3_ARS-UCD2.0_genomic.fna",
        done=RESOURCES / "host" / "download.done",
    params:
        url=config["references"]["host"]["fasta_url"],
    threads: 2
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.fasta})
        curl -L --retry 5 --retry-delay 5 -o {output.fasta}.gz "{params.url}"
        gunzip -f {output.fasta}.gz
        touch {output.done}
        """


rule clean_gtf:
    input:
        gtf=RESOURCES / "genomes" / "{genome}" / "annotation.gtf",
    output:
        gtf=RESOURCES / "genomes" / "{genome}" / "annotation.clean.gtf",
    shell:
        """
        python scripts/clean_gtf.py --in {input.gtf} --out {output.gtf}
        """


rule index_fasta:
    input:
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
    output:
        fai=RESOURCES / "genomes" / "{genome}" / "genome.fna.fai",
        dict=RESOURCES / "genomes" / "{genome}" / "genome.dict",
    threads: 4
    shell:
        """
        set -euo pipefail
        {ENV_CORE} && samtools faidx {input.fasta}
        {ENV_SEL} && gatk CreateSequenceDictionary -R {input.fasta} -O {output.dict}
        """


rule make_exon_bed:
    input:
        gtf=RESOURCES / "genomes" / "{genome}" / "annotation.clean.gtf",
        fai=RESOURCES / "genomes" / "{genome}" / "genome.fna.fai",
    output:
        bed=RESOURCES / "genomes" / "{genome}" / "exons.padded.bed",
        scatter_done=RESOURCES / "genomes" / "{genome}" / "scatter" / "done.txt",
        intervals=expand(
            RESOURCES / "genomes" / "{{genome}}" / "scatter" / "shard_{shard}.intervals",
            shard=SHARDS,
        ),
        beds=expand(
            RESOURCES / "genomes" / "{{genome}}" / "scatter" / "shard_{shard}.bed",
            shard=SHARDS,
        ),
    params:
        scatter_dir=lambda w: genome_dir(w.genome) / "scatter",
        pad=EXON_PAD,
        n=SCATTER_N,
    shell:
        """
        python scripts/make_exon_bed.py \
          --ann {input.gtf} \
          --fai {input.fai} \
          --out-bed {output.bed} \
          --pad {params.pad} \
          --scatter-n {params.n} \
          --scatter-dir {params.scatter_dir}
        touch {output.scatter_done}
        """


rule star_index:
    input:
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
        gtf=RESOURCES / "genomes" / "{genome}" / "annotation.clean.gtf",
    output:
        # Marker only — do not use Genome as the sole output or Snakemake may
        # delete it before the job runs when code/params metadata changes.
        done=RESOURCES / "genomes" / "{genome}" / "STAR_index.done",
    params:
        outdir=lambda w: star_index(w.genome),
        genome=lambda w: star_index(w.genome) / "Genome",
        sa_bases=14,
    threads: THREADS
    resources:
        heavy_slot=1,
        mem_mb=MEM_HEAVY,
    shell:
        f"""
        set -euo pipefail
        mkdir -p {{params.outdir}}
        if [ -s {{params.genome}} ] && [ -s {{params.outdir}}/SA ]; then
          echo "STAR index already built for {{wildcards.genome}}; skipping genomeGenerate"
          touch {{output.done}}
          exit 0
        fi
        {{ENV_CORE}} && STAR --runMode genomeGenerate \\
          --runThreadN {{threads}} \\
          --genomeDir {{params.outdir}} \\
          --genomeFastaFiles {{input.fasta}} \\
          --sjdbGTFfile {{input.gtf}} \\
          --sjdbOverhang 100 \\
          --genomeSAindexNbases {{params.sa_bases}} \\
          --limitGenomeGenerateRAM {STAR_RAM}
        touch {{output.done}}
        """


rule stage_star_index:
    """Copy the persistent STAR index from Q: to durable WSL ext4 once."""
    input:
        done=RESOURCES / "genomes" / "{genome}" / "STAR_index.done",
    output:
        done=EXT4_WORK_ROOT / "star_index" / "{genome}" / ".complete",
    params:
        source=lambda w: star_index(w.genome),
        dest=lambda w: EXT4_WORK_ROOT / "star_index" / w.genome,
    threads: 2
    resources:
        star_slot=1,
        mem_mb=1000,
    shell:
        """
        set -euo pipefail
        tmp="{params.dest}.tmp"
        rm -rf "$tmp"
        mkdir -p "$tmp"
        cp -a {params.source}/. "$tmp/"
        test -s "$tmp/Genome"
        test -s "$tmp/SA"
        rm -rf {params.dest}
        mv "$tmp" {params.dest}
        touch {output.done}
        """


rule index_host_bbmap:
    input:
        fasta=RESOURCES / "host" / "GCF_002263795.3_ARS-UCD2.0_genomic.fna",
    output:
        done=RESOURCES / "host" / "bbmap_index.done",
    params:
        path=RESOURCES / "host" / "bbmap_index",
        xmx=HOST_BBMAP_XMX,
    threads: HOST_BBMAP_THREADS
    resources:
        mem_mb=MEM_HOST,
        host_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p {params.path}
        if [ -f {params.path}/ref/genome/1/summary.txt ]; then
          echo "BBMap host index already built; skipping ref= indexing"
        else
          {ENV_ASM} && bbmap.sh -Xmx{params.xmx} ref={input.fasta} path={params.path} threads={threads}
        fi
        touch {output.done}
        """
