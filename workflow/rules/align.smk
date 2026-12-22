"""STAR two-pass stranded alignment (one job at a time — large genome)."""


rule star_align:
    input:
        r1=RESULTS / "host" / "depleted" / "{sample}" / "{sample}_1.fastq.gz",
        r2=RESULTS / "host" / "depleted" / "{sample}" / "{sample}_2.fastq.gz",
        index=ancient(EXT4_WORK_ROOT / "star_index" / "{genome}" / ".complete"),
    output:
        bam=RESULTS / "{genome}" / "align" / "{sample}" / "{sample}.sorted.bam",
        bai=RESULTS / "{genome}" / "align" / "{sample}" / "{sample}.sorted.bam.bai",
        log=RESULTS / "{genome}" / "align" / "{sample}" / "Log.final.out",
    params:
        genome_dir=lambda w: EXT4_WORK_ROOT / "star_index" / w.genome,
        out_prefix=lambda w: RESULTS / w.genome / "align" / w.sample / "",
        batch=lambda w: batch_of(w.sample),
        scratch=lambda w: SCRATCH_ROOT / "star" / w.genome / w.sample,
    threads: THREADS
    resources:
        heavy_slot=1,
        star_slot=1,
        mem_mb=MEM_HEAVY,
    # limitBAMsortRAM baked in (not params) so primary ~31 GB index + sort fits 54 GB.
    shell:
        f"""
        set -euo pipefail
        mkdir -p $(dirname {{output.bam}})
        rm -rf {{params.scratch}}
        mkdir -p $(dirname {{params.scratch}})
        {{ENV_CORE}} && STAR \\
          --runThreadN {{threads}} \\
          --genomeDir {{params.genome_dir}} \\
          --readFilesIn {{input.r1}} {{input.r2}} \\
          --readFilesCommand zcat \\
          --outSAMtype BAM SortedByCoordinate \\
          --outFileNamePrefix {{params.out_prefix}} \\
          --outTmpDir {{params.scratch}} \\
          --limitBAMsortRAM {STAR_BAM_SORT_RAM} \\
          --twopassMode Basic \\
          --sjdbOverhang 100 \\
          --outSAMattrRGline ID:{{wildcards.sample}} SM:{{wildcards.sample}} LB:{{params.batch}} PL:ILLUMINA \\
          --outSAMstrandField intronMotif \\
          --outFilterIntronStrands RemoveInconsistentStrands \\
          --outFilterIntronMotifs RemoveNoncanonicalUnannotated \\
          --outFilterMismatchNoverReadLmax 0.04 \\
          --outFilterMultimapNmax 20 \\
          --alignIntronMax 500000 \\
          --outSAMunmapped Within \\
          --outSAMattributes NH HI AS NM MD
        mv -f {{params.out_prefix}}Aligned.sortedByCoord.out.bam {{output.bam}}
        cp -f {{params.out_prefix}}Log.final.out {{output.log}}
        {{ENV_CORE}} && samtools index -@ 4 {{output.bam}}
        rm -rf {{params.scratch}}
        """


rule mark_duplicates:
    input:
        bam=RESULTS / "{genome}" / "align" / "{sample}" / "{sample}.sorted.bam",
    output:
        bam=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.markdup.bam",
        metrics=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.markdup.metrics.txt",
    params:
        scratch=lambda w: SCRATCH_ROOT / "markdup" / w.genome / w.sample,
    threads: 4
    resources:
        mem_mb=MEM_GATK,
        gatk_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.bam})
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        # Spill early: secondary BAMs can hold millions of unmatched pairs in RAM
        # on unplaced scaffolds (NW_*), which OOMs a 16g heap before mates resolve.
        {ENV_SEL} && gatk --java-options "-Xmx{JAVA_MEM}g -Djava.io.tmpdir=$scratch" MarkDuplicates \
          -I {input.bam} \
          -O {output.bam} \
          -M {output.metrics} \
          --TMP_DIR "$scratch" \
          --MAX_RECORDS_IN_RAM 500000 \
          --CREATE_INDEX true \
          --VALIDATION_STRINGENCY SILENT
        rm -rf "$scratch"
        trap - EXIT
        """


rule split_ncigar:
    input:
        bam=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.markdup.bam",
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
        fai=RESOURCES / "genomes" / "{genome}" / "genome.fna.fai",
        dict=RESOURCES / "genomes" / "{genome}" / "genome.dict",
    output:
        bam=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.split.bam",
        bai=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.split.bai",
    params:
        scratch=lambda w: SCRATCH_ROOT / "gatk" / "split_ncigar" / w.genome / w.sample,
    threads: 4
    resources:
        mem_mb=MEM_GATK,
        gatk_slot=1,
    shell:
        """
        set -euo pipefail
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        {ENV_SEL} && gatk --java-options "-Xmx{JAVA_MEM}g -Djava.io.tmpdir=$scratch" SplitNCigarReads \
          -R {input.fasta} \
          -I {input.bam} \
          -O {output.bam} \
          --create-output-bam-index true
        rm -rf "$scratch"
        trap - EXIT
        """
