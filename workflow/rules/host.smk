"""Kraken2 screen (optional DB) + BBMap host depletion for BOTH populations."""


rule kraken2_screen:
    input:
        r1=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_1.fastq.gz",
        r2=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_2.fastq.gz",
    output:
        report=RESULTS / "host" / "kraken2" / "{sample}.report.txt",
        out=RESULTS / "host" / "kraken2" / "{sample}.kraken.out",
    params:
        db=config["paths"]["kraken2_db"],
    threads: 8
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.report})
        if [ -d "{params.db}" ] && [ -f "{params.db}/hash.k2d" ]; then
          {ENV_CORE} && kraken2 --db {params.db} --threads {threads} --paired \
            --report {output.report} --output {output.out} \
            {input.r1} {input.r2}
        else
          echo "ERROR: Kraken2 database missing at {params.db}" >&2
          exit 2
        fi
        """


rule host_deplete:
    """Map to B. taurus; keep unmapped PE reads (all populations)."""
    input:
        r1=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_1.fastq.gz",
        r2=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_2.fastq.gz",
        idx=RESOURCES / "host" / "bbmap_index.done",
        fastp_json=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}.fastp.json",
        kraken_report=RESULTS / "host" / "kraken2" / "{sample}.report.txt",
    output:
        r1=RESULTS / "host" / "depleted" / "{sample}" / "{sample}_1.fastq.gz",
        r2=RESULTS / "host" / "depleted" / "{sample}" / "{sample}_2.fastq.gz",
        stats=RESULTS / "host" / "depleted" / "{sample}.host_stats.tsv",
    params:
        path=RESOURCES / "host" / "bbmap_index",
        outdir=lambda w: RESULTS / "host" / "depleted" / w.sample,
        xmx=HOST_BBMAP_XMX,
    threads: HOST_BBMAP_THREADS
    resources:
        mem_mb=MEM_HOST,
        host_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        # Keep large uncompressed intermediates on WSL ext4, not /mnt/q (9p).
        scratch="$SNPS_LINUX_TMP/host/{wildcards.sample}"
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        # Drop stale official outputs from killed runs so restart is clean.
        rm -f {output.r1} {output.r2} {output.stats}
        {ENV_ASM} && bbmap.sh -Xmx{params.xmx} \
          in={input.r1} in2={input.r2} \
          path={params.path} \
          outu="$scratch/unmapped#.fq" \
          outm="$scratch/hostmap#.fq" \
          threads={threads} \
          minid=0.95 \
          maxindel=20 \
          ambiguous=best \
          2> {params.outdir}/bbmap.log
        gzip -c "$scratch/unmapped1.fq" > {output.r1}
        gzip -c "$scratch/unmapped2.fq" > {output.r2}
        python scripts/host_stats_from_bbmap.py \
          --sample {wildcards.sample} \
          --kept-r1 {output.r1} \
          --fastp-json {input.fastp_json} \
          --out {output.stats}
        rm -rf "$scratch"
        trap - EXIT
        """


rule host_summary:
    input:
        expand(RESULTS / "host" / "depleted" / "{sample}.host_stats.tsv", sample=SAMPLE_IDS),
    output:
        json=RESULTS / "host" / "host_depletion_summary.json",
        tsv=RESULTS / "host" / "host_depletion_summary.tsv",
    shell:
        """
        python scripts/host_depletion_summary.py \
          --stats-glob-dir results/host/depleted \
          --samples {config[samples_tsv]} \
          --out {output.json}
        """
