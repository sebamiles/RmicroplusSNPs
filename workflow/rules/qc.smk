"""FastQC + fastp + MultiQC."""


rule fastp_trim:
    input:
        r1=fq1,
        r2=fq2,
    output:
        r1=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_1.fastq.gz",
        r2=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_2.fastq.gz",
        html=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}.fastp.html",
        json=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}.fastp.json",
    threads: 8
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.r1})
        {ENV_CORE} && fastp \
          -i {input.r1} -I {input.r2} \
          -o {output.r1} -O {output.r2} \
          -h {output.html} -j {output.json} \
          --detect_adapter_for_pe \
          --qualified_quality_phred 20 \
          --length_required 50 \
          --trim_poly_g \
          --thread {threads}
        """


rule fastqc_trimmed:
    input:
        r1=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_1.fastq.gz",
        r2=RESULTS / "qc" / "fastp" / "{sample}" / "{sample}_2.fastq.gz",
    output:
        done=RESULTS / "qc" / "fastqc" / "{sample}" / "done.txt",
    params:
        outdir=lambda w: RESULTS / "qc" / "fastqc" / w.sample,
    threads: 4
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        {ENV_CORE} && fastqc -t {threads} -o {params.outdir} {input.r1} {input.r2}
        touch {output.done}
        """


rule multiqc_qc:
    input:
        expand(RESULTS / "qc" / "fastp" / "{sample}" / "{sample}.fastp.json", sample=SAMPLE_IDS),
        expand(RESULTS / "qc" / "fastqc" / "{sample}" / "done.txt", sample=SAMPLE_IDS),
    output:
        html=RESULTS / "qc" / "multiqc" / "multiqc_report.html",
    params:
        indir=RESULTS / "qc",
        outdir=RESULTS / "qc" / "multiqc",
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        {ENV_CORE} && multiqc -f -o {params.outdir} {params.indir}
        """
