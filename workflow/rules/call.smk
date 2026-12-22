"""GATK HaplotypeCaller GVCF scatter-gather + joint genotyping + hard filters."""


rule haplotypecaller_gvcf_shard:
    input:
        bam=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.split.bam",
        bai=RESULTS / "{genome}" / "gatk" / "{sample}" / "{sample}.split.bai",
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
        fai=RESOURCES / "genomes" / "{genome}" / "genome.fna.fai",
        dict=RESOURCES / "genomes" / "{genome}" / "genome.dict",
        # Depend on the shard intervals themselves (not scatter/done.txt) so a
        # make_exon_bed retouch of done.txt does not invalidate finished GVCFs.
        intervals=RESOURCES / "genomes" / "{genome}" / "scatter" / "shard_{shard}.intervals",
    output:
        gvcf=RESULTS / "{genome}" / "variants" / "gvcf" / "{sample}" / "shard_{shard}.g.vcf.gz",
        tbi=RESULTS / "{genome}" / "variants" / "gvcf" / "{sample}" / "shard_{shard}.g.vcf.gz.tbi",
    params:
        scratch=lambda w: (
            SCRATCH_ROOT
            / "gatk"
            / "haplotypecaller"
            / w.genome
            / w.sample
            / f"shard_{w.shard}"
        ),
    threads: 2
    resources:
        mem_mb=MEM_GATK,
        gatk_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gvcf})
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        {ENV_SEL} && gatk --java-options "-Xmx{JAVA_MEM}g -Djava.io.tmpdir=$scratch" HaplotypeCaller \
          -R {input.fasta} \
          -I {input.bam} \
          -O {output.gvcf} \
          -L {input.intervals} \
          -ERC GVCF \
          --dont-use-soft-clipped-bases \
          --standard-min-confidence-threshold-for-calling 20
        rm -rf "$scratch"
        trap - EXIT
        """


rule gather_sample_gvcf:
    input:
        gvcfs=expand(
            RESULTS / "{{genome}}" / "variants" / "gvcf" / "{{sample}}" / "shard_{shard}.g.vcf.gz",
            shard=SHARDS,
        ),
    output:
        gvcf=RESULTS / "{genome}" / "variants" / "gvcf" / "{sample}.g.vcf.gz",
        tbi=RESULTS / "{genome}" / "variants" / "gvcf" / "{sample}.g.vcf.gz.tbi",
    params:
        scratch=lambda w: SCRATCH_ROOT / "gatk" / "gather_gvcf" / w.genome / w.sample,
    resources:
        mem_mb=MEM_GATK_GATHER,
        gatk_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gvcf})
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        INPUTS=""
        for f in {input.gvcfs}; do INPUTS="$INPUTS -I $f"; done
        # Shards are balanced by total bases, so each one spans the whole genome.
        # MergeVcfs does a k-way merge in dictionary order; GatherVcfs only
        # concatenates and requires contiguous, ordered inputs.
        {ENV_SEL} && gatk --java-options "-Xmx{JAVA_MEM}g -Djava.io.tmpdir=$scratch" MergeVcfs \
          $INPUTS -O {output.gvcf}
        {ENV_CORE} && tabix -f -p vcf {output.gvcf}
        rm -rf "$scratch"
        trap - EXIT
        """


rule genomicsdb_import_shard:
    input:
        gvcfs=expand(
            RESULTS / "{{genome}}" / "variants" / "gvcf" / "{sample}.g.vcf.gz",
            sample=SAMPLE_IDS,
        ),
        intervals=RESOURCES / "genomes" / "{genome}" / "scatter" / "shard_{shard}.intervals",
    output:
        done=EXT4_WORK_ROOT / "genomicsdb" / "{genome}" / "shard_{shard}" / ".done",
    params:
        db=lambda w: EXT4_WORK_ROOT / "genomicsdb" / w.genome / f"shard_{w.shard}",
        sample_map=lambda w: (
            EXT4_WORK_ROOT / "genomicsdb" / w.genome / f"shard_{w.shard}.sample_map"
        ),
        scratch=lambda w: (
            SCRATCH_ROOT / "gatk" / "genomicsdb" / w.genome / f"shard_{w.shard}"
        ),
    threads: 4
    resources:
        mem_mb=MEM_GATK,
        gatk_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {params.db})
        rm -rf {params.db}
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        : > {params.sample_map}
        for f in {input.gvcfs}; do
          sid=$(basename "$f" .g.vcf.gz)
          printf '%s\\t%s\\n' "$sid" "$f" >> {params.sample_map}
        done
        {ENV_SEL} && gatk --java-options "-Xmx{JAVA_MEM}g -Djava.io.tmpdir=$scratch" GenomicsDBImport \
          --sample-name-map {params.sample_map} \
          --genomicsdb-workspace-path {params.db} \
          -L {input.intervals} \
          --reader-threads {threads} \
          --batch-size 50
        touch {output.done}
        rm -rf "$scratch"
        trap - EXIT
        """


rule genotype_gvcfs_shard:
    input:
        done=EXT4_WORK_ROOT / "genomicsdb" / "{genome}" / "shard_{shard}" / ".done",
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
        intervals=RESOURCES / "genomes" / "{genome}" / "scatter" / "shard_{shard}.intervals",
    output:
        vcf=RESULTS / "{genome}" / "variants" / "joint" / "shard_{shard}.vcf.gz",
        tbi=RESULTS / "{genome}" / "variants" / "joint" / "shard_{shard}.vcf.gz.tbi",
    params:
        db=lambda w: EXT4_WORK_ROOT / "genomicsdb" / w.genome / f"shard_{w.shard}",
        scratch=lambda w: (
            SCRATCH_ROOT / "gatk" / "genotype" / w.genome / f"shard_{w.shard}"
        ),
    resources:
        mem_mb=MEM_GATK,
        gatk_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.vcf})
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        {ENV_SEL} && gatk --java-options "-Xmx{JAVA_MEM}g -Djava.io.tmpdir=$scratch" GenotypeGVCFs \
          -R {input.fasta} \
          -V gendb://{params.db} \
          -O {output.vcf} \
          -L {input.intervals}
        rm -rf "$scratch"
        trap - EXIT
        """


rule gather_joint_vcf:
    input:
        vcfs=expand(
            RESULTS / "{{genome}}" / "variants" / "joint" / "shard_{shard}.vcf.gz",
            shard=SHARDS,
        ),
    output:
        vcf=RESULTS / "{genome}" / "variants" / "joint.raw.vcf.gz",
        tbi=RESULTS / "{genome}" / "variants" / "joint.raw.vcf.gz.tbi",
    params:
        scratch=lambda w: SCRATCH_ROOT / "gatk" / "gather_joint" / w.genome,
    resources:
        mem_mb=MEM_GATK_GATHER,
        gatk_slot=1,
    shell:
        """
        set -euo pipefail
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        INPUTS=""
        for f in {input.vcfs}; do INPUTS="$INPUTS -I $f"; done
        # Same non-contiguous shard layout as gather_sample_gvcf: merge, don't concatenate.
        {ENV_SEL} && gatk --java-options "-Xmx{JAVA_MEM}g -Djava.io.tmpdir=$scratch" MergeVcfs \
          $INPUTS -O {output.vcf}
        {ENV_CORE} && tabix -f -p vcf {output.vcf}
        rm -rf "$scratch"
        trap - EXIT
        """


rule filter_hc_vcf:
    input:
        vcf=RESULTS / "{genome}" / "variants" / "joint.raw.vcf.gz",
        mask=RESOURCES / "genomes" / "{genome}" / "callable_mask.bed",
    output:
        vcf=RESULTS / "{genome}" / "variants" / "hc.vcf.gz",
        tbi=RESULTS / "{genome}" / "variants" / "hc.vcf.gz.tbi",
    params:
        min_dp=MIN_DP,
        max_miss=MAX_MISS,
        qd=config["thresholds"]["qd"],
        fs=config["thresholds"]["fs"],
        sor=config["thresholds"]["sor_snp"],
        mq=config["thresholds"]["mq"],
        cluster_window=config["thresholds"]["cluster_window"],
        cluster_size=config["thresholds"]["cluster_size"],
        scratch=lambda w: SCRATCH_ROOT / "gatk" / "filter" / w.genome,
    shell:
        """
        set -euo pipefail
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        python scripts/filter_gatk_vcf.py \
          --in {input.vcf} \
          --out "$scratch/hc.vcf" \
          --min-dp {params.min_dp} \
          --max-missing {params.max_miss} \
          --qd {params.qd} \
          --fs {params.fs} \
          --sor {params.sor} \
          --mq {params.mq} \
          --cluster-window {params.cluster_window} \
          --cluster-size {params.cluster_size} \
          --mask-bed {input.mask}
        {ENV_CORE} && bgzip -c "$scratch/hc.vcf" > {output.vcf}
        {ENV_CORE} && tabix -f -p vcf {output.vcf}
        rm -rf "$scratch"
        trap - EXIT
        """


rule core_qc_summary:
    input:
        vcf=RESULTS / "{genome}" / "variants" / "hc.vcf.gz",
        host=RESULTS / "host" / "host_depletion_summary.json",
        logs=expand(
            RESULTS / "{{genome}}" / "align" / "{sample}" / "Log.final.out",
            sample=SAMPLE_IDS,
        ),
    output:
        json=RESULTS / "{genome}" / "variants" / "core_qc_summary.json",
    params:
        titv_low=config["thresholds"]["titv_warn_low"],
        titv_high=config["thresholds"]["titv_warn_high"],
    shell:
        """
        python scripts/core_qc_summary.py \
          --genome {wildcards.genome} \
          --host-summary {input.host} \
          --align-root results/{wildcards.genome}/align \
          --hc-vcf {input.vcf} \
          --out {output.json} \
          --titv-warn-low {params.titv_low} \
          --titv-warn-high {params.titv_high}
        """
