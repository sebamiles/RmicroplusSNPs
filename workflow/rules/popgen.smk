"""Callability-aware popgen with editing exclusion, batch diagnostics, permutation FST."""


rule prepare_popgen_vcf:
    input:
        vcf=RESULTS / "{genome}" / "variants" / "hc.vcf.gz",
        samples=config["samples_tsv"],
    output:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.pre_edit.vcf.gz",
    shell:
        """
        set -euo pipefail
        python scripts/prepare_popgen_vcf.py \
          --vcf {input.vcf} \
          --samples {input.samples} \
          --out results/{wildcards.genome}/popgen/callable_sites.pre_edit.vcf \
          --min-call-rate 0.8 \
          --min-batch-call 0.5
        {ENV_CORE} && bgzip -f results/{wildcards.genome}/popgen/callable_sites.pre_edit.vcf
        {ENV_CORE} && tabix -f -p vcf {output.vcf}
        """


rule exclude_editing_from_popgen:
    input:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.pre_edit.vcf.gz",
        bed=RESULTS / "{genome}" / "editing" / "editing_sites.bed",
    output:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.vcf.gz",
    shell:
        """
        set -euo pipefail
        if [ "{config[editing][exclude_from_popgen]}" = "True" ] || [ "{config[editing][exclude_from_popgen]}" = "true" ]; then
          python scripts/exclude_editing_sites.py \
            --vcf {input.vcf} \
            --editing-bed {input.bed} \
            --out results/{wildcards.genome}/popgen/callable_sites.vcf
        else
          {ENV_CORE} && gunzip -c {input.vcf} > results/{wildcards.genome}/popgen/callable_sites.vcf
        fi
        {ENV_CORE} && bgzip -f results/{wildcards.genome}/popgen/callable_sites.vcf
        {ENV_CORE} && tabix -f -p vcf {output.vcf}
        """


rule population_lists:
    input:
        samples=config["samples_tsv"],
    output:
        lists=expand(RESULTS / "populations" / "{pop}.txt", pop=POPULATIONS),
        balanced=expand(RESULTS / "populations" / "balanced_{pop}.txt", pop=POPULATIONS),
    shell:
        """
        python scripts/write_population_lists.py --samples {input.samples} --outdir results/populations
        """


rule popgen_analysis:
    input:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.vcf.gz",
        samples=config["samples_tsv"],
    output:
        summary=RESULTS / "{genome}" / "popgen" / "popgen_summary.json",
        pca=RESULTS / "{genome}" / "popgen" / "pca_scores.tsv",
        divergence=RESULTS / "{genome}" / "popgen" / "per_site_allele_frequency_divergence.tsv",
    shell:
        """
        python scripts/popgen_analysis.py \
          --vcf {input.vcf} \
          --samples {input.samples} \
          --outdir results/{wildcards.genome}/popgen \
          --min-call-rate 0.0 \
          --min-batch-call 0.0
        """


rule batch_confounding:
    input:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.vcf.gz",
        samples=config["samples_tsv"],
    output:
        summary=RESULTS / "{genome}" / "popgen" / "batch_confounding_summary.json",
        counts=RESULTS / "{genome}" / "popgen" / "batch_population_counts.tsv",
        pca_balanced=RESULTS / "{genome}" / "popgen" / "pca_scores_balanced.tsv",
    params:
        n_perm=config["permutation"]["n_perm"],
    shell:
        """
        export PYTHONPATH=scripts:${{PYTHONPATH:-}}
        python scripts/batch_confounding_analysis.py \
          --vcf {input.vcf} \
          --samples {input.samples} \
          --outdir results/{wildcards.genome}/popgen \
          --n-perm {params.n_perm}
        """


rule weir_cockerham_fst:
    input:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.vcf.gz",
        pop_a=RESULTS / "populations" / (POP_A + ".txt"),
        pop_b=RESULTS / "populations" / (POP_B + ".txt"),
    output:
        fst=RESULTS / "{genome}" / "popgen" / "weir_fst.weir.fst",
    params:
        prefix=lambda w: RESULTS / w.genome / "popgen" / "weir_fst",
    shell:
        """
        set -euo pipefail
        {ENV_SEL} && vcftools --gzvcf {input.vcf} \
          --weir-fst-pop {input.pop_a} \
          --weir-fst-pop {input.pop_b} \
          --out {params.prefix}
        test -s {output.fst}
        """


rule weir_fst_balanced:
    input:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.vcf.gz",
        pop_a=RESULTS / "populations" / ("balanced_" + POP_A + ".txt"),
        pop_b=RESULTS / "populations" / ("balanced_" + POP_B + ".txt"),
    output:
        fst=RESULTS / "{genome}" / "popgen" / "weir_fst_balanced.weir.fst",
    params:
        prefix=lambda w: RESULTS / w.genome / "popgen" / "weir_fst_balanced",
    shell:
        """
        set -euo pipefail
        {ENV_SEL} && vcftools --gzvcf {input.vcf} \
          --weir-fst-pop {input.pop_a} \
          --weir-fst-pop {input.pop_b} \
          --out {params.prefix}
        test -s {output.fst}
        """


rule permutation_fst:
    input:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.vcf.gz",
        samples=config["samples_tsv"],
        fst=RESULTS / "{genome}" / "popgen" / "weir_fst.weir.fst",
        variants=RESULTS / "{genome}" / "annotate" / "variants.tsv",
    output:
        sites=RESULTS / "{genome}" / "popgen" / "permutation_fst_sites.tsv",
        genes=RESULTS / "{genome}" / "popgen" / "permutation_fst_genes.tsv",
        summary=RESULTS / "{genome}" / "popgen" / "permutation_fst_summary.json",
    params:
        n_perm=config["permutation"]["n_perm"],
        fdr=config["permutation"]["fdr_alpha"],
        rarefy="--rarefy" if config["permutation"]["rarefy"] else "",
    shell:
        """
        export PYTHONPATH=scripts:${{PYTHONPATH:-}}
        python scripts/permutation_fst.py \
          --vcf {input.vcf} \
          --samples {input.samples} \
          --weir-fst {input.fst} \
          --variants {input.variants} \
          --outdir results/{wildcards.genome}/popgen \
          --n-perm {params.n_perm} \
          --fdr-alpha {params.fdr} \
          {params.rarefy}
        """


rule plink_export:
    input:
        vcf=RESULTS / "{genome}" / "popgen" / "callable_sites.vcf.gz",
    output:
        bed=RESULTS / "{genome}" / "popgen" / "plink" / "hc.bed",
        bim=RESULTS / "{genome}" / "popgen" / "plink" / "hc.bim",
        fam=RESULTS / "{genome}" / "popgen" / "plink" / "hc.fam",
    params:
        prefix=lambda w: RESULTS / w.genome / "popgen" / "plink" / "hc",
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.bed})
        {ENV_SEL} && plink2 --vcf {input.vcf} --make-bed \
          --allow-extra-chr \
          --set-missing-var-ids @:#:\\$r:\\$a \
          --out {params.prefix}
        awk 'BEGIN{{OFS="\\t"}}{{$1=1;print}}' {output.bim} > {output.bim}.tmp
        mv {output.bim}.tmp {output.bim}
        """


rule admixture_k:
    input:
        bed=RESULTS / "{genome}" / "popgen" / "plink" / "hc.bed",
    output:
        q=RESULTS / "{genome}" / "popgen" / "admixture" / "hc.{k}.Q",
        p=RESULTS / "{genome}" / "popgen" / "admixture" / "hc.{k}.P",
    params:
        outdir=lambda w: RESULTS / w.genome / "popgen" / "admixture",
        prefix=lambda w: RESULTS / w.genome / "popgen" / "plink" / "hc",

    wildcard_constraints:
        k="[1-5]",
    threads: 1
    shell:
        """
        set -euo pipefail
        OUTDIR=$(realpath {params.outdir})
        mkdir -p "$OUTDIR"
        cd $(dirname {input.bed})
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
        {ENV_SEL} && admixture --cv -j1 hc.bed {wildcards.k}
        mv hc.{wildcards.k}.Q hc.{wildcards.k}.P "$OUTDIR"/
        test -s "$OUTDIR"/hc.{wildcards.k}.Q
        test -s "$OUTDIR"/hc.{wildcards.k}.P
        """
