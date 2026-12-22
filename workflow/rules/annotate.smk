"""SnpEff annotation + Ti/Tv / editing tags + VGSC positive-control check."""


rule snpeff_build:
    input:
        fasta=RESOURCES / "genomes" / "{genome}" / "genome.fna",
        gff=RESOURCES / "genomes" / "{genome}" / "annotation.gff",
    output:
        done=EXT4_WORK_ROOT / "snpeff" / "{genome}" / "done.txt",
    params:
        dbname=lambda w: f"rmi_{w.genome}",
        dbdir=lambda w: EXT4_WORK_ROOT / "snpeff" / w.genome,
        xmx=SNPEFF_XMX,
    resources:
        mem_mb=MEM_SNPEFF,
        heavy_slot=1,
    shell:
        """
        set -euo pipefail
        rm -rf {params.dbdir}
        mkdir -p {params.dbdir}/data/{params.dbname}
        cp -f {input.fasta} {params.dbdir}/data/{params.dbname}/sequences.fa
        cp -f {input.gff} {params.dbdir}/data/{params.dbname}/genes.gff
        conf={params.dbdir}/snpEff.config
        # snpEff resolves -dataDir relative to the config file directory; use absolute path.
        datadir=$(cd {params.dbdir}/data && pwd)
        echo "{params.dbname}.genome : Rhipicephalus_microplus_{wildcards.genome}" > "$conf"
        echo "{params.dbname}.codonTable : Standard" >> "$conf"
        # GFF3-only builds lack cds.fa/protein.fa; skip those integrity checks.
        # Conda wrapper defaults to -Xmx1g; pass -Xmx before subcommand so JVM opts are applied.
        {ENV_ANN} && snpEff -Xmx{params.xmx} build -gff3 -v -noCheckCds -noCheckProtein -c "$conf" -dataDir "$datadir" {params.dbname}
        touch {output.done}
        """


rule snpeff_ann:
    input:
        vcf=RESULTS / "{genome}" / "variants" / "hc.vcf.gz",
        db=EXT4_WORK_ROOT / "snpeff" / "{genome}" / "done.txt",
    output:
        vcf=RESULTS / "{genome}" / "annotate" / "hc.snpeff.vcf.gz",
    params:
        dbname=lambda w: f"rmi_{w.genome}",
        dbdir=lambda w: EXT4_WORK_ROOT / "snpeff" / w.genome,
        scratch=lambda w: SCRATCH_ROOT / "snpeff" / w.genome / "annotate",
        xmx=SNPEFF_XMX,
    resources:
        mem_mb=MEM_SNPEFF,
        heavy_slot=1,
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.vcf})
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        conf={params.dbdir}/snpEff.config
        datadir=$(cd {params.dbdir}/data && pwd)
        {ENV_ANN} && snpEff -Xmx{params.xmx} -c "$conf" -dataDir "$datadir" -v {params.dbname} {input.vcf} > "$scratch/hc.snpeff.vcf"
        {ENV_CORE} && bgzip -c "$scratch/hc.snpeff.vcf" > {output.vcf}
        {ENV_CORE} && tabix -f -p vcf {output.vcf}
        rm -rf "$scratch"
        trap - EXIT
        """


rule tag_variants:
    input:
        vcf=RESULTS / "{genome}" / "annotate" / "hc.snpeff.vcf.gz",
    output:
        vcf=RESULTS / "{genome}" / "annotate" / "hc.tagged.vcf.gz",
        tsv=RESULTS / "{genome}" / "annotate" / "variants.tsv",
    params:
        scratch=lambda w: SCRATCH_ROOT / "snpeff" / w.genome / "tag",
    shell:
        """
        set -euo pipefail
        scratch={params.scratch}
        rm -rf "$scratch"
        mkdir -p "$scratch"
        trap 'rm -rf "$scratch"' EXIT
        python scripts/tag_variants.py \
          --in {input.vcf} \
          --out-vcf "$scratch/hc.tagged.vcf" \
          --out-tsv {output.tsv}
        {ENV_CORE} && bgzip -c "$scratch/hc.tagged.vcf" > {output.vcf}
        {ENV_CORE} && tabix -f -p vcf {output.vcf}
        rm -rf "$scratch"
        trap - EXIT
        """


rule vgsc_positive_control:
    input:
        tsv=RESULTS / "{genome}" / "annotate" / "variants.tsv",
    output:
        report=RESULTS / "{genome}" / "annotate" / "vgsc_positive_control.json",
    params:
        sites=config.get("vgsc_positive_control", []),
    run:
        import json
        from pathlib import Path
        sites = params.sites
        found = []
        if sites:
            rows = Path(input.tsv).read_text(encoding="utf-8").splitlines()[1:]
            keys = {tuple(r.split("\t")[:4]) for r in rows if r}
            for s in sites:
                key = (str(s["chrom"]), str(s["pos"]), s["ref"], s["alt"])
                found.append({"site": s, "found": key in keys})
        report = {
            "n_configured": len(sites),
            "results": found,
            "note": "Add VGSC coordinates to config.vgsc_positive_control when known for this assembly.",
        }
        Path(output.report).write_text(json.dumps(report, indent=2), encoding="utf-8")
