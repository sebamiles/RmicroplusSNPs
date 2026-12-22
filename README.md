# RmicroplusSNPs — two-population RNA-seq SNP pipeline

A reproducible Snakemake pipeline for **transcriptome-wide population
genomics from RNA-seq**: compare expressed genetic variation between two
populations (e.g. field vs laboratory), aligned independently to **two reference assemblies** so
conclusions are not tied to one reference.

Miles, S., Parodi, P., Iriarte, A., Rivera-Patron, M., Rial, A., Taborda, N., Menafra, G., Venzal, J. M., Menchaca, A., Chabalgoity, J. A., & Rossi, A. (2026). Transcriptome-wide population genomics of cattle ticks (Rhipicephalus microplus) reveals divergence between laboratory and field populations in Uruguay. bioRxiv. https://doi.org/10.64898/2026.12.09.772788

From paired-end FASTQs and a sample sheet; the pipeline does
QC → contamination screening/host depletion → splice-aware alignment →
GATK RNA-seq joint SNP calling → mappability masking + RNA-editing
exclusion → population-genetic, antigen-mapping and report outputs.
Optional post-core analyses (COI barcoding, LD decay, f3, rarefaction,
population-to-reference divergence, detox/resistance gene panels,
cross-assembly private-allele validation, GO/STRING) live in
`scripts/analyses/`.

## Locked design (defaults — edit `config/config.yaml`)

- Library: totalRNA stranded, PE, **fr-firststrand**, non-polyA
  (adjust `library:` in config for your protocol: strandedness affects
  editing detection strand handling)
- Fresh FASTQ → STAR two-pass (no BAM reuse), both populations
- Kraken2 custom pathogen screen + BBMap host depletion for **all** populations
- Caller: **GATK** RNA-seq joint GVCFs (scatter-gather over exon intervals);
  no FreeBayes, no BQSR by default
- GenMap mappability mask + REDItools2 A-to-I editing exclusion before popgen
- Populations are the distinct values of the `population` column in your
  sample sheet; the headline contrast is the first two. Batch is a
  diagnostic covariate (balanced-batch contrasts are computed alongside);
  genotypes are never batch-corrected. An optional `subgroup` column holds
  finer labels (e.g. PCA subclusters from a first pass).
- Default references are the two *Rhipicephalus microplus* RefSeq assemblies
  (USDA_Rmic `GCF_043290135.1`, BIME_Rmic_1.3 `GCF_013339725.1`; host
  *Bos taurus* ARS-UCD2.0 `GCF_002263795.3`) — **edit the `references:`
  block in `config/config.yaml` for your organism**; download URLs, labels
  and accessions are all config-driven.
- Envs: existing `smileseq-*` mamba envs via PATH prefix + `GATK_LOCAL_JAR`
  fix (exports in `envs/`); set `SMILESEQ_ENVS_DIR` to your env root.

Step-by-step explanation for non-bioinformaticians: [STEPS.md](STEPS.md).

## Run it on your data

```bash
git clone https://github.com/sebamiles/RmicroplusSNPs.git
cd RmicroplusSNPs

# 1. Environments + one-time databases/tools
export SMILESEQ_ENVS_DIR=/path/to/mamba/envs        # contains smileseq-core, -selection, ...
bash scripts/install_env_gaps.sh                     # clones REDItools2 into tools/ (if needed)
bash scripts/build_kraken2_database.sh               # once: curated Kraken2 DB (edit config/kraken2_references.tsv first)

# 2. Sample sheet (the only input you must create)
cp config/samples.tsv.example config/samples.tsv     # then set fastq_dir/fq1/fq2, population, batch

# 3. Core pipeline
bash scripts/preflight.sh                            # envs, FASTQs, GATK jar, Kraken DB checks
snakemake -s workflow/Snakefile --profile profile -n core_primary   # dry-run
bash scripts/run_pipeline.sh core_primary            # first reference only (recommended first pass)
bash scripts/run_pipeline.sh all                     # both references + popgen/editing/antigens/report

# 4. Optional post-core analyses
bash scripts/analyses/run_analyses.sh coi diversity detox crossmap antigens
```

Phase targets: `core`, `core_primary`, `annotate_all`, `popgen_all`,
`dual_all` (whole-genome synteny; off by default via `skip_dual_genome`),
`report_all`. Sensitivity analyses = re-run with a subset sample sheet
(`snakemake --config samples_tsv=config/samples_subset.tsv ...`).

## Layout

```
config/             config.yaml (references, thresholds, memory) +
                    samples.tsv.example (copy -> samples.tsv, git-ignored) +
                    kraken2_references.tsv (panel for the Kraken DB build)
workflow/           Snakefile + rules/ (refs, qc, host, align, mappability,
                    call, annotate, popgen, editing, dual, antigens, report)
scripts/            helpers called by the workflow rules
scripts/analyses/   optional post-core analyses (see its README)
pipeline/           snps_env.py (env PATH + GATK_LOCAL_JAR), snps_scratch.py
envs/               conda exports (smileseq-*) pinning tool versions
resources/inputs/   example inputs: antigen_queries.fa (replace with yours),
                    coi_panel.fa, tick_resistance_genes.tsv
tests/              unit tests for filter/popgen/antigen helpers (pytest)
results/            pipeline outputs — git-ignored, regenerated by Snakemake
docs/publication/   generated at report time (git-ignored)
```

## Notes

- STAR runs one job at a time (~40 GB genome index for large genomes);
  memory/slot budgets in `config/config.yaml` + `profile/config.yaml` target
  ~50 GB RAM. STAR temp files must be on a Linux-native filesystem
  (see `pipeline/snps_scratch.py`).
- Results are *expressed-variant* (RNA-seq) estimates: allele frequencies
  are expression-weighted, ASE/mapping bias apply, and editing candidates
  are excluded conservatively without matched DNA. Interpretation caveats
  are emitted into the generated report.
- Antigen mapping takes any query FASTA (`antigens.fasta` in config);
  the shipped file is a 2-sequence public example.
