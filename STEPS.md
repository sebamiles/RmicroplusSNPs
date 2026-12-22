# STEPS.md — two-population RNA-seq SNP pipeline

A step-by-step guide for biologists and biochemists.

This document explains **what the pipeline does**, **why each tool is used**, and **what files to look for** while a run is in progress. You do not need bioinformatics expertise to follow it.

---

## What question is this answering?

We compare samples from two biological contexts (populations):

| Group | Meaning | n |
|-------|---------|---|
| **Population A** (`popA` in the example sheet) | First `population` value in your `config/samples.tsv` | your n |
| **Population B** (`popB` in the example sheet) | Second `population` value | your n |

Populations are simply the distinct values of the `population` column — name them anything. An optional `subgroup` column can hold finer labels (e.g. subclusters from a first-pass PCA); `subline` is free-text metadata only.

**Input:** paired-end **total RNA-seq** (stranded, reverse/fr-firststrand, not polyA-selected).

**Goal:** find **expressed-sequence differences** (variants visible in RNA) between your two populations, then relate them to genes of interest such as vaccine antigens.

Important framing (RNA-seq, not DNA WGS):

- We see variants that are **expressed** in the transcriptome.
- Some A→G / T→C differences can be **RNA editing**, not germline SNPs — those are flagged and excluded from population genetics.
- Batches are tracked as a **diagnostic covariate**, not “corrected away” in genotypes.

By default we analyse **two reference assemblies** (`primary` and `secondary` in `config/config.yaml`) so results are not tied to a single reference.

---

## How to follow a running job

```bash
# From WSL
cd /mnt/q/SNPs
tail -f logs/snakemake_all_*.log
```

In the log, Snakemake prints **rule names** (e.g. `star_align`, `haplotypecaller_gvcf_shard`). Match them to the stages below.

Useful folders:

| Path | Contents |
|------|----------|
| `results/qc/` | Read quality after trimming |
| `results/host/` | Cattle depletion + pathogen screen |
| `results/{primary\|secondary}/align/` | Tick alignments (BAM) |
| `results/{genome}/variants/` | Final SNP/indel VCFs |
| `results/{genome}/annotate/` | Gene/protein consequences |
| `results/{genome}/popgen/` | Between-population differentiation |
| `results/{genome}/editing/` | RNA-editing candidates |
| `results/{genome}/antigens/` | Query-antigen loci + population SNP tables |
| `results/dual/` | Primary vs secondary genome comparison |
| `results/report/` | Human-readable summaries |
| `resources/genomes/` | Reference FASTA, indexes, masks |

Most heavy stages run **twice** (once per genome). Sample-level steps run for **30 libraries**.

---

## Overview diagram

```mermaid
flowchart TB
  subgraph INPUT["Inputs"]
    FQ["30 × paired FASTQ<br/>totalRNA stranded"]
    AG["Vaccine antigen sequences"]
    REF["Reference genomes primary + secondary<br/>+ host genome"]
  end

  subgraph PREP["0. References & masks"]
    IDX["Index genomes<br/>samtools / GATK / STAR / BBMap"]
    GM["Mappability mask<br/>GenMap"]
  end

  subgraph QC["1. Read QC"]
    FP["fastp trim"]
    FQC["FastQC + MultiQC"]
  end

  subgraph HOST["2. Host / contamination reads"]
    KR["Kraken2 pathogen screen"]
    BB["BBMap remove host reads"]
  end

  subgraph ALN["3. Align to reference genome"]
    STAR["STAR RNA aligner"]
    MD["GATK MarkDuplicates"]
    SPL["GATK SplitNCigarReads"]
  end

  subgraph CALL["4. Variant discovery"]
    HC["GATK HaplotypeCaller<br/>scattered over exons"]
    JT["Joint genotyping"]
    FLT["Hard filters + cluster filter"]
  end

  subgraph ANN["5. Biological annotation"]
    SE["snpEff consequences"]
    TAG["Tag + tables"]
  end

  subgraph EDIT["6. RNA editing"]
    RT["REDItools2"]
    EX["Exclude editing sites<br/>from popgen VCF"]
  end

  subgraph POP["7. Population genetics"]
    FST["vcftools FST"]
    PERM["Permutation FST"]
    ADM["ADMIXTURE + batch QC"]
  end

  subgraph GENE["8. Gene variability"]
    MOS["mosdepth coverage"]
    GV["Invariant / hypervariable genes"]
  end

  subgraph DUAL["9. Dual-genome check"]
    MUM["MUMmer primary vs secondary"]
  end

  subgraph EPI["10. Antigens"]
    MM["minimap2 map antigens"]
    JOIN["Antigen SNP tables"]
  end

  subgraph OUT["11. Reports"]
    REP["Markdown reports + publication figures"]
  end

  FQ --> FP --> KR --> BB --> STAR --> MD --> SPL --> HC --> JT --> FLT
  REF --> IDX --> STAR
  IDX --> GM --> FLT
  FLT --> SE --> TAG
  SPL --> RT --> EX
  TAG --> EX --> FST --> PERM --> ADM
  SPL --> MOS --> GV
  REF --> MUM
  TAG --> MM --> BP3
  MM --> ESM --> DT3 --> JOIN
  AG --> MM
  TAG --> JOIN
  ADM --> REP
  GV --> REP
  JOIN --> REP
  MUM --> REP
  FQC
  FP --> FQC
```

---

## Detailed workflow diagram (tools + main outputs)

```mermaid
flowchart LR
  subgraph S0["Stage 0 — References"]
    direction TB
    A0["genome.fna / GTF / protein.faa"] --> A1["samtools faidx<br/>GATK dict"]
    A0 --> A2["STAR genomeGenerate"]
    A0 --> A3["GenMap index + map<br/>→ callable_mask.bed"]
    H0["Bovine FASTA"] --> H1["BBMap index"]
  end

  subgraph S1["Stage 1 — QC"]
    direction TB
    B0["RAW FASTQ"] --> B1["fastp<br/>→ trimmed FASTQ + JSON"]
    B1 --> B2["FastQC"]
    B2 --> B3["MultiQC HTML"]
  end

  subgraph S2["Stage 2 — Host / microbes"]
    direction TB
    C0["trimmed FASTQ"] --> C1["Kraken2<br/>→ pathogen report"]
    C0 --> C2["BBMap vs host<br/>→ host-depleted FASTQ"]
  end

  subgraph S3["Stage 3 — Align"]
    direction TB
    D0["depleted FASTQ"] --> D1["STAR → BAM"]
    D1 --> D2["MarkDuplicates"]
    D2 --> D3["SplitNCigarReads<br/>→ *.split.bam"]
  end

  subgraph S4["Stage 4 — Call"]
    direction TB
    E0["split BAM"] --> E1["HaplotypeCaller<br/>50 exon shards / sample"]
    E1 --> E2["Gather gVCF"]
    E2 --> E3["GenomicsDB + GenotypeGVCFs"]
    E3 --> E4["hc.vcf.gz<br/>+ core_qc_summary.json"]
  end

  subgraph S5["Stage 5–7 — Annotate / edit / popgen"]
    direction TB
    F0["hc.vcf.gz"] --> F1["snpEff → variants.tsv"]
    F1 --> F2["REDItools → editing_sites.bed"]
    F2 --> F3["callable_sites.vcf.gz"]
    F3 --> F4["FST / ADMIXTURE / permutation"]
  end

  subgraph S6["Stage 8–11 — Dual / antigens / report"]
    direction TB
    G1["MUMmer/minimap2 → genome_comparison_summary.json"]
    G2["minimap2 → antigen_loci.tsv → antigen_population_SNPs.tsv"]
    G3["report.md + publication/"]
  end

  S0 --> S1 --> S2 --> S3 --> S4 --> S5 --> S6
```

---

## Stage-by-stage guide

### Stage 0 — Prepare reference genomes and indexes

**Purpose:** Give every downstream tool a consistent “map” of your organism (and of the host, for depletion).

| Algorithm / software | What it does (in plain language) | Why it matters | Expected outputs |
|----------------------|----------------------------------|----------------|------------------|
| NCBI download (`curl`) | Fetches organism FASTA, GTF/GFF, proteins; host genome | Fixed, citable assemblies | `resources/genomes/{primary,secondary}/`, `resources/host/` |
| **samtools faidx** | Builds a coordinate index for the FASTA | Fast random access to any chromosome region | `genome.fna.fai` |
| **GATK CreateSequenceDictionary** | Writes chromosome names/lengths for GATK | Required by GATK | `genome.dict` |
| Clean GTF + exon BED | Keeps exon intervals; pads and merges them; splits into 50 shards | Limits variant calling to transcribed regions (RNA-seq) | `annotation.clean.gtf`, `exons.padded.bed`, `scatter/shard_*.intervals` |
| **STAR genomeGenerate** | Builds a splice-aware alignment index | Needed before mapping RNA reads | `STAR_index/` (large, slow, high RAM) |
| **BBMap** host index | Indexes the host genome | Speeds host read removal | `resources/host/bbmap_index/` |
| **GenMap** | Scores how uniquely each k-mer maps in the genome | Avoids “fake SNPs” in repetitive DNA | GenMap tracks → `callable_mask.bed` |

**Progress tip:** First long wait is often `star_index`. GenMap on a multi-Gbp genome is another long stretch.

---

### Stage 1 — Quality control of sequencing reads

**Purpose:** Remove technical junk (adapters, low-quality bases) and document library quality.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **fastp** | Trims adapters/low-quality ends; reports length & Q scores | Bad bases create false variants | `results/qc/fastp/{sample}/` (trimmed FASTQ + HTML/JSON) |
| **FastQC** | Per-sample quality plots | Spot failed libraries early | `results/qc/fastqc/` |
| **MultiQC** | One dashboard for all QC reports | Easy overview for lab notebook / paper | `results/qc/multiqc/multiqc_report.html` |

---

### Stage 2 — Remove cattle reads and screen pathogens

**Purpose:** RNA-seq can contain **host** RNA and sometimes pathogen RNA. We remove host reads before mapping, and record a pathogen screen.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **Kraken2** | Classifies reads against a small curated DB (e.g. *Babesia*, *Anaplasma*, …) | Diagnostic / contamination context — **not** a full metagenome | `results/host/kraken2/{sample}/` |
| **BBMap** vs host genome | Aligns reads to host; keeps non-host pairs | Reduces false alignments from host | Host-depleted FASTQ + `host_depletion_summary.json` |

---

### Stage 3 — Align RNA to the reference genome

**Purpose:** Place each remaining read on the reference transcriptome/genome, accounting for **splicing**.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **STAR** | Splice-aware RNA aligner | Industry standard for RNA-seq mapping | `results/{genome}/align/{sample}/*.bam` |
| **samtools index** | Index BAM for random access | Speeds GATK and viewers | `.bai` |
| **GATK MarkDuplicates** | Flags PCR duplicates | Duplicate reads inflate allele counts | Deduplicated BAM + metrics |
| **GATK SplitNCigarReads** | Splits reads at exon–exon junctions (N cigar) | Required GATK RNA-seq best practice before HaplotypeCaller | `{sample}.split.bam` |

**Progress tip:** `star_align` × 30 samples × 2 genomes is a major time block. Only one STAR genome-generate / heavy STAR job at a time by design.

---

### Stage 4 — Discover variants (SNPs / indels) in expressed regions

**Purpose:** Call genetic (and editing-like) differences **where RNA reads cover the genome**, then jointly genotype all samples.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **GATK HaplotypeCaller** (per sample, 50 exon shards) | Local reassembly; emits gVCF | Accurate RNA-seq variant calls in coding/UTR intervals | Many `shard_*.g.vcf.gz` |
| **GATK GatherVcfs** | Merges shards per sample | One gVCF per sample | Sample gVCF + tabix |
| **GATK GenomicsDBImport** | Builds a joint database per genomic shard | Scalable multi-sample genotyping | GenomicsDB directories |
| **GATK GenotypeGVCFs** | Jointly genotypes all samples | Comparable allele frequencies across populations | Shard VCFs → merged joint VCF |
| Filter script (`filter_gatk_vcf.py`) | QD/FS/SOR/MQ filters, missingness, **cluster filter** (RNA artifact window) | Removes technical noise | `results/{genome}/variants/hc.vcf.gz` |
| Core QC script | Ti/Tv, counts, warnings | Sanity check before biology | `core_qc_summary.json` |

**Progress tip:** `haplotypecaller_gvcf_shard` produces the **largest number of jobs** (thousands). Seeing many of these in the log is normal.

---

### Stage 5 — Annotate functional impact

**Purpose:** Translate genomic variants into gene / protein language (synonymous, missense, stop, etc.).

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **snpEff build** | Builds a database from your GFF/GTF | Needed once per genome | snpEff data dir |
| **snpEff** | Predicts consequence on genes/transcripts | Connects SNPs to proteins / antigens | `hc.snpeff.vcf.gz` |
| Tag / table scripts | Flatten to TSV; mark subclass / editing flags | Spreadsheet-friendly for biologists | `variants.tsv` |
| VGSC positive-control check | Looks for known VGSC sites if configured | Validation (may be empty until coordinates are set) | `vgsc_positive_control.json` |

---

### Stage 6 — RNA editing candidates

**Purpose:** Separate **A→I RNA editing** (often seen as A→G on the reference strand) from putative SNPs, so population genetics is not confounded.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **REDItools2** | Strand-aware scan of RNA BAMs for editing-like sites | RNA-only design (no matched DNA) | `editing/reditools/{sample}.txt` |
| Aggregate script | Merges REDItools + provisional A>G/T>C flags | Unified site list | `editing_sites.bed`, `editing_candidates.tsv`, `editing_summary.json` |
| Exclude-from-popgen | Removes those sites from the popgen VCF | Keeps FST/ADMIXTURE closer to genetic (not editing) signal | `callable_sites.vcf.gz` (post-exclusion) |

---

### Stage 7 — Population genetics (population A vs B)

**Purpose:** Quantify differentiation and check that **batch** is not the whole story.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| Prepare callable VCF | Restricts to well-supported, masked sites | Fair comparison across samples | `callable_sites.pre_edit.vcf.gz` → after editing exclusion |
| Popgen summary script | Allele frequencies, basic counts | Per-population AF tables | `popgen_summary.json`, frequency TSVs |
| Batch confounding script | PCA / diagnostics with batch labels | Shows whether lab batch tracks structure | `batch_confounding_summary.json` |
| **vcftools** Weir–Cockerham FST | Classic locus differentiation | Main between-population contrast | `weir_fst.weir.fst` |
| **vcftools** FST on batch2-only | Same contrast in one sequencing batch | Reduces batch confounding in a sensitivity analysis | `weir_fst_batch2.weir.fst` |
| Permutation FST script | Shuffles labels; empirical p / FDR; optional rarefaction | Asks “is this FST surprising?” | `permutation_fst_summary.json` |
| **plink2** | Converts VCF → binary genotypes | Input for ADMIXTURE | `.bed/.bim/.fam` |
| **ADMIXTURE** (K=2,3) | Estimates ancestry-like proportions | Exploratory structure (interpret cautiously for RNA SNPs) | `admixture/hc.2.Q`, `hc.3.Q` |

---

### Stage 8 — Per-gene and family-level analyses (scripts/analyses)

Optional post-core analyses (per-gene FST rebuild, detox/resistance family
panel, pooled pN/pS, editing burden, GO enrichment) live in
`scripts/analyses/` and run on the core outputs; see
`scripts/analyses/README.md`. They are deliberately not part of the default
Snakemake `all` target because some need extra tools (InterProScan, PLINK).

---

### Stage 9 — Dual-genome consistency

**Purpose:** Check whether biology depends on which reference assembly you use.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **MUMmer** (`nucmer`, `delta-filter`, `show-snps`) | Aligns primary vs secondary assemblies | Documents structural/SNP differences between refs | `results/dual/*.delta`, SNP table |
| Affinity / comparison scripts | Compares mapping / call sensitivity across refs | Dual-genome QC | `genome_affinity.tsv`, `genome_comparison_summary.json` |

---

### Stage 10 — Vaccine antigens (or any query gene set)

**Purpose:** Place your query sequences (e.g. vaccine antigens in
`resources/inputs/antigen_queries.fa`, or point `antigens.fasta` in
`config/config.yaml` at your own FASTA) on each genome and ask which
population SNPs fall in those loci. Unmapped/ambiguous queries are kept in a
review table, never silently dropped.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| **minimap2** (splice) + mapping script | Maps query CDS/mRNA to genome loci | Links queries to annotated genes | `antigen_loci.tsv`, `antigen_mapping_review.tsv` |
| Antigen SNP table | Joins variants + AF + FST on query genes | Population differences on genes of interest | `antigen_population_SNPs.tsv` |
| Diploid pop comparison | Mean pairwise allelic diffs between pops, within-pop π, heterozygosity on callable RNA SNPs | `population_diploid_comparison.tsv`, fields in `popgen_summary.json` |


---

### Stage 11 — Reports and publication package

**Purpose:** Bundle results for reading and for a manuscript supplement.

| Algorithm / software | What it does | Why it matters | Expected outputs |
|----------------------|--------------|----------------|------------------|
| Version recorder | Lists tool versions | Reproducibility | `results/versions.json` |
| Report writer | Markdown narrative per genome | Lab-readable summary | `results/report/{genome}/report.md` |
| Publication exporter | Figures (PCA, FST, SFS, …) + TSV tables + manifest | Paper-ready assets | `results/publication/{genome}/`, `docs/publication/` |

---

## Suggested “where am I?” checklist

Use this while watching the log or browsing folders:

1. [ ] `resources/genomes/*/STAR_index/Genome` exists  
2. [ ] `results/qc/fastp/` filling for all samples  
3. [ ] `results/host/` Kraken + depleted reads  
4. [ ] BAM files under `results/*/align/`  
5. [ ] GATK `*.split.bam` present  
6. [ ] Flood of `haplotypecaller_gvcf_shard` jobs, then `hc.vcf.gz`  
7. [ ] `annotate/variants.tsv`  
8. [ ] `editing/editing_summary.json`  
9. [ ] `popgen/weir_fst.weir.fst` + ADMIXTURE `.Q`  
10. [ ] `antigens/antigen_population_SNPs.tsv`  
11. [ ] `results/report/*/report.md` and MultiQC HTML  

---

## Design choices worth remembering

- **Two genomes on purpose** — sensitivity analysis, not duplication for its own sake.  
- **RNA-seq popgen** — interpret as **expressed-variant differentiation**, not full genomic diversity.  
- **Editing exclusion** — reduces A→I inflation of “SNPs”.  
- **Batch diagnostics** — population may still correlate with batch; balanced-batch-restricted FST is the cleaner contrast.  

---

## How to run (reminder)

```bash
# WSL
cd /mnt/q/SNPs
bash scripts/run_pipeline.sh all
```

From PowerShell, use WSL explicitly:

```powershell
wsl -e bash -lc 'cd /mnt/q/SNPs && bash scripts/run_pipeline.sh all'
```

Dry-run (no compute):

```bash
snakemake -s workflow/Snakefile --profile profile -n all
```

---

## Glossary (short)

| Term | Meaning here |
|------|----------------|
| **FASTQ** | Raw sequencing reads + quality scores |
| **BAM** | Reads aligned to a reference |
| **VCF / gVCF** | Variant calls (gVCF = per-sample “genome VCF” for joint calling) |
| **FST** | Measure of allele-frequency differentiation between populations |
| **Ti/Tv** | Transition/transversion ratio; QC for SNP sets |
| **Callable mask** | Genomic positions considered reliable enough to trust variants |

---

*This file describes the Snakemake target `all` as configured in `workflow/Snakefile` and `config/config.yaml`. Rule names in logs match the Stage tables above.*
