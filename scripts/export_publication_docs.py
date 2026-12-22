#!/usr/bin/env python3
"""Regenerate docs/publication/ tables from config + versions + result paths."""

from __future__ import annotations

import argparse
import csv
import json
from datetime import date
from pathlib import Path

import yaml


DOCS = [
    "00_overview.md",
    "01_samples_and_batches.md",
    "02_software_versions.md",
    "03_reference_accessions_and_urls.md",
    "04_methods_pipeline.md",
    "05_limitations_and_caveats.md",
    "06_output_manifest.md",
    "citations.md",
]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--samples", default="config/samples.tsv")
    parser.add_argument("--versions", default="results/versions.json")
    parser.add_argument("--outdir", default="docs/publication")
    parser.add_argument("--results", default="results")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    samples = list(csv.DictReader(Path(args.samples).open(encoding="utf-8"), delimiter="\t"))
    versions = {}
    if Path(args.versions).is_file():
        versions = json.loads(Path(args.versions).read_text(encoding="utf-8"))

    today = date.today().isoformat()

    (outdir / "00_overview.md").write_text(
        f"""# Overview — two-population RNA-seq SNP study

Generated: {today}

## Framing

This study uses **total RNA-seq** as a second-best strategy for population differentiation
in *Rhipicephalus microplus*, where chromosome-scale DNA resequencing of many individuals
is constrained by genome assembly difficulty and repeat content.

Results are interpreted as **expressed-variant differentiation** in midgut transcriptomes
(RNA-Seq-Pop style), not as DNA population structure. Allele-specific expression,
expression-dependent callability, RNA editing, environment-of-origin, and
partial batch confounding are inherent limits.

## Design locks

- Fresh FASTQ → STAR (no BAM reuse)
- Host depletion (BBMap bovine) for **both** populations
- GATK RNA-seq joint calling only
- Dual-genome mapping/calling (primary + secondary)
- Batch treated as a diagnostic / stratified factor (balanced-batch contrasts)
- `subline` values are metadata aliases only, not genetic substructure
""",
        encoding="utf-8",
    )

    # Samples
    lines = [
        "# Samples and batches",
        "",
        f"Generated: {today}",
        "",
        cfg.get("colony_note", "").strip(),
        "",
        "| sample_id | population | batch | subline | notes |",
        "|---|---|---|---|---|",
    ]
    for s in samples:
        lines.append(
            f"| {s['sample_id']} | {s['population']} | {s['batch']} | {s.get('subline','')} | {s.get('notes','')} |"
        )
    from collections import Counter

    grid = Counter((s["batch"], s["population"]) for s in samples)
    lines += ["", "## Batch × population counts", "", "| batch | population | n |", "|---|---|---|"]
    for (b, p), n in sorted(grid.items()):
        lines.append(f"| {b} | {p} | {n} |")
    (outdir / "01_samples_and_batches.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    (outdir / "02_software_versions.md").write_text(
        f"""# Software versions

Generated: {today}

Captured at pipeline runtime in `results/versions.json`:

```json
{json.dumps(versions, indent=2)}
```

Pinned environment roots (mamba):

- `{cfg.get('envs_dir', '')}/smileseq-core`
- `{cfg.get('envs_dir', '')}/smileseq-selection`
- `{cfg.get('envs_dir', '')}/smileseq-assembly`
- `{cfg.get('envs_dir', '')}/smileseq-annotation`
- `{cfg.get('envs_dir', '')}/smileseq-comparison`
- `{cfg.get('envs_dir', '')}/smileseq-python-data`

Install extras (GenMap, REDItools2, BepiPred-3, DiscoTope-3, ESMFold) via
`bash scripts/install_env_gaps.sh`.
""",
        encoding="utf-8",
    )

    refs = cfg["references"]
    (outdir / "03_reference_accessions_and_urls.md").write_text(
        f"""# Reference accessions and URLs

Generated: {today}

## Tick genomes

### Primary ({refs['primary']['label']})
- Accession: `{refs['primary']['accession']}`
- FASTA: {refs['primary']['fasta_url']}
- GFF: {refs['primary']['gff_url']}
- GTF: {refs['primary']['gtf_url']}
- Protein: {refs['primary']['protein_url']}

### Secondary ({refs['secondary']['label']})
- Accession: `{refs['secondary']['accession']}`
- FASTA: {refs['secondary']['fasta_url']}
- GFF: {refs['secondary']['gff_url']}
- GTF: {refs['secondary']['gtf_url']}
- Protein: {refs['secondary']['protein_url']}

## Host (bovine)
- Accession: `{refs['host']['accession']}`
- FASTA: {refs['host']['fasta_url']}

## Kraken2 pathogen panel
- Manifest: `config/kraken2_references.tsv`
- Database: `{cfg['paths']['kraken2_db']}`
- Bovine and tick genomes are **excluded** from Kraken (BBMap/STAR handle those).

## Vaccine antigens
- Input FASTA: `VaccineAntigens.txt`
""",
        encoding="utf-8",
    )

    (outdir / "04_methods_pipeline.md").write_text(
        f"""# Methods — pipeline summary

Generated: {today}

## Library
- Type: {cfg['library']['type']}
- Strandedness: {cfg['library']['strandedness']}
- Non-polyA: {cfg['library']['non_polyA']}

## Key thresholds
```yaml
{yaml.dump(cfg.get('thresholds', {}), sort_keys=False)}
```

## Hardening modules
```yaml
mappability: {yaml.dump(cfg.get('mappability', {}), sort_keys=False)}
editing: {yaml.dump(cfg.get('editing', {}), sort_keys=False)}
permutation: {yaml.dump(cfg.get('permutation', {}), sort_keys=False)}
epitopes: {yaml.dump(cfg.get('epitopes', {}), sort_keys=False)}
```

## Workflow targets
- `core_primary` / `core` — QC, host, align, GATK
- `hardening` — GenMap mask, editing exclusion, batch diagnostics, permutation FST
- `epitopes_all` — BepiPred / structures / DiscoTope / epitope nsSNP tables
- `all` — full publication outputs

Run: `bash scripts/run_pipeline.sh core_primary` then `bash scripts/run_pipeline.sh all`
""",
        encoding="utf-8",
    )

    (outdir / "05_limitations_and_caveats.md").write_text(
        f"""# Limitations and caveats

Generated: {today}

1. **Expressed variants only.** Midgut RNA-seq does not sample non-expressed genomic regions.
2. **ASE and mapping bias** can distort genotypes and allele frequencies.
3. **RNA editing vs SNPs.** Without matched DNA, REDItools candidates are excluded from popgen
   conservatively; residual ambiguity remains.
4. **Batch × population confounding** is partial. Prefer balanced-batch-restricted FST/PCA alongside full-cohort results.
5. **Environment of origin** (e.g. field vs laboratory maintenance) confounds selection inference; record exposure history in sample metadata.
6. **Subline/label-alias columns** are metadata only, not genetic substructure.
7. **Assemblies may differ in size/contiguity.** Dual mapping + comparison summary guide
   which assembly to emphasise; affinity is a QC heuristic, not ancestry.
8. **Midgut microbiota** is unknown; Kraken screens a curated pathogen panel only
   (Babesia, Theileria, Anaplasma, Ehrlichia, Rickettsia, Borrelia, Coxiella).
9. **Epitope structures.** Hybrid ESMFold / user AlphaFold3 overrides; placeholders are
   flagged and must not be published as structural evidence.
10. **VGSC positive control** coordinates remain empty until assembly-specific sites are known.
""",
        encoding="utf-8",
    )

    results = Path(args.results)
    manifest_lines = [
        "# Output manifest",
        "",
        f"Generated: {today}",
        "",
        "## Per-genome analytical products",
        "",
    ]
    for genome in cfg.get("genomes", ["primary", "secondary"]):
        manifest_lines += [
            f"### {genome}",
            f"- Variants: `{results}/{genome}/variants/hc.vcf.gz`",
            f"- Core QC: `{results}/{genome}/variants/core_qc_summary.json`",
            f"- Callable mask: `resources/genomes/{genome}/callable_mask.bed`",
            f"- Popgen summary: `{results}/{genome}/popgen/popgen_summary.json`",
            f"- Batch confounding: `{results}/{genome}/popgen/batch_confounding_summary.json`",
            f"- Weir FST: `{results}/{genome}/popgen/weir_fst.weir.fst`",
            f"- Balanced-batch Weir FST: `{results}/{genome}/popgen/weir_fst_balanced.weir.fst`",
            f"- Permutation FST: `{results}/{genome}/popgen/permutation_fst_summary.json`",
            f"- Editing: `{results}/{genome}/editing/editing_summary.json`",
            f"- Antigens: `{results}/{genome}/antigens/antigen_population_SNPs.tsv`",
            f"- Epitope SNPs: `{results}/{genome}/antigens/antigen_epitope_SNPs.tsv`",
            f"- Publication: `{results}/publication/{genome}/`",
            "",
        ]
    manifest_lines += [
        "## Dual-genome",
        f"- Affinity: `{results}/dual/genome_affinity.tsv`",
        f"- Comparison: `{results}/dual/genome_comparison_summary.json`",
        "",
        "## Documentation",
        "- This folder: `docs/publication/`",
    ]
    (outdir / "06_output_manifest.md").write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    (outdir / "citations.md").write_text(
        """# Key citations / software

- GATK Best Practices for RNA-seq variant calling (Broad Institute)
- GenMap: Pockrandt et al., Bioinformatics (2020) — https://github.com/cpockrandt/genmap
- REDItools2: Picardi & Pesole — https://github.com/BioinfoUNIBA/REDItools2
- BepiPred-3.0: Clifford et al. — https://github.com/UberClifford/BepiPred-3.0
- DiscoTope-3.0: Høie et al. — https://github.com/Magnushhoie/DiscoTope-3.0
- RNA-Seq-Pop: Nagi et al. — https://github.com/sanjaynagi/rna-seq-pop
- Weir & Cockerham FST (vcftools)
- ADMIXTURE 1.3 (Alexander et al.)
""",
        encoding="utf-8",
    )
    print(f"wrote documentation under {outdir}")


if __name__ == "__main__":
    main()
