# scripts/analyses — post-core analyses

Optional analyses that run on top of the core Snakemake workflow outputs
(`results/{genome}/...`, `results/host/depleted/`). Everything here derives
its sample groups from `config/samples.tsv` via `groups.py`:

- groups = distinct `population` values (file order);
- the two-population contrast = first two distinct populations;
- finer groups (subclusters you found e.g. by PCA) = an optional `subgroup`
  column you add to your own sample sheet — nothing is hardcoded.

All scripts take the project root from `SNP_ROOT` (default: repo root when
run from there) and write to `results/analyses/<analysis>/`.
Run any subset: `bash scripts/analyses/run_analyses.sh coi diversity detox`

| Script | Analysis | Needs |
|---|---|---|
| `coi_all30.py` | COI/COII barcoding vs `resources/inputs/coi_panel.fa` (`COI_TARGET_PREFIX` for your target species) | host-depleted FASTQs, minimap2 |
| `A5_ne_estimation.py` | Effective population size (π/θW-based) per population (+subgroup) | callable VCF |
| `A6_ld_decay.py` | LD decay (r² vs distance) + LD-Ne per population | callable VCF, PLINK 1.9 |
| `A8_fstats.py` | f3 admixture tests over population/subgroup triples | callable VCF + `subgroup` column |
| `rarefaction_monomorphism.py` | Rarefied monomorphism/singleton/π (`--exclude` for a reduced subset) | callable VCF |
| `20_pop_distance.py` + `20_pop_distance_persample.sh` + `make_groups_tsv.py` | Per-sample population-to-reference divergence + group tests | host-depleted FASTQs, minimap2, samtools |
| `p0_rebuild_fst.py` … `p5_synthesis.py`, `detox_common.py`, `detox_repertoire_census.py`, `detox_set_enrichment.py`, `overlap_usda.py` | Gene-family (detox/resistance) panel: Pfam annotation, per-gene FST rebuild, matched permutation, CMH, pooled pN/pS, editing burden, synthesis report | callable VCF, variants.tsv; `p1` also InterProScan + Pfam DB in `resources/annotations/pfam/` |
| `private_alleles_crossmap.py` | Private alleles per assembly, cross-mapped by 401 bp flank BLAST | both genomes' callable VCFs, blastn, samtools |
| `vaccine_antigen_analysis.py` | Relaxed antigen-region variant/editing/FST/expression table for queries in `resources/inputs/antigen_queries.fa` | antigen_loci.tsv (core), BAMs, samtools |
| `recompute_concordance.py` | Per-gene FST concordance between assemblies (exon/transcript/gene keys) | both genomes' permutation tables + GTFs |
| `go_enrichment.py` | GO enrichment (Fisher+BH) from InterProScan output | InterProScan TSV |
| `A13_string_network.py` | STRING network for a supplied gene list (`--genes`) | network access to string-db.org |

Sensitivity analyses (e.g. dropping low-mapping libraries) are done by
re-running the core pipeline with a reduced sample sheet:
`snakemake --config samples_tsv=config/samples_subset.tsv ...` — no separate
script and no hardcoded sample lists.
