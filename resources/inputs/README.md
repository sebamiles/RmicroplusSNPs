# resources/inputs — example/reference inputs (replace with yours)

- `antigen_queries.fa` — **example only** (first two public GenBank entries).
  Replace with your own query FASTA (one record per antigen of interest) or
  point `antigens.fasta` in `config/config.yaml` elsewhere. The workflow maps
  each query to both reference genomes and reports unique/ambiguous/unmapped.
- `coi_panel.fa` — example COI/COII reference panel (public sequences,
  `Rhipicephalus_microplus_COI` first for the default target prefix in
  `scripts/analyses/coi_all30.py`; edit panel/target for your taxon).
- `tick_resistance_genes.tsv` — example curated resistance-gene list used by
  the detox panel scripts; replace with your gene set.

Downloaded reference genomes/indexes belong in `resources/genomes/` etc.
(git-ignored, fetched by the workflow from the URLs in `config/config.yaml`).
