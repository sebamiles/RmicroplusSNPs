#!/usr/bin/env bash
# Run the post-core analyses (scripts/analyses/*) after a core pipeline run.
# Groups come from config/samples.tsv via groups.py — no dataset-specific
# sample lists. Outputs land in results/analyses/<analysis>/.
#
# Usage: bash scripts/analyses/run_analyses.sh [step ...]
# Steps (default: all):
#   coi          COI barcoding (needs results/host/depleted/, resources/inputs/coi_panel.fa)
#   diversity    A5 Ne estimation + A6 LD decay + A8 f3 + rarefaction
#   popdistance  per-sample population-to-reference divergence (minimap2+samtools)
#   detox        detox panel p0-p5 + census/enrichment (p1 needs InterProScan+Pfam)
#   crossmap     cross-assembly private-allele validation (needs blastn+samtools)
#   antigens     relaxed vaccine-antigen variant analysis (needs samtools)
#   concordance  per-gene FST concordance between the two assemblies
#   go           GO enrichment (needs InterProScan output)
#   string       STRING network for a gene list (--genes via STRING_GENES env)
set -u
cd "$(cd "$(dirname "$0")/../.." && pwd)"
export SNP_ROOT="${SNP_ROOT:-$PWD}"
export PYTHONPATH="$PWD/scripts/analyses${PYTHONPATH:+:$PYTHONPATH}"
PY=python3
run() { echo "=== $* ==="; "$@" || echo "WARN: failed: $*"; }

steps=("$@")
want() { [ ${#steps[@]} -eq 0 ] || [[ " ${steps[*]} " == *" $1 "* ]]; }

if want coi; then
  run $PY scripts/analyses/coi_all30.py
fi
if want diversity; then
  run $PY scripts/analyses/A5_ne_estimation.py
  run $PY scripts/analyses/A6_ld_decay.py
  run $PY scripts/analyses/A8_fstats.py
  run $PY scripts/analyses/rarefaction_monomorphism.py
fi
if want popdistance; then
  bash scripts/analyses/20_pop_distance_persample.sh
fi
if want detox; then
  for s in p0_rebuild_fst p1_pfam_annotate p2_panel p3a_perm p3b_cmh p3c_pnps p4_fixed_edit p5_synthesis detox_repertoire_census detox_set_enrichment overlap_usda; do
    run $PY "scripts/analyses/$s.py"
  done
fi
if want crossmap; then
  run $PY scripts/analyses/private_alleles_crossmap.py
fi
if want antigens; then
  run $PY scripts/analyses/vaccine_antigen_analysis.py
fi
if want concordance; then
  run $PY scripts/analyses/recompute_concordance.py
fi
if want go; then
  run $PY scripts/analyses/go_enrichment.py --help
  echo "go_enrichment.py takes InterProScan TSV + significant/background gene lists; see its --help."
fi
if want string; then
  if [ -n "${STRING_GENES:-}" ]; then
    run $PY scripts/analyses/A13_string_network.py --genes "$STRING_GENES"
  else
    echo "=== string skipped: set STRING_GENES=/path/to/genes.tsv ==="
  fi
fi
echo "run_analyses done"
