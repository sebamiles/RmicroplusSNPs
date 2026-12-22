#!/usr/bin/env bash
# Install missing tools into the existing smileseq-* envs and clone REDItools2
# (used by workflow/rules/editing.smk via config editing.reditools_py).
# Safe to re-run; envs that already have the tools are untouched except for
# the (idempotent) conda install calls.
set -euo pipefail
E="${SMILESEQ_ENVS_DIR:-/home/smiles/.local/share/mamba/envs}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
M=""
for c in \
  /home/smiles/.local/bin/micromamba \
  /home/smiles/.local/bin/mamba \
  /home/smiles/miniconda3/bin/mamba \
  /home/smiles/miniconda3/bin/conda
do
  if [ -x "$c" ]; then
    M="$c"
    echo "using $M"
    break
  fi
done
if [ -z "$M" ]; then
  echo "No mamba/conda found" >&2
  exit 1
fi

install_pkg() {
  local prefix="$1"; shift
  echo "=== install into $prefix: $* ==="
  "$M" install -y -p "$prefix" -c conda-forge -c bioconda "$@"
}

install_pkg "$E/smileseq-python-data" snakemake-minimal pyyaml numpy pandas matplotlib scipy
install_pkg "$E/smileseq-core" kraken2 minimap2 mosdepth ncbi-datasets-cli genmap
install_pkg "$E/smileseq-selection" plink2 admixture vcftools
install_pkg "$E/smileseq-annotation" snpeff
install_pkg "$E/smileseq-comparison" mummer

echo "=== clone REDItools2 into tools/ (editing detection) ==="
mkdir -p "$ROOT/tools"
if [ -d "$ROOT/tools/REDItools2/.git" ]; then
  echo "already present: $ROOT/tools/REDItools2"
else
  git clone --depth 1 https://github.com/BioinfoUNIBA/REDItools2 "$ROOT/tools/REDItools2"
fi

echo DONE
