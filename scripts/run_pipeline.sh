#!/usr/bin/env bash
# Usage: bash scripts/run_pipeline.sh [target]
# Examples:
#   bash scripts/run_pipeline.sh core_primary
#   bash scripts/run_pipeline.sh all
set -eu
cd "$(cd "$(dirname "$0")/.." && pwd)"
TARGET="${1:-core_primary}"
export SMILESEQ_ENVS_DIR="${SMILESEQ_ENVS_DIR:-/home/smiles/.local/share/mamba/envs}"
export PYTHONPATH="$(pwd)"
export SNPS_LINUX_TMP="${SNPS_LINUX_TMP:-/tmp/snps_scratch}"
export PATH="$SMILESEQ_ENVS_DIR/smileseq-python-data/bin:/usr/bin:/bin:$PATH"
mkdir -p "$SNPS_LINUX_TMP" "$SNPS_LINUX_TMP/shadow" results logs
# Drop stale lock if a previous crash left one (safe when no other snakemake is running)
if [ -d .snakemake/locks ] && ! pgrep -f 'snakemake -s workflow/Snakefile' >/dev/null 2>&1; then
  snakemake -s workflow/Snakefile --unlock >/dev/null 2>&1 || true
fi
echo "Running target: $TARGET"
RES_FLAGS=$(bash scripts/snakemake_resources.sh)
snakemake -s workflow/Snakefile --profile profile \
  $RES_FLAGS \
  --retries 2 \
  --keep-going \
  --rerun-incomplete \
  "$TARGET" \
  2>&1 | tee "logs/snakemake_${TARGET}_$(date +%Y%m%d_%H%M%S).log"
