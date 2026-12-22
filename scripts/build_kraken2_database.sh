#!/usr/bin/env bash
# Build a curated Kraken2 contamination database for tick-borne pathogens.
#
# Sequences are labelled as >ACCESSION|kraken:taxid|<id> ..., so only NCBI
# taxdump (nodes.dmp/names.dmp) is required.
#
# Bovine host depletion is handled by BBMap. Tick identity is evaluated by STAR.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DB="${1:-$ROOT/resources/kraken2/minikraken}"
CORE="${SMILESEQ_ENVS_DIR:-/home/smiles/.local/share/mamba/envs}/smileseq-core/bin"
PYTHON="${SMILESEQ_ENVS_DIR:-/home/smiles/.local/share/mamba/envs}/smileseq-python-data/bin/python"
MANIFEST="$ROOT/config/kraken2_references.tsv"
SOURCE_DIR="$ROOT/resources/kraken2/references"
TMP_DIR="$ROOT/resources/kraken2/downloads"
TAX_DIR="$DB/taxonomy"

test -f "$MANIFEST"
mkdir -p "$DB" "$SOURCE_DIR" "$TMP_DIR" "$TAX_DIR"

download_accession() {
  local accession="$1"
  local zip="$TMP_DIR/$accession.zip"
  local raw="$TMP_DIR/$accession.fna"
  local attempt
  for attempt in 1 2 3 4 5; do
    if [ -s "$raw" ] && [ "$(wc -c < "$raw")" -gt 1000 ]; then
      return 0
    fi
    rm -f "$zip" "$raw"
    if "$CORE/datasets" download genome accession "$accession" --include genome --filename "$zip"; then
      if unzip -l "$zip" | grep -q '\.fna$'; then
        unzip -p "$zip" 'ncbi_dataset/data/*/*.fna' > "$raw"
        if [ -s "$raw" ] && [ "$(wc -c < "$raw")" -gt 1000 ]; then
          return 0
        fi
      fi
    fi
    echo "WARN: download attempt $attempt failed for $accession" >&2
    sleep $((attempt * 5))
  done
  echo "ERROR: failed to download genome accession $accession" >&2
  return 1
}

tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r name taxid accession; do
  labelled="$SOURCE_DIR/$name.fna"
  download_accession "$accession"
  "$PYTHON" scripts/prepare_kraken_references.py \
    --source "$TMP_DIR/$accession.fna" \
    --out "$labelled" \
    --taxid "$taxid"
done

if [ ! -f "$DB/hash.k2d" ]; then
  if [ ! -s "$TAX_DIR/nodes.dmp" ] || [ ! -s "$TAX_DIR/names.dmp" ]; then
    if [ ! -s "$TMP_DIR/taxdump.tar.gz" ]; then
      bash "$ROOT/scripts/download_url.sh" \
        "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz" \
        "$TMP_DIR/taxdump.tar.gz"
    fi
    tar -C "$TAX_DIR" -xzf "$TMP_DIR/taxdump.tar.gz"
  fi
  test -s "$TAX_DIR/nodes.dmp"
  test -s "$TAX_DIR/names.dmp"

  rm -rf "$DB/library" "$DB/hash.k2d" "$DB/opts.k2d" "$DB/taxo.k2d"
  mkdir -p "$DB/library"
  while IFS=$'\t' read -r name taxid accession; do
    "$CORE/kraken2-build" --add-to-library "$SOURCE_DIR/$name.fna" --db "$DB"
  done < <(tail -n +2 "$MANIFEST")
  "$CORE/kraken2-build" --build --threads 22 --db "$DB"
fi

test -f "$DB/hash.k2d"
cp "$MANIFEST" "$DB/reference_manifest.tsv"
cat > "$DB/build_notes.txt" <<'EOF'
included: curated tick-borne pathogen panel from config/kraken2_references.tsv
excluded_from_kraken: Bos_taurus (BBMap host depletion)
excluded_from_kraken: Rhipicephalus_microplus (expected organism; STAR mapping QC)
taxonomy_source: NCBI HTTPS taxdump only (sequences carry kraken:taxid headers)
EOF
echo "Built Kraken2 DB: $DB"
