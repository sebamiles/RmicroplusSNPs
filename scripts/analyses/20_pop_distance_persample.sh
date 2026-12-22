#!/usr/bin/env bash
# Per-sample population-to-reference divergence (pooling-free).
#
# Maps every sample's host-depleted reads (results/host/depleted/, from the
# core pipeline) to both reference assemblies, computes per-sample mismatch
# rate at callable sites, then aggregates within groups from
# config/groups.tsv (generate with make_groups_tsv.py). Sample-level
# replication (n = individuals) avoids the pooling-heterozygosity confound.
#
# Run from the repo root in an env with minimap2 + samtools:
#   THREADS=16 bash scripts/analyses/20_pop_distance_persample.sh
# Reference FASTAs default to config genomes primary/secondary
# (resources/genomes/{primary,secondary}/genome.fna); override with
# REF_A_FA / REF_B_FA and labels with REF_A_LABEL / REF_B_LABEL.
set -euo pipefail
cd "$(cd "$(dirname "$0")/../.." && pwd)"

THREADS="${THREADS:-8}"
OUT="results/analyses/pop_distance"
WORK="$OUT/per_sample"
GROUPS_TSV="${GROUPS_TSV:-config/groups.tsv}"
SCRIPT="scripts/analyses/20_pop_distance.py"
REF_A_FA="${REF_A_FA:-resources/genomes/primary/genome.fna}"
REF_B_FA="${REF_B_FA:-resources/genomes/secondary/genome.fna}"
REF_A_LABEL="${REF_A_LABEL:-primary}"
REF_B_LABEL="${REF_B_LABEL:-secondary}"
DEPLETED="results/host/depleted"
mkdir -p "$WORK"

for t in minimap2 samtools python3; do
  if ! command -v "$t" >/dev/null 2>&1; then
    echo "[env] '$t' not on PATH (need minimap2 + samtools)" >&2
    exit 1
  fi
done

if [[ ! -s "$GROUPS_TSV" ]]; then
  python3 scripts/analyses/make_groups_tsv.py --out "$GROUPS_TSV"
fi

# reference indexes (once)
for spec in "$REF_A_LABEL:$REF_A_FA" "$REF_B_LABEL:$REF_B_FA"; do
  ref="${spec%%:*}"; refpath="${spec#*:}"
  if [[ ! -s "$OUT/$ref.mmi" ]]; then
    minimap2 -t "$THREADS" -d "$OUT/$ref.mmi" "$refpath"
  fi
done

# unique sample ids from the groups file
: > "$WORK/samples.txt"
declare -A SEEN
while IFS=$'\t' read -r grp sid; do
  grp="${grp%$'\r'}"; sid="${sid%$'\r'}"
  [[ "$grp" == \#* || -z "$grp" ]] && continue
  [[ "$grp" == "group" ]] && continue
  if [[ -z "${SEEN[$sid]:-}" ]]; then
    SEEN[$sid]=1
    echo "$sid" >> "$WORK/samples.txt"
  fi
done < "$GROUPS_TSV"
NSAMPLES=$(wc -l < "$WORK/samples.txt")
echo "[per-sample] $NSAMPLES unique samples -> $((NSAMPLES * 2)) BAMs expected"
echo "[reads] host-depleted FASTQs from $DEPLETED (run core pipeline host stage first)"

MANIFEST="$WORK/manifest.tsv"; : > "$MANIFEST"
i=0; n_new=0; n_skip=0
t0=$(date +%s)
while read -r sid; do
  i=$((i+1))
  R1="$DEPLETED/$sid/${sid}_1.fastq.gz"; R2="$DEPLETED/$sid/${sid}_2.fastq.gz"
  if [[ ! -s "$R1" ]]; then
    echo "[skip] $sid: no host-depleted reads at $R1" >&2
    continue
  fi
  for spec in "$REF_A_LABEL:$REF_A_FA" "$REF_B_LABEL:$REF_B_FA"; do
    ref="${spec%%:*}"; refpath="${spec#*:}"
    bam="$WORK/${sid}_${ref}.bam"
    if [[ -s "$bam" ]] && samtools quickcheck -v "$bam" >/dev/null 2>&1; then
      n_skip=$((n_skip+1))
    else
      rm -f "$bam"
      minimap2 -ax sr --secondary=no -t "$THREADS" \
        -R "@RG\tID:$sid" "$OUT/$ref.mmi" "$R1" "$R2" 2>/dev/null \
        | samtools sort -@ "$THREADS" -o "$bam" -
      samtools index -@ "$THREADS" "$bam"
      n_new=$((n_new+1))
    fi
    echo -e "${sid}\t${ref}\t${bam}\t${refpath}" >> "$MANIFEST"
  done
  if (( i % 5 == 0 )); then
    el=$(( $(date +%s) - t0 ))
    echo "[map] $i/$NSAMPLES  (new=$n_new reused=$n_skip, ${el}s elapsed)"
  fi
done < "$WORK/samples.txt"
echo "[map] done: $n_new aligned, $n_skip reused from a previous run"

python3 "$SCRIPT" divergence --manifest "$MANIFEST" --out-dir "$WORK" \
  --dmin 5 --dmax 5000 >/dev/null

python3 "$SCRIPT" aggregate \
  --per-sample "$WORK/pop_distance.tsv" \
  --groups    "$GROUPS_TSV" \
  --out-dir   "$WORK"

echo
echo "[done] per-sample results in $WORK"
echo "  per-sample TSV   : $WORK/pop_distance.tsv  (group column = sample id)"
echo "  group summary     : $WORK/per_sample_group_summary.tsv"
echo "  tests + summary   : $WORK/per_sample_summary.txt"
