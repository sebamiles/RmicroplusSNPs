#!/usr/bin/env bash
# Preflight checks for the RNA-seq SNP pipeline
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"
export SMILESEQ_ENVS_DIR="${SMILESEQ_ENVS_DIR:-/home/smiles/.local/share/mamba/envs}"

echo "=== SNPs preflight ==="
echo "ROOT=$ROOT"

python3 - <<'PY'
import csv, sys
from pathlib import Path
sys.path.insert(0, ".")
from pipeline.snps_env import build_env, gatk_local_jar, ENV_BY_NAME

ok = True
# samples / FASTQs
with open("config/samples.tsv", encoding="utf-8") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
print(f"samples: {len(rows)}")
pops = {r["population"] for r in rows}
if len(pops) < 2:
    print(f"ERROR: sample sheet has <2 populations: {sorted(pops)}")
    ok = False
for r in rows:
    sid = r["sample_id"]
    for fq in (r["fq1"], r["fq2"]):
        p = Path(r["fastq_dir"]) / fq
        if not p.is_file():
            print(f"ERROR: missing FASTQ {p}")
            ok = False
print("samples/FASTQs OK" if ok else "sample-sheet/FASTQ problems")

kraken_db = Path("resources/kraken2/minikraken")
if not (kraken_db / "hash.k2d").is_file() or not (kraken_db / "reference_manifest.tsv").is_file():
    print(f"ERROR: required curated Kraken2 database is missing or incomplete: {kraken_db}")
    print("       Run: bash scripts/build_kraken2_database.sh")
    ok = False

jar = gatk_local_jar()
print(f"GATK_LOCAL_JAR={jar}")
if jar is None:
    print("ERROR: GATK jar not found")
    ok = False
else:
    env = build_env("selection")
    import subprocess
    r = subprocess.run(["gatk", "HaplotypeCaller", "--version"], env=env, capture_output=True, text=True)
    print((r.stdout or r.stderr).splitlines()[0] if (r.stdout or r.stderr) else f"rc={r.returncode}")
    if r.returncode != 0 and "GATK" not in (r.stdout + r.stderr):
        # gatk --version on HC prints version then may exit 0
        pass
    if "GATK" not in (r.stdout + r.stderr):
        print("ERROR: GATK did not report version with GATK_LOCAL_JAR set")
        ok = False
    else:
        print("GATK OK")

for name in ("core", "selection", "assembly", "annotation", "comparison"):
    p = ENV_BY_NAME[name]
    print(f"env {name}: {'OK' if p.is_dir() else 'MISSING'} ({p})")
    if not p.is_dir():
        ok = False

# tools
checks = [
    ("core", ["STAR", "--version"]),
    ("core", ["fastp", "--version"]),
    ("core", ["samtools", "--version"]),
    ("assembly", ["bbmap.sh"]),
]
for env_name, cmd in checks:
    env = build_env(env_name)
    r = subprocess.run(cmd, env=env, capture_output=True, text=True)
    status = "OK" if r.returncode == 0 or (r.stdout or r.stderr) else "FAIL"
    print(f"tool {cmd[0]} ({env_name}): {status}")

sys.exit(0 if ok else 1)
PY

echo "=== snakemake dry-run (core_primary) ==="
export PATH="${SMILESEQ_ENVS_DIR}/smileseq-python-data/bin:${PATH:-}"
if command -v snakemake >/dev/null 2>&1; then
  snakemake -s workflow/Snakefile --configfile config/config.yaml -n core_primary --quiet 2>&1 | tail -30
else
  echo "WARN: snakemake not found in ${SMILESEQ_ENVS_DIR}/smileseq-python-data/bin"
fi
echo "=== preflight done ==="
