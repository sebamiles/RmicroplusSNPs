"""Shared config / sample loading for SNPs Snakemake workflow."""

import csv
from pathlib import Path

configfile: "config/config.yaml"

WORKDIR = Path(".").resolve()
RESULTS = Path(config["paths"]["results"])
RESOURCES = Path(config["paths"]["resources"])
THREADS = int(config["resources"]["threads"])
SCATTER_N = int(config["resources"]["gatk_scatter_n"])
SCRATCH_ROOT = Path(config["resources"].get("scratch_root", "/tmp/snps_scratch"))
EXT4_WORK_ROOT = Path(
    config["resources"].get("ext4_work_root", "/home/smiles/snps_work")
).expanduser()
_MEM = config.get("memory", {})
JAVA_MEM = int(_MEM.get("java_mem_gb", config["resources"].get("java_mem_gb", 16)))
STAR_RAM = int(_MEM.get("star_ram_bytes", config["resources"].get("star_ram_limit", 40000000000)))
TOTAL_MEM_MB = int(_MEM.get("total_mem_mb", 54000))
_MEM_MB = _MEM.get("mem_mb", {})
HOST_BBMAP = _MEM.get("host_bbmap", {})
MUMMER_CFG = _MEM.get("mummer", {})


def rule_mem(key, default):
    return int(_MEM_MB.get(key, default))


MEM_HEAVY = rule_mem("heavy", 44000)
MEM_MUMMER = rule_mem("mummer", 42000)
MEM_HOST = rule_mem("host_bbmap", 33000)
MEM_GATK = rule_mem("gatk", 18000)
MEM_GATK_GATHER = rule_mem("gatk_gather", 22000)
MEM_GENMAP = rule_mem("genmap", 12000)
MEM_SNPEFF = rule_mem("snpeff", 44000)
MEM_MINIMAP = rule_mem("minimap", 22000)
MEM_ESMFOLD = rule_mem("esmfold", 20000)
MEM_BEPIPRED = rule_mem("bepipred", 12000)
MEM_DISCOTOPE = rule_mem("discotope", 12000)
# Streams the GenMap bedgraph line-by-line; needs little RAM but must be
# budgeted so it cannot stack unmetered on top of BBMap/GATK jobs.
MEM_CALLABLE = rule_mem("callable", 6000)
# REDItools2 runs once per sample x genome (60 jobs). Unbudgeted it stacked
# on 22 cores and could OOM the VM at the editing stage.
MEM_REDITOOLS = rule_mem("reditools", 8000)
HOST_BBMAP_XMX = HOST_BBMAP.get("xmx", "18g")
HOST_BBMAP_THREADS = int(HOST_BBMAP.get("threads", 8))
MUMMER_THREADS = int(MUMMER_CFG.get("threads", 4))
MUMMER_REFERENCE = MUMMER_CFG.get("reference", "secondary")
MUMMER_QUERY = MUMMER_CFG.get("query", "primary")
# When true, `all` / `hardening` / publication skip MUMmer dual-genome outputs.
SKIP_DUAL_GENOME = bool(config.get("skip_dual_genome", False))
DUAL_TARGETS = (
    []
    if SKIP_DUAL_GENOME
    else [
        RESULTS / "dual" / "genome_affinity.tsv",
        RESULTS / "dual" / "genome_comparison_summary.json",
    ]
)
# Not in rule params — changing this must not force STAR index rebuilds.
STAR_BAM_SORT_RAM = int(_MEM.get("star_bam_sort_ram_bytes", 10000000000))
# Conda snpEff wrapper defaults to -Xmx1g; large tick genomes need a real heap.
SNPEFF_XMX = _MEM.get("snpeff_xmx", f"{max(JAVA_MEM, 24)}g")
EXON_PAD = int(config["thresholds"]["exon_pad_bp"])
MIN_DP = int(config["thresholds"]["min_dp"])
MAX_MISS = float(config["thresholds"]["max_missing"])

GENOMES = list(config["genomes"])
REFCFG = config["references"]


def load_samples(path):
    with open(path, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


SAMPLES = load_samples(config["samples_tsv"])
SAMPLE_IDS = [s["sample_id"] for s in SAMPLES]
SAMPLE_META = {s["sample_id"]: s for s in SAMPLES}
POPULATIONS: list[str] = []
for _s in SAMPLES:
    if _s["population"] not in POPULATIONS:
        POPULATIONS.append(_s["population"])
POP_A = POPULATIONS[0] if POPULATIONS else ""
POP_B = POPULATIONS[1] if len(POPULATIONS) > 1 else ""


def fq1(wildcards):
    s = SAMPLE_META[wildcards.sample]
    return str(Path(s["fastq_dir"]) / s["fq1"])


def fq2(wildcards):
    s = SAMPLE_META[wildcards.sample]
    return str(Path(s["fastq_dir"]) / s["fq2"])


def batch_of(sample):
    return SAMPLE_META[sample]["batch"]


def genome_dir(genome):
    return RESOURCES / "genomes" / genome


def fasta(genome):
    return genome_dir(genome) / "genome.fna"


def gtf(genome):
    return genome_dir(genome) / "annotation.gtf"


def gff(genome):
    return genome_dir(genome) / "annotation.gff"


def clean_gtf(genome):
    return genome_dir(genome) / "annotation.clean.gtf"


def exon_bed(genome):
    return genome_dir(genome) / "exons.padded.bed"


def star_index(genome):
    return genome_dir(genome) / "STAR_index"


def shard_ids():
    return [f"{i:03d}" for i in range(SCATTER_N)]


SHARDS = shard_ids()

wildcard_constraints:
    sample="|".join(SAMPLE_IDS),
    genome="primary|secondary",
    shard="[0-9]{3}",
    k="[1-5]",

# Env shell prefixes (evaluated at parse time under WSL)
import sys
sys.path.insert(0, str(WORKDIR))
from pipeline.snps_env import shell_prefix  # noqa: E402

ENV_CORE = shell_prefix("core")
ENV_ASM = shell_prefix("assembly")
ENV_SEL = shell_prefix("selection")
ENV_ANN = shell_prefix("annotation")
ENV_CMP = shell_prefix("comparison")
ENV_R = shell_prefix("r")
