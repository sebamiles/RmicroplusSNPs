#!/usr/bin/env python3

import os as _os
from pathlib import Path as _Path
_R = _os.environ.get("SNP_ROOT", ".")
Path = _Path
"""COI barcoding for all samples in config/samples.tsv: target-species COI reads + identity."""
import gzip
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(_R).resolve()
OUT = ROOT / "results" / "analyses" / "coi"
OUT.mkdir(parents=True, exist_ok=True)
HOST_DEPL = ROOT / "results" / "host" / "depleted"
MMI = OUT / "coi_refs.mmi"

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from groups import load_samples as _load_samples, display_name as _display_name
_samples = _load_samples()
SAMPLES = [r["sample_id"] for r in _samples]
POP_BY_SAMPLE = {r["sample_id"]: r["population"] for r in _samples}
# Reference-name prefix counted as the target species (edit for your organism,
# or set COI_TARGET_PREFIX). The panel FASTA ships tick COI/COII references.
TARGET_PREFIX = _os.environ.get("COI_TARGET_PREFIX", "Rhipicephalus_microplus")
COI_FA = ROOT / "resources/inputs/coi_panel.fa"
if not MMI.exists():
    OUT.mkdir(parents=True, exist_ok=True)
    subprocess.run(f"minimap2 -d {MMI} {COI_FA}", shell=True, check=True)
N_LINES = 1_200_000  # 300k read pairs per sample


def subsample(sid):
    r1 = OUT / f"{sid}_1.fq"
    r2 = OUT / f"{sid}_2.fq"
    f1 = HOST_DEPL / sid / f"{sid}_1.fastq.gz"
    f2 = HOST_DEPL / sid / f"{sid}_2.fastq.gz"
    if not f1.exists():
        return False
    with gzip.open(f1, "rt") as a, open(r1, "w") as o:
        for _ in range(N_LINES):
            line = a.readline()
            if not line:
                break
            o.write(line)
    with gzip.open(f2, "rt") as b, open(r2, "w") as o:
        for _ in range(N_LINES):
            line = b.readline()
            if not line:
                break
            o.write(line)
    return True


def count_coi(sid):
    """Count reads mapping to target COI with >95% identity."""
    sam = OUT / f"{sid}.sam"
    rmic_reads = 0
    rmic_idents = []
    amb_reads = 0
    total = 0
    with open(sam) as f:
        for line in f:
            if line.startswith("@"):
                continue
            p = line.split("\t")
            if len(p) < 5:
                continue
            flag = int(p[1])
            if flag & 0x4 or flag & 0x100:
                continue
            if p[4] == "0":
                continue
            total += 1
            ref = p[2]
            nm = None
            for t in p[11:]:
                if t.startswith("NM:i:"):
                    nm = int(t[5:])
                    break
            cigar = p[5]
            aln = sum(int(x) for x in re.findall(r"(\d+)[MIDN=]", cigar))
            if nm is None or aln <= 50:
                continue
            ident = 1 - nm / aln
            if ref.startswith(TARGET_PREFIX):
                if ident > 0.95:
                    rmic_reads += 1
                    rmic_idents.append(ident)
            elif ident > 0.95:
                amb_reads += 1
    mean_id = sum(rmic_idents) / len(rmic_idents) if rmic_idents else 0.0
    return rmic_reads, mean_id, amb_reads, total


results = {}
for sid in SAMPLES:
    if not subsample(sid):
        print(f"{sid}: MISSING", flush=True)
        results[sid] = (None, None, None, None)
        continue
    sam = OUT / f"{sid}.sam"
    subprocess.run(
        f"minimap2 -ax sr -t 4 {MMI} {OUT / (sid + '_1.fq')} {OUT / (sid + '_2.fq')} > {sam} 2>/dev/null",
        shell=True)
    rmic, mean_id, amb, tot = count_coi(sid)
    results[sid] = (rmic, mean_id, amb, tot)
    print(f"{sid}: Rmic_COI_reads={rmic} mean_ident={mean_id:.3f} amb_reads={amb} total_mapped={tot}", flush=True)
    (OUT / f"{sid}_1.fq").unlink(missing_ok=True)
    (OUT / f"{sid}_2.fq").unlink(missing_ok=True)
    sam.unlink(missing_ok=True)

# Write results TSV
with open(OUT / "coi_confirmation.tsv", "w") as f:
    f.write("sample\tdisplay\tpopulation\ttarget_COI_reads\tmean_identity\tother_COI_reads\ttotal_COI_mapped\n")
    for sid in SAMPLES:
        rmic, mean_id, amb, tot = results[sid]
        f.write(f"{sid}\t{_display_name(_samples, sid)}\t{POP_BY_SAMPLE.get(sid, '')}\t")
        f.write(f"{rmic if rmic is not None else ''}\t{mean_id if mean_id is not None else ''}\t")
        f.write(f"{amb if amb is not None else ''}\t{tot if tot is not None else ''}\n")
print(f"WROTE {OUT/'coi_confirmation.tsv'}", flush=True)
