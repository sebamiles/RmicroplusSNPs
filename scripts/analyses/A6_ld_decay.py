#!/usr/bin/env python3

import os as _os
from pathlib import Path as _Path
_R = _os.environ.get("SNP_ROOT", ".")
def _find_manuscript_dir():
    for _p in Path(__file__).resolve().parents:
        if (_p / "style.py").exists():
            return _p
        _cand = _p / "scripts" / "manuscript"
        if (_cand / "style.py").exists():
            return _cand
    return Path(_R) / "scripts" / "manuscript"

Path = _Path
"""A6_ld_decay.py — LD decay curve for Field vs Lab colony (pure Python, no bcftools)."""
import gzip, subprocess, sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

sys.path.insert(0, str(_find_manuscript_dir()))
from style import *

ROOT = Path(_R).resolve()
OUT = Path(_R) / "results/analyses/A6_ld_decay"
FIG = Path(_R) / "results/analyses/A6_ld_decay/figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
import shutil as _shutil
PLINK = _os.environ.get("PLINK_BIN", _shutil.which("plink") or "plink")

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from groups import load_samples, by_population, two_populations, by_subgroup
_samples = load_samples()
_pops = by_population(_samples)
POP_A, POP_B = two_populations(_samples)
FIELD = _pops[POP_A]
LAB = _pops[POP_B]
_subs_a = by_subgroup(_samples).get(POP_A, {})
SUB_A_NAME = next(iter(_subs_a), "subgroup1")
SUB_B_NAME = next((k for k in _subs_a if k != SUB_A_NAME), "subgroup2")
SUB_A = _subs_a.get(SUB_A_NAME, [])
SUB_B = _subs_a.get(SUB_B_NAME, [s for s in FIELD if s not in SUB_A])


VCF = ROOT/"results/secondary/popgen/callable_sites.vcf.gz"

def write_plink_from_vcf(vcf_path, samples, out_prefix):
    """Convert VCF to PLINK BED/BIM/FAM format using Python + PLINK."""
    sample_set = set(samples)
    
    # Read VCF and extract genotypes for target samples
    chrom_map = {}
    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                header = line.strip().split("\t")
                cols = header[9:]
                sample_idx = [i for i, s in enumerate(cols) if s in sample_set]
                sample_names = [cols[i] for i in sample_idx]
                print(f"  {out_prefix}: {len(sample_names)} samples, {len(cols)} total")
                continue
            if line.startswith("#"): continue
            parts = line.strip().split("\t")
            chrom = parts[0]
            pos = int(parts[1])
            snp_id = f"{chrom}:{pos}"
            ref = parts[3]
            alt = parts[4]
            fmt = parts[8].split(":")
            gi = fmt.index("GT")
            
            genos = []
            for si in sample_idx:
                gt = parts[9+si].split(":")[gi]
                if "." in gt:
                    genos.append(-1)  # missing
                else:
                    a = gt.replace("|","/").split("/")
                    genos.append(sum(1 for x in a if x == "1"))
            chrom_map.setdefault(chrom, []).append((pos, snp_id, ref, alt, genos))
    
    # Write .map file
    with open(f"{out_prefix}.map", "w") as f:
        for chrom, sites in chrom_map.items():
            for pos, snp_id, ref, alt, _ in sites:
                f.write(f"{chrom}\t{snp_id}\t0\t{pos}\n")
    
    # Write .ped file (PLINK ped format: FID IID PAT MAT SEX PHENOTYPE G1G1 G1G2 ...)
    with open(f"{out_prefix}.ped", "w") as f:
        for i, s in enumerate(sample_names):
            genos_per_site = [snp[4][i] for snp in chrom_map[list(chrom_map.keys())[0]]]  # wrong
            # Need to restructure
    
    # Simpler: write .raw file and convert
    # Actually, let's use a different approach: write a VCF with only target samples
    tmp_vcf = f"{out_prefix}_subset.vcf.gz"
    with gzip.open(vcf_path, "rt") as fin, gzip.open(tmp_vcf, "wt") as fout:
        for line in fin:
            if line.startswith("#CHROM"):
                # Reconstruct header with only target samples
                parts = line.strip().split("\t")
                new_header = parts[:9] + sample_names
                fout.write("\t".join(new_header) + "\n")
                continue
            if line.startswith("#"):
                fout.write(line)
                continue
            parts = line.strip().split("\t")
            new_parts = parts[:9] + [parts[9+i] for i in sample_idx]
            fout.write("\t".join(new_parts) + "\n")
    
    # Convert with PLINK
    cmd = f"{PLINK} --vcf {tmp_vcf} --make-bed --out {out_prefix} --allow-extra-chr --silent --noweb 2>/dev/null"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  PLINK error: {result.stderr[:200]}")
        return None
    return out_prefix

def compute_ld(bed_prefix, max_kb=2000):
    """Compute r² using PLINK."""
    cmd = f"{PLINK} --bfile {bed_prefix} --r2 --ld-window 10000 --ld-window-kb {max_kb} --ld-window-r2 0 --allow-extra-chr --out {bed_prefix}_ld --silent --noweb 2>/dev/null"
    subprocess.run(cmd, shell=True, capture_output=True)
    
    ld_file = f"{bed_prefix}_ld.ld"
    try:
        ld = pd.read_csv(ld_file, sep=r"\s+", engine="python")
        if len(ld) == 0:
            return None
        ld["dist_kb"] = abs(ld["BP_A"] - ld["BP_B"]) / 1000
        # Bin by distance (10kb bins)
        bins = np.arange(0, max_kb + 10, 10)
        ld["bin"] = pd.cut(ld["dist_kb"], bins=bins)
        result = ld.groupby("bin", observed=True).agg(
            r2=("R2", "mean"), n=("R2", "count"),
            dist_kb=("dist_kb", "mean")).reset_index()
        return result[result["n"] >= 5]  # require at least 5 pairs per bin
    except:
        return None

# ── Convert and compute ──
print("Converting VCF to PLINK...")
field_bed = write_plink_from_vcf(VCF, FIELD, str(OUT/"pop_a"))
lab_bed = write_plink_from_vcf(VCF, LAB, str(OUT/"pop_b"))

if field_bed and lab_bed:
    print("\nComputing LD decay...")
    field_ld = compute_ld(field_bed)
    lab_ld = compute_ld(lab_bed)
    
    # ── Ne from LD ──
    def ne_ld(r2, dist_kb):
        """Ne from Hill & Weir (1988) simplified: Ne ≈ 1/(4*r²*c) where c = genetic distance."""
        c = dist_kb / 1000  # rough Morgans
        if r2 <= 0 or c <= 0: return np.nan
        return 1.0 / (4 * r2 * c)
    
    print("\n=== LD-based Ne estimates ===")
    for name, ld in [(POP_A, field_ld), (POP_B, lab_ld)]:
        if ld is not None:
            mid = ld[(ld["dist_kb"]>=50) & (ld["dist_kb"]<=100)]
            if len(mid):
                r2 = mid["r2"].mean()
                ne = ne_ld(r2, 75/1000)  # 75kb in Morgans
                print(f"  {name}: r²(50-100kb)={r2:.4f} → Ne ≈ {ne:,.0f}")
    
    # ── Plot ──
    fig, ax = plt.subplots(figsize=(85*MM, 70*MM))
    if field_ld is not None:
        ax.plot(field_ld["dist_kb"], field_ld["r2"], color=CAMPO, lw=1.5, label=POP_A, marker="o", ms=2)
    if lab_ld is not None:
        ax.plot(lab_ld["dist_kb"], lab_ld["r2"], color=MOZO, lw=1.5, label=POP_B, marker="o", ms=2)
    ax.set_xlabel("Physical distance (kb)", fontsize=9)
    ax.set_ylabel("Mean r²", fontsize=9)
    ax.set_xlim(0, 500)
    ax.set_ylim(0, 1)
    ax.legend(fontsize=8)
    ax.set_title("LD decay", fontsize=10, fontweight="bold")
    ax.tick_params(labelsize=7)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    
    fig.savefig(f"{FIG}/A6_ld_decay.pdf", bbox_inches="tight", pad_inches=0.05)
    fig.savefig(f"{FIG}/A6_ld_decay.png", dpi=300, bbox_inches="tight", pad_inches=0.05, facecolor="white")
    plt.close(fig)
    print(f"\nSaved {FIG}/A6_ld_decay.pdf|png")
else:
    print("ERROR: PLINK conversion failed")
