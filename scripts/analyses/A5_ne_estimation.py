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
"""A5_ne_estimation.py — Ne from SFS using classical moment estimators."""
import gzip
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import sys
sys.path.insert(0, str(_find_manuscript_dir()))
from style import *

ROOT = Path(_R).resolve()
OUT = Path(_R) / "results/analyses/A5_ne_estimation"
FIG = Path(_R) / "results/analyses/A5_ne_estimation/figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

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


# Mutation rate: ~1e-8 per bp per generation (typical for arthropods)
MU = 1e-8

def load_vcf(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.strip().split("\t")[9:]; break
        rows = []
        for line in f:
            if line.startswith("#"): continue
            parts = line.strip().split("\t")
            gi = parts[8].split(":").index("GT")
            row = []
            for sd in parts[9:]:
                gt = sd.split(":")[gi]
                if "." in gt: row.append(np.nan)
                else:
                    a = gt.replace("|","/").split("/")
                    row.append(sum(1 for x in a if x == "1"))
            rows.append(row)
    return np.array(rows, dtype=float).T, samples

print("Loading VCF...")
G, samples = load_vcf(ROOT/"results/secondary/popgen/callable_sites.vcf.gz")
si = {s:i for i,s in enumerate(samples)}

# Compute Ne for each population
print("\n=== Effective population size estimates ===\n")
results = []

for pop_name, pop_samples in [(POP_A, FIELD), (POP_B, LAB)] + ([(f"{POP_A}-{SUB_A_NAME}", SUB_A)] if SUB_A else []):
    idx = [si[s] for s in pop_samples if s in si]
    gg = G[idx]
    n_sites = gg.shape[1]
    
    # Per-site allele counts
    nc = gg.shape[0] * 2 - np.isnan(gg).sum(0)  # chromosomes called
    p = np.nansum(gg, 0) / nc
    
    # Nucleotide diversity (π)
    pi = np.mean(2 * p * (1 - p))
    
    # Watterson's theta (Watterson 1975)
    n_chroms = gg.shape[0] * 2
    a1 = np.sum(1.0 / np.arange(1, n_chroms))
    n_seg = np.sum((p > 0) & (p < 1) & (nc > 0))
    theta_W = n_seg / a1 / n_sites  # per-site theta
    
    # Ne from π: Ne = π / (2μ) for diploid
    Ne_pi = pi / (2 * MU)
    
    # Ne from θ_W: Ne = θ_W / (4μ) for diploid
    Ne_theta = theta_W / (4 * MU)
    
    # Jackknife SE for π
    chroms = np.array(["unknown"] * n_sites)  # placeholder
    # Actually use real chroms
    _, all_samples = load_vcf(ROOT/"results/secondary/popgen/callable_sites.vcf.gz")
    # Need chroms from the VCF — load them
    chroms_all = []
    with gzip.open(ROOT/"results/secondary/popgen/callable_sites.vcf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"): continue
            chroms_all.append(line.split("\t")[0])
    chroms_arr = np.array(chroms_all)
    
    het = 2 * p * (1 - p)
    pseudo = []
    for ch in np.unique(chroms_arr):
        m = chroms_arr == ch
        pseudo.append(np.nanmean(het[m]))
    pseudo = np.array(pseudo)
    se_pi = np.sqrt((len(pseudo)-1)/len(pseudo) * np.sum((pseudo-pseudo.mean())**2))
    
    row = {
        "pop": pop_name,
        "n_samples": len(idx),
        "n_sites": n_sites,
        "pi": pi,
        "theta_W": theta_W,
        "n_segregating": int(n_seg),
        "Ne_from_pi": Ne_pi,
        "Ne_from_theta": Ne_theta,
        "pi_se": se_pi,
        "Ne_ci95_lo": pi / (2*MU) - 1.96*se_pi / (2*MU),
        "Ne_ci95_hi": pi / (2*MU) + 1.96*se_pi / (2*MU),
        "mono_pct": 100 * ((p == 0) | (p == 1)).sum() / n_sites,
    }
    results.append(row)
    
    print(f"{pop_name} (n={len(idx)}):")
    print(f"  π = {pi:.4f} ± {se_pi:.4f}")
    print(f"  θ_W = {theta_W:.4f}")
    print(f"  Ne (from π) ≈ {Ne_pi:,.0f}  (95% CI: {row['Ne_ci95_lo']:,.0f}–{row['Ne_ci95_hi']:,.0f})")
    print(f"  Ne (from θ_W) ≈ {Ne_theta:,.0f}")
    print(f"  % monomorphic = {row['mono_pct']:.1f}%")
    print()

# Save
df = pd.DataFrame(results)
df.to_csv(OUT/"A5_ne_estimates.tsv", sep="\t", index=False)

# Plot
fig, axes = plt.subplots(1, 2, figsize=(170*MM, 65*MM))

# π comparison
pops = df["pop"].tolist()
pis = df["pi"].tolist()
colors = [CAMPO, MOZO, SUB_A_COLOR][:len(results)]
axes[0].bar(range(len(pops)), pis, color=colors, width=0.5, edgecolor="white")
axes[0].set_xticks(range(len(pops)))
axes[0].set_xticklabels(pops, fontsize=8)
axes[0].set_ylabel("Nucleotide diversity (π)", fontsize=9)
axes[0].set_title("Genetic diversity", fontsize=10, fontweight="bold")
for i, v in enumerate(pis):
    axes[0].text(i, v + 0.005, f"{v:.3f}", ha="center", fontsize=8)

# Ne comparison
nes = df["Ne_from_pi"].tolist()
axes[1].bar(range(len(pops)), nes, color=colors, width=0.5, edgecolor="white")
axes[1].set_xticks(range(len(pops)))
axes[1].set_xticklabels(pops, fontsize=8)
axes[1].set_ylabel("Effective population size (Ne)", fontsize=9)
axes[1].set_title("LD-based Ne", fontsize=10, fontweight="bold")
for i, v in enumerate(nes):
    axes[1].text(i, v * 1.05, f"{v:,.0f}", ha="center", fontsize=8)

fig.savefig(f"{FIG}/A5_ne_estimates.pdf", bbox_inches="tight", pad_inches=0.05)
fig.savefig(f"{FIG}/A5_ne_estimates.png", dpi=300, bbox_inches="tight", pad_inches=0.05, facecolor="white")
plt.close(fig)
print(f"Saved {FIG}/A5_ne_estimates.pdf|png")
print(f"Saved {OUT}/A5_ne_estimates.tsv")
