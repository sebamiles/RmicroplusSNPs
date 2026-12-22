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
"""A8_fstats.py — f3, f4, D-stat for admixture tests between Field subgroups and Lab."""
import gzip
import numpy as np
import pandas as pd
from pathlib import Path
import sys
sys.path.insert(0, str(_find_manuscript_dir()))
from style import *

ROOT = Path(_R).resolve()
OUT = Path(_R) / "results/analyses/A8_fstats"
FIG = Path(_R) / "results/analyses/A8_fstats/figures"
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

# Chromosomes are taken from the VCF itself (no assembly-specific list).
MAIN_CHROMS: set[str] | None = None

def load_vcf(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.strip().split("\t")[9:]; break
        chroms, rows = [], []
        for line in f:
            if line.startswith("#"): continue
            parts = line.strip().split("\t")
            chroms.append(parts[0])
            gi = parts[8].split(":").index("GT")
            row = []
            for sd in parts[9:]:
                gt = sd.split(":")[gi]
                if "." in gt: row.append(np.nan)
                else:
                    a = gt.replace("|","/").split("/")
                    row.append(sum(1 for x in a if x == "1"))
            rows.append(row)
    return np.array(rows, dtype=float).T, samples, np.array(chroms)

print("Loading VCF...")
G, samples, chroms = load_vcf(ROOT/"results/secondary/popgen/callable_sites.vcf.gz")
si = {s:i for i,s in enumerate(samples)}

def af(group):
    """Per-site allele frequency for a group."""
    idx = [si[s] for s in group if s in si]
    gg = G[idx]
    n = gg.shape[0] * 2 - np.isnan(gg).sum(0)
    p = np.nansum(gg, 0) / n
    called = n > 0
    return p[called], n[called]

def f3_stat(Cx, A, B):
    """f3(C; A, B) — tests if C is a mixture of A and B.
    Negative f3 = evidence of admixture."""
    px, nx = af(Cx)
    pa, na = af(A)
    pb, nb = af(B)
    
    # Need to align sites
    # Simple approach: use all sites, weight by n
    # f3 = px(1-px) - [E_a(p(1-p)) + E_b(p(1-p))]/2
    # But this requires within-pop diversity at the same sites
    
    # Better: compute f3 per site, then weighted average
    # f3_site = (px - pa)(px - pb) - ... simplified
    # Actually: f3(C; A, B) = E[(px - pa)(px - pb)] (Patterson 2012)
    
    # For per-site: need aligned allele frequencies
    # Use the mean AF across all sites (weighted by n)
    # This is approximate but standard for genome-wide f3
    
    # Genome-wide f3
    f3_val = np.average((px - pa) * (px - pb), weights=nx)
    return f3_val

def f4_stat(A, B, C, D=None):
    """f4(A, B; C, D) — tests allele sharing.
    f4 > 0 means A-C sharing > B-C sharing (or A-D > B-D)."""
    pa, na = af(A)
    pb, nb = af(B)
    pc, nc = af(C)
    
    if D is None:
        # Simple f4 without outgroup: f4(A, B; C, C) = 0
        # Need outgroup for meaningful f4
        # Use f3 instead
        return None
    
    pd_arr, nd = af(D)
    
    # f4(A,B;C,D) = E[(pa-pc)(pb-pd)] (Patterson 2012)
    # Weighted by n
    # Approximate: use genome-wide means
    common = set(range(len(pa))) & set(range(len(pb)))
    f4_val = np.average((pa[common] - pc[common]) * (pb[common] - pd_arr[common]),
                        weights=(na[common] + nb[common] + nc[common] + nd[common]) / 4)
    return f4_val

# ── Compute f3 statistics ──
print("\n=== f3 statistics ===\n")
# Groups: the two populations plus any `subgroup` values in the sample sheet.
F3_GROUPS = {POP_B: LAB, POP_A: FIELD}
if SUB_A:
    F3_GROUPS[f"{POP_A}-{SUB_A_NAME}"] = SUB_A
if SUB_B:
    F3_GROUPS[f"{POP_A}-{SUB_B_NAME}"] = SUB_B
if len(F3_GROUPS) < 3:
    raise SystemExit(
        "f3 needs >= 3 groups (e.g. two populations + >=1 subgroup of one "
        "population). Add a `subgroup` column to config/samples.tsv and re-run."
    )

import itertools as _it
f3_tests = []
for c_name, c_group in F3_GROUPS.items():
    others = [(n, g) for n, g in F3_GROUPS.items() if n != c_name]
    for (a_name, a_group), (b_name, b_group) in _it.combinations(others, 2):
        f3_tests.append((f"{c_name}; {a_name}, {b_name}", c_group, a_group, b_group))

results = {}
for test_name, Cx, A, B in f3_tests:
    val = f3_stat(Cx, A, B)
    results[f"f3({test_name})"] = val
    print(f"f3({test_name}) = {val:.6f}  {'ADMIXTURE (negative)' if val < 0 else 'no admixture (positive)'}")

# ── Bootstrap CIs for f3 ──
print("\n=== Bootstrap CIs (1000 replicates) ===\n")

def bootstrap_f3(Cx, A, B, n_boot=1000):
    """Bootstrap f3 by resampling sites."""
    px, nx = af(Cx)
    pa, na = af(A)
    pb, nb = af(B)
    n_sites = len(px)
    
    vals = []
    for _ in range(n_boot):
        idx = np.random.choice(n_sites, size=n_sites, replace=True)
        val = np.average((px[idx] - pa[idx]) * (px[idx] - pb[idx]),
                        weights=nx[idx])
        vals.append(val)
    vals = np.array(vals)
    return float(np.mean(vals)), float(np.std(vals)), float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))

ci_results = []
for name, Cx, A, B in f3_tests:
    mean, se, lo, hi = bootstrap_f3(Cx, A, B)
    admixture = "Yes" if lo < 0 else "No"
    ci_results.append({
        "test": f"f3({name})", "f3": mean, "se": se,
        "ci95_lo": lo, "ci95_hi": hi, "admixture": admixture,
    })
    print(f"  f3({name}) = {mean:.6f} ± {se:.6f} (95% CI: {lo:.6f}–{hi:.6f}) → {admixture}")

# Save
ci_df = pd.DataFrame(ci_results)
ci_df.to_csv(OUT/"A8_f3_statistics.tsv", sep="\t", index=False)
print(f"\nSaved {OUT}/A8_f3_statistics.tsv")

# ── Interpretation ──
print("\n=== Interpretation ===")
for _, row in ci_df.iterrows():
    if row["admixture"] == "Yes":
        print(f"  {row['test']}: NEGATIVE f3 → evidence of admixture")
    else:
        print(f"  {row['test']}: positive f3 → no admixture signal")
