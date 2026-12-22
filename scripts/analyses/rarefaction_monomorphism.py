#!/usr/bin/env python3

import os as _os
from pathlib import Path
_R = _os.environ.get("SNP_ROOT", ".")
"""Rarefaction-corrected monomorphism / singleton / pi analysis.

Groups come from config/samples.tsv populations (see groups.py); an optional
--exclude list (comma-separated sample ids) adds reduced-sample point
estimates, the generic equivalent of a low-mapping sensitivity subset.
"""
import gzip, random, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

random.seed(42); np.random.seed(42)
VCF = str(Path(_R) / "results/secondary/popgen/callable_sites.vcf.gz")
OUT = str(Path(_R) / "results/analyses/rarefaction")

import argparse as _ap
import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from groups import load_samples, by_population, two_populations
_parser = _ap.ArgumentParser()
_parser.add_argument("--exclude", default="", help="Comma-separated sample ids dropped for reduced-sample point estimates")
_args = _parser.parse_args()
LOWMAP = [s for s in _args.exclude.split(",") if s]
_samples = load_samples()
_pops = by_population(_samples)
POP_A, POP_B = two_populations(_samples)
FIELD = _pops[POP_A]
LAB = _pops[POP_B]

def load(vcf):
    with gzip.open(vcf,"rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                samples = line.strip().split("\t")[9:]; break
        rows=[]
        for line in f:
            if line.startswith("#"): continue
            fl=line.rstrip("\n").split("\t")
            gi=fl[8].split(":").index("GT")
            row=[]
            for sd in fl[9:]:
                gt=sd.split(":")[gi]
                if "." in gt: row.append(np.nan)
                else:
                    a=gt.replace("|","/").split("/")
                    row.append(sum(1 for x in a if x=="1"))
            rows.append(row)
    return np.array(rows,dtype=float).T, samples

G,samples = load(VCF)
si={s:i for i,s in enumerate(samples)}
print(f"{G.shape[0]} samples x {G.shape[1]} sites")

def stats(ids):
    gg=G[[si[s] for s in ids]]
    nc = gg.shape[0]*2 - np.isnan(gg).sum(0)
    p = np.nansum(gg,0)/nc
    called = nc>0
    poly = called&(p>0)&(p<1); mono = called&((p==0)|(p==1))
    pi = float(np.nanmean((2*p*(1-p))[called]))
    mac = np.minimum(np.nansum(gg,0), nc-np.nansum(gg,0))
    sing = called&(mac==1)
    nt=int(called.sum())
    return dict(n=len(ids), pi=pi, mono_pct=100*int(mono.sum())/nt,
                sing_pct=100*int(sing.sum())/nt)

def rarefy(ids,k,reps=500):
    ms,ss=[],[]
    for _ in range(reps):
        st=stats(random.sample(ids,k)); ms.append(st["mono_pct"]); ss.append(st["sing_pct"])
    return np.mean(ms),np.std(ms),np.mean(ss),np.std(ss)

fld_clean=[s for s in FIELD if s not in LOWMAP]
lab_clean=[s for s in LAB if s not in LOWMAP]
sets={POP_A:FIELD,POP_B:LAB}
if LOWMAP:
    sets[f"{POP_A}_reduced"] = fld_clean
    sets[f"{POP_B}_reduced"] = lab_clean

lines=["# Rarefaction analysis (input: callable_sites.vcf.gz)\n"]
print("\n== Point estimates ==")
point={}
for name,ids in sets.items():
    st=stats(ids); point[name]=st
    print(f"{name:14s} n={st['n']:2d} pi={st['pi']:.4f} mono%={st['mono_pct']:6.2f} sing%={st['sing_pct']:5.2f}")
    lines.append(f"point\t{name}\t{st['n']}\t{st['pi']:.4f}\t{st['mono_pct']:.2f}\t{st['sing_pct']:.2f}\n")

print("\n== Rarefied (500 reps each) ==")
rar={}
for k in (5,8,10,11):
    row=[k]
    for name in sets:
        m,ms_,s,ss_=rarefy(sets[name],min(k,len(sets[name])))
        rar[(name,k)]=(m,ms_,s,ss_)
        print(f"n={k:2d} {name:12s} mono {m:6.2f}±{ms_:4.2f}  sing {s:5.2f}±{ss_:4.2f}")
        lines.append(f"rare\t{name}\t{k}\t{m:.2f}\t{ms_:.2f}\t{s:.2f}\t{ss_:.2f}\n")

os.makedirs(OUT,exist_ok=True)
open(f"{OUT}/monomorphism_rarefaction.tsv","w").writelines(lines)

# figure
fig,axes=plt.subplots(1,2,figsize=(10,4))
ks=[5,8,10,11]
cols={name: ["#1f77b4", "#d62728", "#17becf", "#9467bd"][i % 4] for i, name in enumerate(sets)}
for name in cols:
    ksx=[k for k in ks if k<=len(sets[name])]
    axes[0].errorbar(ksx,[rar[(name,k)][0] for k in ksx],yerr=[rar[(name,k)][1] for k in ksx],
                     label=name,color=cols[name],capsize=3,marker="o")
    axes[1].errorbar(ksx,[rar[(name,k)][2] for k in ksx],yerr=[rar[(name,k)][3] for k in ksx],
                     label=name,color=cols[name],capsize=3,marker="o")
axes[0].set_xlabel("rarefied sample size n"); axes[0].set_ylabel("monomorphic sites (%)")
axes[0].set_title("Monomorphism is strongly n-dependent"); axes[0].legend()
axes[1].set_xlabel("rarefied sample size n"); axes[1].set_ylabel("singleton sites (%)")
axes[1].set_title("Singleton fraction vs n"); axes[1].legend()
plt.tight_layout(); plt.savefig(str(Path(_R) / "results/analyses/rarefaction/fig_rarefaction_monomorphism.png"),dpi=150)
print("\nwrote", f"{OUT}/monomorphism_rarefaction.tsv")
