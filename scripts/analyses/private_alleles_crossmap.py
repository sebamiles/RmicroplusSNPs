#!/usr/bin/env python3

import os as _os
from pathlib import Path
_R = _os.environ.get("SNP_ROOT", ".")
"""
Cross-assembly private-allele analysis (USDA vs BIME).

1. Compute private alleles independently in each assembly:
   freq > 0.95 in Lab & < 0.05 in Field (Lab-private) and vice versa (Field-private).
2. Cross-map each private-allele locus between assemblies by blasting the
   401-bp flanking window of the reference allele against the other genome.
3. At each matched locus, read the allele frequencies in the other assembly:
   is the allele shared? how close to private?
"""
import gzip, subprocess, os, csv
import numpy as np

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from groups import load_samples, by_population, two_populations
_samples = load_samples()
_pops = by_population(_samples)
POP_A, POP_B = two_populations(_samples)  # A = first population, B = second
FIELD = _pops[POP_A]
LAB = _pops[POP_B]
OUT=str(Path(_R) / "results/analyses/crossmap")

def load(vcf):
    with gzip.open(vcf,"rt") as f:
        for line in f:
            if line.startswith("#CHROM"): samples=line.strip().split("\t")[9:]; break
        rows=[]; meta=[]
        for line in f:
            if line.startswith("#"): continue
            fl=line.rstrip("\n").split("\t")
            gi=fl[8].split(":").index("GT")
            row=[]
            for sd in fl[9:]:
                gt=sd.split(":")[gi]
                if "." in gt: row.append(np.nan)
                else: row.append(sum(1 for x in gt.replace("|","/").split("/") if x=="1"))
            rows.append(row); meta.append((fl[0],int(fl[1]),fl[3],fl[4]))
    return np.array(rows,dtype=float).T, samples, meta

def priv_alleles(vcf,label):
    G,samples,meta=load(vcf)
    si={s:i for i,s in enumerate(samples)}
    fi=[si[s] for s in FIELD if s in si]; li=[si[s] for s in LAB if s in si]
    out=[]
    for j,(c,p,ref,alt) in enumerate(meta):
        pf=np.nansum(G[fi,j],0)/ (2*np.sum(~np.isnan(G[fi,j])))
        pl=np.nansum(G[li,j],0)/ (2*np.sum(~np.isnan(G[li,j])))
        if np.isnan(pf) or np.isnan(pl): continue
        tag=None
        if pl>0.95 and pf<0.05: tag=POP_B
        elif pf>0.95 and pl<0.05: tag=POP_A
        if tag:
            df=np.sum(~np.isnan(G[fi,j])); dl=np.sum(~np.isnan(G[li,j]))
            out.append(dict(assembly=label,chrom=c,pos=p,ref=ref,alt=alt,cls=tag,
                            p_field=round(pf,3),p_lab=round(pl,3),  # p_field=POP_A freq, p_lab=POP_B freq (legacy col names)
                            n_field=int(df),n_lab=int(dl)))
    return out

bime=priv_alleles(str(Path(_R) / "results/secondary/popgen/callable_sites.vcf.gz"),"secondary")
usda=priv_alleles(str(Path(_R) / "results/primary/popgen/callable_sites.vcf.gz"),"primary")
print(f"secondary private alleles: {len(bime)} (Lab {sum(1 for b in bime if b['cls']=='Lab')}, Field {sum(1 for b in bime if b['cls']=='Field')})")
print(f"primary private alleles: {len(usda)} (Lab {sum(1 for u in usda if u['cls']=='Lab')}, Field {sum(1 for u in usda if u['cls']=='Field')})")

def flank_fasta(genome,chrom,pos,w=200):
    reg=f"{chrom}:{max(1,pos-w)}-{pos+w}"
    r=subprocess.run(["samtools","faidx",genome,reg],capture_output=True,text=True)
    if r.returncode!=0 or not r.stdout: return None
    seq="".join(r.stdout.splitlines()[1:]).upper()
    return seq

def blast(seq,db):
    if not seq: return None
    open("/tmp/vax/_q.fna","w").write(f">q\n{seq}\n")
    r=subprocess.run(["blastn","-query","/tmp/vax/_q.fna","-db",db,
                      "-outfmt","6 sseqid sstart send pident length","-max_target_seqs","3",
                      "-evalue","1e-40"],capture_output=True,text=True)
    if not r.stdout.strip(): return None
    s=r.stdout.strip().split("\n")[0].split("\t")
    return dict(chrom=s[0],start=int(s[1]),end=int(s[2]),pident=float(s[3]),alen=int(s[4]))

GEN_USDA=str(Path(_R) / "resources/genomes/primary/genome.fna")
GEN_BIME=str(Path(_R) / "resources/genomes/secondary/genome.fna")

# index BIME allele freqs for lookup
G2,samples2,meta2=load(str(Path(_R) / "results/secondary/popgen/callable_sites.vcf.gz"))
si2={s:i for i,s in enumerate(samples2)}
fi2=[si2[s] for s in FIELD if s in si2]; li2=[si2[s] for s in LAB if s in si2]
meta2_d={(c,p):(j) for j,(c,p,_,_) in enumerate(meta2)}

def bime_af(chrom,pos):
    j=meta2_d.get((chrom,pos))
    if j is None: return None,None
    pf=np.nansum(G2[fi2,j])/(2*np.sum(~np.isnan(G2[fi2,j])))
    pl=np.nansum(G2[li2,j])/(2*np.sum(~np.isnan(G2[li2,j])))
    return round(pf,3),round(pl,3)

rows=[]
for u in usda:
    seq=flank_fasta(GEN_USDA,u["chrom"],u["pos"])
    hit=blast(seq,"/tmp/vax/bime_db")
    rec=dict(u)
    if hit:
        # midpoint of alignment ~ orthologous position
        mid=(hit["start"]+hit["end"])//2
        pf,pl=bime_af(hit["chrom"],mid)
        rec.update(bime_chrom=hit["chrom"],bime_pos=mid,bime_pident=hit["pident"],
                   bime_p_field=pf,bime_p_lab=pl)
        if pf is None:
            rec["verdict"]="no secondary variant at orthologous position"
        elif u["cls"]=="Lab":
            if pl>0.95 and pf<0.05: rec["verdict"]="replicated: private in secondary too"
            elif pl>0.95 and pf<0.5: rec["verdict"]="partial: fixed but polymorphic in secondary"
            elif abs(pl-pf)<0.5: rec["verdict"]="shared polymorphism"
            else: rec["verdict"]=f"other (secondary pf={pf}, pl={pl})"
        else:
            if pf>0.95 and pl<0.05: rec["verdict"]="replicated: private in secondary too"
            elif pf>0.95: rec["verdict"]="partial: fixed but not private in secondary"
            else: rec["verdict"]="shared polymorphism"
    else:
        rec.update(bime_chrom=None,bime_pos=None,bime_pident=None,
                   bime_p_field=None,bime_p_lab=None,verdict="no blast hit")
    rows.append(rec)

# and reverse direction for BIME alleles -> USDA
G1,samples1,meta1=load(str(Path(_R) / "results/primary/popgen/callable_sites.vcf.gz"))
si1={s:i for i,s in enumerate(samples1)}
fi1=[si1[s] for s in FIELD if s in si1]; li1=[si1[s] for s in LAB if s in si1]
meta1_d={(c,p):j for j,(c,p,_,_) in enumerate(meta1)}
def usda_af(chrom,pos):
    j=meta1_d.get((chrom,pos))
    if j is None: return None,None
    pf=np.nansum(G1[fi1,j])/(2*np.sum(~np.isnan(G1[fi1,j])))
    pl=np.nansum(G1[li1,j])/(2*np.sum(~np.isnan(G1[li1,j])))
    return round(pf,3),round(pl,3)

rows2=[]
for b in bime:
    seq=flank_fasta(GEN_BIME,b["chrom"],b["pos"])
    hit=blast(seq,"/tmp/vax/usda_db")
    rec=dict(b)
    if hit:
        mid=(hit["start"]+hit["end"])//2
        pf,pl=usda_af(hit["chrom"],mid)
        rec.update(usda_chrom=hit["chrom"],usda_pos=mid,usda_pident=hit["pident"],
                   usda_p_field=pf,usda_p_lab=pl)
        if pf is None:
            rec["verdict"]="no primary variant at orthologous position"
        elif b["cls"]=="Lab":
            if pl>0.95 and pf<0.05: rec["verdict"]="replicated: private in primary too"
            elif pl>0.95: rec["verdict"]="partial: fixed but polymorphic in primary"
            elif abs(pl-pf)<0.5: rec["verdict"]="shared polymorphism"
            else: rec["verdict"]=f"other (primary pf={pf}, pl={pl})"
        else:
            if pf>0.95 and pl<0.05: rec["verdict"]="replicated: private in primary too"
            else: rec["verdict"]="shared/other"
    else:
        rec.update(usda_chrom=None,usda_pos=None,usda_pident=None,usda_p_field=None,
                   usda_p_lab=None,verdict="no blast hit")
    rows2.append(rec)

cols=["assembly","chrom","pos","ref","alt","cls","p_field","p_lab","n_field","n_lab",
      "bime_chrom","bime_pos","bime_pident","bime_p_field","bime_p_lab","verdict"]
with open(f"{OUT}/private_alleles_crossmap_usda.tsv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=cols,delimiter="\t",extrasaction="ignore"); w.writeheader()
    for r in rows: w.writerow(r)
cols2=["assembly","chrom","pos","ref","alt","cls","p_field","p_lab","n_field","n_lab",
       "usda_chrom","usda_pos","usda_pident","usda_p_field","usda_p_lab","verdict"]
with open(f"{OUT}/private_alleles_crossmap_bime.tsv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=cols2,delimiter="\t",extrasaction="ignore"); w.writeheader()
    for r in rows2: w.writerow(r)

print("\n=== primary private alleles -> secondary orthologs ===")
for r in rows:
    print(f"{r['cls']:5s} {r['chrom']}:{r['pos']} {r['ref']}>{r['alt']} "
          f"primary(pf={r['p_field']},pl={r['p_lab']}) -> secondary {r.get('bime_chrom')}:{r.get('bime_pos')} "
          f"(pf={r.get('bime_p_field')},pl={r.get('bime_p_lab')}) :: {r['verdict']}")
print("\n=== secondary private alleles -> primary orthologs ===")
for r in rows2:
    print(f"{r['cls']:5s} {r['chrom']}:{r['pos']} {r['ref']}>{r['alt']} -> primary {r.get('usda_chrom')}:{r.get('usda_pos')} "
          f"(pf={r.get('usda_p_field')},pl={r.get('usda_p_lab')}) :: {r['verdict']}")
