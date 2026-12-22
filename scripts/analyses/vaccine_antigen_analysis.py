#!/usr/bin/env python3

import os as _os
from pathlib import Path
_R = _os.environ.get("SNP_ROOT", ".")
"""
Paper-v4 — Vaccine-antigen analysis (mirrors DetoxAnalysis for antigen genes).

Inputs:
  results/secondary/antigens/antigen_loci.tsv   (blast mapping, previous run)
  /mnt/q/SNPs/VaccineAntigens.txt               (13 query sequences)
  results/secondary/annotate/variants.tsv       (per-variant records + editing_flag)
  results/secondary/popgen/permutation_fst_genes.tsv
  results/secondary/align/<S>/<S>.sorted.bam    (BIME-aligned, all 30 samples)
  resources/genomes/secondary/annotation.gff

Outputs (Paper-v4):
  analysis/results/vaccine_antigens.tsv         per-gene summary
  analysis/results/vaccine_variants_detail.tsv  per-variant records in antigen genes
"""
import csv, re, os, subprocess, math
from collections import defaultdict

SEC = str(Path(_R) / "results/secondary")
GFF = str(Path(_R) / "resources/genomes/secondary/annotation.gff")
OUT = str(Path(_R) / "results/analyses/antigens")

KNOWN_ANTIGENS = {   # optional short labels for common tick vaccine queries
 "KJ626366.1": ("AQP1",      "aquaporin"),
 "KP406519.1": ("AQP2",      "aquaporin"),
 "M29321.1":   ("BM86",      "gut antigen"),
 "GBBR01000100.1": ("Chitinase 1", "enzyme"),
 "KF784792.1": ("GST (class-conserved)", "detox/enzyme"),
 "DQ118970.1": ("MP4 metalloprotease", "secreted"),
 "KC990104.1": ("RmS-5 serpin", "serpin"),
 "KM115651.1": ("Subolesin/Akirin", "conserved"),
 "GU994210.1": ("VDAC",      "mitochondrial"),
}
UNMAPPED = {
 "KC990100.1": "RmS-1 serpin — ambiguous (multi-copy loci)",
 "KC990110.1": "RmS-11 serpin — ambiguous (multi-copy loci)",
 "JX502818.1": "Voraxin alpha-like — no BIME gene model at hit",
 "KY781176.1": ("Vitellogenin receptor — no ortholog recoverable in BIME "
                "(best hit 73% id over 118 bp)"),
 "KP143546.1": "Mitogenome (ND5) — reference control, not an antigen",
}

# ── gene -> exons from GFF ──
loc_exons = defaultdict(list); loc_tx = defaultdict(set)
tx_gene = {}
for line in open(GFF):
    if "\texon\t" not in line: continue
    f = line.rstrip("\n").split("\t")
    m = re.search(r"gene=(LOC\d+)", f[8]); t = re.search(r"ID=(exon-[^;]+)", f[8])
    if m and t:
        loc_exons[m.group(1)].append((f[0], int(f[3]), int(f[4])))
        tx = re.search(r"Parent=rna-([^;]+)", f[8])
        if tx: tx_gene[tx.group(1)] = m.group(1)

def merge(ivs):
    ivs = sorted(ivs); out=[]
    for c,s,e in ivs:
        if out and out[-1][0]==c and s<=out[-1][2]+1: out[-1][2]=max(out[-1][2],e)
        else: out.append([c,s,e])
    return out

# ── map antigens to LOC (from prior blast review) ──
q2loc={}
for r in csv.DictReader(open(f"{SEC}/antigens/antigen_loci.tsv"), delimiter="\t"):
    if r["gene_id"].startswith("LOC"): q2loc[r["query_id"]]=(r["gene_id"], float(r["identity"]), float(r["query_coverage"]))

import sys as _sys
_sys.path.insert(0, str(Path(__file__).resolve().parent))
from groups import load_samples, by_population, two_populations
_samples = load_samples()
_pops = by_population(_samples)
POP_A, POP_B = two_populations(_samples)
samples = [r["sample_id"] for r in _samples]
FIELD = set(_pops[POP_A])
LAB = set(_pops[POP_B])

# Dynamic antigen list: every query in the FASTA (default resources/inputs/
# antigen_queries.fa) plus any mapped locus not in the FASTA.
ANTIGENS = {}
_fa = Path(_R) / "resources/inputs/antigen_queries.fa"
if _fa.exists():
    _hdr = None
    for _line in _fa.read_text().splitlines():
        if _line.startswith(">"):
            _hdr = _line[1:].split()[0]
            ANTIGENS[_hdr] = KNOWN_ANTIGENS.get(_hdr, (_hdr, "query"))
for _q in q2loc:
    ANTIGENS.setdefault(_q, KNOWN_ANTIGENS.get(_q, (_q, "query")))

# ── variants + editing per gene ──
var_by_gene=defaultdict(lambda: {"n":0,"edit":0,"missense":0,"syn":0,"utr3":0,"other":0})
vdetail=[]
for r in csv.DictReader(open(f"{SEC}/annotate/variants.tsv"), delimiter="\t"):
    g=r["gene"]
    if ".1-" in g: g=tx_gene.get(g.replace("exon-","").rsplit("-",1)[0], g)
    if g.startswith("exon-"):
        # fallback: match by exon id prefix
        key=g.replace("exon-","")
        g=next((tg for k,tg in tx_gene.items() if key.startswith(k)), g)
    if not g.startswith("LOC"): continue
    if g not in set(l for l,_,_ in q2loc.values()): continue
    d=var_by_gene[g]; d["n"]+=1
    if r["editing_flag"]=="yes": d["edit"]+=1
    c=r["consequence"]
    if "missense" in c: d["missense"]+=1
    elif "synonymous" in c: d["syn"]+=1
    elif "3_prime_UTR" in c: d["ut3"]=d.get("ut3",0)+1; d["utr3"]=d["ut3"]
    else: d["other"]+=1
    vdetail.append(r)

# ── FST per gene ──
fst={}
for r in csv.DictReader(open(f"{SEC}/popgen/permutation_fst_genes.tsv"), delimiter="\t"):
    try: fst[r["gene"]]=(float(r["mean_weir_fst"]) if r["mean_weir_fst"]!="nan" else None,
                         float(r["q_value"]))
    except: pass

# ── expression: samtools counts over merged exons, all 30 BAMs ──
def expr(loc):
    bed="/tmp/vax/_region.bed"
    with open(bed,"w") as fh:
        for c,s,e in merge(loc_exons[loc]): fh.write(f"{c}\t{s-1}\t{e}\n")
    cnt={}
    for s in samples:
        bam=f"{SEC}/align/{s}/{s}.sorted.bam"
        o=subprocess.run(["samtools","view","-c","-q","255","-L",bed,bam],
                         capture_output=True,text=True)
        cnt[s]=int(o.stdout.strip() or 0)
    fl=[cnt[s] for s in samples if s in FIELD]
    ll=[cnt[s] for s in samples if s in LAB]
    med_f=sorted(fl)[len(fl)//2]; med_l=sorted(ll)[len(ll)//2]
    l2f=math.log2((med_l+1)/(med_f+1))
    # Mann-Whitney (scipy)
    from scipy.stats import mannwhitneyu
    u,p=mannwhitneyu(fl,ll,alternative="two-sided")
    return dict(**{f"median_{POP_A}": med_f, f"median_{POP_B}": med_l}, log2fc=l2f, p=p,
                mean_field=sum(fl)/len(fl), mean_lab=sum(ll)/len(ll))

rows=[]
for q,(name,cls) in ANTIGENS.items():
    if q not in q2loc:
        rows.append(dict(query=q,name=name,status="unmapped")); continue
    loc,pid,qcov=q2loc[q]
    v=var_by_gene.get(loc,{"n":0,"edit":0,"missense":0,"syn":0,"utr3":0,"other":0})
    e=expr(loc)
    f=fst.get(loc,(None,None))
    rows.append(dict(query=q, name=name, locus=loc, product_class=cls,
        blast_identity=pid, query_cov=qcov,
        variants=v["n"], editing_sites=v["edit"],
        missense=v["missense"], synonymous=v["syn"], utr3=v["utr3"], other=v["other"],
        editing_fraction=round(v["edit"]/v["n"],3) if v["n"] else 0.0,
        mean_FST=f[0], FST_q=f[1], **{k:round(x,3) if isinstance(x,float) else x for k,x in e.items()}))

os.makedirs(OUT,exist_ok=True)
cols=["query","name","locus","product_class","blast_identity","query_cov","variants",
      "editing_sites","editing_fraction","missense","synonymous","utr3","other",
      "mean_FST","FST_q",f"median_{POP_A}",f"median_{POP_B}","log2fc","p"]
with open(f"{OUT}/vaccine_antigens.tsv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=cols,delimiter="\t",extrasaction="ignore")
    w.writeheader()
    for r in sorted(rows,key=lambda r:-r.get("variants",0)): w.writerow(r)
with open(f"{OUT}/unmapped_antigens.txt","w") as fh:
    for q in ANTIGENS:
        if q not in q2loc:
            fh.write(f"{q}\t{UNMAPPED.get(q, 'no unique locus in antigen_loci.tsv')}\n")
print(open(f"{OUT}/vaccine_antigens.tsv").read())
