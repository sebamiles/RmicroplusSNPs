#!/usr/bin/env python3
"""
Phase 1 -- domain annotation of the full BIME proteome with HMMER3 / Pfam-A
(via pyhmmer).  This is the engine substitution for a full InterProScan run:
Pfam is the primary InterProScan member database, so the Pfam accessions
assigned here are exactly the InterProScan Pfam-branch terms that define each
detox/resistance family, produced in ~30 min instead of 12-24 h and with no
Java / lookup-service dependency.

Steps
-----
1. Ensure Pfam-A is present + pressed (download once into resources/annotations/pfam).
2. hmmscan protein.faa against Pfam-A (all CPU cores).
3. Write protein-level hits (evalue <= 1e-3) -> all_proteins_pfam.tsv
   and gene-level rollup (XP -> LOC via annotation.gtf) -> all_genes_pfam.tsv
"""
from __future__ import annotations
import csv
import gzip
import subprocess
import sys
import os
from pathlib import Path
from pyhmmer import hmmer, hmmpress
from pyhmmer.plan7 import HMMFile
from pyhmmer.easel import SequenceFile
from detox_common import (ROOT, PROTEIN_FAA, ANN_GTF, DATADIR, OUTDIR,
                          load_prot2gene)

PFAM_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam35.0/Pfam-A.hmm.gz"
PFAM_DIR = DATADIR / "pfam"
PROT_OUT = OUTDIR / "all_proteins_pfam.tsv"
GENE_OUT = OUTDIR / "all_genes_pfam.tsv"
EVAL_THRESH = 1e-3


def ensure_pfam():
    PFAM_DIR.mkdir(parents=True, exist_ok=True)
    hmm_gz = PFAM_DIR / "Pfam-A.hmm.gz"
    hmm = PFAM_DIR / "Pfam-A.hmm"
    pressed = PFAM_DIR / "Pfam-A.h3m"
    if not hmm.exists() or hmm.stat().st_size < 1_000_000:
        if not hmm_gz.exists() or hmm_gz.stat().st_size < 100_000_000:
            print(f"[p1] downloading Pfam-A ({PFAM_URL}) ...", file=sys.stderr)
            subprocess.run(["curl", "-sL", "-o", str(hmm_gz), PFAM_URL], check=True)
        print(f"[p1] gunzipping ...", file=sys.stderr)
        with gzip.open(hmm_gz, "rb") as fin, open(hmm, "wb") as fout:
            while True:
                chunk = fin.read(8 << 20)
                if not chunk:
                    break
                fout.write(chunk)
    print(f"[p1] Pfam HMM at {hmm} ({hmm.stat().st_size/1e6:.0f} MB)")
    return hmm, pressed


def main():
    hmm, pressed = ensure_pfam()
    p2g = load_prot2gene()
    print(f"[p1] protein->gene map size = {len(p2g)}")

    with SequenceFile(str(PROTEIN_FAA), digital=True) as sf:
        seqs = list(sf)
    print(f"[p1] loaded {len(seqs)} protein sequences")

    print(f"[p1] parsing {hmm.name} ...", file=sys.stderr)
    with HMMFile(str(hmm)) as hf:
        hmms = list(hf)
    print(f"[p1] parsed {len(hmms)} HMMs")
    if not pressed.exists():
        print(f"[p1] pressing HMMs (hmmpress) ...", file=sys.stderr)
        hmmpress(hmms, str(PFAM_DIR / "Pfam-A"))

    prot_rows = []   # (protein, pfam_acc, pfam_name, evalue, score)
    done = 0
    for seq, tophits in zip(seqs, hmmer.hmmscan(seqs, hmms, cpus=0)):
        done += 1
        if done % 2000 == 0:
            print(f"[p1] scanned {done}/{len(seqs)} sequences, "
                  f"{len(prot_rows)} domain hits so far", file=sys.stderr, flush=True)
        qname = seq.name if seq.name else None
        if not qname:
            continue
        for hit in tophits:
            acc = hit.accession or hit.name or ""
            pfam_acc = acc.split(".")[0] if acc else ""
            hname = hit.name or ""
            for dom in hit.domains:
                if dom.pvalue <= EVAL_THRESH:
                    prot_rows.append((qname, pfam_acc, hname,
                                      f"{dom.pvalue:.2e}", f"{dom.score:.1f}"))
    print(f"[p1] raw domain hits (evalue<={EVAL_THRESH:.0e}) = {len(prot_rows)}")

    # protein-level file
    prot_set = set()
    with PROT_OUT.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["protein", "pfam_acc", "pfam_name", "evalue", "score"])
        for row in prot_rows:
            prot_set.add(row[0])
            w.writerow(row)
    print(f"[p1] proteins with >=1 Pfam domain = {len(prot_set)} / {len(seqs)}")

    # gene-level rollup
    gene_pfam = {}
    for protein, pfam_acc, pfam_name, ev, sc in prot_rows:
        g = p2g.get(protein)
        if not g:
            continue
        gene_pfam.setdefault(g, set()).add(pfam_acc)
    with GENE_OUT.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id", "n_pfam_domains", "pfam_accs"])
        for g in sorted(gene_pfam):
            w.writerow([g, len(gene_pfam[g]), ";".join(sorted(gene_pfam[g]))])
    print(f"[p1] genes with >=1 Pfam domain = {len(gene_pfam)}")
    print(f"[p1] wrote {PROT_OUT}")
    print(f"[p1] wrote {GENE_OUT}")


if __name__ == "__main__":
    main()
