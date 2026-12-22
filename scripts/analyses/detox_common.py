#!/usr/bin/env python3
"""
detox_common.py -- shared fixtures and helpers for the full-proteome
detoxification / resistance gene-set analysis.

All phases import from here so the exon->gene map, the protein->gene map,
the population map, and the family panel are defined exactly once.

Family panel
------------
Each family = (name, category_code, pfam_list_or_None, keyword_or_None).
A gene is assigned to a family if (a) it carries >=1 Pfam accession from
pfam_list (when pfam_list is not None) AND/OR (b) its product name matches
keyword (when keyword is not None).  Families are tested in order and the
first match wins, so a gene belongs to at most one family.

Pfam accessions are the InterProScan member-database terms that define each
family; running HMMER3/Pfam over the whole proteome is functionally
equivalent to the Pfam member-DB branch of InterProScan for family
assignment (engine substitution documented in the report).
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path

import os as _os
ROOT = Path(_os.environ.get("SNP_ROOT", ".")).resolve()
ANN_GFF = ROOT / "resources/genomes/secondary/annotation.gff"
ANN_GTF = ROOT / "resources/genomes/secondary/annotation.gtf"
PROTEIN_FAA = ROOT / "resources/genomes/secondary/protein.faa"
GENE_MAP = ROOT / "results/secondary/annotate/gene_protein_map.tsv"
FST_SITES = ROOT / "results/secondary/popgen/permutation_fst_sites.tsv"
VARIANTS = ROOT / "results/secondary/annotate/variants.tsv"
RESIST = ROOT / "resources/inputs/tick_resistance_genes.tsv"
SAMPLES = ROOT / "config/samples.tsv"
CALLABLE_VCF = ROOT / "results/secondary/popgen/callable_sites.vcf.gz"
FIXED_DIFF = ROOT / "results/primary/popgen/fixed_differences.tsv"
OUTDIR = ROOT / "results" / "analyses" / "detox"
DATADIR = ROOT / "resources" / "annotations"

# ---------------------------------------------------------------------------
# Family panel (category codes: I/II/III = metabolic phases, T = target site,
# P = penetration/cuticle, R = redox/stress, G = regulation, X = immune/adhesion)
# ---------------------------------------------------------------------------
FAMILIES = [
    # ---- Phase I metabolism ----
    ("Cytochrome P450", "I", ["PF00067"], None),
    ("P450 reductase (CPR)", "I", ["PF00667", "PF00111"], None),
    ("Flavin monooxygenase (FMO)", "I", ["PF00743"], None),
    ("Carboxylesterase / CCE", "I", ["PF00135"], "carboxyl|esterase"),
    ("Epoxide hydrolase", "I", ["PF06441"], None),
    ("Aldo-keto reductase (AKR)", "I", ["PF00248"], None),
    ("Short-chain DH/reductase (SDR)", "I", ["PF00106"], None),
    ("Esterase / lipase (broad)", "I", ["PF00561"], None),
    ("Amine oxidase", "I", ["PF01593"], None),
    # ---- Phase II conjugation ----
    ("Glutathione S-transferase", "II", ["PF00043", "PF02798", "PF14497"], None),
    ("UDP-glucuronosyltransferase (UGT)", "II", ["PF00201"], None),
    ("Sulfotransferase (SULT)", "II", ["PF00688", "PF13467"], None),
    ("N-acetyltransferase (NAT)", "II", ["PF00797"], None),
    ("Glutathione peroxidase", "II", ["PF00255"], None),
    ("Catechol O-methyltransferase", "II", ["PF00891"], None),
    # ---- Phase III efflux ----
    ("ABC transporter", "III", ["PF00005", "PF00664", "PF12698"], None),
    ("Major facilitator (MFS)", "III", ["PF07690"], None),
    ("MATE efflux", "III", ["PF01554"], None),
    ("MRP / ABCC", "III", ["PF00005"], "multidrug resistance-associated|MRP"),
    # ---- Target sites (domain + keyword; curated list overlaid in p2) ----
    ("VGSC (pyrethroid)", "T", None, "sodium channel"),
    ("AChE (organophosphate)", "T", ["PF00135"], "acetylcholinesterase"),
    ("GluCl (macrocyclic lactone)", "T", ["PF02932"], "glutamate-gated chloride"),
    ("GABA-R / Rdl (fipronil)", "T", ["PF02932"], "GABA-gated|GABA receptor"),
    ("Octopamine/Tyramine R (amitraz)", "T", ["PF00001"], "octopamine|tyramine receptor"),
    ("Nicotinic AChR", "T", ["PF02932"], "nicotinic acetylcholine"),
    ("Ryanodine receptor (diamide)", "T", None, "ryanodine"),
    ("Chitin synthase (benzoylurea)", "T", ["PF03142", "PF08465"], None),
    ("Cytochrome b (bifenazate)", "T", ["PF00032"], None),
    # ---- Penetration / cuticle ----
    ("Chitinase (GH18)", "P", ["PF00704", "PF00182"], None),
    ("Chitin-binding / peritrophin", "P", ["PF01607", "PF08652", "PF00379"], None),
    ("Cuticle protein", "P", ["PF00379"], "cuticle"),
    ("Laccase / multicopper oxidase", "P", ["PF00394"], None),
    ("Prophenoloxidase", "P", ["PF00659"], None),
    # ---- Redox / stress ----
    ("Catalase", "R", ["PF00199"], None),
    ("Haem peroxidase", "R", ["PF03098", "PF01045"], None),
    ("Superoxide dismutase", "R", ["PF00080", "PF00081", "PF00082"], None),
    ("Peroxiredoxin", "R", ["PF00578"], None),
    ("Thioredoxin", "R", ["PF00085"], None),
    ("Heat-shock protein", "R", ["PF00012"], "heat[_ -]shock"),
    ("Glutathione reductase", "R", None, "glutathione reductase"),
    # ---- Regulation of detox ----
    ("CncC / Nrf2", "G", ["PF03131"], None),
    ("Keap1", "G", ["PF01344", "PF00651"], None),
    ("Nuclear receptor HR96", "G", ["PF00104", "PF00105"], None),
    ("Aryl hydrocarbon receptor (AhR)", "G", ["PF00989"], "aryl hydrocarbon"),
    # ---- Immune / adhesion (dominated the old 87-gene set) ----
    ("Immunoglobulin-like", "X", ["PF00047", "PF07679", "PF05790", "PF13895", "PF13927"], None),
    ("Defensin", "X", ["PF00323", "PF01097"], None),
    ("Kunitz / BmTI protease inhibitor", "X", ["PF00014"], "kunitz|protease inhibitor"),
]

CATEGORY = {"I": "Phase I metabolism", "II": "Phase II conjugation",
            "III": "Phase III efflux", "T": "Target site",
            "P": "Penetration / cuticle", "R": "Redox / stress",
            "G": "Detox regulation", "X": "Immune / adhesion"}

# Curated target-site / resistance genes whose presence we explicitly track.
CURATED_RESISTANCE = [
    "VGSC (pyrethroid)", "AChE (organophosphate)", "GluCl (macrocyclic lactone)",
    "GABA-R / Rdl (fipronil)", "Ryanodine receptor (diamide)",
    "Chitin synthase (benzoylurea)", "Cytochrome b (bifenazate)",
    "Carboxylesterase / CCE", "Glutathione S-transferase",
    "Cytochrome P450", "ABC transporter",
    "Defensin", "Kunitz / BmTI protease inhibitor",
]


# ---------------------------------------------------------------------------
# Maps
# ---------------------------------------------------------------------------
def load_exon2gene():
    """exon feature ID (as used in permutation_fst_sites.tsv) -> LOC gene."""
    e2g = {}
    with ANN_GFF.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            gid = a.get("gene")
            eid = a.get("ID")
            if eid and gid:
                e2g[eid] = gid
    return e2g


def load_prot2gene():
    """XP_ protein accession -> LOC gene (from annotation.gtf protein_id)."""
    p2g = {}
    rx = re.compile(r'gene_id "([^"]+)".*?protein_id "([^"]+)"')
    with ANN_GTF.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if "protein_id" not in line:
                continue
            m = rx.search(line)
            if m:
                p2g[m.group(2)] = m.group(1)
    return p2g


def load_sample_pop():
    """sample_id -> population label (as in samples.tsv)."""
    sp = {}
    with SAMPLES.open(encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sp[r["sample_id"]] = r["population"]
    return sp


def load_gene_products():
    """LOC gene -> set of product-name strings (from GFF)."""
    prod = defaultdict(set)
    with ANN_GFF.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            gid = a.get("gene") or a.get("Name")
            if gid and "product" in a:
                prod[gid].add(a["product"])
    return prod


def load_resistance_terms():
    """curated resistance gene -> (category, search_terms list)."""
    out = {}
    with RESIST.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = [x.strip() for x in line.rstrip("\n").split("\t")]
            if len(p) < 5:
                continue
            symbol, name, category, refseq, terms = p[0], p[1], p[2], p[3], p[4]
            out[symbol] = (category, [t.strip().lower() for t in terms.split(";") if t.strip()])
    return out


# ---------------------------------------------------------------------------
# Stats helpers
# ---------------------------------------------------------------------------
def fisher(a, b, c, d):
    from math import lgamma, exp, log
    n = a + b + c + d
    r1, r2, c1 = a + b, c + d, a + c
    if min(r1, r2, c1, n - c1) == 0:
        return 1.0
    lo, hi = max(0, c1 - r2), min(r1, c1)
    logp = [lgamma(r1 + 1) - lgamma(x + 1) - lgamma(r1 - x + 1)
            + lgamma(r2 + 1) - lgamma(c1 - x + 1) - lgamma(r2 - c1 + x + 1)
            - (lgamma(n + 1) - lgamma(c1 + 1) - lgamma(n - c1 + 1))
            for x in range(lo, hi + 1)]
    p_obs = exp(logp[a - lo])
    tot = sum(exp(v) for v in logp)
    if tot <= 0:
        return 1.0
    return min(1.0, sum(exp(v) for v in logp if v <= log(p_obs) + 1e-9) / tot)


def median(v):
    v = sorted(x for x in v if x == x)
    if not v:
        return float("nan")
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def bh(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [1.0] * m
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        prev = min(prev, pvals[i] * m / (m - rank + 1))
        q[i] = prev
    return q


def or_adj(a, b, c, d):
    if a + b == 0 or c + d == 0:
        return float("nan")
    return round(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)), 3)


def mannwhitney(x, y):
    """Two-sided Mann-Whitney U, normal approximation with tie correction."""
    import math
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return (float("nan"), 0.0, 1.0)
    comb = sorted([(v, 0) for v in x] + [(v, 1) for v in y])
    ranks = [0.0] * len(comb)
    ties, i = [], 0
    while i < len(comb):
        j = i
        while j + 1 < len(comb) and comb[j + 1][0] == comb[i][0]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = avg
        ties.append(j - i + 1)
        i = j + 1
    r1 = sum(ranks[k] for k in range(len(comb)) if comb[k][1] == 0)
    u1 = r1 - n1 * (n1 + 1) / 2.0
    n = n1 + n2
    tie_term = sum(t ** 3 - t for t in ties)
    sd = math.sqrt((n1 * n2 / 12.0) * ((n + 1) - tie_term / (n * (n - 1))))
    if sd == 0:
        return (u1, 0.0, 1.0)
    z = (u1 - n1 * n2 / 2.0) / sd
    return (u1, z, math.erfc(abs(z) / math.sqrt(2)))
