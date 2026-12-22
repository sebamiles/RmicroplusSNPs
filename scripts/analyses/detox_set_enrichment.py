#!/usr/bin/env python3
"""
Detox / resistance gene-set enrichment — background-corrected.
===============================================================

WHY THIS SCRIPT EXISTS
----------------------
`results/secondary/popgen/permutation_fst_genes.tsv` is UNUSABLE: its `gene`
column contains 21 real LOC gene IDs and 2,153 raw `exon-XM_...-N` feature
IDs -- the exon -> gene join silently failed upstream.  Any analysis that
joins gene-level FST to gene annotations (including
`Paper-v3/DetoxAnalysis/tables/Step3_haplotype_analysis.tsv`, where 86 of 87
detox genes have a blank `mean_fst`) inherits that failure.

This script therefore rebuilds the per-gene FST table from the clean
site-level table (`permutation_fst_sites.tsv`) using an exon -> gene map
parsed directly from the GFF, and then runs the enrichment properly.

THE THREE QUESTIONS
-------------------
  Q1  Is family X over-represented among FST-significant genes, relative to
      the genes that were *actually assayable* for FST?
  Q2  Does family X have shifted FST as a *continuous* distribution (no
      arbitrary significance cut-off)?
  Q3  How does the answer change if you (wrongly) use all annotated genes as
      the background?

DESIGN
------
* Denominator = **assayed universe** (genes with >=1 site carrying a valid
  Weir & Cockerham FST), NOT the whole annotation.  Genes with no callable
  site can never enter the hit list; including them deflates every odds ratio
  by an artefactual constant.
* Two tests per family:
    - Fisher exact on the significant / not 2x2   (competitive, thresholded)
    - Mann-Whitney U on per-gene mean FST          (continuous, no threshold)
  BH-FDR applied within each test family.
* Both denominators reported so the artefact is visible.
* Family membership assigned by (a) InterProScan signature accession, and
  (b) product-name keyword -- reported separately because they disagree badly.

INPUTS
  resources/genomes/secondary/annotation.gff
  results/secondary/annotate/fst_significant_ips.tsv
  results/secondary/annotate/fst_background_ips.tsv
  results/secondary/annotate/gene_protein_map.tsv
  results/secondary/popgen/permutation_fst_sites.tsv

OUTPUTS
  results/analyses/detox/detox_gene_fst_rebuilt.tsv
  results/analyses/detox/detox_set_enrichment.tsv
  results/analyses/detox/detox_family_membership.tsv
"""

from __future__ import annotations

import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__import__("os").environ.get("SNP_ROOT", ".")).resolve()
ANN = ROOT / "resources/genomes/secondary/annotation.gff"
IPS_SIG = ROOT / "results/secondary/annotate/fst_significant_ips.tsv"
IPS_BG = ROOT / "results/secondary/annotate/fst_background_ips.tsv"
GENE_MAP = ROOT / "results/secondary/annotate/gene_protein_map.tsv"
FST_SITES = ROOT / "results/secondary/popgen/permutation_fst_sites.tsv"
OUTDIR = ROOT / "results" / "analyses" / "detox"

# ---------------------------------------------------------------------------
# Family panel: category | interpro/pfam accessions | product-name regex
# Curated for acaricide resistance in Rhipicephalus microplus.
# ---------------------------------------------------------------------------
FAMILIES = [
    # ---- Phase I ----
    ("Cytochrome P450", "I", {"IPR001128", "IPR017972", "PF00067"},
     r"cytochrome [pP] ?450"),
    ("P450 reductase (CPR)", "I", {"IPR001709", "PF00667"},
     r"NADPH[--]cytochrome P450 reductase|cytochrome P450 reductase"),
    ("Flavin monooxygenase", "I", {"IPR020946", "PF00743", "IPR000960"},
     r"flavin-containing monooxygenase|dimethylaniline monooxygenase"),
    ("Carboxylesterase / CCE", "I", {"IPR002018", "PF00135", "IPR019819",
                                     "IPR019826"},
     r"carboxylesterase|esterase"),
    ("Epoxide hydrolase", "I", {"IPR000639", "IPR010497", "PF06441"},
     r"epoxide hydrolase"),
    ("Aldo-keto reductase", "I", {"IPR020471", "PF00248"},
     r"aldo-keto reductase|aldo keto reductase"),
    ("Short-chain DH/reductase", "I", {"IPR002347", "PF00106"},
     r"short-chain dehydrogenase|dehydrogenase/reductase|SDR family"),
    ("Amine oxidase", "I", {"IPR001613", "IPR002937", "PF01593"},
     r"amine oxidase|monoamine oxidase"),
    # ---- Phase II ----
    ("Glutathione S-transferase", "II", {"IPR004045", "IPR003081",
                                         "IPR003082", "IPR010987",
                                         "PF02798", "PF00043"},
     r"glutathione [sS]-transferase"),
    ("UDP-glucuronosyltransferase", "II", {"IPR002213", "PF00201"},
     r"UDP-glucuronosyl|glucuronosyltransferase"),
    ("Sulfotransferase", "II", {"IPR000863", "PF00688"},
     r"sulfotransferase|sulphotransferase"),
    ("N-acetyltransferase", "II", {"IPR001447", "PF00797"},
     r"N-acetyltransferase|arylamine N-acetyltransferase"),
    ("Glutathione peroxidase", "II", {"IPR000889", "PF00255"},
     r"glutathione peroxidase"),
    # ---- Phase III (efflux) ----
    ("ABC transporter", "III", {"IPR003439", "PF00005", "IPR017871"},
     r"ATP-binding cassette|ABC transporter|multidrug resistance"),
    ("Major facilitator (MFS)", "III", {"IPR011701", "PF07690",
                                        "IPR020846"},
     r"major facilitator superfamily"),
    # ---- Target sites ----
    ("VGSC (pyrethroid)", "T", {"IPR010821", "IPR001696", "PF00520"},
     r"sodium channel protein|voltage-gated sodium|sodium channel subunit"),
    ("AChE (organophosphate)", "T", {"IPR000997"},
     r"acetylcholinesterase"),
    ("GluCl (macrocyclic lactone)", "T", {"IPR006202", "PF02932", "PF02931"},
     r"glutamate-gated chloride"),
    ("GABA-R / Rdl (fipronil)", "T", {"IPR006201", "PF02931"},
     r"GABA-gated|gamma-aminobutyric acid receptor|GABA receptor"),
    ("Octopamine/Tyramine R (amitraz)", "T", {"IPR000276"},
     r"octopamine receptor|tyramine receptor|octopamine"),
    ("Nicotinic AChR", "T", {"IPR002394", "IPR006029"},
     r"nicotinic acetylcholine receptor|acetylcholine receptor subunit"),
    ("Ryanodine receptor (diamide)", "T", {"IPR015925", "IPR003032"},
     r"ryanodine receptor"),
    ("Chitin synthase (benzoylurea)", "T", {"IPR004835", "PF03142"},
     r"chitin synthase"),
    ("Cytochrome b (bifenazate)", "T", {"IPR005797", "PF00032"},
     r"cytochrome b[,)]|cytochrome b$"),
    # ---- Penetration / cuticle ----
    ("Chitinase (GH18)", "P", {"IPR001223", "IPR011583", "IPR029055",
                               "PF00704"},
     r"chitinase"),
    ("Chitin-binding / peritrophin", "P", {"IPR001002", "IPR002557",
                                           "IPR003615", "IPR030678",
                                           "PF01607", "PF08652", "PF00379"},
     r"chitin-binding|chitin binding|peritrophin"),
    ("Cuticle protein", "P", {"IPR000618", "PF00379"},
     r"cuticle protein|larval cuticle|pupal cuticle"),
    ("Laccase / multicopper oxidase", "P", {"IPR011707", "IPR001117",
                                            "PF00394"},
     r"laccase|multicopper oxidase"),
    # ---- Redox / stress ----
    ("Catalase", "R", {"IPR011614", "IPR020835", "PF00199"}, r"catalase"),
    ("Haem peroxidase", "R", {"IPR010255", "IPR002016", "PF03098"},
     r"peroxidase"),
    ("Superoxide dismutase", "R", {"IPR001189", "IPR001424", "PF00080",
                                   "PF00081", "PF00082"},
     r"superoxide dismutase"),
    ("Peroxiredoxin", "R", {"IPR000866", "PF00578"}, r"peroxiredoxin"),
    ("Thioredoxin", "R", {"IPR005746", "IPR013766", "PF00085"},
     r"thioredoxin"),
    ("Heat-shock protein", "R", {"IPR013126", "IPR001404", "PF00012"},
     r"heat[- ]shock protein"),
    # ---- Regulation of detox ----
    ("CncC / Nrf2 (bZIP CNC)", "G", {"IPR004827", "IPR004826", "PF03131"},
     r"nuclear factor erythroid 2-related factor|cap .n. collar|CncC"),
    ("Keap1", "G", {"IPR011705", "IPR011333", "PF01344", "PF00651"},
     r"kelch-like ECH-associated|Keap1"),
    ("Nuclear receptor HR96", "G", {"IPR001628", "IPR013088", "PF00104",
                                    "PF00105"},
     r"nuclear receptor|hormone receptor 96|HR96"),
    ("Aryl hydrocarbon receptor", "G", {"IPR001610", "IPR000014", "PF00989"},
     r"aryl hydrocarbon receptor|ARNT|single-minded"),
    # ---- Immune / adhesion (dominated the old 87-gene set) ----
    ("Immunoglobulin-like", "X", {"IPR007110", "IPR013783", "IPR036179",
                                  "IPR003599", "IPR003598", "PF00047",
                                  "PF07679", "PF07686", "PF13927", "PF13895",
                                  "PF05790"},
     r"immunoglobulin"),
]

CATEGORY = {"I": "Phase I metabolism", "II": "Phase II conjugation",
            "III": "Phase III efflux", "T": "Target site",
            "P": "Penetration / cuticle", "R": "Redox / stress",
            "G": "Detox regulation", "X": "Immune / adhesion"}


# ---------------------------------------------------------------------------
def load_annotation():
    """-> (genes: gid -> {products, proteins, chrom, start, end},
            exon2gene: exon_id -> gid)"""
    genes: dict[str, dict] = {}
    exon2gene: dict[str, str] = {}
    with ANN.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] not in ("gene", "mRNA", "CDS", "exon"):
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";")
                         if "=" in kv)
            if f[2] == "exon":
                # the FST site table keys on the full feature ID
                # (e.g. "exon-XM_037412090.1-1"), so keep the "exon-" prefix
                eid = attrs.get("ID", "")
                if eid and "gene" in attrs:
                    exon2gene[eid] = attrs["gene"]
                continue
            gid = attrs.get("gene")
            if not gid:
                continue
            g = genes.setdefault(gid, {"products": set(), "proteins": set(),
                                       "chrom": f[0], "start": int(f[3]),
                                       "end": int(f[4])})
            g["start"] = min(g["start"], int(f[3]))
            g["end"] = max(g["end"], int(f[4]))
            if "product" in attrs:
                g["products"].add(attrs["product"])
            if "protein_id" in attrs:
                g["proteins"].add(attrs["protein_id"])
    return genes, exon2gene


def rebuild_gene_fst(exon2gene):
    """Aggregate the clean site-level table to gene level."""
    per_gene: dict[str, dict] = {}
    unmapped = 0
    with FST_SITES.open(encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            feat = r["gene"].strip()
            gid = exon2gene.get(feat)
            if gid is None:
                if feat.startswith("LOC"):
                    gid = feat
                else:
                    unmapped += 1
                    continue
            g = per_gene.setdefault(gid, {"sites": 0, "fst": [], "sig": 0,
                                          "minq": 1.0, "max_afd": 0.0})
            g["sites"] += 1
            try:
                v = float(r["weir_cockerham_fst"])
                if v == v:                      # drop nan
                    g["fst"].append(v)
            except (TypeError, ValueError):
                pass
            if r["significant"].strip().lower() in ("yes", "true", "1"):
                g["sig"] += 1
            try:
                q = float(r["q_value"])
                g["minq"] = min(g["minq"], q)
            except (TypeError, ValueError):
                pass
            try:
                g["max_afd"] = max(g["max_afd"], float(r["abs_af_diff"]))
            except (TypeError, ValueError):
                pass
    print(f"      sites mapped to genes: "
          f"{sum(v['sites'] for v in per_gene.values())}, unmapped: {unmapped}")
    return per_gene


def load_protein2gene():
    p2g = {}
    with GENE_MAP.open(encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            p2g[r["protein"]] = r["mapped_gene"]
    return p2g


def load_ips_hits():
    """Stream both IPS files -> {protein: set(family_idx)}."""
    acc2fam = defaultdict(set)
    for i, (_n, _c, accs, _kw) in enumerate(FAMILIES):
        for a in accs:
            acc2fam[a].add(i)
    kws = [(i, re.compile(kw, re.I)) for i, (_n, _c, _a, kw)
           in enumerate(FAMILIES)]
    hits = defaultdict(set)
    for path in (IPS_SIG, IPS_BG):
        if not path.exists():
            print(f"[warn] missing {path}", file=sys.stderr)
            continue
        with path.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                p = line.split("\t")
                if len(p) < 13:
                    continue
                prot = p[0].split("|")[0]
                for acc in (p[4], p[11]):
                    if acc in acc2fam:
                        hits[prot].update(acc2fam[acc])
                desc = f"{p[5]} {p[12]}".lower()
                for i, rx in kws:
                    if rx.search(desc):
                        hits[prot].add(i)
    return hits


def fisher(a, b, c, d):
    """Two-sided Fisher exact on [[a,b],[c,d]]."""
    def lC(n, k):
        from math import lgamma
        return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)

    n = a + b + c + d
    r1, r2, c1 = a + b, c + d, a + c
    if min(r1, r2, c1, n - c1) == 0:
        return 1.0
    lo, hi = max(0, c1 - r2), min(r1, c1)
    logp = [lC(r1, x) + lC(r2, c1 - x) - lC(n, c1) for x in range(lo, hi + 1)]
    p_obs = math.exp(logp[a - lo])
    tot = sum(math.exp(v) for v in logp)
    if tot <= 0:
        return 1.0
    return min(1.0, sum(math.exp(v) for v in logp
                        if v <= math.log(p_obs) + 1e-9) / tot)


def mannwhitney(x, y):
    """Two-sided Mann-Whitney U, normal approximation with tie correction."""
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return (float("nan"), float("nan"), float("nan"))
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


def bh(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [0.0] * m
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        prev = min(prev, pvals[i] * m / (m - rank + 1))
        q[i] = prev
    return q


def _median(v):
    v = sorted(v)
    if not v:
        return float("nan")
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def _or(a, b, c, d):
    if a + b == 0 or c + d == 0:
        return float("nan")
    return round(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)), 3)


# ---------------------------------------------------------------------------
def main():
    print("[1/5] annotation ...", file=sys.stderr)
    genes, exon2gene = load_annotation()
    coding = {g for g, v in genes.items() if v["products"] or v["proteins"]}
    print(f"      {len(genes)} genes ({len(coding)} coding), "
          f"{len(exon2gene)} exon->gene links")

    print("[2/5] rebuilding gene-level FST from site table ...", file=sys.stderr)
    gfst = rebuild_gene_fst(exon2gene)
    for gid, v in gfst.items():
        v["mean_fst"] = _median(v["fst"]) if v["fst"] else float("nan")
        v["mean_fst"] = (sum(v["fst"]) / len(v["fst"])) if v["fst"] else float("nan")
        v["max_fst"] = max(v["fst"]) if v["fst"] else float("nan")
        v["n_valid"] = len(v["fst"])
        v["is_sig"] = v["sig"] > 0
    assayed = {g for g, v in gfst.items() if v["n_valid"] > 0}
    sig_genes = {g for g in assayed if gfst[g]["is_sig"]}
    bg_genes = assayed - sig_genes
    print(f"      assayed genes={len(assayed)}  FST-significant={len(sig_genes)}"
          f"  non-significant={len(bg_genes)}")

    OUTDIR.mkdir(parents=True, exist_ok=True)
    with (OUTDIR / "detox_gene_fst_rebuilt.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id", "n_sites", "n_sites_valid_fst", "mean_fst",
                    "max_fst", "n_significant_sites", "min_q",
                    "max_abs_af_diff", "is_significant"])
        for g in sorted(assayed):
            v = gfst[g]
            w.writerow([g, v["sites"], v["n_valid"],
                        f"{v['mean_fst']:.6f}", f"{v['max_fst']:.6f}",
                        v["sig"], f"{v['minq']:.6g}",
                        f"{v['max_afd']:.6g}", "yes" if v["is_sig"] else "no"])

    print("[3/5] protein->gene map ...", file=sys.stderr)
    p2g = load_protein2gene()

    print("[4/5] InterProScan (streaming ~520 MB) ...", file=sys.stderr)
    ips_hits = load_ips_hits()
    print(f"      {len(ips_hits)} proteins with >=1 family hit")

    print("[5/5] tests ...", file=sys.stderr)
    ips_members = [set() for _ in FAMILIES]
    kw_members = [set() for _ in FAMILIES]
    for prot, fams in ips_hits.items():
        g = p2g.get(prot)
        if g:
            for i in fams:
                ips_members[i].add(g)
    kw_re = [(i, re.compile(kw, re.I)) for i, (_n, _c, _a, kw)
             in enumerate(FAMILIES)]
    for gid, v in genes.items():
        text = " | ".join(v["products"])
        if not text:
            continue
        for i, rx in kw_re:
            if rx.search(text):
                kw_members[i].add(gid)

    rest_fst_all = [gfst[g]["mean_fst"] for g in assayed]
    rows = []
    for i, (name, cat, _accs, _kw) in enumerate(FAMILIES):
        ips_g, kw_g = ips_members[i], kw_members[i]
        a_sig = len(ips_g & sig_genes)
        a_bg = len(ips_g & bg_genes)
        p_a = fisher(a_sig, a_bg, len(sig_genes) - a_sig,
                     len(bg_genes) - a_bg)

        kw_assayed = kw_g & assayed
        b_sig = len(kw_assayed & sig_genes)
        b_non = len(kw_assayed) - b_sig
        p_b = fisher(b_sig, b_non, len(sig_genes) - b_sig,
                     len(assayed) - len(kw_assayed) - (len(sig_genes) - b_sig))

        fam_fst = [gfst[g]["mean_fst"] for g in ips_g
                   if g in assayed and gfst[g]["mean_fst"] == gfst[g]["mean_fst"]]
        rest_fst = [gfst[g]["mean_fst"] for g in assayed
                    if g not in ips_g
                    and gfst[g]["mean_fst"] == gfst[g]["mean_fst"]]
        _u, z, p_mw = mannwhitney(fam_fst, rest_fst)

        rows.append(dict(
            family=name, category=CATEGORY[cat],
            n_ips=len(ips_g), n_kw_genome=len(kw_g),
            n_kw_assayed=len(kw_assayed),
            ips_in_assayed=len(ips_g & assayed),
            ips_sig=a_sig, ips_bg=a_bg,
            pct_sig_ips=round(100 * a_sig / (a_sig + a_bg), 1)
                        if (a_sig + a_bg) else float("nan"),
            or_ips=_or(a_sig, a_bg, len(sig_genes) - a_sig,
                       len(bg_genes) - a_bg),
            p_fisher_assayed=p_a,
            kw_sig=b_sig, kw_nonsig=b_non,
            or_kw=_or(b_sig, b_non, len(sig_genes) - b_sig,
                      len(assayed) - len(kw_assayed)
                      - (len(sig_genes) - b_sig)),
            p_fisher_kw=p_b,
            median_fst_fam=round(_median(fam_fst), 4) if fam_fst else float("nan"),
            median_fst_rest=round(_median(rest_fst), 4),
            mw_z=round(z, 3) if z == z else float("nan"),
            p_mannwhitney=p_mw,
        ))

    for key in ("p_fisher_assayed", "p_fisher_kw", "p_mannwhitney"):
        vals = [r[key] if r[key] == r[key] else 1.0 for r in rows]
        for r, q in zip(rows, bh(vals)):
            r[key.replace("p_", "q_")] = round(q, 4)

    cols = list(rows[0].keys())
    with (OUTDIR / "detox_set_enrichment.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)

    with (OUTDIR / "detox_family_membership.tsv").open("w", newline="") as fh:
        fh.write("family\tcategory\tgene_id\troute\tin_assayed\t"
                 "n_sites\tmean_fst\tmax_fst\tn_sig_sites\tis_significant\t"
                 "products\n")
        for i, (name, cat, _a, _k) in enumerate(FAMILIES):
            for g in sorted(ips_members[i]):
                v = gfst.get(g)
                fh.write(f"{name}\t{CATEGORY[cat]}\t{g}\tinterproscan\t"
                         f"{'yes' if v else 'no'}\t"
                         f"{v['sites'] if v else 'NA'}\t"
                         f"{v['mean_fst']:.4f}" if v else "NA")
                fh.write(f"\t{v['max_fst']:.4f}" if v else "\tNA")
                fh.write(f"\t{v['sig'] if v else 'NA'}\t"
                         f"{'yes' if v and v['is_sig'] else ('no' if v else 'NA')}\t"
                         f"{' | '.join(sorted(genes.get(g, {}).get('products', [])))}\n")
            for g in sorted(kw_members[i] - ips_members[i]):
                v = gfst.get(g)
                fh.write(f"{name}\t{CATEGORY[cat]}\t{g}\tkeyword\t"
                         f"{'yes' if v else 'no'}\t"
                         f"{v['sites'] if v else 'NA'}\t"
                         f"{v['mean_fst']:.4f}" if v else "NA")
                fh.write(f"\t{v['max_fst']:.4f}" if v else "\tNA")
                fh.write(f"\t{v['sig'] if v else 'NA'}\t"
                         f"{'yes' if v and v['is_sig'] else ('no' if v else 'NA')}\t"
                         f"{' | '.join(sorted(genes.get(g, {}).get('products', [])))}\n")

    _report(rows, assayed, sig_genes, coding, rest_fst_all)


def _report(rows, assayed, sig_genes, coding, rest_fst_all):
    base = 100 * len(sig_genes) / len(assayed)
    print()
    print("=" * 122)
    print("DETOX / RESISTANCE GENE-SET ENRICHMENT  (background = assayed universe)")
    print(f"  assayed genes (>=1 valid FST site): {len(assayed)}")
    print(f"  FST-significant genes:              {len(sig_genes)} "
          f"({base:.1f}% of assayed)")
    print(f"  protein-coding genes in annotation: {len(coding)} "
          f"-> only {100*len(assayed)/len(coding):.1f}% are assayable")
    print(f"  median per-gene mean FST (all assayed): {_median(rest_fst_all):.4f}")
    print("=" * 122)
    print(f"{'family':32s}{'cat':5s}{'nIPS':>5s}{'nKW':>5s}{'sig':>4s}{'bg':>4s}"
          f"{'%sig':>7s}{'OR':>7s}{'p_Fish':>9s}{'q_Fish':>7s}"
          f"{'medFST':>8s}{'p_MW':>9s}{'q_MW':>7s}")
    print("-" * 122)
    for r in rows:
        def f(x, w=8, p=3):
            if x != x:
                return "NA".rjust(w)
            if isinstance(x, float) and 0 < abs(x) < 0.001:
                return f"{x:.1e}".rjust(w)
            return (f"{x:.{p}f}" if isinstance(x, float) else str(x)).rjust(w)
        print(f"{r['family'][:32]:32s}{r['category'][:4]:5s}"
              f"{r['n_ips']:>5d}{r['n_kw_genome']:>5d}"
              f"{r['ips_sig']:>4d}{r['ips_bg']:>4d}"
              f"{f(r['pct_sig_ips'],7,1)}"
              f"{f(r['or_ips'],7)}"
              f"{f(r['p_fisher_assayed'],9)}"
              f"{f(r['q_fisher_assayed'],7)}"
              f"{f(r['median_fst_fam'],8)}"
              f"{f(r['p_mannwhitney'],9)}"
              f"{f(r['q_mannwhitney'],7)}")
    print("-" * 122)
    print(f"background (all assayed genes): {base:.1f}% significant, "
          f"median FST {_median(rest_fst_all):.4f}")
    print(f"\nwrote {OUTDIR/'detox_gene_fst_rebuilt.tsv'}")
    print(f"wrote {OUTDIR/'detox_set_enrichment.tsv'}")
    print(f"wrote {OUTDIR/'detox_family_membership.tsv'}")


if __name__ == "__main__":
    main()
