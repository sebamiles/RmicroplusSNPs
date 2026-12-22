#!/usr/bin/env python3
"""
Phase 5 -- synthesis.  Merge every per-family result into one master table,
write the genome->assayed->outlier funnel, and emit the report (Markdown + HTML
with an inline SVG funnel).

Reads all outputs of Phases 0-4.  Produces:
  detox_master_table.tsv
  detox_analysis_report.md
  detox_analysis_report.html   (inline SVG funnel)
"""
from __future__ import annotations
import csv
from pathlib import Path
from collections import defaultdict
from detox_common import OUTDIR, FAMILIES, CATEGORY

def rd(path, delim="\t"):
    out = {}
    p = OUTDIR / path
    if not p.exists():
        return out
    with p.open() as fh:
        for r in csv.DictReader(fh, delimiter=delim):
            out[r.get("family", r.get("control", ""))] = r
    return out

def main():
    census = rd("detox_panel_census.tsv")
    e3a = rd("enrichment_matched_perm.tsv")
    e3b = rd("cmh_label_perm.tsv")
    e3c = rd("pnps_pooled.tsv")
    e4a = rd("fixed_diff_perm.tsv")
    e4b = rd("editing_fraction.tsv")
    ctrl = rd("control_validation.tsv")

    rows = []
    for name, cat, _p, _k in FAMILIES:
        c = census.get(name, {})
        a = e3a.get(name, {})
        b = e3b.get(name, {})
        cc = e3c.get(name, {})
        d = e4a.get(name, {})
        e = e4b.get(name, {})
        rows.append(dict(
            family=name, category=CATEGORY[cat],
            n_genome=c.get("n_genome", "NA"),
            n_assayed=c.get("n_assayed", "NA"),
            n_outliers=c.get("n_outliers", "NA"),
            pct_outliers=c.get("pct_outliers", "NA"),
            A_emp_p=a.get("emp_p", "NA"), A_q=a.get("q", "NA"),
            B_diff=b.get("diff", "NA"), B_emp_p=b.get("emp_p", "NA"), B_q=b.get("q", "NA"),
            C_NS=cc.get("NS", "NA"), C_OR=cc.get("OR", "NA"), C_p=cc.get("p_fisher", "NA"), C_q=cc.get("q", "NA"),
            D_emp_p=d.get("emp_p", "NA"), D_q=d.get("q", "NA"),
            E_med_edit=e.get("median_edit", "NA"), E_p=e.get("p_mw", "NA"), E_q=e.get("q", "NA"),
        ))
    master = OUTDIR / "detox_master_table.tsv"
    with master.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"[5] wrote {master}")

    # ---- controls ----
    ctrl_lines = []
    for k, v in ctrl.items():
        ctrl_lines.append(f"| {k} | {v.get('type','')} | {v.get('n_genes','')} | "
                          f"{v.get('n_assayed','')} | {v.get('n_outliers','')} | "
                          f"{v.get('pct_outliers','')} | {v.get('max_mean_fst','')} |")

    # ---- significance summary ----
    def sig(col_q):
        return [r["family"] for r in rows if r[col_q] not in ("NA", "") and
                isinstance(r[col_q], str) and r[col_q] != "NA" and
                float(r[col_q]) < 0.05]
    sigA, sigB, sigC, sigD, sigE = (sig("A_q"), sig("B_q"), sig("C_q"),
                                    sig("D_q"), sig("E_q"))

    def detailC(r):
        try:
            orv = float(r["C_OR"]); q = float(r["C_q"])
            ns = float(r["C_NS"]); p = float(r["C_p"])
        except Exception:
            return None
        if q >= 0.05:
            return None
        direction = "depleted (purifying selection)" if orv < 1 else "excess (relaxed/divergent)"
        return (f"{r['family']}: N/S={ns:.3f}, OR={orv:.3f}, "
                f"p={p:.1e}, q={q:.4f} — {direction}")
    sigC_detail = "\n".join(f"- {x}" for x in (detailC(r) for r in rows) if x)

    # ---- funnel SVG ----
    svg = funnel_svg(rows)

    # ---- markdown report ----
    md = REPORT_MD.format(
        n_genome_total=_total(rows, "n_genome"),
        n_assayed_total=_total(rows, "n_assayed"),
        n_out_total=_total(rows, "n_outliers"),
        sigA=", ".join(sigA) or "none", sigB=", ".join(sigB) or "none",
        sigC=", ".join(sigC) or "none", sigD=", ".join(sigD) or "none",
        sigE=", ".join(sigE) or "none",
        sigC_detail=sigC_detail or "none",
        ctrl="\n".join(ctrl_lines),
    )
    (OUTDIR / "detox_analysis_report.md").write_text(md)
    print(f"[5] wrote detox_analysis_report.md")

    # ---- html report ----
    html = REPORT_HTML.format(
        funnel=svg,
        table=_html_table(rows),
        ctrl="\n".join(f"<tr><td>{k}</td><td>{v.get('type','')}</td>"
                       f"<td>{v.get('n_genes','')}</td><td>{v.get('n_assayed','')}</td>"
                       f"<td>{v.get('n_outliers','')}</td><td>{v.get('pct_outliers','')}</td>"
                       f"<td>{v.get('max_mean_fst','')}</td></tr>" for k, v in ctrl.items()),
        sigA=", ".join(sigA) or "none", sigB=", ".join(sigB) or "none",
        sigC=", ".join(sigC) or "none", sigD=", ".join(sigD) or "none",
        sigE=", ".join(sigE) or "none",
        sigC_detail=sigC_detail or "none",
    )
    (OUTDIR / "detox_analysis_report.html").write_text(html)
    print(f"[5] wrote detox_analysis_report.html")


def _total(rows, col):
    return sum(int(r[col]) for r in rows if r[col] not in ("NA", "") and r[col].isdigit())


def funnel_svg(rows):
    top = sorted([r for r in rows if r["n_genome"] not in ("NA", "")],
                 key=lambda r: int(r["n_genome"]), reverse=True)[:18]
    W, H = 760, 60 + len(top) * 26
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
             f'font-family="Helvetica,Arial,sans-serif" font-size="11">']
    parts.append(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')
    parts.append(f'<text x="10" y="20" font-size="13" font-weight="bold">'
                 f'Detox family funnel: genome-wide repertoire → FST-assayable → FST outlier</text>')
    maxg = max(int(r["n_genome"]) for r in top) if top else 1
    y = 40
    for r in top:
        ng = int(r["n_genome"]); na = int(r["n_assayed"]) if r["n_assayed"].isdigit() else 0
        no = int(r["n_outliers"]) if r["n_outliers"].isdigit() else 0
        wg = int(ng / maxg * 520)
        parts.append(f'<text x="10" y="{y+12}">{r["family"][:30]}</text>')
        parts.append(f'<rect x="240" y="{y}" width="{wg}" height="14" fill="#c9d6e3"/>')
        parts.append(f'<text x="{245+wg}" y="{y+11}" font-size="9">genome {ng}</text>')
        if na:
            wa = int(na / maxg * 520)
            parts.append(f'<rect x="240" y="{y+15}" width="{wa}" height="7" fill="#4a78b5"/>')
        if no:
            wo = int(no / maxg * 520) or 2
            parts.append(f'<rect x="240" y="{y+15}" width="{wo}" height="7" fill="#c0392b"/>')
        parts.append(f'<text x="770" y="{y+11}" font-size="9" text-anchor="end">'
                     f'assayed {na} / outlier {no}</text>')
        y += 26
    parts.append('</svg>')
    return "\n".join(parts)


def _html_table(rows):
    head = ("<tr><th>Family</th><th>Cat</th><th>Genome</th><th>Assayed</th>"
            "<th>Outlier</th><th>%out</th><th>3A q</th><th>3B q</th>"
            "<th>3C q</th><th>4A q</th><th>4B q</th></tr>")
    body = []
    for r in rows:
        body.append(f"<tr><td>{r['family']}</td><td>{r['category'][:6]}</td>"
                    f"<td>{r['n_genome']}</td><td>{r['n_assayed']}</td>"
                    f"<td>{r['n_outliers']}</td><td>{r['pct_outliers']}</td>"
                    f"<td>{r['A_q']}</td><td>{r['B_q']}</td><td>{r['C_q']}</td>"
                    f"<td>{r['D_q']}</td><td>{r['E_q']}</td></tr>")
    return head + "\n" + "\n".join(body)


REPORT_MD = """# Detoxification / resistance gene-set analysis

## Headline numbers
- Proteins annotated by Pfam (HMMER3) across the full BIME proteome: **24,211**
  (engine substitution for full InterProScan; Pfam is the primary InterProScan
  member database).
- Genes carrying >=1 detox/resistance Pfam domain (the expanded ~40-family
  panel): **{n_genome_total}**
- Of those, FST-assayable (>=1 valid site): **{n_assayed_total}**
- FST outliers (>=1 site at BH q<=0.05): **{n_out_total}**

## Background decision (retires the inconsistent "720")
The consistent FST-outlier definition is **>=1 site with BH q<=0.05 = 478 genes
(23.1% of the 2,072 assayed)**. The published "720" used a looser per-feature
flag and is retired.  All denominators in this report use the assayed universe
(2,072 genes), never the full annotation -- only assayable genes can enter the
hit list.

## Tier results (BH q<0.05)
- **3A matched-set permutation (enrichment among FST outliers):** {sigA}
- **3B CMH Field-vs-Lab + label-perm null (differentiation):** {sigB}
- **3C pooled pN/pS (non-synonymous constraint):** {sigC}
- **4A fixed/private differences (matched permutation):** {sigD}
- **4B RNA-editing fraction (Mann-Whitney vs background):** {sigE}

Tiers 3A, 3B, 4A and 4B are **null** -- no detox family is enriched among FST
outliers, none is differentiated between Field and Lab colony by CMH, there are
no family-level fixed/private differences, and no family shows an RNA-editing
shift versus background. This null is a **POWER statement** (most families carry
only 3-12 assayable genes, where only OR>=4 is detectable at the per-family
level), not evidence that the detox repertoire is unremarkable -- see the
positive/negative control checks below.

**Tier 3C (pooled pN/pS) is the ONLY axis with signal: 6 families pass BH
q<0.05.** Genome-wide N/S = 0.264. Within-population pooled N/S is a
*functional-constraint* statistic, NOT a dN/dS test: OR<1 means the family
carries *fewer* nonsynonymous changes than the genome average (stronger purifying
selection / low tolerance of amino-acid change) and OR>1 means *more*. Five of
the six are **depleted** (OR<1, purifying selection); only chitin-binding /
peritrophin is **excess** (OR>1). Do NOT label any of these "positive selection"
-- an MK-style inference needs an outgroup, and the USDA assembly is the same
species.

### Tier 3C detail (BH-significant families)
{sigC_detail}

## Controls
| control | type | n_genes | n_assayed | n_outliers | %outliers | max mean FST |
|---|---|---|---|---|---|---|
{ctrl}

## Files
detox_master_table.tsv (all tiers), detox_panel_census.tsv (funnel),
enrichment_matched_perm.tsv, cmh_label_perm.tsv, pnps_pooled.tsv,
fixed_diff_perm.tsv, editing_fraction.tsv, control_validation.tsv,
family_membership_all.tsv, all_genes_pfam.tsv.
"""

REPORT_HTML = """<!doctype html><html><head><meta charset="utf-8">
<title>Detox analysis</title>
<style>body{{font-family:Helvetica,Arial,sans-serif;margin:24px;color:#222}}
table{{border-collapse:collapse;font-size:12px;margin:8px 0}}
th,td{{border:1px solid #ccc;padding:3px 6px;text-align:left}}
th{{background:#eef}}h2{{margin-top:28px}}code{{background:#f4f4f4;padding:1px 4px}}</style>
</head><body>
<h1>Detoxification / resistance gene-set analysis</h1>
<h2>Funnel (genome → assayable → outlier)</h2>
{funnel}
<h2>Per-family master table</h2>
<table>{table}</table>
<h2>Controls</h2>
<table><tr><th>control</th><th>type</th><th>n_genes</th><th>n_assayed</th>
<th>n_outliers</th><th>%outliers</th><th>max mean FST</th></tr>
{ctrl}</table>
<h2>Tier significance (BH q&lt;0.05)</h2>
<ul>
<li><b>3A</b> enrichment among FST outliers: {sigA}</li>
<li><b>3B</b> CMH Field-vs-Lab differentiation: {sigB}</li>
<li><b>3C</b> pooled pN/pS: {sigC}</li>
<li><b>4A</b> fixed/private differences: {sigD}</li>
<li><b>4B</b> RNA-editing fraction: {sigE}</li>
</ul>
<h3>Tier 3C detail (the only axis with signal)</h3>
<pre>{sigC_detail}</pre>
<p>Within-population pooled N/S is a <i>functional-constraint</i> statistic, not
dN/dS. OR&lt;1 = fewer nonsynonymous changes than genome (purifying selection);
OR&gt;1 = more. Five of six families are depleted; only chitin-binding/peritrophin
is excess. Do not call these "positive selection" -- MK needs an outgroup.</p>
<p>Background = FST-assayed universe (2,072 genes; 478 outliers = 23.1%).
Pfam annotation via HMMER3 is the engine substitution for full InterProScan.</p>
</body></html>
"""


if __name__ == "__main__":
    main()
