#!/usr/bin/env python3
"""
20_pop_distance.py - population-to-reference genetic distance.

Answers: is one population closer to the reference assemblies than the others?
Lower per-base mismatch rate = closer. Groups are supplied with --groups
(group<TAB>sample_id TSV, see make_groups_tsv.py).

Why this and not the de novo consensus audit:
  * The consensus audit measured identity of each group's *de novo* consensus to
    the references. De novo consensus carries ~0.5-1% assembly error, which
    swamps the ~0.1-0.5% biological signal and made all groups look ~99% (and
    the high-coverage pooled Field looked spuriously "closest").
  * Here we map the RAW (bait-filtered, paired) reads straight to each reference
    and count mismatches at callable sites. Raw reads have low, uniform error,
    and we DOWNSAMPLE every group to the same read count so coverage/error is
    equalised across groups -> the comparison is fair.

Two subcommands:
  downsample  equalise read counts across groups (paired, deterministic)
  divergence  per (group, reference) mismatch rate from samtools mpileup,
              Wilson 95% CI, and a Lab-vs-Field comparison table.

Dependencies: minimap2 + samtools 1.x on PATH (the same env that ran the audit).
"""
import argparse
import csv
import gzip
import json
import math
import os
import random
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

# pileup read_bases cleanup
PILE_START = re.compile(r"\^.")                     # ^<mapq>
PILE_INDEL = re.compile(r"[+-]\d+[ACGTNacgtn]+")    # indel ops

MATCH_CH = set(".,")
MIS_CH = set("ACGTNacgtn")


def classify(bases):
    """Return (matches, mismatches) from a samtools mpileup read_bases field."""
    b = PILE_START.sub("", bases)
    b = PILE_INDEL.sub("", b)
    m = sum(1 for ch in b if ch in MATCH_CH)
    mm = sum(1 for ch in b if ch in MIS_CH)
    return m, mm


def wilson(k, n, z=1.96):
    """Wilson score 95% CI for a proportion k/n -> (lo, hi)."""
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = (z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


# ---------------------------------------------------------- downsample
def downsample(r1, r2, prob, seed, out_r1, out_r2):
    rng = random.Random(seed)
    kept = 0
    with gzip.open(r1, "rt") as a, gzip.open(r2, "rt") as b, \
         gzip.open(out_r1, "wt") as oa, gzip.open(out_r2, "wt") as ob:
        while True:
            h = a.readline()
            if not h:
                break
            s1 = [h, a.readline(), a.readline(), a.readline()]
            s2 = [b.readline(), b.readline(), b.readline(), b.readline()]
            if rng.random() < prob:
                oa.writelines(s1)
                ob.writelines(s2)
                kept += 1
    return kept


# ---------------------------------------------------------- divergence
def divergence(bam, ref, dmin=10, dmax=5000, mapq=20, baseq=13):
    cmd = ["samtools", "mpileup", "-f", ref, "-q", str(mapq),
           "-Q", str(baseq), "--no-BAQ", "-d", "5000", bam]
    matches = mism = fixed = hfixed = callable_ = 0
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, text=True)
    for line in proc.stdout:
        if not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 5:
            continue
        depth = int(f[3])
        if depth < dmin or depth > dmax:
            continue
        m, mm = classify(f[4])
        total = m + mm
        if total < dmin or total > dmax:
            continue
        callable_ += 1
        matches += m
        mism += mm
        rf = m / total
        if rf < 0.8:          # majority non-reference (incl. heterozygous sites)
            fixed += 1
        if rf < 0.2:          # >=80% non-reference => HOMOZYGOUS fixed difference;
            hfixed += 1       # robust to the pooling-heterozygosity confound
    proc.wait()
    n = mism + matches
    d = mism / n if n else 0.0
    lo, hi = wilson(mism, n)
    return {"callable": callable_, "matches": matches, "mismatches": mism,
            "divergence": d, "ci_lo": lo, "ci_hi": hi,
            "fixed": fixed, "fixed_rate": (fixed / callable_ if callable_ else 0.0),
            "hfixed": hfixed, "hfixed_rate": (hfixed / callable_ if callable_ else 0.0)}


def cmd_downsample(a):
    kept = downsample(a.r1, a.r2, a.prob, a.seed, a.out_r1, a.out_r2)
    print(f"[downsample] kept {kept} pairs (prob={a.prob:.4f}) -> {a.out_r1}")


def cmd_divergence(a):
    rows = []
    with open(a.manifest) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            grp, ref, bam, refpath = line.split("\t")
            print(f"[divergence] {grp} vs {ref} ...", file=sys.stderr)
            st = divergence(bam, refpath, a.dmin, a.dmax, a.mapq, a.baseq)
            rows.append((grp, ref, st))
            print(f"             d={st['divergence']:.4f} "
                  f"[{st['ci_lo']:.4f},{st['ci_hi']:.4f}] "
                  f"callable={st['callable']} fixed={st['fixed']}",
                  file=sys.stderr)

    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    # detailed TSV
    with open(out / "pop_distance.tsv", "w") as fh:
        fh.write("group\tref\tn_callable\tn_match\tn_mismatch\t"
                 "divergence\tci_lo\tci_hi\tn_fixed\tn_hfixed\t"
                 "fixed_rate\thfixed_rate\n")
        for grp, ref, st in rows:
            fh.write(f"{grp}\t{ref}\t{st['callable']}\t{st['matches']}\t"
                     f"{st['mismatches']}\t{st['divergence']:.6f}\t"
                     f"{st['ci_lo']:.6f}\t{st['ci_hi']:.6f}\t"
                     f"{st['fixed']}\t{st['hfixed']}\t"
                     f"{st['fixed_rate']:.6f}\t{st['hfixed_rate']:.6f}\n")

    # comparison summary
    data = {(grp, ref): st for grp, ref, st in rows}
    lines = []
    lines.append("=== Population-to-reference divergence (lower = closer) ===\n")
    lines.append(f"{'group':8s} {'ref':5s} {'divergence':>11s} "
                 f"{'95% CI':>20s} {'fixed%':>8s} {'hfix%':>7s}")
    for grp, ref, st in rows:
        lines.append(f"{grp:8s} {ref:5s} {st['divergence']:11.4f} "
                     f"[{st['ci_lo']:.4f},{st['ci_hi']:.4f}] "
                     f"{100*st['fixed_rate']:7.2f}% "
                     f"{100*st['hfixed_rate']:6.2f}%")
    lines.append("")
    lines.append("(hfix% = sites >=80% non-reference = HOMOZYGOUS fixed difference; "
                 "robust to pooling-heterozygosity confound)")
    lines.append("")

    _groups_present = []
    for _g, _r, _st in rows:
        if _g not in _groups_present:
            _groups_present.append(_g)
    _base = "Lab" if "Lab" in _groups_present else (_groups_present[0] if _groups_present else None)
    for ref in sorted({r for _, r, _ in rows}):
        lines.append(f"--- {ref}: {_base} vs other groups ---")
        lab = data.get((_base, ref)) if _base else None
        if not lab:
            continue
        for fg in [g for g in _groups_present if g != _base]:
            fgst = data.get((fg, ref))
            if not fgst:
                continue
            d_lab, d_fg = lab["divergence"], fgst["divergence"]
            n_lab = lab["mismatches"] + lab["matches"]
            n_fg = fgst["mismatches"] + fgst["matches"]
            var = d_lab * (1 - d_lab) / n_lab + d_fg * (1 - d_fg) / n_fg
            se = math.sqrt(var)
            diff = d_lab - d_fg
            cilo, cihi = diff - 1.96 * se, diff + 1.96 * se
            verdict = (f"{_base} CLOSER" if cihi < 0 else
                       f"{fg} CLOSER" if cilo > 0 else "no clear difference")
            lines.append(
                f"  {_base} d={d_lab:.4f} hfix={100*lab['hfixed_rate']:.2f}%  "
                f"{fg} d={d_fg:.4f} hfix={100*fgst['hfixed_rate']:.2f}%  "
                f"Δd={diff:+.4f} [{cilo:+.4f},{cihi:+.4f}]  -> {verdict}")
        lines.append("")

    summary = "\n".join(lines)
    (out / "pop_distance_summary.txt").write_text(summary)
    print(summary)


# ---------------------------------------------------- per-sample aggregation
def mann_whitney(x, y):
    """Mann-Whitney U with tie-corrected normal approximation (no scipy)."""
    n1, n2 = len(x), len(y)
    if n1 < 1 or n2 < 1:
        return float("nan"), float("nan")
    z = [*x, *y]
    order = sorted(range(len(z)), key=z.__getitem__)
    # average ranks with ties
    ranks = [0.0] * len(z)
    i = 0
    while i < len(z):
        j = i
        while j + 1 < len(z) and z[order[j + 1]] == z[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    R1 = sum(ranks[:n1])
    U1 = R1 - n1 * (n1 + 1) / 2.0
    U2 = n1 * n2 - U1
    U = min(U1, U2)
    mu = n1 * n2 / 2.0
    N = n1 + n2
    # tie correction
    ties = {}
    for v in z:
        ties[v] = ties.get(v, 0) + 1
    tie = sum(t * t * t - t for t in ties.values()) / (N * (N - 1))
    sigma = math.sqrt(n1 * n2 * (N + 1 - tie) / 12.0)
    if sigma == 0:
        return float("nan"), float("nan")
    z = (U - mu - 0.5) / sigma
    p = math.erfc(abs(z) / math.sqrt(2))
    return U, p


def cmd_aggregate(a):
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    per = {}
    with open(a.per_sample) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            per[(r["group"], r["ref"].lower())] = {
                "div": float(r["divergence"]),
                "n": int(r["n_callable"]),
            }

    s2g = defaultdict(list)
    with open(a.groups, encoding="utf-8-sig") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 2:
                continue
            grp, sid = p[0].strip(), p[1].strip()
            if grp == "group":
                continue
            s2g[sid].append(grp)

    data = defaultdict(dict)   # (group, ref) -> {sid: divergence}
    dropped = []
    for (sid, ref), st in per.items():
        if st["n"] < a.min_callable:
            dropped.append((sid, ref, st["n"]))
            continue
        for g in s2g.get(sid, []):
            data[(g, ref)][sid] = st["div"]

    groups = sorted({g for g, _ in data})
    refs = sorted({r for _, r in data})

    with open(out / "per_sample_group_summary.tsv", "w") as fh:
        fh.write("group\tref\tn_samples\tmean\tmedian\tsd\tsem\t"
                 "min\tmax\tmean_pct\n")
        rows = []
        for g in groups:
            for rf in refs:
                vs = list(data[(g, rf)].values())
                if not vs:
                    continue
                n = len(vs); mn = sum(vs)/n
                med = sorted(vs)[n//2] if n % 2 else \
                    (sorted(vs)[n//2 - 1] + sorted(vs)[n//2]) / 2
                var = sum((v - mn)**2 for v in vs) / (n - 1) if n > 1 else 0.0
                sd = math.sqrt(var); sem = sd / math.sqrt(n)
                fh.write(f"{g}\t{rf}\t{n}\t{mn:.6f}\t{med:.6f}\t{sd:.6f}\t"
                         f"{sem:.6f}\t{min(vs):.6f}\t{max(vs):.6f}\t"
                         f"{mn*100:.4f}\n")
                rows.append((g, rf, vs, mn, med, sd, sem))

    out_lines = []
    out_lines.append("=== Per-sample divergence (pooling-free) ===\n")
    out_lines.append(f"{'group':8s} {'ref':5s}  n   mean%    median%   sd%")
    for g in groups:
        for rf in refs:
            r = next((x for x in rows if x[0] == g and x[1] == rf), None)
            if r is None:
                continue
            mn, med, sd = r[3], r[4], r[5]
            out_lines.append(
                f"{g:8s} {rf:5s} {len(r[2]):2d}  {mn*100:7.4f}  "
                f"{med*100:7.4f}  {sd*100:6.4f}")

    out_lines.append("")
    _base2 = "Lab" if "Lab" in groups else (groups[0] if groups else None)
    out_lines.append(f"=== Mann-Whitney U test: {_base2} vs other groups (per ref) ===\n")
    for rf in refs:
        lab = next((x for x in rows if x[0] == _base2 and x[1] == rf), None) if _base2 else None
        if not lab:
            continue
        for fg in [g for g in groups if g != _base2]:
            fgst = next((x for x in rows if x[0] == fg and x[1] == rf), None)
            if not fgst:
                continue
            U, p = mann_whitney(lab[2], fgst[2])
            sig = ("***" if p < 0.001 else "**" if p < 0.01
                   else "*" if p < 0.05 else "ns")
            diff = (sum(lab[2])/len(lab[2]) - sum(fgst[2])/len(fgst[2])) * 100
            out_lines.append(
                f"  {rf}  {_base2} vs {fg:<12s}  Δ mean = {diff:+.4f} pp   "
                f"Mann-Whitney U={U:.0f}  p={p:.4g} {sig}")

    out_lines.append("")
    if dropped:
        out_lines.append(f"Dropped {len(dropped)} (sample,ref) with n_callable"
                         f" < {a.min_callable}")
    text = "\n".join(out_lines)
    (out / "per_sample_summary.txt").write_text(text)
    print(text)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)

    ds = sub.add_parser("downsample")
    ds.add_argument("--r1", required=True)
    ds.add_argument("--r2", required=True)
    ds.add_argument("--prob", type=float, required=True,
                    help="keep fraction of read pairs (target/count)")
    ds.add_argument("--seed", type=int, default=42)
    ds.add_argument("--out-r1", required=True)
    ds.add_argument("--out-r2", required=True)
    ds.set_defaults(func=cmd_downsample)

    dv = sub.add_parser("divergence")
    dv.add_argument("--manifest", required=True,
                    help="tab: group\\tref\\tbam\\trefpath")
    dv.add_argument("--out-dir", required=True)
    dv.add_argument("--dmin", type=int, default=10)
    dv.add_argument("--dmax", type=int, default=5000)
    dv.add_argument("--mapq", type=int, default=20)
    dv.add_argument("--baseq", type=int, default=13)
    dv.set_defaults(func=cmd_divergence)

    ag = sub.add_parser("aggregate",
                        help="per-sample -> per-group stats with Mann-Whitney test")
    ag.add_argument("--per-sample", required=True,
                    help="pop_distance.tsv produced by `divergence` whose "
                         "'group' column actually holds sample ids")
    ag.add_argument("--groups", required=True,
                    help="fst_audit_groups.tsv (group -> sample_id)")
    ag.add_argument("--out-dir", required=True)
    ag.add_argument("--min-callable", type=int, default=1000,
                    help="drop samples with fewer callable sites than this")
    ag.set_defaults(func=cmd_aggregate)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
