#!/usr/bin/env python3
"""Summarize STAR mapping rates, host depletion, and VCF genotype QC gates."""

from __future__ import annotations

import argparse
import gzip
import json
import re
from collections import Counter
from pathlib import Path

TI = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def vcf_qc_metrics(vcf: Path) -> dict:
    transitions = transversions = 0
    het = hom_alt = missing = called = 0
    per_sample_called: Counter[str] = Counter()
    per_sample_total: Counter[str] = Counter()
    sample_ids: list[str] = []
    n_sites = 0
    with open_text(vcf) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                sample_ids = line.rstrip("\n").split("\t")[9:]
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            n_sites += 1
            ref, alt = parts[3].upper(), parts[4].upper()
            if len(ref) == 1 and len(alt) == 1 and "," not in alt:
                if (ref, alt) in TI:
                    transitions += 1
                else:
                    transversions += 1
            for sid, sample in zip(sample_ids, parts[9:]):
                gt = sample.split(":", 1)[0].replace("|", "/")
                per_sample_total[sid] += 1
                if gt in ("./.", ".", ""):
                    missing += 1
                    continue
                called += 1
                per_sample_called[sid] += 1
                a, b = gt.split("/")[:2] if "/" in gt else (gt, gt)
                if a != b:
                    het += 1
                elif a == "1":
                    hom_alt += 1
    titv = (transitions / transversions) if transversions else None
    call_rates = {
        sid: (per_sample_called[sid] / per_sample_total[sid] if per_sample_total[sid] else 0.0)
        for sid in sample_ids
    }
    return {
        "n_sites": n_sites,
        "transitions": transitions,
        "transversions": transversions,
        "titv": titv,
        "n_het": het,
        "n_hom_alt": hom_alt,
        "het_hom_ratio": (het / hom_alt) if hom_alt else None,
        "genotype_missing_rate": (missing / (missing + called)) if (missing + called) else None,
        "per_sample_call_rate": call_rates,
        "mean_sample_call_rate": (sum(call_rates.values()) / len(call_rates) if call_rates else None),
    }


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--genome", required=True)
    p.add_argument("--host-summary", required=True)
    p.add_argument("--align-root", required=True)
    p.add_argument("--hc-vcf", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--titv-warn-low", type=float, default=1.5)
    p.add_argument("--titv-warn-high", type=float, default=3.5)
    args = p.parse_args()

    rates = {}
    for path in Path(args.align_root).glob("*/Log.final.out"):
        text = path.read_text(encoding="utf-8", errors="replace")
        m = re.search(r"Uniquely mapped reads %\s*\|\s*([0-9.]+)", text)
        if m:
            rates[path.parent.name] = float(m.group(1))
    host = json.loads(Path(args.host_summary).read_text(encoding="utf-8"))
    vcf_metrics = vcf_qc_metrics(Path(args.hc_vcf))
    warnings = []
    titv = vcf_metrics.get("titv")
    if titv is not None and (titv < args.titv_warn_low or titv > args.titv_warn_high):
        warnings.append(
            f"Ti/Tv={titv:.3f} outside warn range [{args.titv_warn_low}, {args.titv_warn_high}]"
        )
    summary = {
        "genome": args.genome,
        "n_align_logs": len(rates),
        "mean_unique_map_pct": (sum(rates.values()) / len(rates) if rates else None),
        "per_sample_unique_map_pct": rates,
        "host_summary": host,
        "hc_vcf": args.hc_vcf,
        "bqsr": False,
        "caller": "gatk",
        "vcf_qc": vcf_metrics,
        "qc_warnings": warnings,
        "framing": "expressed_variant_differentiation_rna_seq",
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
