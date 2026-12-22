#!/usr/bin/env python3
"""Callability-aware PCA / FST / private alleles / SFS from filtered VCF + samples.tsv."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

import numpy as np


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def load_samples(tsv: Path) -> list[dict[str, str]]:
    with open(tsv, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _col(label: str) -> str:
    """Column-name-safe version of a population label."""
    return "".join(ch if ch.isalnum() or ch == "_" else "_" for ch in label)


def gt_to_dose(gt: str) -> float | None:
    if gt in ("./.", ".", ".|.", ""):
        return None
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != 2 or any(a not in ("0", "1") for a in alleles):
        return None
    return float(int(alleles[0]) + int(alleles[1]))


def read_matrix(vcf: Path, sample_ids: list[str], min_call_rate: float, min_batch_call: float, batches: dict[str, str]):
    """Return genotype matrix (n_samples x n_sites), site keys, kept mask info."""
    with open_text(vcf) as handle:
        header = None
        for line in handle:
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                break
        if header is None:
            raise RuntimeError("No VCF header")
        cols = header[9:]
        idx = [cols.index(s) for s in sample_ids if s in cols]
        names = [cols[i] for i in idx]
        batch_of = {s: batches.get(s, "NA") for s in names}
        unique_batches = sorted(set(batch_of.values()))

        rows = []
        keys = []
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            ref, alt = parts[3], parts[4]
            if len(ref) != 1 or len(alt) != 1 or "," in alt:
                continue
            doses = []
            for i in idx:
                gt = parts[9 + i].split(":")[0]
                doses.append(gt_to_dose(gt))
            called = [d is not None for d in doses]
            call_rate = sum(called) / len(doses) if doses else 0
            if call_rate < min_call_rate:
                continue
            # batch-balanced callability
            ok_batches = True
            for b in unique_batches:
                memb = [i for i, s in enumerate(names) if batch_of[s] == b]
                if not memb:
                    continue
                br = sum(called[i] for i in memb) / len(memb)
                if br < min_batch_call:
                    ok_batches = False
                    break
            if not ok_batches:
                continue
            # impute missing with site mean for PCA only (track missing separately)
            called_vals = [d for d in doses if d is not None]
            mean = sum(called_vals) / len(called_vals) if called_vals else 0.0
            row = [mean if d is None else d for d in doses]
            rows.append(row)
            keys.append(f"{parts[0]}:{parts[1]}:{ref}:{alt}")
    mat = np.array(rows, dtype=float).T if rows else np.zeros((len(names), 0))
    return mat, names, keys


def pca(mat: np.ndarray, n_comp: int = 3):
    if mat.size == 0 or mat.shape[1] < 2:
        return None, None
    x = mat - mat.mean(axis=0, keepdims=True)
    # samples x sites
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    scores = u[:, :n_comp] * s[:n_comp]
    var = (s**2) / max(1, (mat.shape[0] - 1))
    pve = var / var.sum() if var.sum() else var
    return scores[:, :n_comp], pve[:n_comp]


def allele_freq(doses: list[float | None]) -> float | None:
    vals = [d for d in doses if d is not None]
    if not vals:
        return None
    return sum(vals) / (2 * len(vals))


def allele_frequency_divergence(p1: float, p2: float, n1: int, n2: int) -> float | None:
    """Squared difference in population allele frequencies, not FST."""
    if n1 < 1 or n2 < 1:
        return None
    return (p1 - p2) ** 2


def pairwise_diploid_diffs(mat: np.ndarray, idx_a: list[int], idx_b: list[int] | None = None):
    """Mean pairwise genotype differences (dose Hamming / 2 ≈ allelic diffs per site).

    Returns (mean_diffs_per_site, mean_het_a, mean_het_b_or_none, pi_a, pi_b_or_none).
    Heterozygosity = fraction of sites with dose==1 among called comparisons.
    π = mean pairwise allelic differences within a population (dose diff / 2).
    """
    if mat.size == 0:
        return None, None, None, None, None

    def het_rate(indices: list[int]) -> float | None:
        if not indices:
            return None
        # mat rows are samples; values are allele doses 0/1/2
        sub = mat[indices, :]
        return float(np.mean(sub == 1.0))

    def within_pi(indices: list[int]) -> float | None:
        if len(indices) < 2:
            return None
        diffs = []
        for i in range(len(indices)):
            for j in range(i + 1, len(indices)):
                # allelic differences: |dose_i - dose_j| / 2, averaged over sites
                diffs.append(float(np.mean(np.abs(mat[indices[i]] - mat[indices[j]]) / 2.0)))
        return float(np.mean(diffs)) if diffs else None

    between = []
    b_idx = idx_b if idx_b is not None else idx_a
    cross = idx_b is not None
    if cross:
        for i in idx_a:
            for j in idx_b:
                between.append(float(np.mean(np.abs(mat[i] - mat[j]) / 2.0)))
    mean_between = float(np.mean(between)) if between else None
    return (
        mean_between,
        het_rate(idx_a),
        het_rate(idx_b) if cross else None,
        within_pi(idx_a),
        within_pi(idx_b) if cross else None,
    )


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--vcf", required=True)
    p.add_argument("--samples", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--min-call-rate", type=float, default=0.8)
    p.add_argument("--min-batch-call", type=float, default=0.5)
    args = p.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    samples = load_samples(Path(args.samples))
    sample_ids = [s["sample_id"] for s in samples]
    meta = {s["sample_id"]: s for s in samples}
    batches = {s["sample_id"]: s["batch"] for s in samples}
    pops = {s["sample_id"]: s["population"] for s in samples}

    mat, names, keys = read_matrix(
        Path(args.vcf), sample_ids, args.min_call_rate, args.min_batch_call, batches
    )
    scores, pve = pca(mat)

    # PCA TSV
    with open(outdir / "pca_scores.tsv", "w", encoding="utf-8") as handle:
        handle.write("sample_id\tpopulation\tbatch\tsubline\tPC1\tPC2\tPC3\n")
        if scores is not None:
            for i, sid in enumerate(names):
                row = scores[i]
                pcs = list(row) + [0.0] * (3 - len(row))
                m = meta.get(sid, {})
                handle.write(
                    f"{sid}\t{m.get('population','')}\t{m.get('batch','')}\t"
                    f"{m.get('subline','')}\t{pcs[0]:.6f}\t{pcs[1]:.6f}\t{pcs[2]:.6f}\n"
                )

    # Per-site allele frequencies + descriptive divergence + private alleles.
    # The actual Weir-Cockerham FST is produced separately by vcftools.
    # Populations are the distinct `population` values in the sample sheet;
    # the headline contrast is the first two (see scripts/analyses/groups.py).
    pop_labels: list[str] = []
    for s in samples:
        if s["population"] not in pop_labels:
            pop_labels.append(s["population"])
    if len(pop_labels) < 2:
        raise ValueError(f"popgen_analysis needs >= 2 populations, found {pop_labels}")
    pop_a, pop_b = pop_labels[0], pop_labels[1]
    idx_a = [i for i, s in enumerate(names) if pops.get(s) == pop_a]
    idx_b = [i for i, s in enumerate(names) if pops.get(s) == pop_b]
    col_a, col_b = _col(pop_a), _col(pop_b)
    divergence_vals = []
    private_a = private_b = 0
    sfs: dict[str, defaultdict] = {lab: defaultdict(int) for lab in pop_labels}

    # Re-scan VCF for AF (only kept sites)
    keyset = set(keys)
    with open_text(Path(args.vcf)) as handle, open(
        outdir / "per_site_allele_frequency_divergence.tsv", "w", encoding="utf-8"
    ) as fout:
        fout.write(f"site\tp_{col_a}\tp_{col_b}\tallele_frequency_divergence\n")
        header = None
        cols = []
        for line in handle:
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                cols = header[9:]
                continue
            if line.startswith("#") or header is None:
                continue
            parts = line.rstrip("\n").split("\t")
            key = f"{parts[0]}:{parts[1]}:{parts[3]}:{parts[4]}"
            if key not in keyset:
                continue
            doses = []
            for sid in names:
                j = cols.index(sid)
                doses.append(gt_to_dose(parts[9 + j].split(":")[0]))
            d_c = [doses[i] for i in idx_a]
            d_m = [doses[i] for i in idx_b]
            pc = allele_freq(d_c)
            pm = allele_freq(d_m)
            if pc is None or pm is None:
                continue
            n1 = sum(1 for d in d_c if d is not None)
            n2 = sum(1 for d in d_m if d is not None)
            divergence = allele_frequency_divergence(pc, pm, n1, n2)
            if divergence is not None:
                divergence_vals.append(divergence)
                fout.write(f"{key}\t{pc:.6f}\t{pm:.6f}\t{divergence:.6f}\n")
            # private alleles (near-fixed vs near-absent)
            if pc > 0.95 and pm < 0.05:
                private_a += 1
            if pm > 0.95 and pc < 0.05:
                private_b += 1
            # folded SFS counts (minor allele count)
            for label, dlist in ((pop_a, d_c), (pop_b, d_m)):
                store = sfs[label]
                called = [d for d in dlist if d is not None]
                if not called:
                    continue
                ac = int(round(sum(called)))
                nchr = 2 * len(called)
                mac = min(ac, nchr - ac)
                store[mac] += 1

    for lab in pop_labels:
        with open(outdir / f"sfs_{lab}.tsv", "w", encoding="utf-8") as handle:
            handle.write("mac\tcount\n")
            for k in sorted(sfs[lab]):
                handle.write(f"{k}\t{sfs[lab][k]}\n")

    mean_between, het_a, het_b, pi_a, pi_b = pairwise_diploid_diffs(mat, idx_a, idx_b)
    het_by_pop = {pop_a: het_a, pop_b: het_b}
    pi_by_pop = {pop_a: pi_a, pop_b: pi_b}

    summary = {
        "n_samples": len(names),
        "n_sites_callability_filtered": len(keys),
        "pve": [float(x) for x in (pve.tolist() if pve is not None else [])],
        "mean_allele_frequency_divergence": float(np.mean(divergence_vals)) if divergence_vals else None,
        "median_allele_frequency_divergence": float(np.median(divergence_vals)) if divergence_vals else None,
        "populations": pop_labels,
        "contrast": [pop_a, pop_b],
        **{f"private_{pop_a}": private_a, f"private_{pop_b}": private_b},
        f"mean_pairwise_allelic_diffs_{pop_a}_vs_{pop_b}": mean_between,
        **{f"mean_heterozygosity_{lab}": het_by_pop[lab] for lab in (pop_a, pop_b)},
        **{f"pi_within_{lab}": pi_by_pop[lab] for lab in (pop_a, pop_b)},
        "note_diploid_metrics": (
            "Pairwise allelic diffs / π are averages of |dose_i-dose_j|/2 over callable SNP sites "
            "(RNA-seq diploid genotypes 0/1/2). Not whole-genome DNA diversity."
        ),
        "caveats": [
            "RNA-seq FST is approximate: variable depth, ASE, and reference-mapping bias.",
            "Missing genotypes are not treated as hom-ref; sites restricted to cross-batch callable set.",
            "Check substructure within each population in the PCA before interpreting pooled contrasts.",
            "ADMIXTURE on RNA-seq SNPs may be unstable — interpret cautiously.",
        ],
    }
    (outdir / "popgen_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    with open(outdir / "population_diploid_comparison.tsv", "w", encoding="utf-8") as handle:
        handle.write("metric\tvalue\tdescription\n")
        handle.write(
            f"n_callable_snp_sites\t{len(keys)}\t"
            "Biallelic SNPs passing callability filters (RNA-seq)\n"
        )
        handle.write(
            f"mean_pairwise_allelic_diffs_{pop_a}_vs_{pop_b}\t{mean_between if mean_between is not None else ''}\t"
            f"Mean |dose_{pop_a}-dose_{pop_b}|/2 over sites (≈ allelic differences per SNP site)\n"
        )
        for lab in (pop_a, pop_b):
            handle.write(
                f"pi_within_{lab}\t{pi_by_pop[lab] if pi_by_pop[lab] is not None else ''}\t"
                f"Mean pairwise allelic diversity within {lab}\n"
            )
            handle.write(
                f"mean_heterozygosity_{lab}\t{het_by_pop[lab] if het_by_pop[lab] is not None else ''}\t"
                f"Fraction of callable sites that are heterozygous in {lab} samples\n"
            )
        handle.write(f"private_{pop_a}\t{private_a}\tNear-fixed in {pop_a}, near-absent in {pop_b}\n")
        handle.write(f"private_{pop_b}\t{private_b}\tNear-fixed in {pop_b}, near-absent in {pop_a}\n")

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
