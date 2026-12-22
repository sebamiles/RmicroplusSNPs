#!/usr/bin/env python3
"""Batch × population confounding diagnostics for RNA-seq popgen.

Emits counts, PC variance partition, a simple PERMANOVA on allele-dose
distances, balanced-batch-restricted PCA scores, and generic confounding notes.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from popgen_analysis import gt_to_dose, pca, read_matrix


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def load_samples(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def anova_r2(scores: np.ndarray, groups: list[str]) -> float | None:
    """One-way ANOVA R² for PC1~group (or PC scores matrix first column)."""
    if scores is None or scores.size == 0:
        return None
    y = scores[:, 0]
    labels = sorted(set(groups))
    if len(labels) < 2:
        return None
    overall = float(np.mean(y))
    ss_tot = float(np.sum((y - overall) ** 2))
    if ss_tot <= 0:
        return None
    ss_between = 0.0
    for label in labels:
        idx = [i for i, g in enumerate(groups) if g == label]
        if not idx:
            continue
        mean = float(np.mean(y[idx]))
        ss_between += len(idx) * (mean - overall) ** 2
    return ss_between / ss_tot


def pairwise_euclidean(mat: np.ndarray) -> np.ndarray:
    """n×n distance matrix from sample×site allele doses."""
    n = mat.shape[0]
    dist = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.sqrt(np.sum((mat[i] - mat[j]) ** 2)))
            dist[i, j] = dist[j, i] = d
    return dist


def permanova(dist: np.ndarray, groups: list[str], n_perm: int = 999, seed: int = 1) -> dict:
    """Simple one-factor PERMANOVA (Anderson 2001) returning F and empirical p."""
    rng = np.random.default_rng(seed)
    labels = np.array(groups)
    unique = sorted(set(groups))
    if len(unique) < 2 or dist.shape[0] < 4:
        return {"F": None, "p": None, "n_perm": n_perm}

    def statistic(lab: np.ndarray) -> float:
        n = len(lab)
        ss_t = np.sum(dist ** 2) / (2 * n)
        ss_w = 0.0
        for g in unique:
            idx = np.where(lab == g)[0]
            if len(idx) < 2:
                continue
            sub = dist[np.ix_(idx, idx)]
            ss_w += np.sum(sub ** 2) / (2 * len(idx))
        ss_a = ss_t - ss_w
        df_a = len(unique) - 1
        df_w = n - len(unique)
        if df_w <= 0 or ss_w <= 0:
            return 0.0
        return (ss_a / df_a) / (ss_w / df_w)

    obs = statistic(labels)
    greater = 0
    for _ in range(n_perm):
        perm = labels.copy()
        rng.shuffle(perm)
        if statistic(perm) >= obs:
            greater += 1
    return {"F": float(obs), "p": (greater + 1) / (n_perm + 1), "n_perm": n_perm}


def write_pca(path: Path, names: list[str], meta: dict[str, dict], scores: np.ndarray | None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        handle.write("sample_id\tpopulation\tbatch\tsubline\tPC1\tPC2\tPC3\n")
        if scores is None:
            return
        for i, sid in enumerate(names):
            row = list(scores[i]) + [0.0] * (3 - scores.shape[1])
            m = meta.get(sid, {})
            handle.write(
                f"{sid}\t{m.get('population','')}\t{m.get('batch','')}\t"
                f"{m.get('subline','')}\t{row[0]:.6f}\t{row[1]:.6f}\t{row[2]:.6f}\n"
            )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--balanced-batch", default=None, help="Batch for restricted PCA; default: most balanced batch (both contrast populations)")
    parser.add_argument("--n-perm", type=int, default=999)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    samples = load_samples(Path(args.samples))
    meta = {s["sample_id"]: s for s in samples}
    sample_ids = [s["sample_id"] for s in samples]
    batches = {s["sample_id"]: s["batch"] for s in samples}
    pops = {s["sample_id"]: s["population"] for s in samples}

    grid = Counter((s["batch"], s["population"]) for s in samples)
    grid_rows = [
        {"batch": b, "population": p, "n": n}
        for (b, p), n in sorted(grid.items())
    ]
    with (outdir / "batch_population_counts.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["batch", "population", "n"], delimiter="\t")
        writer.writeheader()
        writer.writerows(grid_rows)

    mat, names, _keys = read_matrix(Path(args.vcf), sample_ids, 0.0, 0.0, batches)
    scores, pve = pca(mat)
    pop_groups = [pops[s] for s in names]
    batch_groups = [batches[s] for s in names]
    r2_pop = anova_r2(scores, pop_groups) if scores is not None else None
    r2_batch = anova_r2(scores, batch_groups) if scores is not None else None

    dist = pairwise_euclidean(mat) if mat.size else np.zeros((0, 0))
    perm_pop = permanova(dist, pop_groups, n_perm=args.n_perm) if dist.size else {"F": None, "p": None}
    perm_batch = permanova(dist, batch_groups, n_perm=args.n_perm) if dist.size else {"F": None, "p": None}

    # Balanced-batch subset: batch containing both contrast populations
    # (first two distinct populations) with the largest balanced size.
    if args.balanced_batch is None:
        pop_labels = []
        for s in samples:
            if s["population"] not in pop_labels:
                pop_labels.append(s["population"])
        best_batch, best_score = None, None
        for bt in sorted(set(batches.values())):
            counts = Counter(pops[s] for s in batches if batches[s] == bt)
            score = (min(counts.get(pop_labels[0], 0), counts.get(pop_labels[1], 0)) if len(pop_labels) > 1 else 0, sum(counts.values()))
            if best_score is None or score > best_score:
                best_batch, best_score = bt, score
        args.balanced_batch = best_batch
    balanced = [
        s for s in names
        if batches.get(s) == args.balanced_batch
    ]
    bal_idx = [names.index(s) for s in balanced]
    bal_mat = mat[bal_idx, :] if bal_idx else np.zeros((0, 0))
    bal_scores, bal_pve = pca(bal_mat)
    write_pca(outdir / "pca_scores_balanced.tsv", balanced, meta, bal_scores)

    summary = {
        "batch_population_counts": grid_rows,
        "pc1_r2_population": r2_pop,
        "pc1_r2_batch": r2_batch,
        "pve": [float(x) for x in (pve.tolist() if pve is not None else [])],
        "permanova_population": perm_pop,
        "permanova_batch": perm_batch,
        "balanced_batch": args.balanced_batch,
        "n_balanced_batch_samples": len(balanced),
        "balanced_batch_populations": dict(Counter(pops[s] for s in balanced)),
        "balanced_batch_pve": [float(x) for x in (bal_pve.tolist() if bal_pve is not None else [])],
        "colony_note": (
            "Subline/label-alias columns in the sample sheet are metadata only; "
            "populations analysed here are the distinct `population` values."
        ),
        "interpretation": (
            "Population and batch are partially confounded. Prefer balanced-batch-restricted "
            "contrasts alongside full-cohort analyses; do not equate FST with selection."
        ),
    }
    (outdir / "batch_confounding_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
