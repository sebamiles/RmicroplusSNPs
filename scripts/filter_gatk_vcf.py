#!/usr/bin/env python3
"""Hard-filter GATK RNA-seq VCF: site filters, DP mask, missingness, cluster filter."""

from __future__ import annotations

import argparse
import gzip
from collections import deque
from pathlib import Path


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def parse_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in info.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
        elif item:
            out[item] = "1"
    return out


def site_pass(info: dict[str, str], args: argparse.Namespace) -> bool:
    def fget(key: str, default: float) -> float:
        try:
            return float(info.get(key, default))
        except ValueError:
            return default

    if fget("QD", 99) < args.qd:
        return False
    if fget("FS", 0) > args.fs:
        return False
    if fget("SOR", 0) > args.sor:
        return False
    if fget("MQ", 99) < args.mq:
        return False
    if "MQRankSum" in info and fget("MQRankSum", 0) < -12.5:
        return False
    if "ReadPosRankSum" in info and fget("ReadPosRankSum", 0) < -8.0:
        return False
    return True


def mask_genotypes(fmt: str, samples: list[str], min_dp: int) -> list[str]:
    keys = fmt.split(":")
    out = []
    for sample in samples:
        vals = sample.split(":")
        d = dict(zip(keys, vals))
        gt = d.get("GT", "./.")
        try:
            dp = int(d.get("DP", "0") or "0")
        except ValueError:
            dp = 0
        if gt in (".", "./.", ".|.") or dp < min_dp:
            d["GT"] = "./."
        out.append(":".join(d.get(k, ".") for k in keys))
    return out


def mask_allele_balance(fmt: str, samples: list[str], min_dp: int) -> list[str]:
    """Mask individual heterozygotes with implausible allelic balance.

    RNA-seq can show ASE, so this is deliberately a genotype-level mask rather
    than a site-level rejection: a single imbalanced sample must not discard a
    well-supported polymorphism in the rest of the cohort.
    """
    keys = fmt.split(":")
    if "AD" not in keys:
        return samples
    ad_i = keys.index("AD")
    out = []
    for sample in samples:
        vals = sample.split(":")
        gt = vals[0] if vals else "./."
        if gt in ("0/1", "1/0", "0|1", "1|0") and len(vals) > ad_i:
            try:
                ref_depth, alt_depth = [int(x) for x in vals[ad_i].split(",")[:2]]
                total = ref_depth + alt_depth
                if total >= min_dp and not 0.2 <= alt_depth / total <= 0.8:
                    vals[0] = "./."
            except (ValueError, ZeroDivisionError):
                pass
        out.append(":".join(vals))
    return out


def cluster_fail_positions(
    records: list[tuple[str, int]],
    window: int,
    cluster_size: int,
) -> set[tuple[str, int]]:
    """Mark sites that fall in clusters of >= cluster_size SNPs within window bp."""
    if window <= 0 or cluster_size <= 1:
        return set()
    fail: set[tuple[str, int]] = set()
    by_chrom: dict[str, list[int]] = {}
    for chrom, pos in records:
        by_chrom.setdefault(chrom, []).append(pos)
    for chrom, positions in by_chrom.items():
        positions.sort()
        q: deque[int] = deque()
        for pos in positions:
            q.append(pos)
            while q and pos - q[0] > window:
                q.popleft()
            if len(q) >= cluster_size:
                for p in q:
                    fail.add((chrom, p))
    return fail


def filter_vcf(inp: Path, outp: Path, args: argparse.Namespace) -> dict[str, int]:
    stats = {
        "in": 0,
        "kept": 0,
        "fail_site": 0,
        "fail_multi": 0,
        "fail_indel": 0,
        "fail_miss": 0,
        "fail_cluster": 0,
        "fail_mask": 0,
    }
    # Two-pass for cluster filter: collect candidate sites then emit.
    candidates: list[tuple[str, int, list[str]]] = []
    headers: list[str] = []
    mask_intervals: list[tuple[str, int, int]] = []
    if args.mask_bed:
        for line in Path(args.mask_bed).read_text(encoding="utf-8", errors="replace").splitlines():
            if not line or line.startswith("#") or line.startswith("track"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            mask_intervals.append((parts[0], int(parts[1]), int(parts[2])))
        mask_intervals.sort()

    def in_mask(chrom: str, pos: int) -> bool:
        """0-based BED half-open; VCF POS is 1-based."""
        if not mask_intervals:
            return True
        # binary search over intervals for chrom
        lo, hi = 0, len(mask_intervals)
        while lo < hi:
            mid = (lo + hi) // 2
            if mask_intervals[mid][0] < chrom or (
                mask_intervals[mid][0] == chrom and mask_intervals[mid][2] < pos
            ):
                lo = mid + 1
            else:
                hi = mid
        for i in range(max(0, lo - 2), min(len(mask_intervals), lo + 3)):
            c, start, end = mask_intervals[i]
            if c == chrom and start < pos <= end:
                return True
        return False

    with open_text(inp) as hin:
        for line in hin:
            if line.startswith("#"):
                headers.append(line)
                continue
            stats["in"] += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            ref, alt = parts[3], parts[4]
            if "," in alt or len(ref) != 1 or len(alt) != 1:
                if len(ref) != 1 or any(len(a) != 1 for a in alt.split(",")):
                    stats["fail_indel"] += 1
                else:
                    stats["fail_multi"] += 1
                continue
            if parts[6] not in ("PASS", "."):
                stats["fail_site"] += 1
                continue
            info = parse_info(parts[7])
            if not site_pass(info, args):
                stats["fail_site"] += 1
                continue
            chrom, pos = parts[0], int(parts[1])
            if args.mask_bed and not in_mask(chrom, pos):
                stats["fail_mask"] += 1
                continue
            samples = mask_genotypes(parts[8], parts[9:], args.min_dp)
            samples = mask_allele_balance(parts[8], samples, args.min_dp)
            n = len(samples)
            missing = sum(1 for s in samples if s.split(":")[0] in ("./.", ".", ".|."))
            if n and (missing / n) > args.max_missing:
                stats["fail_miss"] += 1
                continue
            parts[9:] = samples
            candidates.append((chrom, pos, parts))

    clustered = cluster_fail_positions(
        [(c, p) for c, p, _ in candidates],
        args.cluster_window,
        args.cluster_size,
    )

    outp.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if str(outp).endswith(".gz") else open
    with opener(outp, "wt", encoding="utf-8") as hout:  # type: ignore[arg-type]
        for line in headers:
            hout.write(line)
        for chrom, pos, parts in candidates:
            if (chrom, pos) in clustered:
                stats["fail_cluster"] += 1
                continue
            hout.write("\t".join(parts) + "\n")
            stats["kept"] += 1
    return stats


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--in", dest="inp", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-dp", type=int, default=8)
    p.add_argument("--max-missing", type=float, default=0.5)
    p.add_argument("--qd", type=float, default=2.0)
    p.add_argument("--fs", type=float, default=30.0)
    p.add_argument("--sor", type=float, default=3.0)
    p.add_argument("--mq", type=float, default=40.0)
    p.add_argument("--cluster-window", type=int, default=35)
    p.add_argument("--cluster-size", type=int, default=3)
    p.add_argument("--mask-bed", default="", help="Optional mappability∩exon BED (keep sites inside)")
    args = p.parse_args()
    if not args.mask_bed:
        args.mask_bed = ""
    stats = filter_vcf(Path(args.inp), Path(args.out), args)
    print("filter_gatk_vcf:", stats)


if __name__ == "__main__":
    main()
