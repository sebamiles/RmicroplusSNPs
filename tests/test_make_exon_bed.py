"""Tests for padded exon BED / GATK scatter interval generation."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from make_exon_bed import merge  # noqa: E402


def test_merge_clips_pad_to_contig_end() -> None:
    # Exon at contig end with pad=5 must not exceed contig length (BED exclusive end).
    exons = [("chr1", 90, 100)]
    assert merge(exons, pad=5, contig_lengths={"chr1": 100}) == [("chr1", 85, 100)]


def test_merge_clips_pad_at_contig_start() -> None:
    exons = [("chr1", 0, 10)]
    assert merge(exons, pad=5, contig_lengths={"chr1": 100}) == [("chr1", 0, 15)]


def test_merge_drops_unknown_contigs_when_fai_given() -> None:
    exons = [("chrMissing", 0, 10), ("chr1", 0, 10)]
    assert merge(exons, pad=0, contig_lengths={"chr1": 100}) == [("chr1", 0, 10)]


def test_merge_without_fai_keeps_overhang() -> None:
    # Legacy behavior when no fai is supplied (start still floored at 0).
    exons = [("chr1", 90, 100)]
    assert merge(exons, pad=5, contig_lengths=None) == [("chr1", 85, 105)]


if __name__ == "__main__":
    test_merge_clips_pad_to_contig_end()
    test_merge_clips_pad_at_contig_start()
    test_merge_drops_unknown_contigs_when_fai_given()
    test_merge_without_fai_keeps_overhang()
    print("OK")
