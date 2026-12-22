"""Tests for editing-site exclusion from VCF."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from exclude_editing_sites import load_sites  # noqa: E402
from permutation_fst import bh_fdr  # noqa: E402


def test_load_editing_bed(tmp_path: Path) -> None:
    bed = tmp_path / "e.bed"
    bed.write_text("chr1\t9\t10\nchr1\t99\t100\n", encoding="utf-8")
    assert load_sites(bed) == {("chr1", 10), ("chr1", 100)}


def test_bh_fdr_monotonic() -> None:
    q = bh_fdr([0.001, 0.02, 0.5])
    assert q[0] <= q[1] <= q[2]
    assert q[0] < 0.05
