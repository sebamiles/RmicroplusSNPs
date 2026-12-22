"""Tests for callable mask intersection and GenMap bedGraph parsing."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from build_callable_mask import intersect, parse_bedgraph_unique  # noqa: E402


def test_intersect_intervals() -> None:
    a = [("chr1", 0, 100), ("chr1", 200, 300)]
    b = [("chr1", 50, 150), ("chr1", 250, 260)]
    assert intersect(a, b) == [("chr1", 50, 100), ("chr1", 250, 260)]


def test_parse_bedgraph_unique(tmp_path: Path) -> None:
    path = tmp_path / "m.bedgraph"
    path.write_text(
        "chr1\t0\t10\t1.0\nchr1\t10\t20\t1.0\nchr1\t20\t30\t0.5\nchr1\t30\t40\t1.0\n",
        encoding="utf-8",
    )
    intervals = parse_bedgraph_unique(path, min_score=1.0)
    assert intervals == [("chr1", 0, 20), ("chr1", 30, 40)]
