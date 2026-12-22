"""Tests for vaccine-antigen FASTA parsing and mapping selection."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from map_vaccine_antigens import parse_fasta, select_unique_hits  # noqa: E402


def test_parse_fasta_uses_accession_and_description(tmp_path: Path) -> None:
    fasta = tmp_path / "antigens.fa"
    fasta.write_text(">KJ626366.1 aquaporin 1\nACGT\n", encoding="utf-8")
    records = parse_fasta(fasta)
    assert records == [("KJ626366.1", "aquaporin 1", "ACGT")]


def test_select_unique_hits_rejects_near_equivalent_loci() -> None:
    hits = [
        {"query_id": "AQP1", "target": "chr1", "start": 10, "end": 100, "identity": 0.99, "query_coverage": 0.95, "score": 900},
        {"query_id": "AQP1", "target": "chr2", "start": 50, "end": 140, "identity": 0.99, "query_coverage": 0.95, "score": 880},
        {"query_id": "BM86", "target": "chr3", "start": 5, "end": 105, "identity": 0.98, "query_coverage": 0.90, "score": 700},
    ]
    selected, rejected = select_unique_hits(hits, min_identity=0.95, min_coverage=0.80, score_margin=0.05)
    assert selected == [hits[2]]
    assert {row["reason"] for row in rejected} == {"ambiguous"}


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as directory:
        test_parse_fasta_uses_accession_and_description(Path(directory))
    test_select_unique_hits_rejects_near_equivalent_loci()
    print("OK")
