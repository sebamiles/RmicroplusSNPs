"""Tests for joining antigen loci to population SNP metrics."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from antigen_variant_analysis import antigen_variant_rows  # noqa: E402


def test_antigen_variant_rows_joins_population_frequencies() -> None:
    antigens = [{"query_id": "AQP1", "gene_id": "GENE1", "gene_name": "aquaporin"}]
    variants = [{"chrom": "chr1", "pos": "10", "ref": "A", "alt": "G", "gene": "GENE1"}]
    frequencies = {"chr1:10:A:G": {"p_popA": "0.9", "p_popB": "0.1"}}
    fst = {"chr1:10": "0.7"}
    rows = antigen_variant_rows(antigens, variants, frequencies, fst)
    assert rows[0]["antigen_id"] == "AQP1"
    assert rows[0]["p_popA"] == "0.9"
    assert rows[0]["weir_cockerham_fst"] == "0.7"


if __name__ == "__main__":
    test_antigen_variant_rows_joins_population_frequencies()
    print("OK")
