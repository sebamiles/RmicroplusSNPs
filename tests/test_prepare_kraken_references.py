"""Tests for taxid-labelled Kraken2 reference FASTA generation."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from prepare_kraken_references import label_fasta  # noqa: E402


def test_label_fasta_adds_kraken_taxid_header(tmp_path: Path) -> None:
    source = tmp_path / "input.fa"
    output = tmp_path / "output.fa"
    source.write_text(">sequence one\nACGT\n", encoding="utf-8")
    label_fasta(source, output, 5866)
    assert output.read_text(encoding="utf-8") == ">sequence|kraken:taxid|5866 one\nACGT\n"


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as directory:
        test_label_fasta_adds_kraken_taxid_header(Path(directory))
    print("OK")
