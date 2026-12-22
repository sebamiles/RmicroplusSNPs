"""Unit test for MUMmer show-snps parser."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from dual_genome_affinity import load_mummer_snps  # noqa: E402


def test_show_snps_parser(tmp_path: Path) -> None:
    path = tmp_path / "snps.tsv"
    path.write_text(
        "reference query\nNUCMER\n\n"
        "[P1]\t[SUB]\t[SUB]\t[P2]\t[BUFF]\t[DIST]\t[LEN R]\t[LEN Q]\t[FRM]\t[TAGS]\n"
        "42\tA\tG\t42\t10\t10\t100\t100\t1\tchrSec\tchr1\n",
        encoding="utf-8",
    )
    assert load_mummer_snps(path) == {("chr1", 42): "A"}


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as directory:
        test_show_snps_parser(Path(directory))
    print("OK")
