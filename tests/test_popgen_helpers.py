"""Unit tests for popgen genotype helpers."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from popgen_analysis import allele_frequency_divergence, gt_to_dose, allele_freq  # noqa: E402


def test_gt_to_dose() -> None:
    assert gt_to_dose("0/0") == 0.0
    assert gt_to_dose("0/1") == 1.0
    assert gt_to_dose("1/1") == 2.0
    assert gt_to_dose("./.") is None
    assert gt_to_dose("0|1") == 1.0


def test_allele_freq_and_divergence() -> None:
    assert allele_freq([0.0, 2.0, None]) == 0.5
    divergence = allele_frequency_divergence(0.9, 0.1, 10, 10)
    assert divergence is not None and divergence > 0.2


if __name__ == "__main__":
    test_gt_to_dose()
    test_allele_freq_and_divergence()
    print("OK")
