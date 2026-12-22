from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read(relative: str) -> str:
    return (ROOT / relative).read_text(encoding="utf-8")


def test_skip_dual_genome_flag_in_config() -> None:
    cfg = read("config/config.yaml")
    assert "skip_dual_genome: true" in cfg


def test_dual_targets_gated_in_workflow() -> None:
    common = read("workflow/common.smk")
    snakefile = read("workflow/Snakefile")
    report = read("workflow/rules/report.smk")
    assert "SKIP_DUAL_GENOME" in common
    assert "DUAL_TARGETS" in common
    assert "*DUAL_TARGETS" in snakefile
    assert "*DUAL_TARGETS" in report
    assert 'RESULTS / "dual" / "genome_affinity.tsv"' not in snakefile.split("rule dual_all:")[0]
