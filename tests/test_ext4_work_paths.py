from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def read(relative: str) -> str:
    return (ROOT / relative).read_text(encoding="utf-8")


def test_ext4_work_root_is_centralized() -> None:
    assert "ext4_work_root: /home/smiles/snps_work" in read("config/config.yaml")
    assert "EXT4_WORK_ROOT" in read("workflow/common.smk")
    assert "SCRATCH_ROOT" in read("workflow/common.smk")


def test_star_uses_staged_ext4_index() -> None:
    refs = read("workflow/rules/refs.smk")
    align = read("workflow/rules/align.smk")
    assert "rule stage_star_index" in refs
    assert 'EXT4_WORK_ROOT / "star_index"' in refs
    assert 'EXT4_WORK_ROOT / "star_index"' in align
    assert "ancient(" in align


def test_gatk_work_uses_ext4() -> None:
    align = read("workflow/rules/align.smk")
    call = read("workflow/rules/call.smk")
    assert 'SCRATCH_ROOT / "markdup"' in align
    assert "-Djava.io.tmpdir=$scratch" in align
    assert call.count("-Djava.io.tmpdir=$scratch") >= 5
    assert 'EXT4_WORK_ROOT / "genomicsdb"' in call


def test_other_large_workspaces_use_ext4() -> None:
    # dual.smk now uses chunked minimap2 writing directly to results/dual
    # (no mummer ext4 workspace); genmap/snpeff still stage on ext4.
    assert 'EXT4_WORK_ROOT / "genmap"' in read("workflow/rules/mappability.smk")
    assert 'EXT4_WORK_ROOT / "snpeff"' in read("workflow/rules/annotate.smk")
