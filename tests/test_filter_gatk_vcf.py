"""Unit tests for filter_gatk_vcf.py."""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from filter_gatk_vcf import filter_vcf  # noqa: E402
import argparse  # noqa: E402


FIXTURE = """##fileformat=VCFv4.2
##INFO=<ID=QD,Number=1,Type=Float,Description="QD">
##INFO=<ID=FS,Number=1,Type=Float,Description="FS">
##INFO=<ID=SOR,Number=1,Type=Float,Description="SOR">
##INFO=<ID=MQ,Number=1,Type=Float,Description="MQ">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
chr1	100	.	A	G	100	PASS	QD=10;FS=1;SOR=0.5;MQ=60	GT:DP:AD	0/1:20:10,10	0/0:15:15,0	1/1:12:0,12
chr1	200	.	A	G	100	PASS	QD=0.5;FS=1;SOR=0.5;MQ=60	GT:DP:AD	0/1:20:10,10	0/0:15:15,0	1/1:12:0,12
chr1	300	.	A	GT	100	PASS	QD=10;FS=1;SOR=0.5;MQ=60	GT:DP:AD	0/1:20:10,10	0/0:15:15,0	1/1:12:0,12
chr1	400	.	A	G	100	PASS	QD=10;FS=1;SOR=0.5;MQ=60	GT:DP:AD	0/1:2:1,1	./.:0:0,0	./.:0:0,0
"""


def test_filter_keeps_good_snp(tmp_path: Path) -> None:
    inp = tmp_path / "in.vcf"
    out = tmp_path / "out.vcf.gz"
    inp.write_text(FIXTURE, encoding="utf-8")
    args = argparse.Namespace(
        min_dp=8,
        max_missing=0.5,
        qd=2.0,
        fs=30.0,
        sor=3.0,
        mq=40.0,
        cluster_window=35,
        cluster_size=3,
        mask_bed="",
    )
    stats = filter_vcf(inp, out, args)
    assert stats["kept"] == 1
    assert stats["fail_site"] >= 1
    assert stats["fail_indel"] >= 1
    with gzip.open(out, "rt", encoding="utf-8") as handle:
        body = [ln for ln in handle if not ln.startswith("#")]
    assert len(body) == 1
    assert "chr1\t100" in body[0]


def test_cluster_filter_removes_dense_snps(tmp_path: Path) -> None:
    from filter_gatk_vcf import cluster_fail_positions

    fail = cluster_fail_positions(
        [("chr1", 10), ("chr1", 15), ("chr1", 20), ("chr1", 200)],
        window=35,
        cluster_size=3,
    )
    assert ("chr1", 10) in fail and ("chr1", 200) not in fail


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        test_filter_keeps_good_snp(Path(d))
    print("OK")
