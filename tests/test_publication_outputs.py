"""Smoke test for publication figure/table generation."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def test_publication_outputs(tmp_path: Path) -> None:
    results = tmp_path / "results"
    genome = "primary"
    samples = tmp_path / "samples.tsv"
    write(
        samples,
        "sample_id\tpopulation\tbatch\tsubline\n"
        "C1\tpopA\tbatch1\t\n"
        "M1\tpopB\tbatch2\tsub1\n",
    )
    write(
        results / "host" / "host_depletion_summary.tsv",
        "sample_id\ttotal_pairs\tkept_pairs\thost_fraction\tpopulation\tbatch\n"
        "C1\t100\t90\t0.1\tpopA\tbatch1\nM1\t100\t95\t0.05\tpopB\tbatch2\n",
    )
    write(
        results / genome / "variants" / "core_qc_summary.json",
        json.dumps({"per_sample_unique_map_pct": {"C1": 80.0, "M1": 82.0}}),
    )
    write(
        results / genome / "popgen" / "pca_scores.tsv",
        "sample_id\tpopulation\tbatch\tsubline\tPC1\tPC2\tPC3\n"
        "C1\tpopA\tbatch1\t\t1\t2\t0\nM1\tpopB\tbatch2\tsub1\t-1\t-2\t0\n",
    )
    write(
        results / genome / "popgen" / "weir_fst.weir.fst",
        "CHROM\tPOS\tWEIR_AND_COCKERHAM_FST\nchr1\t10\t0.2\nchr1\t20\t0.4\n",
    )
    write(results / genome / "popgen" / "sfs_popA.tsv", "mac\tcount\n1\t2\n")
    write(results / genome / "popgen" / "sfs_popB.tsv", "mac\tcount\n1\t3\n")
    write(
        results / genome / "popgen" / "popgen_summary.json",
        json.dumps({"n_sites_callability_filtered": 2}),
    )
    write(
        results / genome / "annotate" / "variants.tsv",
        "chrom\tpos\tref\talt\tgene\tconsequence\timpact\tsubclass\tediting_flag\n"
        "chr1\t10\tA\tG\tGene1\tmissense_variant\tMODERATE\ttransition\tyes\n",
    )
    write(
        results / genome / "editing" / "editing_candidates.tsv",
        "chrom\tpos\tref\talt\tgene\tconsequence\timpact\tsubclass\tediting_flag\n"
        "chr1\t10\tA\tG\tGene1\tmissense_variant\tMODERATE\ttransition\tyes\n",
    )
    write(results / "dual" / "genome_affinity.tsv", "sample_id\tn_sites\tn_secondary_like\taffinity\nC1\t1\t1\t1\nM1\t1\t0\t0\n")
    write(
        results / genome / "antigens" / "antigen_loci.tsv",
        "query_id\ttarget\tstart\tend\tstrand\tidentity\tquery_coverage\tscore\tgene_id\tgene_name\treason\n"
        "AQP1\tchr1\t1\t100\t+\t0.99\t0.95\t100\tGENE1\taquaporin\t\n",
    )
    write(
        results / genome / "antigens" / "antigen_population_SNPs.tsv",
        "antigen_id\tantigen_gene_id\tantigen_gene_name\tchrom\tpos\tref\talt\tgene\tconsequence\timpact\tsubclass\tediting_flag\tp_popA\tp_popB\tweir_cockerham_fst\n"
        "AQP1\tGENE1\taquaporin\tchr1\t10\tA\tG\tGENE1\tmissense_variant\tMODERATE\ttransition\tyes\t0.9\t0.1\t0.7\n",
    )
    write(
        results / genome / "gene_metrics" / "gene_variability.tsv",
        "gene_id\tgene_name\texon_bp\tvariant_count\tsnps_per_callable_kb\tpopA_callable_fraction\tpopB_callable_fraction\tclassification\n"
        "GENE1\taquaporin\t100\t1\t10\t0.9\t0.9\thypervariable\n",
    )

    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "make_publication_outputs.py"),
            "--genome",
            genome,
            "--samples",
            str(samples),
            "--results",
            str(results),
            "--outdir",
            str(tmp_path / "publication"),
        ],
        check=True,
    )
    assert (tmp_path / "publication" / "publication_output_manifest.json").is_file()
    assert (tmp_path / "publication" / "figures" / "Figure_3_FST_landscape.pdf").is_file()
    assert (tmp_path / "publication" / "tables" / "Table_S4_top_Weir_Cockerham_FST_sites.tsv").is_file()


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as directory:
        test_publication_outputs(Path(directory))
    print("OK")
