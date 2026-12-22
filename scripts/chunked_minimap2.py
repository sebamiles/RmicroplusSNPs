#!/usr/bin/env python3
"""Chunked minimap2 alignment: split query FASTA, align chunks, merge results.

Both MUMmer 3/4 and single-shot minimap2 OOM on ~2.5 Gbp genomes within
50 GB WSL. This script splits the query into ~500 MB chunks, aligns each
independently against the reference, and concatenates show-snps-format output.
Each chunk-alignment peaks at ~10-15 GB RAM.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path


def split_fasta(path: Path, chunk_mb: int, max_contig_mb: int) -> tuple[list[list[str]], int]:
    """Return groups of sequence headers that fit within chunk_mb each.
    
    Contigs larger than max_contig_mb are skipped. Returns (chunks, n_skipped).
    """
    max_bytes = max_contig_mb * 1024 * 1024
    chunk_bytes = chunk_mb * 1024 * 1024
    chunks: list[list[str]] = []
    current_chunk: list[str] = []
    current_size = 0
    n_skipped = 0

    current_header = ""
    seq_len = 0
    accumulating = False
    accumulating = False

    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                # Commit previous sequence
                if accumulating and current_header:
                    if seq_len > max_bytes:
                        n_skipped += 1
                    else:
                        if current_size + seq_len > chunk_bytes and current_chunk:
                            chunks.append(current_chunk)
                            current_chunk = []
                            current_size = 0
                        current_chunk.append(current_header)
                        current_size += seq_len
                current_header = line[1:].split()[0]
                seq_len = 0
                accumulating = True
            elif accumulating:
                seq_len += len(line)

        # Commit last sequence
        if accumulating and current_header:
            if seq_len > max_bytes:
                n_skipped += 1
            else:
                if current_size + seq_len > chunk_bytes and current_chunk:
                    chunks.append(current_chunk)
                    current_chunk = []
                    current_size = 0
                current_chunk.append(current_header)
                current_size += seq_len

    if current_chunk:
        chunks.append(current_chunk)

    return chunks, n_skipped


def extract_fasta_headers(input_path: Path, headers: set[str], output_path: Path):
    """Write sequences matching given headers from input_path to output_path."""
    include = False
    with input_path.open(encoding="utf-8", errors="replace") as f_in, \
         output_path.open("w", encoding="utf-8") as f_out:
        for line in f_in:
            if line.startswith(">"):
                hid = line[1:].split()[0]
                include = hid in headers
            if include:
                f_out.write(line)


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Chunked minimap2 alignment for large genomes"
    )
    ap.add_argument("--reference", required=True, help="Reference FASTA (secondary)")
    ap.add_argument("--query", required=True, help="Query FASTA (primary)")
    ap.add_argument("--ref-fasta", required=True, help="Same as --reference (for converter)")
    ap.add_argument("--qry-fasta", required=True, help="Same as --query (for converter)")
    ap.add_argument("--chunk-mb", type=int, default=500, help="Max chunk size in MB")
    ap.add_argument("--max-contig-mb", type=int, default=None,
                    help="Skip contigs larger than this (default: chunk-mb)")
    ap.add_argument("--out", required=True, help="Output .snps file")
    args = ap.parse_args()

    max_contig_mb = args.max_contig_mb or args.chunk_mb
    chunk_mb = args.chunk_mb

    ref_path = Path(args.reference)
    qry_path = Path(args.query)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    script_dir = Path(__file__).resolve().parent
    converter = script_dir / "paf_to_showsnps.py"

    # Split query into chunks
    max_bytes = max_contig_mb * 1024 * 1024
    print(f"Splitting {qry_path.name} into ~{chunk_mb} MB chunks "
          f"(max contig {max_contig_mb} MB)...",
          file=sys.stderr)
    chunks, n_skipped = split_fasta(qry_path, chunk_mb, max_contig_mb)
    total_contigs = sum(len(c) for c in chunks)
    print(f"  {len(chunks)} chunk(s), {total_contigs} contigs"
          + (f" ({n_skipped} large contig(s) skipped)" if n_skipped else ""),
          file=sys.stderr)

    # Align each chunk
    with out_path.open("w", encoding="utf-8") as out_handle:
        for i, headers in enumerate(chunks, 1):
            print(f"  Chunk {i}/{len(chunks)}: {len(headers)} contig(s) ...", file=sys.stderr)

            # Write chunk FASTA
            with tempfile.NamedTemporaryFile(
                mode="w", suffix=".fa", delete=False, encoding="utf-8"
            ) as tmp_fa:
                extract_fasta_headers(qry_path, set(headers), Path(tmp_fa.name))
                chunk_fa = tmp_fa.name

            try:
                # Run minimap2 -> converter sequentially, blocking on each chunk
                cmd_minimap2 = [
                    "minimap2", "-x", "asm5", "--cs=short", "-t1",
                    str(ref_path), chunk_fa,
                ]
                cmd_converter = [
                    sys.executable, str(converter),
                    "--ref", str(Path(args.ref_fasta)),
                    "--qry", str(Path(args.qry_fasta)),
                ]
                p1 = subprocess.Popen(cmd_minimap2, stdout=subprocess.PIPE,
                                      text=True)
                p2 = subprocess.Popen(cmd_converter, stdin=p1.stdout,
                                      stdout=subprocess.PIPE, text=True)
                p1.stdout.close()  # allow SIGPIPE propagation
                for line in p2.stdout:
                    out_handle.write(line)
                rc2 = p2.wait()
                rc1 = p1.wait()
                if rc1 != 0 or rc2 != 0:
                    print(f"    WARNING: minimap2 exit={rc1}, converter exit={rc2}",
                          file=sys.stderr)

            finally:
                Path(chunk_fa).unlink(missing_ok=True)

    print(f"Done. Output: {out_path} ({out_path.stat().st_size} bytes)", file=sys.stderr)


if __name__ == "__main__":
    main()
