#!/usr/bin/env python3
"""Record tool versions using snps_env PATH prefixes."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pipeline.snps_env import build_env  # noqa: E402


TOOLS = [
    ("core", ["STAR", "--version"]),
    ("core", ["fastp", "--version"]),
    ("core", ["samtools", "--version"]),
    ("core", ["gffread", "--version"]),
    ("selection", ["gatk", "--version"]),
    ("selection", ["bcftools", "--version"]),
    ("assembly", ["bbmap.sh", "version"]),
]


def main() -> None:
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "results/versions.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    versions = {}
    for env_name, cmd in TOOLS:
        key = cmd[0]
        try:
            env = build_env(env_name)
            r = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=60)
            text = (r.stdout or r.stderr or "").strip().splitlines()
            versions[key] = text[0] if text else f"exit={r.returncode}"
        except Exception as exc:  # noqa: BLE001
            versions[key] = f"ERROR: {exc}"
    # jar path
    from pipeline.snps_env import gatk_local_jar

    jar = gatk_local_jar()
    versions["GATK_LOCAL_JAR"] = str(jar) if jar else "NOT_FOUND"
    out.write_text(json.dumps(versions, indent=2), encoding="utf-8")
    print(json.dumps(versions, indent=2))


if __name__ == "__main__":
    main()
