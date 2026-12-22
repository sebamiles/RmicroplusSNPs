"""Mamba env PATH prefixes + GATK_LOCAL_JAR fix.

Reuses the same smileseq-* env layout as LabVsField (lvf_envs.py).
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence

MAMBA_ENVS = Path(os.environ.get("SMILESEQ_ENVS_DIR", "/home/smiles/.local/share/mamba/envs"))

ENV_BY_NAME = {
    "core": MAMBA_ENVS / "smileseq-core" / "bin",
    "assembly": MAMBA_ENVS / "smileseq-assembly" / "bin",
    "comparison": MAMBA_ENVS / "smileseq-comparison" / "bin",
    "selection": MAMBA_ENVS / "smileseq-selection" / "bin",
    "r": MAMBA_ENVS / "smileseq-r" / "bin",
    "python-data": MAMBA_ENVS / "smileseq-python-data" / "bin",
    "annotation": MAMBA_ENVS / "smileseq-annotation" / "bin",
    "te": MAMBA_ENVS / "smileseq-te" / "bin",
}


def env_prefix(name: str) -> str:
    try:
        return str(ENV_BY_NAME[name])
    except KeyError as exc:
        known = ", ".join(sorted(ENV_BY_NAME))
        raise KeyError(f"Unknown env '{name}'. Known: {known}") from exc


def env_root(name: str) -> Path:
    return ENV_BY_NAME[name].parent


def gatk_local_jar() -> Optional[Path]:
    """Locate gatk-package-*-local.jar under smileseq-selection."""
    share = env_root("selection") / "share"
    if not share.is_dir():
        return None
    jars = sorted(share.glob("gatk4-*/gatk-package-*-local.jar"))
    return jars[-1] if jars else None


def build_env(env_name: str, extra: Optional[Mapping[str, str]] = None) -> Dict[str, str]:
    """os.environ with PATH prefix and GATK_LOCAL_JAR when using selection."""
    env = os.environ.copy()
    prefix = env_prefix(env_name)
    env["PATH"] = prefix + os.pathsep + env.get("PATH", "")
    if env_name == "selection":
        jar = gatk_local_jar()
        if jar is not None:
            env["GATK_LOCAL_JAR"] = str(jar)
    if extra:
        env.update(extra)
    return env


def run_cmd(
    cmd: Sequence[str],
    env_name: str,
    cwd: Optional[Path] = None,
    check: bool = True,
    capture: bool = False,
    timeout: Optional[int] = None,
) -> subprocess.CompletedProcess:
    env = build_env(env_name)
    print(f"  [{env_name}] $ {' '.join(str(c) for c in list(cmd)[:10])}{'...' if len(cmd) > 10 else ''}")
    result = subprocess.run(
        list(cmd),
        env=env,
        cwd=str(cwd) if cwd else None,
        capture_output=capture,
        text=True if capture else None,
        timeout=timeout,
    )
    if check and result.returncode != 0:
        err = ""
        if capture and result.stderr:
            err = result.stderr[:800]
        raise RuntimeError(
            f"Command failed ({result.returncode}): {' '.join(str(c) for c in list(cmd)[:6])} {err}"
        )
    return result


def shell_prefix(env_name: str) -> str:
    """Bash preamble for Snakemake shell blocks."""
    prefix = env_prefix(env_name)
    lines = [f'export PATH="{prefix}:$PATH"']
    if env_name == "selection":
        jar = gatk_local_jar()
        if jar is not None:
            lines.append(f'export GATK_LOCAL_JAR="{jar}"')
    return " && ".join(lines)
