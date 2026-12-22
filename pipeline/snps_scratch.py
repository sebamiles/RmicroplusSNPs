"""WSL / Linux-native scratch helpers (FIFOs fail on /mnt/q NTFS)."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path


def to_wsl(path: Path | str) -> str:
    p = str(path).replace("\\", "/")
    if len(p) >= 2 and p[1] == ":":
        drive = p[0].lower()
        rest = p[2:].lstrip("/")
        return f"/mnt/{drive}/{rest}"
    return p


def prefer_wsl_path(path: Path | str) -> str:
    if os.name != "nt":
        s = str(path)
        if len(s) >= 2 and s[1] == ":":
            return to_wsl(s)
        return s
    return to_wsl(path)


def is_drvfs_mount(path: Path | str) -> bool:
    s = prefer_wsl_path(path).replace("\\", "/")
    return s.startswith("/mnt/") and len(s) > 6 and s[5].isalpha() and s[6] == "/"


def linux_scratch_dir(*parts: str) -> Path:
    """Directory on a Linux-native FS (supports FIFOs for STAR)."""
    root = os.environ.get("SNPS_LINUX_TMP", "").strip()
    if not root:
        root = os.environ.get("LABVSFIELD_LINUX_TMP", "").strip()
    if not root:
        root = "/tmp/snps_scratch" if Path("/tmp").is_dir() else tempfile.gettempdir()
    path = Path(root).joinpath(*parts)
    path.mkdir(parents=True, exist_ok=True)
    return path
