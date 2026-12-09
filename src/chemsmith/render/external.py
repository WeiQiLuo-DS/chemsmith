"""Optional external command hooks for binary .cdx conversion or external renderers."""

from __future__ import annotations

import os
import shlex
import subprocess
from pathlib import Path
from typing import Any, Dict, Optional, Union


def _split_hook_cmd(tmpl: str) -> list[str]:
    if os.name == "nt":
        parts = shlex.split(tmpl, posix=False)
        cleaned = []
        for tok in parts:
            if len(tok) >= 2 and ((tok[0] == '"' and tok[-1] == '"') or (tok[0] == "'" and tok[-1] == "'")):
                tok = tok[1:-1]
            cleaned.append(tok)
        return cleaned
    return shlex.split(tmpl, posix=True)


def _run_hook(env_var: str, src: Path, dst: Path) -> Dict[str, Any]:
    tmpl = os.environ.get(env_var, "").strip()
    if not tmpl:
        return {
            "ok": False,
            "error": (
                f"External hook environment variable {env_var} is not configured. "
                f"Native ChemSmith outputs are strict DTD .cdxml, clean-room .svg, and .png."
            ),
        }
    parts = [tok.replace("{in}", str(src)).replace("{out}", str(dst)) for tok in _split_hook_cmd(tmpl)]
    dst.parent.mkdir(parents=True, exist_ok=True)
    try:
        proc = subprocess.run(parts, capture_output=True, text=True, check=False)
    except OSError as exc:
        return {"ok": False, "error": f"Failed to execute {env_var}: {exc}"}
    if proc.returncode != 0:
        return {
            "ok": False,
            "error": f"{env_var} exited with code {proc.returncode}: {proc.stderr.strip() or proc.stdout.strip()}",
        }
    if not dst.is_file() or dst.stat().st_size <= 0:
        return {
            "ok": False,
            "reason": "external_output_missing",
            "returncode": 0,
            "error": f"{env_var} exited with code 0 but output file is missing or empty: {dst}",
        }
    return {"ok": True, "path": str(dst)}


def run_external_cdx(cdxml_path: Union[str, Path], out_cdx: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    """Run user-configured CHEMSMITH_CDX_CMD (with {in}/{out}) to emit binary .cdx."""
    src = Path(cdxml_path)
    dst = Path(out_cdx) if out_cdx is not None else src.with_suffix(".cdx")
    return _run_hook("CHEMSMITH_CDX_CMD", src, dst)


def run_external_exact_render(cdxml_path: Union[str, Path], out_png: Optional[Union[str, Path]] = None) -> Dict[str, Any]:
    """Run user-configured CHEMSMITH_EXACT_RENDER_CMD (with {in}/{out}) if provided."""
    src = Path(cdxml_path)
    dst = Path(out_png) if out_png is not None else src.with_suffix(".png")
    return _run_hook("CHEMSMITH_EXACT_RENDER_CMD", src, dst)
