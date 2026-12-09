"""Pure-stdlib DSH Marketplace installation helper for ChemSmith (ASCII-only)."""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path
from typing import Iterable, List

BEGIN_MARKER = "# BEGIN chemsmith (managed by chemsmith installer)"
END_MARKER = "# END chemsmith"


def _atomic_write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(content, encoding="utf-8", newline="\n")
    os.replace(tmp, path)


def resolve_profiles(dsh_home: Path) -> List[Path]:
    """Resolve DSH profile directories following DSH-Plugins-Marketplace rules."""
    candidates: List[Path] = []
    seen = set()

    def add_if_dir(p: Path) -> None:
        try:
            rp = p.resolve()
        except OSError:
            rp = p
        if rp.is_dir() and str(rp) not in seen:
            seen.add(str(rp))
            candidates.append(rp)

    env_dir = os.environ.get("DSH_PROFILE_DIR", "").strip()
    if env_dir:
        add_if_dir(Path(env_dir))

    cfg_file = dsh_home / "marketplace" / "config.json"
    if cfg_file.is_file():
        try:
            cfg = json.loads(cfg_file.read_text(encoding="utf-8"))
            target = str(cfg.get("targetProfile") or "").strip()
            if target and re.match(r"^[a-zA-Z0-9_-]+$", target):
                add_if_dir(dsh_home / "profiles" / target)
        except Exception:
            pass

    env_profile = os.environ.get("DSH_PROFILE", "").strip()
    if env_profile and re.match(r"^[a-zA-Z0-9_-]+$", env_profile):
        add_if_dir(dsh_home / "profiles" / env_profile)

    profiles_root = dsh_home / "profiles"
    if profiles_root.is_dir():
        for child in sorted(profiles_root.iterdir(), key=lambda x: x.name):
            if not child.is_dir():
                continue
            if (child / "cordis.patch.yml").exists() or (child / "package.json").exists():
                add_if_dir(child)

    return candidates


def _yaml_single_quote(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


def _build_managed_block(python_path: Path) -> str:
    cmd_yaml = _yaml_single_quote(os.path.abspath(str(python_path)))
    return "\n".join([
        BEGIN_MARKER,
        "- insert:",
        "    - id: chemsmith",
        "      name: '@deepseek-ai/dsh-mcp-client'",
        "      config:",
        "        serverName: chemsmith",
        "        transport: stdio",
        f"        command: {cmd_yaml}",
        "        args:",
        "          - '-X'",
        "          - 'utf8'",
        "          - '-m'",
        "          - 'chemsmith'",
        "          - 'mcp'",
        "        cwd: !!js process.cwd()",
        END_MARKER,
    ])


_BLOCK_RE = re.compile(
    r"(?ms)^" + re.escape(BEGIN_MARKER) + r"\r?\n.*?^" + re.escape(END_MARKER) + r"\r?\n?"
)


def _strip_empty_placeholder(text: str) -> str:
    lines = [ln for ln in text.splitlines() if not re.match(r"^\[\]\s*$", ln)]
    return "\n".join(lines).strip()


def register_patch(patch_path: Path, python_path: Path) -> str:
    existing = patch_path.read_text(encoding="utf-8") if patch_path.is_file() else ""
    block = _build_managed_block(python_path)

    if BEGIN_MARKER in existing and END_MARKER in existing:
        updated = _BLOCK_RE.sub(lambda _m: block + "\n", existing, count=1)
        updated = re.sub(r"\n{3,}", "\n\n", updated).strip() + "\n"
        _atomic_write(patch_path, updated)
        return f"UPDATED:{patch_path}"

    if re.search(r"(?m)^\s*(?:id|serverName)\s*:\s*['\"]?chemsmith['\"]?\s*$", existing):
        return f"SKIPPED_EXISTING:{patch_path}"

    base = _strip_empty_placeholder(existing)
    content = f"{base}\n\n{block}\n" if base else f"{block}\n"
    _atomic_write(patch_path, content)
    return f"REGISTERED:{patch_path}"


def unregister_patch(patch_path: Path) -> str:
    if not patch_path.is_file():
        return f"MISSING:{patch_path}"
    existing = patch_path.read_text(encoding="utf-8")
    if BEGIN_MARKER not in existing:
        return f"UNCHANGED:{patch_path}"
    cleaned = _BLOCK_RE.sub("", existing)
    cleaned = re.sub(r"\n{3,}", "\n\n", cleaned).strip()
    has_content = any(
        ln.strip() and not ln.strip().startswith("#")
        for ln in cleaned.splitlines()
    )
    final_text = f"{cleaned}\n" if has_content else "[]\n"
    _atomic_write(patch_path, final_text)
    return f"UNREGISTERED:{patch_path}"


def _collect_patch_files(dsh_home: Path, explicit_dirs: Iterable[str]) -> List[Path]:
    seen = set()
    files: List[Path] = []

    def add_dir(d: Path) -> None:
        pf = (d / "cordis.patch.yml").resolve() if d.exists() else (d / "cordis.patch.yml")
        if str(pf) not in seen and pf.is_file():
            seen.add(str(pf))
            files.append(pf)

    for raw in explicit_dirs:
        if raw.strip():
            add_dir(Path(raw))
    env_dir = os.environ.get("DSH_PROFILE_DIR", "").strip()
    if env_dir:
        add_dir(Path(env_dir))
    profiles_root = dsh_home / "profiles"
    if profiles_root.is_dir():
        for child in sorted(profiles_root.iterdir(), key=lambda x: x.name):
            if child.is_dir():
                add_dir(child)
    return files


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="ChemSmith DSH profile installer helper")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_res = sub.add_parser("resolve-profiles")
    p_res.add_argument("--dsh-home", required=True)

    p_reg = sub.add_parser("register")
    p_reg.add_argument("--python", required=True)
    p_reg.add_argument("--profile-dir", action="append", default=[])

    p_unreg = sub.add_parser("unregister")
    p_unreg.add_argument("--dsh-home", required=True)
    p_unreg.add_argument("--profile-dir", action="append", default=[])

    args = parser.parse_args(argv)

    if args.cmd == "resolve-profiles":
        dsh_home = Path(args.dsh_home)
        found = resolve_profiles(dsh_home)
        if not found:
            sys.stderr.write(
                f"ERROR: No initialized DSH profile found under '{dsh_home}'. "
                "Please open DeepSeek Harness (DSH) Desktop at least once before installing ChemSmith.\n"
            )
            return 1
        for p in found:
            print(str(p))
        return 0

    if args.cmd == "register":
        py = Path(args.python)
        if not args.profile_dir:
            sys.stderr.write("ERROR: register requires at least one --profile-dir\n")
            return 1
        for d in args.profile_dir:
            print(register_patch(Path(d) / "cordis.patch.yml", py))
        return 0

    if args.cmd == "unregister":
        dsh_home = Path(args.dsh_home)
        for pf in _collect_patch_files(dsh_home, args.profile_dir):
            print(unregister_patch(pf))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
