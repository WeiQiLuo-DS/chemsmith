"""Pure-stdlib DSH Marketplace installation helper for ChemSmith (ASCII-only)."""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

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

    if re.search(r"(?m)^\s*(?:-\s*)?(?:id|serverName)\s*:\s*['\"]?chemsmith['\"]?\s*$", existing):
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
    lines = cleaned.splitlines()
    has_content = any(
        ln.strip() and not ln.strip().startswith("#")
        for ln in lines
    )
    if has_content:
        final_text = f"{cleaned}\n"
    else:
        comment_lines = [ln for ln in lines if ln.strip().startswith("#")]
        if comment_lines:
            final_text = "\n".join(comment_lines) + "\n[]\n"
        else:
            final_text = "[]\n"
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


_MIRRORS: List[Dict[str, Any]] = [
    {
        "name": "tuna",
        "index_url": "https://pypi.tuna.tsinghua.edu.cn/simple",
        "trusted_host": "pypi.tuna.tsinghua.edu.cn",
        "bypass_proxy": True,
    },
    {
        "name": "aliyun",
        "index_url": "https://mirrors.aliyun.com/pypi/simple/",
        "trusted_host": "mirrors.aliyun.com",
        "bypass_proxy": True,
    },
    {
        "name": "pypi",
        "index_url": "",
        "trusted_host": "",
        "bypass_proxy": False,
    },
]

_DEPENDENCY_SPECS = [
    "setuptools>=68.0",
    "wheel",
    "rdkit>=2023.9",
    "Pillow>=10.0",
    "PyYAML>=6.0",
    "mcp>=1.0.0,<2.0.0",
]


def _build_mirror_env(bypass_proxy: bool) -> Dict[str, str]:
    env = dict(os.environ)
    if bypass_proxy:
        for k in ("HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "PIP_PROXY", "http_proxy", "https_proxy", "all_proxy", "pip_proxy"):
            env.pop(k, None)
        env["NO_PROXY"] = "*"
        env["no_proxy"] = "*"
    env["PYTHONUTF8"] = "1"
    env["PIP_NO_INPUT"] = "1"
    return env


def _probe_mirror(index_url: str, bypass_proxy: bool, timeout_sec: float = 1.5) -> Optional[float]:
    url = index_url or "https://pypi.org/simple/"
    opener = (
        urllib.request.build_opener(urllib.request.ProxyHandler({}))
        if bypass_proxy
        else urllib.request.build_opener()
    )
    t0 = time.monotonic()
    for method in ("HEAD", "GET"):
        try:
            req = urllib.request.Request(url, method=method, headers={"User-Agent": "chemsmith-installer/2"})
            with opener.open(req, timeout=timeout_sec) as resp:
                if getattr(resp, "status", 200) < 500:
                    return time.monotonic() - t0
        except urllib.error.HTTPError as exc:
            if exc.code in (405, 501) and method == "HEAD":
                continue
            if exc.code < 500:
                return time.monotonic() - t0
            return None
        except Exception:
            return None
    return None


def _rank_mirrors(probe_timeout: float = 1.5) -> List[Dict[str, Any]]:
    scored: List[Tuple[int, float, int, Dict[str, Any]]] = []
    for idx, m in enumerate(_MIRRORS):
        lat = _probe_mirror(str(m["index_url"]), bool(m["bypass_proxy"]), timeout_sec=probe_timeout)
        if lat is not None:
            scored.append((0, lat, idx, m))
        else:
            scored.append((1, 0.0, idx, m))
    scored.sort(key=lambda item: (item[0], item[1], item[2]))
    return [item[3] for item in scored]


def _build_pip_step_args(
    python_path: Path,
    repo_root: Path,
    mirror: Optional[Dict[str, Any]] = None,
) -> Tuple[List[str], List[str]]:
    py_s = os.path.abspath(str(python_path))
    deps_args = [
        py_s,
        "-X",
        "utf8",
        "-m",
        "pip",
        "install",
        "--upgrade",
        "--prefer-binary",
        "--no-warn-script-location",
        "--timeout",
        "20",
        "--retries",
        "1",
    ]
    if mirror and mirror.get("index_url"):
        deps_args.extend(["-i", str(mirror["index_url"]), "--trusted-host", str(mirror["trusted_host"])])
    deps_args.extend(_DEPENDENCY_SPECS)

    pkg_args = [
        py_s,
        "-X",
        "utf8",
        "-m",
        "pip",
        "install",
        "--no-deps",
        "--no-build-isolation",
        "--no-warn-script-location",
        os.path.abspath(str(repo_root)),
    ]
    return deps_args, pkg_args


def pip_install(python_path: Path, repo_root: Path, wall_timeout: int = 180) -> int:
    py_s = os.path.abspath(str(python_path))
    repo_s = os.path.abspath(str(repo_root))

    probe = subprocess.run(
        [py_s, "-X", "utf8", "-c", "import rdkit, PIL, yaml, mcp, setuptools"],
        capture_output=True,
        text=True,
        check=False,
    )
    if probe.returncode == 0:
        print("[chemsmith] Required packages already present; installing chemsmith offline...", flush=True)
        _, pkg_args = _build_pip_step_args(python_path, repo_root, None)
        res = subprocess.run(pkg_args, check=False)
        return int(res.returncode)

    ranked = _rank_mirrors()
    order_str = " -> ".join(str(m["name"]) for m in ranked)
    print(f"[chemsmith] Mirror order after probe: {order_str}", flush=True)

    for mirror in ranked:
        name = str(mirror["name"])
        bypass = bool(mirror["bypass_proxy"])
        env = _build_mirror_env(bypass)
        deps_args, pkg_args = _build_pip_step_args(python_path, repo_root, mirror)
        mode_note = "direct (NO_PROXY=*)" if bypass else "configured proxy/default"
        print(f"[chemsmith] Installing chemsmith[all] wheels via {name} ({mode_note}, max {wall_timeout}s)...", flush=True)
        try:
            proc_deps = subprocess.run(deps_args, env=env, timeout=wall_timeout, check=False)
        except subprocess.TimeoutExpired:
            print(f"[chemsmith] Mirror {name} exceeded {wall_timeout}s wall-clock timeout; switching to next mirror...", flush=True)
            continue
        if proc_deps.returncode != 0:
            print(f"[chemsmith] Mirror {name} failed with exit code {proc_deps.returncode}; switching to next mirror...", flush=True)
            continue

        proc_pkg = subprocess.run(pkg_args, cwd=repo_s, env=env, timeout=60, check=False)
        if proc_pkg.returncode == 0:
            return 0
        print(f"[chemsmith] Package install step failed on {name} (exit code {proc_pkg.returncode}).", flush=True)

    sys.stderr.write(
        "[chemsmith] ERROR: pip install failed across all mirrors (tuna, aliyun, pypi).\n"
        "[chemsmith] Troubleshooting:\n"
        "[chemsmith]   1. Check your internet/DNS connection or disable global TUN VPN mode.\n"
        "[chemsmith]   2. Re-run the installer once network access is restored (the venv is reused idempotently).\n"
        "[chemsmith]   3. Optionally use a custom PyPI mirror via PIP_INDEX_URL.\n"
    )
    return 1


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="ChemSmith DSH profile installer helper")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_res = sub.add_parser("resolve-profiles")
    p_res.add_argument("--dsh-home", required=True)

    p_pip = sub.add_parser("pip-install")
    p_pip.add_argument("--python", required=True)
    p_pip.add_argument("--repo-root", required=True)
    p_pip.add_argument("--wall-timeout", type=int, default=180)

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

    if args.cmd == "pip-install":
        return pip_install(Path(args.python), Path(args.repo_root), wall_timeout=int(args.wall_timeout))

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
