#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DSH_HOME_VAL="${DSH_HOME:-$HOME/.dsh}"
PYTHON_EXE=""
VENV_DIR=""
SKIP_PIP=0

while [ $# -gt 0 ]; do
  case "$1" in
    --dsh-home)
      DSH_HOME_VAL="$2"
      shift 2
      ;;
    --python)
      PYTHON_EXE="$2"
      shift 2
      ;;
    --venv-dir)
      VENV_DIR="$2"
      shift 2
      ;;
    --skip-pip)
      SKIP_PIP=1
      shift
      ;;
    *)
      echo "[chemsmith] Unknown argument: $1" >&2
      exit 2
      ;;
  esac
done

check_python() {
  local cand="$1"
  if [ -z "$cand" ]; then
    return 1
  fi
  if command -v "$cand" >/dev/null 2>&1; then
    cand="$(command -v "$cand")"
  elif [ ! -x "$cand" ]; then
    return 1
  fi
  if "$cand" -c "import sys, venv, ensurepip; raise SystemExit(0 if sys.version_info >= (3, 10) else 1)" >/dev/null 2>&1; then
    "$cand" -c "import sys; print(sys.executable)"
    return 0
  fi
  return 1
}

BASE_PY=""
if [ -n "$PYTHON_EXE" ]; then
  BASE_PY="$(check_python "$PYTHON_EXE" || true)"
else
  for cand in \
    python3 \
    python \
    "$DSH_HOME_VAL/dsh-runtimes/dsh-primary-runtime/dependencies/python/bin/python3" \
    "$DSH_HOME_VAL"/dsh-runtimes/*/dependencies/python/bin/python3; do
    BASE_PY="$(check_python "$cand" || true)"
    if [ -n "$BASE_PY" ]; then
      break
    fi
  done
fi

if [ -z "$BASE_PY" ]; then
  echo "[chemsmith] ERROR: Python 3.10+ (with venv & ensurepip) was not found. Please install Python 3.11+ and retry." >&2
  exit 1
fi
echo "[chemsmith] Using Python: $BASE_PY"

HELPER_SRC="$REPO_ROOT/scripts/dsh_install_helper.py"
PROFILE_DIRS=()
while IFS= read -r line; do
  [ -n "$line" ] && PROFILE_DIRS+=("$line")
done < <("$BASE_PY" -X utf8 "$HELPER_SRC" resolve-profiles --dsh-home "$DSH_HOME_VAL")

if [ "${#PROFILE_DIRS[@]}" -eq 0 ]; then
  echo "[chemsmith] ERROR: No DSH profile directories found under $DSH_HOME_VAL" >&2
  exit 1
fi
echo "[chemsmith] Target DSH profile(s): ${PROFILE_DIRS[*]}"

INSTALL_ROOT="$DSH_HOME_VAL/chemsmith"
mkdir -p "$INSTALL_ROOT"

RUNTIME_PY="$BASE_PY"
if [ "$SKIP_PIP" -eq 0 ]; then
  TARGET_VENV="${VENV_DIR:-$INSTALL_ROOT/venv}"
  if [ ! -x "$TARGET_VENV/bin/python" ]; then
    echo "[chemsmith] Creating virtual environment at $TARGET_VENV ..."
    "$BASE_PY" -m venv "$TARGET_VENV"
  fi
  RUNTIME_PY="$(cd "$(dirname "$TARGET_VENV/bin/python")" && pwd)/python"

  if "$RUNTIME_PY" -X utf8 -c "import rdkit, PIL, yaml, mcp" >/dev/null 2>&1; then
    echo "[chemsmith] Required packages already present; installing chemsmith offline..."
    (cd "$REPO_ROOT" && "$RUNTIME_PY" -X utf8 -m pip install --no-deps --no-build-isolation --no-warn-script-location ".")
  else
    echo "[chemsmith] Installing chemsmith[all] (RDKit, Pillow, PyYAML, MCP)..."
    if ! (cd "$REPO_ROOT" && "$RUNTIME_PY" -X utf8 -m pip install --upgrade --no-warn-script-location --progress-bar off --timeout 25 --retries 1 ".[all]"); then
      echo "[chemsmith] Default PyPI failed or timed out; retrying domestic mirrors without proxy..."
      if ! (cd "$REPO_ROOT" && env -u HTTP_PROXY -u HTTPS_PROXY -u ALL_PROXY -u http_proxy -u https_proxy -u all_proxy NO_PROXY="pypi.tuna.tsinghua.edu.cn,mirrors.aliyun.com" no_proxy="pypi.tuna.tsinghua.edu.cn,mirrors.aliyun.com" "$RUNTIME_PY" -X utf8 -m pip install --upgrade --no-warn-script-location --progress-bar off --timeout 25 --retries 1 -i https://pypi.tuna.tsinghua.edu.cn/simple --trusted-host pypi.tuna.tsinghua.edu.cn ".[all]"); then
        echo "[chemsmith] Tsinghua mirror failed; retrying Aliyun mirror without proxy..."
        (cd "$REPO_ROOT" && env -u HTTP_PROXY -u HTTPS_PROXY -u ALL_PROXY -u http_proxy -u https_proxy -u all_proxy NO_PROXY="pypi.tuna.tsinghua.edu.cn,mirrors.aliyun.com" no_proxy="pypi.tuna.tsinghua.edu.cn,mirrors.aliyun.com" "$RUNTIME_PY" -X utf8 -m pip install --upgrade --no-warn-script-location --progress-bar off --timeout 25 --retries 1 -i https://mirrors.aliyun.com/pypi/simple/ --trusted-host mirrors.aliyun.com ".[all]")
      fi
    fi
  fi
fi

SKILL_DIR="$DSH_HOME_VAL/skills/chemsmith"
mkdir -p "$SKILL_DIR"
cp "$REPO_ROOT/SKILL.md" "$SKILL_DIR/SKILL.md"
cp "$REPO_ROOT/AI_SETUP.md" "$SKILL_DIR/AI_SETUP.md"

if [ -d "$REPO_ROOT/examples" ]; then
  mkdir -p "$INSTALL_ROOT/examples"
  cp -R "$REPO_ROOT/examples/." "$INSTALL_ROOT/examples/"
fi
cp "$HELPER_SRC" "$INSTALL_ROOT/dsh_install_helper.py"
cp "$REPO_ROOT/uninstall.sh" "$INSTALL_ROOT/uninstall.sh"
cp "$REPO_ROOT/uninstall.ps1" "$INSTALL_ROOT/uninstall.ps1"
chmod +x "$INSTALL_ROOT/uninstall.sh" || true

REG_ARGS=(-X utf8 "$INSTALL_ROOT/dsh_install_helper.py" register --python "$RUNTIME_PY")
for pd in "${PROFILE_DIRS[@]}"; do
  REG_ARGS+=(--profile-dir "$pd")
done
"$RUNTIME_PY" "${REG_ARGS[@]}"

if [ "$SKIP_PIP" -eq 1 ]; then
  export PYTHONPATH="$REPO_ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
fi

echo "[chemsmith] Running self-tests (packs & mcp --selftest)..."
"$RUNTIME_PY" -X utf8 -m chemsmith packs
"$RUNTIME_PY" -X utf8 -m chemsmith mcp --selftest

echo ""
echo "[chemsmith] Installation completed successfully!"
echo "[chemsmith] Skill installed at: $SKILL_DIR/SKILL.md"
echo "[chemsmith] IMPORTANT: Please completely close and reopen DeepSeek Harness (DSH) Desktop once to activate ChemSmith."
echo "[chemsmith] To uninstall later, run: bash $INSTALL_ROOT/uninstall.sh"
