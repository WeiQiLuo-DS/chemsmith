#!/usr/bin/env bash
set -euo pipefail

DSH_HOME_VAL="${DSH_HOME:-$HOME/.dsh}"

while [ $# -gt 0 ]; do
  case "$1" in
    --dsh-home)
      DSH_HOME_VAL="$2"
      shift 2
      ;;
    *)
      echo "[chemsmith] Unknown argument: $1" >&2
      exit 2
      ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INSTALL_ROOT="$DSH_HOME_VAL/chemsmith"
SKILL_DIR="$DSH_HOME_VAL/skills/chemsmith"

HELPER=""
for h in "$INSTALL_ROOT/dsh_install_helper.py" "$SCRIPT_DIR/scripts/dsh_install_helper.py"; do
  if [ -f "$h" ]; then
    HELPER="$h"
    break
  fi
done

PY_EXE=""
for c in \
  "$INSTALL_ROOT/venv/bin/python" \
  python3 \
  python \
  "$DSH_HOME_VAL/dsh-runtimes/dsh-primary-runtime/dependencies/python/bin/python3"; do
  if command -v "$c" >/dev/null 2>&1; then
    PY_EXE="$(command -v "$c")"
    break
  elif [ -x "$c" ]; then
    PY_EXE="$c"
    break
  fi
done

if [ -n "$HELPER" ] && [ -n "$PY_EXE" ]; then
  "$PY_EXE" -X utf8 "$HELPER" unregister --dsh-home "$DSH_HOME_VAL"
else
  echo "[chemsmith] WARNING: Python or dsh_install_helper.py not found; check $DSH_HOME_VAL/profiles/*/cordis.patch.yml manually." >&2
fi

if [ -d "$SKILL_DIR" ]; then
  rm -rf "$SKILL_DIR"
  echo "[chemsmith] Removed $SKILL_DIR"
fi
EXO_BRIDGE_DST="$DSH_HOME_VAL/workbench-v2/parts/chemsmith.mjs"
if [ -f "$EXO_BRIDGE_DST" ]; then
  rm -f "$EXO_BRIDGE_DST"
  echo "[chemsmith] Removed $EXO_BRIDGE_DST"
fi
if [ -d "$INSTALL_ROOT" ]; then
  rm -rf "$INSTALL_ROOT"
  echo "[chemsmith] Removed $INSTALL_ROOT"
fi

echo "[chemsmith] Uninstall complete. Restart DeepSeek Harness (DSH) to apply."
