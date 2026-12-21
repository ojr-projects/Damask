#!/usr/bin/env bash
# Build damask._core and run pytest. Extra args are forwarded to pytest.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ -z "${PYTHON:-}" ]]; then
  if [[ -x "$ROOT/.venv/bin/python" ]]; then
    PYTHON="$ROOT/.venv/bin/python"
  else
    _common="$(git -C "$ROOT" rev-parse --path-format=absolute --git-common-dir 2>/dev/null || true)"
    if [[ -n "$_common" && -x "$(dirname "$_common")/.venv/bin/python" ]]; then
      PYTHON="$(dirname "$_common")/.venv/bin/python"
    elif [[ -x "/home/oliver/code/HGSSE/.venv/bin/python" ]]; then
      PYTHON="/home/oliver/code/HGSSE/.venv/bin/python"
    else
      PYTHON="$(command -v python3)"
    fi
  fi
fi
export PYTHON
"$ROOT/scripts/build.sh"
PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}" "$PYTHON" -m pytest "$@"
