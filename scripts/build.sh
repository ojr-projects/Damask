#!/usr/bin/env bash
# One-command dev build: configure + build into build/, then copy _core*.so
# into src/damask/ so `import damask` works from the source tree.
#
# Environment overrides:
#   PYTHON       interpreter to build against (default: .venv/bin/python, else
#                main worktree .venv, else /home/oliver/code/HGSSE/.venv/bin/python)
#   BUILD_DIR    build directory              (default: build)
#   BUILD_TYPE   CMake build type             (default: Release)
#   DAMASK_NATIVE ON | OFF                    (default: ON)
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
VENV_BIN="$(dirname "$PYTHON")"
CMAKE="${CMAKE:-$VENV_BIN/cmake}"
command -v "$CMAKE" >/dev/null 2>&1 || CMAKE=cmake
BUILD_DIR="${BUILD_DIR:-$ROOT/build}"
BUILD_TYPE="${BUILD_TYPE:-Release}"
DAMASK_NATIVE="${DAMASK_NATIVE:-ON}"

GEN_ARGS=()
if [[ ! -f "$BUILD_DIR/CMakeCache.txt" ]] && [[ -x "$VENV_BIN/ninja" ]]; then
  GEN_ARGS=(-G Ninja -DCMAKE_MAKE_PROGRAM="$VENV_BIN/ninja")
fi

"$CMAKE" -S "$ROOT" -B "$BUILD_DIR" "${GEN_ARGS[@]}" \
  -DCMAKE_BUILD_TYPE="$BUILD_TYPE" \
  -DPython_EXECUTABLE="$PYTHON" \
  -DDAMASK_NATIVE="$DAMASK_NATIVE"
"$CMAKE" --build "$BUILD_DIR" --parallel

shopt -s nullglob
mods=("$BUILD_DIR"/_core*.so)
if [[ ${#mods[@]} -ne 1 ]]; then
  echo "build.sh: expected exactly one _core*.so in $BUILD_DIR, found ${#mods[@]}" >&2
  exit 1
fi
rm -f "$ROOT"/src/damask/_core*.so
cp -f "${mods[0]}" "$ROOT/src/damask/"
echo "build.sh: installed $(basename "${mods[0]}") into src/damask/"
