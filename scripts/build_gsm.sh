#!/usr/bin/env bash
# Build the C++ `gsm` program (ZimmermanGroup/molecularGSM) with the Q-Chem
# interface and install it into the active pixi `gsm` environment.
#
#     pixi run -e gsm build-gsm
#
# The compiler, CMake and MKL come from the environment, so no HPC modules are
# needed. The molecularGSM commit is pinned so every user builds the same code.
# Override with GSM_REV=<commit> or GSM_BACKEND=<QCHEM|ORCA|...> if you need to.
set -euo pipefail

: "${CONDA_PREFIX:?Run this through pixi: pixi run -e gsm build-gsm}"

GSM_REPO="${GSM_REPO:-https://github.com/ZimmermanGroup/molecularGSM.git}"
GSM_REV="${GSM_REV:-cd668e0cc1c8b6c40ee9f8f2fa0fd1b1294de774}"
GSM_BACKEND="${GSM_BACKEND:-QCHEM}"

workdir="$(mktemp -d)"
trap 'rm -rf "$workdir"' EXIT

git clone --quiet "$GSM_REPO" "$workdir/src"
git -C "$workdir/src" checkout --quiet "$GSM_REV"

MKLROOT="$CONDA_PREFIX" cmake -S "$workdir/src" -B "$workdir/build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
    "-DGSM_ENABLE_${GSM_BACKEND}=1"
cmake --build "$workdir/build" --parallel "${GSM_BUILD_JOBS:-4}"

built="$(find "$workdir/build" -type f -name gsm -perm -u+x | head -n 1)"
if [ -z "$built" ]; then
    echo "build finished but no gsm executable was produced" >&2
    exit 1
fi
install -m 755 "$built" "$CONDA_PREFIX/bin/gsm"
echo "Installed $CONDA_PREFIX/bin/gsm (molecularGSM $GSM_REV, backend $GSM_BACKEND)"
