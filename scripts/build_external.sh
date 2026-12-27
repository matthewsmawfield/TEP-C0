#!/usr/bin/env bash
# Reproducible host-native build script for TEP-C0 external compiled codes:
#   1. Patched CLASS v3.3.4 (upstream lesgourg/class_public @ e858083 + external/patches/class_v3.3.4_tep.patch)
#   2. AlterBBN (upstream espensem/AlterBBN @ d3cc09a, built with host C compiler)
#
# Usage:
#   bash scripts/build_external.sh

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXT_DIR="${REPO_ROOT}/external"
PATCH_FILE="${EXT_DIR}/patches/class_v3.3.4_tep.patch"
PYTHON_BIN="${PYTHON_BIN:-python3}"

CLASS_UPSTREAM_URL="https://github.com/lesgourg/class_public.git"
CLASS_UPSTREAM_SHA="e858083"
ALTERBBN_UPSTREAM_URL="https://github.com/espensem/AlterBBN.git"
ALTERBBN_UPSTREAM_SHA="d3cc09a"

echo "=== TEP-C0 External Build (host: $(uname -s)/$(uname -m), python: $(${PYTHON_BIN} --version)) ==="

# 1. Build patched CLASS v3.3.4
CLASS_DIR="${EXT_DIR}/class"
if [ ! -d "${CLASS_DIR}/.git" ] && [ ! -f "${CLASS_DIR}/.git" ]; then
    echo "[CLASS] Cloning upstream class_public..."
    git clone "${CLASS_UPSTREAM_URL}" "${CLASS_DIR}"
fi

if ! grep -q "tep_mode" "${CLASS_DIR}/include/background.h" 2>/dev/null; then
    echo "[CLASS] Checking out upstream v3.3.4 (${CLASS_UPSTREAM_SHA}) and applying TEP source patch..."
    git -C "${CLASS_DIR}" fetch --all --tags || true
    git -C "${CLASS_DIR}" checkout "${CLASS_UPSTREAM_SHA}"
    git -C "${CLASS_DIR}" apply --check "${PATCH_FILE}"
    git -C "${CLASS_DIR}" apply "${PATCH_FILE}"
else
    echo "[CLASS] TEP source modifications already present in ${CLASS_DIR}."
fi

echo "[CLASS] Building libclass.a and classy Python extension..."
make -C "${CLASS_DIR}" clean || true
make -C "${CLASS_DIR}" -j"$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)"
(cd "${CLASS_DIR}/python" && "${PYTHON_BIN}" setup.py build_ext --inplace)

# 2. Build AlterBBN
BBN_DIR="${EXT_DIR}/AlterBBN"
if [ ! -d "${BBN_DIR}/.git" ] && [ ! -f "${BBN_DIR}/.git" ]; then
    echo "[AlterBBN] Cloning upstream AlterBBN..."
    git clone "${ALTERBBN_UPSTREAM_URL}" "${BBN_DIR}"
    git -C "${BBN_DIR}" checkout "${ALTERBBN_UPSTREAM_SHA}"
fi

echo "[AlterBBN] Building AlterBBN library and primary executable..."
make -C "${BBN_DIR}" clean || true
make -C "${BBN_DIR}" CC="${CC:-gcc}"

echo "=== External build complete ==="
echo "For Python imports, add ${CLASS_DIR}/python to PYTHONPATH."
